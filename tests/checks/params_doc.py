#!/usr/bin/env python3
"""Check that documentation/params.md still describes the parameters the code reads.

The "Every key, A to Z" table is the contract: a key marked ✗ is inert, any other key is live.
Fails when
  - the code reads a key the table does not list, or lists as inert;
  - the table lists a live key that nothing reads any more;
  - a key set in nextflow.config's params block, params.yml or params_example/*.yml is not in
    the table, so an operator meets a key nobody explained;
  - the counts in the sentence above the table no longer match it;
  - a live key has no scope (project, cohort, both or run) in the table's last column, or an
    inert one has one;
  - lib/ParamIndex.groovy, which gives the pipeline each key's scope and steps, is not what the
    table generates.

    tests/checks/params_doc.py
    tests/checks/params_doc.py --update     # write lib/ParamIndex.groovy from the table
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "documentation" / "params.md"
INDEX = ROOT / "lib" / "ParamIndex.groovy"
SCOPES = ("project", "cohort", "both", "run")

# Spellings the code accepts that are deliberately not documented as keys of their own
ALIASES = {"cleanStaleFamilies"}  # camelCase form of clean_stale_families, main.nf

# Methods of the params map, not keys
MAP_METHODS = {"containsKey", "get", "keySet", "each", "collect", "findAll", "getOrDefault",
               "size", "isEmpty", "toString", "entrySet", "values"}


def strip_comments(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    return re.sub(r"(?m)(^|[^:\"'])//.*$", r"\1", text)


def params_block(config):
    """Text of the top-level `params { ... }` block of nextflow.config, by brace matching."""
    start = re.search(r"(?m)^params\s*\{", config)
    if not start:
        return "", config
    depth, i = 0, start.end() - 1
    while i < len(config):
        if config[i] == "{":
            depth += 1
        elif config[i] == "}":
            depth -= 1
            if depth == 0:
                return config[start.end():i], config[:start.start()] + config[i + 1:]
        i += 1
    sys.exit("params_doc: unbalanced params block in nextflow.config")


def keys_read(text):
    keys = set(re.findall(r"\bparams\.([A-Za-z_]\w*)", text))
    keys |= set(re.findall(r"\bparams\[\s*['\"](\w+)['\"]\s*\]", text))
    keys |= set(re.findall(r"\bparams\.(?:get|containsKey)\(\s*['\"](\w+)['\"]", text))
    # Lists of names checked with params[key], e.g. ['ancestry_reference', ...].findAll { key -> !params[key] }
    for names, _var in re.findall(r"\[([^\[\]]*)\]\s*\.findAll\s*\{\s*(\w+)\s*->\s*!?params\[\2\]", text):
        keys |= set(re.findall(r"['\"](\w+)['\"]", names))
    return keys - MAP_METHODS


def yaml_top_keys(path):
    return {m.group(1) for m in re.finditer(r"(?m)^([A-Za-z_]\w*)\s*:", path.read_text())}


def valid_steps():
    """The step names main.nf accepts in `steps`."""
    match = re.search(r"def valid_steps = \[([^\]]*)\]", (ROOT / "main.nf").read_text())
    if not match:
        sys.exit("params_doc: no `def valid_steps = [...]` in main.nf")
    return re.findall(r"'(\w+)'", match.group(1))


def index_rows(section):
    """[key, inert, read when, scope] for every row of the A-Z table."""
    rows = []
    for line in section.splitlines():
        match = re.match(r"^\| `(\w+)`( [^|]*)?\|(.*)\|\s*$", line)
        if match:
            cells = [cell.strip() for cell in match.group(3).split("|")]
            rows.append((match.group(1), "✗" in (match.group(2) or ""), cells[0], cells[-1]))
    return rows


def render_index(rows, steps):
    """The text of lib/ParamIndex.groovy: each live key's scope and the steps that read it."""
    lines = [
        "/**",
        " * Every parameter's scope, and the steps that read it.",
        " *",
        " * GENERATED from the \"Every key, A to Z\" table of documentation/params.md by",
        " * tests/checks/params_doc.py --update. Do not edit: change the table, then regenerate.",
        " * CI fails when the two differ.",
        " *",
        " * SCOPE: 'project' for a key that shapes files under samples/ or families/, which the cohorts",
        " * of a data directory share; 'cohort' for one that names the cohort, says what it runs or only",
        " * changes files under cohorts/<cohort>/; 'both' for resources; 'run' for what one run may do,",
        " * which belongs on the command line. STEPS: the steps the table's \"Read when\" names for the",
        " * key, empty when it is read whatever the steps.",
        " */",
        "class ParamIndex {",
        "",
        "    static final Map<String, String> SCOPE = [",
    ]
    live = [(key, read_when, scope) for key, inert, read_when, scope in rows if not inert]
    for key, _read_when, scope in sorted(live):
        lines.append(f"        '{key}': '{scope}',")
    lines += ["    ]", "", "    static final Map<String, List<String>> STEPS = ["]
    for key, read_when, _scope in sorted(live):
        # "always", "most steps", "optional", "... and everything downstream": no step decides
        whatever = read_when.startswith(("always", "most steps", "optional")) or "everything downstream" in read_when
        named = [] if whatever else [name for name in re.findall(r"`(\w+)`", read_when) if name in steps]
        named = sorted(set(named), key=steps.index)
        lines.append(f"        '{key}': [{', '.join(repr(name) for name in named)}],")
    lines += ["    ]", "}", ""]
    return "\n".join(lines)


def main():
    doc = DOC.read_text()
    section = re.search(r"(?ms)^## Every key, A to Z\n(.*?)^## ", doc)
    if not section:
        sys.exit("params_doc: no '## Every key, A to Z' section in documentation/params.md")
    rows = re.findall(r"(?m)^\| `(\w+)`( [^|]*)?\|", section.group(1))
    live = {key for key, marks in rows if "✗" not in (marks or "")}
    inert = {key for key, marks in rows if "✗" in (marks or "")}

    config = (ROOT / "nextflow.config").read_text()
    block, rest_of_config = params_block(strip_comments(config))
    sources = [rest_of_config]
    for pattern in ("*.nf", "workflows/*.nf", "modules/**/*.nf", "lib/*.groovy"):
        sources += [strip_comments(p.read_text()) for p in ROOT.glob(pattern)]
    read = set().union(*(keys_read(s) for s in sources)) - ALIASES

    declared = {m.group(1) for m in re.finditer(r"(?m)^\s*([A-Za-z_]\w*)\s*=", block)}
    in_files = {"nextflow.config params block": declared}
    for path in [ROOT / "params.yml", *sorted((ROOT / "params_example").glob("*.yml"))]:
        in_files[str(path.relative_to(ROOT))] = yaml_top_keys(path)

    errors = []
    for key in sorted(read - live - inert):
        errors.append(f"`{key}` is read by the code but missing from the A-Z table")
    for key in sorted(read & inert):
        errors.append(f"`{key}` is marked inert (✗) but the code reads it")
    for key in sorted(live - read):
        errors.append(f"`{key}` is documented as live but nothing reads it: mark it ✗ or remove it")
    for where, keys in in_files.items():
        for key in sorted(keys - live - inert):
            errors.append(f"`{key}` is set in {where} but missing from the A-Z table")

    counts = re.search(r"(\d+) keys are read by the code; (\d+) more", section.group(1))
    if not counts:
        errors.append("the 'N keys are read by the code; M more' sentence is gone from the A-Z section")
    elif (int(counts.group(1)), int(counts.group(2))) != (len(live), len(inert)):
        errors.append(f"the A-Z section says {counts.group(1)} live and {counts.group(2)} inert keys; "
                      f"the table has {len(live)} and {len(inert)}")

    table = index_rows(section.group(1))
    for key, is_inert, _read_when, scope in table:
        if is_inert and scope != "–":
            errors.append(f"`{key}` is inert and has the scope '{scope}': give it –")
        elif not is_inert and scope not in SCOPES:
            errors.append(f"`{key}` has the scope '{scope}': one of {', '.join(SCOPES)}")
    generated = render_index(table, valid_steps())
    if "--update" in sys.argv[1:]:
        if not errors:
            INDEX.write_text(generated)
            print(f"params_doc: wrote {INDEX.relative_to(ROOT)}")
    elif not INDEX.is_file() or INDEX.read_text() != generated:
        errors.append("lib/ParamIndex.groovy is not what the A-Z table generates: "
                      "run tests/checks/params_doc.py --update")

    if errors:
        print("documentation/params.md is out of step with the code:")
        for e in errors:
            print(f"  - {e}")
        return 1
    print(f"params_doc: ok ({len(live)} live keys, {len(inert)} inert, all read keys documented)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
