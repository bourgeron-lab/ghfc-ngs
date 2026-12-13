#!/usr/bin/env nextflow

/*
 * WisecondorX cohort merge module
 * Merges all family WisecondorX aberrations BED files into cohort-level BED file, with a Parquet copy
 */

nextflow.enable.dsl=2

process MERGE_COHORT_ABERRATIONS {
  /*
  Merge all family WisecondorX aberrations BED files into cohort-level BED file

  Parameters
  ----------
  cohort_name : val
    Name of the cohort
  family_bed_files : list
    List of family aberrations BED files
  tsv_parquet : path
    modules/parquet/scripts/tsv_parquet, which writes the Parquet copy

  Returns
  -------
  Tuple of cohort name and merged BED file; and its Parquet copy (<cohort>_aberrations.parquet),
  typed, sorted by family_id then barcode (the BED's chromosome order kept within a sample)
  */

  tag "${cohort_name}"

  publishDir "${params.data}/cohorts/${cohort_name}/svs/wisecondorx",
    mode: 'copy',
    pattern: "${cohort_name}_aberrations.{bed,parquet}"

  // The default container: the Parquet copy needs python3 and polars
  label 'merge_cohort_aberrations'

  input:
  tuple val(cohort_name), path(family_bed_files), path(tsv_parquet)

  output:
  tuple val(cohort_name), path("${output_bed}"), emit: cohort_aberrations_bed
  path "${output_parquet}", emit: cohort_aberrations_parquet

  script:
  output_bed = "${cohort_name}_aberrations.bed"
  output_parquet = "${cohort_name}_aberrations.parquet"

  """
  set -euo pipefail

  # Set temp directory to current work directory and memory buffer for sort
  export TMPDIR=\$(pwd)
  SORT_OPTS="-T \${TMPDIR} -S 4G"

  # List all BED files (sorted for consistency)
  # find, not ls: a large cohort expands the glob past the kernel argument limit.
  # No match leaves the list empty, which the explicit check below reports clearly
  find . -maxdepth 1 -name '*_aberrations.annotated.bed' -printf '%f\\n' | sort -u > file_list.txt

  # Refuse to publish an empty cohort file over an existing one
  if [ ! -s file_list.txt ]; then
    echo "ERROR: no annotated family aberrations BED files were staged for cohort ${cohort_name}" >&2
    exit 1
  fi

  # Get the first file to check for header
  first_file=\$(head -n 1 file_list.txt)
  first_line=\$(head -n 1 "\${first_file}")

  # Extract first field (column) from the first line
  first_field=\$(echo "\${first_line}" | awk '{print \$1}')

  # Check if first field is a typical header indicator (case-insensitive)
  # Headers typically start with: #, track, browser, chr, chrom, chromosome (not a number or X/Y)
  if echo "\${first_field}" | grep -qiE '^(#|track|browser|chr|chrom|chromosome)\$'; then
    # Has header - write it with added family_id column
    echo -e "\${first_line}\tfamily_id" > ${output_bed}

    # Concatenate all files, skipping their first line (header) and adding family_id column
    while IFS= read -r file; do
      # Extract family ID from filename (remove _aberrations.annotated.bed suffix)
      fid=\$(basename "\${file}" _aberrations.annotated.bed)
      # Add family_id column to each line
      tail -n +2 "\${file}" | awk -v fid="\${fid}" '{print \$0 "\t" fid}' >> ${output_bed}
    done < file_list.txt

    # Sort only the data lines (skip header at line 1)
    head -n 1 ${output_bed} > ${output_bed}.tmp
    tail -n +2 ${output_bed} | sort \${SORT_OPTS} -k1,1V -k2,2n >> ${output_bed}.tmp
    mv ${output_bed}.tmp ${output_bed}

    # The Parquet copy, for readers that want a few columns or a few families
    # (barcode? : family BEDs merged by older versions may not have it)
    python3 ${tsv_parquet} ${output_bed} ${output_parquet} --sort 'family_id,barcode?'
  else
    # No header detected. WisecondorX writes one, so this is a table from elsewhere: its
    # columns have no names, and neither could its Parquet copy's
    echo "ERROR: \${first_file} has no header line (chr start end ...): the cohort table and its Parquet copy need column names" >&2
    exit 1
  fi
  """

  stub:
  output_bed = "${cohort_name}_aberrations.bed"
  output_parquet = "${cohort_name}_aberrations.parquet"
  """
  echo "chr\tstart\tend" > ${output_bed}
  touch ${output_parquet}
  """
}
