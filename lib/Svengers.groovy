import groovy.json.JsonSlurper

/**
 * The svengers step: SVengers' per-sample `call` on its fast path, the CRAM scanned for junction
 * evidence only, depth from the 1 kb mosdepth bedgraphs, B-allele fraction from the VAF bedgraph.
 *
 * Each sample gets, under samples/{S1}/{S2}/<ID>/svs/svengers/:
 *   <ID>.<label>.evidence.zarr/         the evidence store (a zarr 3 directory)
 *   <ID>.<label>.svengers.vcf.gz(.tbi)  the raw calls
 *   <ID>.<label>.call.log               what svengers call wrote
 *   <ID>.<label>.wave_qc.tsv            svengers wave-qc: wave scores before and after, causes
 *   <ID>.<label>.wave.bedgraph.gz       the fitted 100 kb coverage wave (a panel with a wave basis)
 * and, beside its CRAM, the every-MAPQ depth track <ID>.by1000.q0.bedgraph.gz(.tbi).
 *
 * The plan is in documentation/svengers_step_plan.md.
 */
class Svengers {

    /** SVengers' fast-path bin: its depth bedgraphs must be on this grid */
    static final int BIN = 1000

    /** The suffix of the every-MAPQ track, between by<bin> and .bedgraph.gz */
    static final String ALLMQ_SUFFIX = '.q0'

    /** The output paths of a sample, under its sample directory */
    static Map<String, String> outputs(String sampleDir, String barcode, String label) {
        def prefix = "${sampleDir}/svs/svengers/${barcode}.${label}"
        return [
            vcf  : "${prefix}.svengers.vcf.gz".toString(),
            tbi  : "${prefix}.svengers.vcf.gz.tbi".toString(),
            store: "${prefix}.evidence.zarr".toString(),
            log  : "${prefix}.call.log".toString(),
            // svengers wave-qc: the QC row, and the fitted wave when svengers_pon has a basis
            wave_qc: "${prefix}.wave_qc.tsv".toString(),
            wave   : "${prefix}.wave.bedgraph.gz".toString(),
        ]
    }

    /** A sample's MAPQ 40 track (the alignment step's) and every-MAPQ track, each with its .tbi */
    static Map<String, String> depthTracks(String sampleDir, String barcode, Object bin) {
        def base = "${sampleDir}/sequences/${barcode}.by${bin}"
        return [
            q40    : "${base}.bedgraph.gz".toString(),
            q40_tbi: "${base}.bedgraph.gz.tbi".toString(),
            q0     : "${base}${ALLMQ_SUFFIX}.bedgraph.gz".toString(),
            q0_tbi : "${base}${ALLMQ_SUFFIX}.bedgraph.gz.tbi".toString(),
        ]
    }

    /** A sample's VAF bedgraph (deepvariant_sample's) and its .tbi */
    static Map<String, String> vafTrack(String sampleDir, String barcode) {
        def path = "${sampleDir}/sequences/${barcode}.vaf.bedgraph.gz"
        return [vaf: path.toString(), vaf_tbi: "${path}.tbi".toString()]
    }

    /** A track and its index both on disk: the test the alignment planner makes of the bedgraph */
    static boolean present(String path, String index) {
        return new File(path).exists() && new File(index).exists()
    }

    /**
     * Whether an evidence store is complete: svengers call (store schema 0.8) sets the root
     * attribute `complete` to true only once it has finished, so a store a killed task or a
     * partial copy left behind reads as not done.
     */
    static boolean storeComplete(String store) {
        def meta = new File(store, 'zarr.json')
        if (!meta.isFile() || meta.length() == 0) return false
        try {
            def parsed = new JsonSlurper().parse(meta, 'UTF-8')
            return parsed instanceof Map && parsed.attributes instanceof Map && parsed.attributes.complete == true
        } catch (Exception ignored) {
            return false
        }
    }

    /** Whether a sample is called under this label: its VCF and index, and a complete store */
    static boolean called(String sampleDir, String barcode, String label) {
        def out = outputs(sampleDir, barcode, label)
        return new File(out.vcf).length() > 0 && new File(out.tbi).length() > 0 && storeComplete(out.store)
    }

    /**
     * Why the step cannot run with these parameters, one message each; empty when it can. Takes
     * the params map, so that it can be tested without Nextflow.
     */
    static List<String> check(Map p) {
        def failures = []
        def missing = ['svengers_label', 'svengers_config', 'svengers_pon', 'svengers_resources', 'ref']
            .findAll { key -> !p.get(key) }
        if (missing) {
            failures << "the 'svengers' step requires ${missing.join(', ')} to be set".toString()
        }
        def label = p.get('svengers_label')
        if (label && !(label.toString() ==~ /[A-Za-z0-9_.-]+/)) {
            failures << "svengers_label '${label}' may only hold letters, digits, '.', '_' and '-': it is part of every SVengers file name".toString()
        }
        if (p.get('bin')?.toString() != BIN.toString()) {
            failures << "the 'svengers' step reads the ${BIN} bp depth bedgraphs, and bin is '${p.get('bin')}'".toString()
        }
        def vaf = p.get('vaf_bedgraph')
        if (vaf == false || vaf?.toString() == 'false') {
            failures << "the 'svengers' step reads each sample's VAF bedgraph, and vaf_bedgraph is off".toString()
        }
        if (p.get('glnexus_bed')) {
            failures << "the 'svengers' step calls whole genomes, and glnexus_bed makes this an exome cohort".toString()
        }
        if (missing) {
            return failures
        }

        def files = [
            svengers_config: p.get('svengers_config'),
            ref            : p.get('ref'),
            'ref .fai'     : "${p.get('ref')}.fai",
        ]
        def absent = files.findAll { _key, path -> !new File(path.toString()).isFile() }
        if (absent) {
            failures << "the 'svengers' step cannot find ${absent.collect { key, path -> "${key} (${path})" }.join(', ')}".toString()
        }
        def pon = new File(p.get('svengers_pon').toString())
        if (!new File(pon, 'zarr.json').isFile()) {
            failures << "svengers_pon ${pon} is not a zarr panel of normals (no zarr.json in it)".toString()
        }
        // Built once, then read-only: a task that found no cache would try to write one there
        def resources = new File(p.get('svengers_resources').toString())
        def cached = resources.isDirectory() &&
            resources.list().any { name -> name ==~ /reftracks_.+_${BIN}_.+\.npz/ }
        if (!cached) {
            failures << "svengers_resources ${resources} holds no ${BIN} bp reference track cache (reftracks_*_${BIN}_*.npz): build it once before the step runs".toString()
        }
        return failures
    }
}
