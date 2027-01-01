#!/usr/bin/env nextflow
/*
 * ampliresist
 *
 * ONT amplicon variant calling and P. falciparum drug-resistance genotyping,
 * end to end in a single pipeline: raw flowcell output -> resistance-allele
 * frequencies and summary plots.
 *
 * Adapted from sanger-pathogens/nano-rave (C) 2022,2023 Genome Research Ltd.
 */

include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'

include { PREPARE_READS      } from './subworkflows/local/01_prepare_reads'
include { PREPARE_REFERENCES } from './subworkflows/local/02_prepare_references'
include { ALIGN_AND_COVERAGE } from './subworkflows/local/03_align_and_coverage'
include { CALL_VARIANTS      } from './subworkflows/local/04_call_variants'
include { DRUG_RESISTANCE    } from './subworkflows/local/05_drug_resistance'

include { DUMP_VERSIONS      } from './modules/local/16_dump_versions'

workflow {

    if (params.validate_params) {
        validateParameters()
    }
    log.info(paramsSummaryLog(workflow))

    // The conda envs are Linux-only for clair3, medaka and pycoQC (no macOS builds),
    // so on a Mac the run would fail at the first of those tasks. Stop before any work.
    if (workflow.profile.tokenize(',').contains('conda') && System.getProperty('os.name').toLowerCase().contains('mac')) {
        error("-profile conda needs Linux: clair3, medaka and pycoQC have no macOS conda builds. On a Mac use -profile docker.")
    }

    // Cross-parameter checks the JSON schema cannot express on its own.
    if (params.variant_caller == 'clair3' && !params.clair3_model) {
        error("--clair3_model is required when --variant_caller is 'clair3'. It must match the basecaller and chemistry of the reads, e.g. r1041_e82_400bps_sup_v430 (Dorado v4.3.0 SUP) or r1041_e82_400bps_sup_g615 (Guppy 6.x SUP); the Clair3 image bundles neither. See assets/references/clair3_models/PROVENANCE.md.")
    }
    if (params.variant_caller == 'medaka_haploid' && !params.medaka_model) {
        error("--medaka_model is required when --variant_caller is 'medaka_haploid'. It must match the basecaller, e.g. r1041_e82_400bps_sup_variant_v4.3.0 (Dorado v4.3.0 SUP) or r1041_e82_400bps_sup_variant_g615 (Guppy 6.x SUP); a path to a model file keeps the run offline.")
    }
    if (params.medaka_model && params.variant_caller != 'medaka_haploid') {
        log.warn("--medaka_model was given but --variant_caller is '${params.variant_caller}'; it will be ignored.")
    }
    if (params.clair3_model && params.variant_caller != 'clair3') {
        log.warn("--clair3_model was given but --variant_caller is '${params.variant_caller}'; it will be ignored.")
    }
    // Panel markers are genotyped from read counts (stage 12b) and do not depend on
    // the caller. k13 discovery, csp, msp1 and the artefact catalogue (stage 13)
    // still read Clair3's FORMAT GT, DP and AF, and the complexity-of-infection
    // table (stage 17) reads GT and AF. medaka writes no FORMAT DP or AF, and
    // FreeBayes no AF, so with another caller those outputs would come out empty or
    // wrong while the run still succeeded. Other callers are kept for VCF output only.
    if (params.drug_resistance && params.variant_caller != 'clair3') {
        error("--drug_resistance needs --variant_caller clair3: k13 discovery, csp, msp1 and the artefact catalogue (stage 13) and stage 17 read Clair3's FORMAT GT/DP/AF. For '${params.variant_caller}' VCFs only, add --drug_resistance false.")
    }

    //
    // Preflight: fail fast, before any compute, with actionable messages.
    // Covers what the JSON schema cannot: asset completeness (not just the top
    // path), Clair3 model files, workbook type, and run-name uniqueness.
    // (From origin/refactor/portable-release 7a90177, minus the stage 18 map check.)
    //
    def preflight = []

    // Reference panel: every FASTA named in the manifest must exist.
    def manifest_ids = []
    file(params.reference_manifest).readLines().drop(1).each { row ->
        if (!row?.trim()) return
        def cols = row.split(',')
        manifest_ids << cols[0].trim()
        def rp = cols.size() > 1 ? cols[1].trim() : ''
        def rf = rp.startsWith('/') ? file(rp) : file("${projectDir}/${rp}")
        if (!rf.exists()) preflight << "reference FASTA missing for '${cols[0]}': ${rf}"
    }

    // The resistance stages each read every amplicon's coverage, so a manifest missing
    // one would stop stage 12 after all the alignment and calling.
    if (params.drug_resistance) {
        def missing = ['crt', 'dhfr', 'dhps', 'mdr1', 'k13', 'csp', 'msp1'] - manifest_ids
        if (missing)
            preflight << "--drug_resistance needs the full amplicon panel in --reference_manifest; missing: ${missing.join(', ')}. Add them, or run with --drug_resistance false."
    }

    // Clair3 model: Clair3 2.x loads PyTorch weights (pileup.pt, full_alignment.pt).
    // A TensorFlow-only model directory (Clair3 1.x, ONT Rerio) fails inside the
    // task with an unclear error, so check here.
    if (params.variant_caller == 'clair3' && params.clair3_model) {
        ['pileup.pt', 'full_alignment.pt'].each { f ->
            if (!file("${params.clair3_model}/${f}").exists())
                preflight << "Clair3 model file missing: ${params.clair3_model}/${f}. Clair3 2.x needs the PyTorch model files; see assets/references/clair3_models/PROVENANCE.md for where to get them."
        }
    }

    // The drug-resistance analysis reads the metadata from an .xlsx workbook.
    if (params.drug_resistance) {
        if (!params.samplesheet)
            preflight << "--samplesheet is required for the drug-resistance analysis: an .xlsx workbook with a '${params.multiplex_sheet}' sheet."
        else if (!(params.samplesheet ==~ /(?i).*\.xlsx$/))
            preflight << "--samplesheet must be an .xlsx workbook (read via read_xlsx): ${params.samplesheet}"
        else if (!file(params.samplesheet).exists())
            preflight << "--samplesheet not found: ${params.samplesheet}"
    }

    // Run manifest: run_name keys the metadata join and must be unique.
    def runNames = file(params.input).readLines().drop(1)
        .findAll { it?.trim() }.collect { it.split(',')[0].trim() }
    def counts = [:]
    runNames.each { counts[it] = (counts[it] ?: 0) + 1 }
    def dupRuns = counts.findAll { e -> e.value > 1 }.collect { e -> e.key }
    if (dupRuns) preflight << "duplicate run_name(s) in --input: ${dupRuns.join(', ')}"

    if (preflight) {
        error("Preflight validation failed:\n  - " + preflight.join("\n  - "))
    }

    //
    // Input: one row per sequencing run. Any number of runs may be given; the
    // drug-resistance analysis is grouped per run automatically.
    //
    ch_runs = Channel.fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true, sep: ',', strip: true)
        .map { row ->
            if (!row.run_name || !row.sequencing_dir) {
                error("--input needs columns 'run_name,sequencing_dir[,sequencing_summary]'; got: ${row}")
            }
            // Relative paths resolve against the pipeline directory, so the
            // bundled test samplesheet works from any launch directory.
            def dir = row.sequencing_dir.startsWith('/')
                ? row.sequencing_dir
                : "${projectDir}/${row.sequencing_dir}"
            // The sequencing summary only feeds run-level QC (pycoQC). It is
            // optional: archived reads (e.g. from ENA) and some demultiplexers
            // have none, and every other stage works from the FASTQs alone.
            def summ = null
            if (row.sequencing_summary) {
                summ = row.sequencing_summary.startsWith('/')
                    ? row.sequencing_summary
                    : "${projectDir}/${row.sequencing_summary}"
                summ = file(summ, checkIfExists: true)
            } else {
                log.warn("Run '${row.run_name}' has no sequencing_summary: run-level QC (pycoQC) is skipped for it.")
            }

            [ row.run_name,
              file(dir, checkIfExists: true),
              summ ]
        }

    ch_versions = Channel.empty()

    // 01 - reads + QC
    PREPARE_READS(ch_runs)
    ch_versions = ch_versions.mix(PREPARE_READS.out.versions)

    // 02 - references
    PREPARE_REFERENCES(file(params.reference_manifest, checkIfExists: true))
    ch_versions = ch_versions.mix(PREPARE_REFERENCES.out.versions)

    // 03 - alignment + coverage
    ALIGN_AND_COVERAGE(PREPARE_READS.out.reads, PREPARE_REFERENCES.out.references)
    ch_versions = ch_versions.mix(ALIGN_AND_COVERAGE.out.versions)

    // 04 - variant calling
    ch_clair3_model = params.clair3_model
        ? Channel.value(file(params.clair3_model, checkIfExists: true))
        : Channel.value([])

    // --medaka_model is a model name (resolved by medaka) or a model file; a file
    // is passed as a staged input so the container can see it.
    def medakaFile = params.medaka_model ? file(params.medaka_model) : null
    ch_medaka_model = (medakaFile && medakaFile.exists())
        ? Channel.value([ '', medakaFile ])
        : Channel.value([ params.medaka_model ?: '', [] ])

    CALL_VARIANTS(
        ALIGN_AND_COVERAGE.out.bam,
        ALIGN_AND_COVERAGE.out.reads_with_ref,
        ch_clair3_model,
        ch_medaka_model
    )
    ch_versions = ch_versions.mix(CALL_VARIANTS.out.versions)

    // 05 - drug-resistance analysis, over ALL flowcells pooled into one cohort.
    //
    // Resistance-allele frequencies are a property of the sample set, not of a
    // flowcell, so the denominators are only correct when the runs are analysed
    // together. Per-flowcell QC is still published separately (01_qc, 02_coverage).
    if (params.drug_resistance) {
        ch_run_names = ch_runs.map { run_name, seq_dir, summary -> run_name }.collect()

        DRUG_RESISTANCE(
            ALIGN_AND_COVERAGE.out.bedgraphs.collect(),
            CALL_VARIANTS.out.vcfs_plain.collect(),
            ALIGN_AND_COVERAGE.out.bam.map { meta, bam, bai, fasta, fai -> [ meta, bam, bai ] },
            CALL_VARIANTS.out.per_call.map { _run, tsv -> tsv }.collect(),
            ch_run_names,
            file(params.resources, checkIfExists: true),
            file(params.samplesheet, checkIfExists: true)
        )
        ch_versions = ch_versions.mix(DRUG_RESISTANCE.out.versions)
    }


    DUMP_VERSIONS(ch_versions.unique().collectFile(name: 'collated_versions.yml'))
}
