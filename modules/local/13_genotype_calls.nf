// Stage 13 - drug-resistance genotype calls across the pooled cohort.
//
// Runs once over ALL flowcells pooled: resistance-allele frequencies are a
// property of the sample set, not of a flowcell. The R stage keys samples on
// (ont_multiplex_group, ont_barcode), since barcode01 exists on every flowcell.

process GENOTYPE_CALLS {
    tag "${params.cohort_name}"
    label 'process_medium'
    container "${params.container_registry}/ampliresist-r-analysis:4.5.3"
    conda "${moduleDir}/../../envs/r_analysis.yml"

    input:
    path coverage_qc     // 01_coverage_qc/ - per-specimen, per-gene callability
    path vcfs
    path base_counts     // stage 12b *.base_counts.tsv, every barcode x amplicon
    path k13_phasing     // stage 12c *.k13_marker_support.tsv and *.k13_read_codons.tsv.gz
    val  run_names
    path resources
    path samplesheet

    output:
    path "02_genotype_calls", emit: block

    script:
    """
    mkdir -p input/variant_calling_unzip run
    cp -L *.vcf input/variant_calling_unzip/
    mkdir -p input/base_counts
    cp -L *.base_counts.tsv input/base_counts/
    mkdir -p input/k13_phasing
    for f in *.k13_marker_support.tsv *.k13_read_codons.tsv.gz; do [ -e "\$f" ] && cp -L "\$f" input/k13_phasing/; done || true

    export HOME="\$PWD"
    export NANORAVE_RUN_NAME='${params.cohort_name}'
    export NANORAVE_RUNS='${run_names.join("|")}'
    export NANORAVE_ANALYSIS_DATE='${params.analysis_date}'
    export NANORAVE_MIN_COV='${params.min_cov}'
    export NANORAVE_RESOURCE_DIR="\$PWD/${resources}"
    export NANORAVE_METADATA_FILE="\$PWD/${samplesheet}"
    export NANORAVE_MULTIPLEX_SHEET='${params.multiplex_sheet}'
    export NANORAVE_RUN_OUTPUT_DIR="\$PWD/run"

    # Per-specimen callability. Without it, specimens below the coverage
    # threshold get filled in as WILD TYPE, which deflates every resistance
    # estimate (dhfr is callable in only ~28% of specimens).
    # -L: the staged directory is a symlink; find will not descend without it.
    export NANORAVE_COVERAGE_TABLE=\$(find -L ${coverage_qc} -name '*coverage_by_run_sample*.csv' | head -1)
    export NANORAVE_INPUT_DIR="\$PWD/input"
    export NANORAVE_MIN_DP='${params.min_cov}'
    export NANORAVE_BASE_COUNTS_DIR="\$PWD/input/base_counts"
    export NANORAVE_MIXED_MIN_FRAC='${params.mixed_min_frac}'
    export NANORAVE_RUN_BACKGROUND_ACTION='${params.run_background_action}'

    02_genotype_calls.R

    mv run/02_genotype_calls .
    """

    stub:
    """
    mkdir -p 02_genotype_calls && touch 02_genotype_calls/stub.csv
    """
}
