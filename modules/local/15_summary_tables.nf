// Stage 15 - summary plots for the cohort (coverage, drug-response call counts).
// It writes no tables: those are published once by stages 12-14.
//
// Runs once over ALL flowcells pooled: resistance-allele frequencies are a
// property of the sample set, not of a flowcell. The R stage keys samples on
// (ont_multiplex_group, ont_barcode), since barcode01 exists on every flowcell.

process SUMMARY_TABLES {
    tag "${params.cohort_name}"
    label 'process_low'
    container "${params.container_registry}/ampliresist-r-analysis:4.5.3"
    conda "${moduleDir}/../../envs/r_analysis.yml"

    input:
    path coverage_qc
    path frequencies
    val  run_names
    path resources
    path samplesheet

    output:
    path "04_summary", emit: block

    script:
    """
    mkdir -p run
    cp -rL ${coverage_qc} ${frequencies} run/

    export HOME="\$PWD"
    export NANORAVE_RUN_NAME='${params.cohort_name}'
    export NANORAVE_RUNS='${run_names.join("|")}'
    export NANORAVE_ANALYSIS_DATE='${params.analysis_date}'
    export NANORAVE_MIN_COV='${params.min_cov}'
    export NANORAVE_RESOURCE_DIR="\$PWD/${resources}"
    export NANORAVE_METADATA_FILE="\$PWD/${samplesheet}"
    export NANORAVE_MULTIPLEX_SHEET='${params.multiplex_sheet}'
    export NANORAVE_RUN_OUTPUT_DIR="\$PWD/run"

    04_summary_tables.R

    mv run/04_summary .
    """

    stub:
    """
    mkdir -p 04_summary/coverage/plots 04_summary/tables/plots
    touch 04_summary/coverage/plots/coverage_amplicon_run_summary.jpeg \\
          04_summary/tables/plots/count_Summary_1_plot.jpeg
    """
}
