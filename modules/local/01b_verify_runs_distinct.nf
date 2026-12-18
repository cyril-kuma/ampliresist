// Refuse to pool the same flowcell twice.
//
// This pipeline exists to merge several flowcell batches into ONE cohort, so the
// most damaging input error is a duplicated run: every sample in the repeated
// flowcell is then counted more than once under different sample_ids, and the
// resulting allele frequencies are pseudoreplicated. Nothing downstream can
// detect this -- the run completes cleanly and the numbers look plausible.
//
// SORT_FASTQS fingerprints each run (bin/run_fingerprint.sh); identical
// fingerprints mean identical reads and abort the run (bin/verify_runs_distinct.sh).
// There is no override: a deliberately duplicated flowcell must be given distinct
// reads, or the run must not be pooled.

process VERIFY_RUNS_DISTINCT {
    label 'process_single'
    container "${params.container_registry}/ampliresist-python:3.14.10"
    conda "${moduleDir}/../../envs/python.yml"

    input:
    path fingerprints

    output:
    path "run_fingerprints.tsv", emit: report

    script:
    """
    verify_runs_distinct.sh ${fingerprints}
    """

    stub:
    """
    printf 'run\\tread_id_fingerprint\\n' > run_fingerprints.tsv
    """
}
