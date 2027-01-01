// Stage 12c - kelch13 WHO marker positions phased on single reads.
//
// One kelch13 amplicon read spans every WHO marker codon, so the markers that
// occur together on one molecule can be read from the read itself. Runs on the
// kelch13 BAM of each barcode only. Output is per barcode; see
// bin/phase_k13_markers.py for the rules.

process K13_PHASING {
    tag "${meta.id}"
    label 'process_low'
    container "${params.container_registry}/ampliresist-python:3.14.10"
    conda "${moduleDir}/../../envs/python.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    path resources

    output:
    path "${meta.id}.k13_marker_support.tsv", emit: support
    path "${meta.id}.k13_haplotypes.tsv",     emit: haplotypes

    script:
    """
    phase_k13_markers.py ${bam} --sample ${meta.id} --prefix ${meta.id} --resources ${resources}
    """

    stub:
    """
    printf 'sample\\taa_change\\n' > ${meta.id}.k13_marker_support.tsv
    printf 'sample\\thaplotype\\n' > ${meta.id}.k13_haplotypes.tsv
    """
}
