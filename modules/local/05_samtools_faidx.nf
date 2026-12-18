// Index the reference FASTA (Clair3 needs the .fai).

process SAMTOOLS_FAIDX {
    tag "${meta.id}"
    label 'process_single'
    container "${params.container_registry}/ampliresist-minimap2-samtools:2.31-1.25"
    conda "${moduleDir}/../../envs/minimap2_samtools.yml"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path(fasta), path("*.fai"), emit: fasta
    path "versions.yml",                         emit: versions

    script:
    """
    samtools faidx ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/^samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${fasta}.fai versions.yml
    """
}
