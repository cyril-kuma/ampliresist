// Per-barcode read QC (length/quality distributions).

process NANOPLOT {
    tag "${meta.id}"
    label 'process_low'
    container "${params.container_registry}/ampliresist-nanoplot:1.48.0"
    conda "${moduleDir}/../../envs/nanoplot.yml"

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}_nanoplot/*"), emit: report
    path "versions.yml",                            emit: versions

    script:
    """
    NanoPlot -t ${task.cpus} --fastq ${fastq} -o ${meta.id}_nanoplot

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        nanoplot: \$(NanoPlot --version | sed 's/^NanoPlot //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${meta.id}_nanoplot && touch ${meta.id}_nanoplot/report.html
    touch versions.yml
    """
}
