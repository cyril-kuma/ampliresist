// Stage 12b - base counts at every position of each barcode x amplicon BAM.
//
// Stage 13 genotypes the panel markers from these counts. A variant caller is
// not used for that: Clair3 writes no record, or a RefCall, at many mixed sites,
// which the old record-based logic then reported as wild type (reanalysis
// report 4, 2026-12). The counts are small (one row per covered position).

process PANEL_PILEUP {
    tag "${meta.id}"
    label 'process_low'
    container "${params.container_registry}/ampliresist-minimap2-samtools:2.31-1.25"
    conda "${moduleDir}/../../envs/minimap2_samtools.yml"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    path "${meta.id}.base_counts.tsv", emit: counts
    path "versions.yml",               emit: versions

    script:
    """
    pileup_base_counts.sh ${bam} > ${meta.id}.base_counts.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/^samtools //')
    END_VERSIONS
    """

    stub:
    """
    printf 'chrom\\tpos\\tA\\tC\\tG\\tT\\ta\\tc\\tg\\tt\\tdel\\n' > ${meta.id}.base_counts.tsv
    touch versions.yml
    """
}
