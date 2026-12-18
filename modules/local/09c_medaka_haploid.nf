// Medaka haploid variant calling (calls straight from reads, not the BAM).

process MEDAKA_HAPLOID {
    tag "${meta.id}"
    label 'process_medium'
    // medaka 1.11.3: the last release with medaka_haploid_variant (removed in 2.x).
    container "${params.container_registry}/ampliresist-medaka:1.11.3"
    conda "${moduleDir}/../../envs/medaka.yml"

    input:
    tuple val(meta), path(fastq), path(fasta), path(fai), path(mmi)
    val  model_name   // --medaka_model when it is a model name, else ''
    path model_file   // --medaka_model when it is a file (staged, so it is visible in the container), else []

    output:
    tuple val(meta), path("${meta.id}.vcf"), emit: vcf
    path "versions.yml",                     emit: versions

    script:
    def model = model_file ? model_file.name : model_name
    """
    # -m always: medaka's default model is one chemistry only (--medaka_model).
    medaka_haploid_variant -r ${fasta} -i ${fastq} -m ${model} -t ${task.cpus}

    awk '\$1 ~ /^#/ { print; next } { print | "sort -k1,1 -k2,2n" }' \\
        medaka/medaka.annotated.vcf > ${meta.id}.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        medaka: \$(medaka --version | sed 's/^medaka //')
        medaka_model: ${model}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.vcf versions.yml
    """
}
