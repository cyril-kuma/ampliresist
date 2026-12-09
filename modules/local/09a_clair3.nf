// Clair3 variant calling.
//
// Clair3 2.x (PyTorch): the model directory given by --clair3_model must hold
// pileup.pt and full_alignment.pt matching the basecaller chemistry. The model
// is a staged input channel, so it works the same under Docker, Singularity,
// conda and any executor.

process CLAIR3 {
    tag "${meta.id}"
    label 'process_medium'
    container "${params.container_registry}/ampliresist-clair3:2.0.6"
    conda "${moduleDir}/../../envs/clair3.yml"

    input:
    tuple val(meta), path(bam), path(bai), path(fasta), path(fai)
    path model

    output:
    tuple val(meta), path("${meta.id}.vcf"), emit: vcf
    path "versions.yml",                     emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    run_clair3.sh \\
        --bam_fn=${bam} \\
        --ref_fn=${fasta} \\
        --model_path=\$PWD/${model} \\
        --threads=${task.cpus} \\
        --platform=ont \\
        --output=. \\
        ${args}

    # Amplicons are small: when the full-alignment stage finds nothing to merge,
    # Clair3 leaves merge_output empty. The pileup calls are still valid.
    if [[ ! -s merge_output.vcf.gz ]]; then
        cp pileup.vcf.gz merge_output.vcf.gz
    fi

    # Sort by coordinate so tabix can index it.
    zcat merge_output.vcf.gz \\
        | awk '\$1 ~ /^#/ { print; next } { print | "sort -k1,1 -k2,2n" }' \\
        > ${meta.id}.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clair3: \$(run_clair3.sh --version 2>&1 | sed 's/^Clair3 //' | head -n1)
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.vcf versions.yml
    """
}
