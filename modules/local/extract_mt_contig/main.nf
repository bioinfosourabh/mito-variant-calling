process EXTRACT_MT_CONTIG {
    tag "${params.mt_contig}"
    label 'process_single'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    path fasta
    path fai

    output:
    path "mt_input.fasta", emit: fasta
    path "versions.yml"  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    samtools faidx ${fasta} ${params.mt_contig} > mt_input.fasta
    if [ ! -s mt_input.fasta ]; then
        echo "Contig '${params.mt_contig}' not found in ${fasta}; set --mt_contig (e.g. MT)" >&2
        exit 1
    fi

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n 1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    awk -v c='${params.mt_contig}' '/^>/{keep = (substr(\$1, 2) == c)} keep' ${fasta} > mt_input.fasta

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        samtools: 1.21
    END_VERSIONS
    """
}
