process BWA_MEM_MT {
    tag "${meta.id}:${ref_type}"
    label 'process_medium'
    container 'quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:1bd8542a8a0b42e0981337910954371d0230828e-0'

    input:
    tuple val(meta), path(fastq), val(ref_type), path(ref)

    output:
    tuple val(meta), val(ref_type), path("*.aligned.bam"), emit: bam
    path "versions.yml"                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    bwa mem -K 100000000 -p -v 3 -t ${task.cpus} -Y ${ref}/mt.fasta ${fastq} \\
        | samtools view -b -o ${meta.id}.${ref_type}.aligned.bam -

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        bwa: \$(bwa 2>&1 | sed -n 's/^Version: //p')
        samtools: \$(samtools --version | head -n 1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.${ref_type}.aligned.bam

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        bwa: 0.7.18-r1243-dirty
        samtools: 1.20
    END_VERSIONS
    """
}
