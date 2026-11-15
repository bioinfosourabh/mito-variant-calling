// Reads aligned to the mitochondrial contig (pairs with a mate elsewhere are
// dropped, which removes many NuMT-derived reads), reverted to an unaligned
// BAM and written as interleaved FASTQ for realignment.
process EXTRACT_MT_READS {
    tag "${meta.id}"
    label 'process_low'
    container 'broadinstitute/gatk:4.6.1.0'

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("${meta.id}.mt.unmapped.bam"), path("${meta.id}.mt.interleaved.fastq.gz"), emit: reads
    path "versions.yml"                                                                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    def gatk = "gatk --java-options \"-Xmx${avail_mem}M -XX:-UsePerfData\""
    def ref_cmd = fasta ? "--reference ${fasta}" : ''
    """
    ${gatk} PrintReads \\
        ${ref_cmd} \\
        --input ${bam} \\
        --intervals ${params.mt_contig} \\
        --read-filter MateOnSameContigOrNoMappedMateReadFilter \\
        --read-filter MateUnmappedAndUnmappedReadFilter \\
        --output mt.bam

    ${gatk} RevertSam \\
        --INPUT mt.bam \\
        --OUTPUT ${meta.id}.mt.unmapped.bam \\
        --OUTPUT_BY_READGROUP false \\
        --VALIDATION_STRINGENCY LENIENT \\
        --ATTRIBUTE_TO_CLEAR FT \\
        --ATTRIBUTE_TO_CLEAR CO \\
        --SORT_ORDER queryname \\
        --RESTORE_ORIGINAL_QUALITIES false

    ${gatk} SamToFastq \\
        --INPUT ${meta.id}.mt.unmapped.bam \\
        --FASTQ ${meta.id}.mt.interleaved.fastq.gz \\
        --INTERLEAVE true \\
        --INCLUDE_NON_PF_READS true

    rm -f mt.bam mt.bai

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version 2>&1 | sed -n 's/^The Genome Analysis Toolkit (GATK) v//p')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.mt.unmapped.bam
    echo "" | gzip > ${meta.id}.mt.interleaved.fastq.gz

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.6.1.0
    END_VERSIONS
    """
}
