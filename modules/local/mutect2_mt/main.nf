// Mutect2 in mitochondria mode on one alignment (standard or shifted),
// restricted to the region that alignment is used for.
process MUTECT2_MT {
    tag "${meta.id}:${ref_type}"
    label 'process_low'
    container 'broadinstitute/gatk:4.6.1.0'

    input:
    tuple val(meta), val(ref_type), path(bam), path(bai), path(ref), path(intervals)

    output:
    tuple val(meta), val(ref_type), path("*.vcf.gz"), path("*.vcf.gz.tbi"), path("*.vcf.gz.stats"), emit: vcf
    path "versions.yml"                                                                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    def prefix = "${meta.id}.${ref_type}"
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" Mutect2 \\
        --reference ${ref}/mt.fasta \\
        --input ${bam} \\
        --intervals ${intervals} \\
        --mitochondria-mode \\
        --read-filter MateOnSameContigOrNoMappedMateReadFilter \\
        --read-filter MateUnmappedAndUnmappedReadFilter \\
        --annotation StrandBiasBySample \\
        --max-reads-per-alignment-start ${params.max_reads_per_alignment_start} \\
        --max-mnp-distance 0 \\
        --output ${prefix}.vcf.gz \\
        ${args}

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version 2>&1 | sed -n 's/^The Genome Analysis Toolkit (GATK) v//p')
    END_VERSIONS
    """

    stub:
    def prefix = "${meta.id}.${ref_type}"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi ${prefix}.vcf.gz.stats

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.6.1.0
    END_VERSIONS
    """
}
