// Lift the shifted-reference calls (control region) back to standard
// coordinates and merge them with the standard calls and Mutect2 stats.
process LIFTOVER_MERGE {
    tag "${meta.id}"
    label 'process_single'
    container 'broadinstitute/gatk:4.6.1.0'

    input:
    tuple val(meta), path(std_vcf), path(std_tbi), path(std_stats), path(sh_vcf), path(sh_tbi), path(sh_stats)
    path ref
    path chain

    output:
    tuple val(meta), path("${meta.id}.raw.vcf.gz"), path("${meta.id}.raw.vcf.gz.tbi"), path("${meta.id}.raw.vcf.gz.stats"), emit: vcf
    tuple val(meta), path("${meta.id}.liftover_rejected.vcf")                                                       , emit: rejected
    path "versions.yml"                                                                                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    def gatk = "gatk --java-options \"-Xmx${avail_mem}M -XX:-UsePerfData\""
    """
    ${gatk} LiftoverVcf \\
        --INPUT ${sh_vcf} \\
        --OUTPUT shifted_back.vcf \\
        --REFERENCE_SEQUENCE ${ref}/mt.fasta \\
        --CHAIN ${chain} \\
        --REJECT ${meta.id}.liftover_rejected.vcf

    ${gatk} MergeVcfs \\
        --INPUT ${std_vcf} \\
        --INPUT shifted_back.vcf \\
        --OUTPUT ${meta.id}.raw.vcf.gz

    ${gatk} MergeMutectStats \\
        --stats ${std_stats} \\
        --stats ${sh_stats} \\
        --output ${meta.id}.raw.vcf.gz.stats

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version 2>&1 | sed -n 's/^The Genome Analysis Toolkit (GATK) v//p')
    END_VERSIONS
    """

    stub:
    """
    echo "" | gzip > ${meta.id}.raw.vcf.gz
    touch ${meta.id}.raw.vcf.gz.tbi ${meta.id}.raw.vcf.gz.stats ${meta.id}.liftover_rejected.vcf

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.6.1.0
    END_VERSIONS
    """
}
