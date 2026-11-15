// Coverage of the mitochondrial genome (standard alignment).
process COLLECT_WGS_METRICS {
    tag "${meta.id}"
    label 'process_low'
    container 'broadinstitute/gatk:4.6.1.0'

    publishDir "${params.outdir}/qc/${meta.id}", mode: params.publish_dir_mode,
        saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(meta), path(bam), path(bai), path(ref)

    output:
    tuple val(meta), path("${meta.id}.wgs_metrics.txt"), emit: metrics
    path "versions.yml"                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" CollectWgsMetrics \\
        --INPUT ${bam} \\
        --REFERENCE_SEQUENCE ${ref}/mt.fasta \\
        --OUTPUT ${meta.id}.wgs_metrics.txt \\
        --USE_FAST_ALGORITHM true \\
        --INCLUDE_BQ_HISTOGRAM true \\
        --COVERAGE_CAP 100000 \\
        --READ_LENGTH ${params.read_length}

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version 2>&1 | sed -n 's/^The Genome Analysis Toolkit (GATK) v//p')
    END_VERSIONS
    """

    stub:
    """
    printf '## METRICS CLASS\\tpicard.analysis.WgsMetrics\\nGENOME_TERRITORY\\tMEAN_COVERAGE\\tMEDIAN_COVERAGE\\n16569\\t300\\t300\\n' > ${meta.id}.wgs_metrics.txt

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.6.1.0
    END_VERSIONS
    """
}
