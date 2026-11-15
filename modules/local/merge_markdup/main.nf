// MergeBamAlignment (restores unaligned-read data), MarkDuplicates and
// coordinate sorting, as in the GATK mitochondria workflow.
process MERGE_MARKDUP {
    tag "${meta.id}:${ref_type}"
    label 'process_low'
    container 'broadinstitute/gatk:4.6.1.0'

    publishDir "${params.outdir}/alignment/${meta.id}", mode: params.publish_dir_mode,
        saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(meta), val(ref_type), path(aligned), path(unmapped), path(ref)

    output:
    tuple val(meta), val(ref_type), path("${meta.id}.${ref_type}.bam"), path("${meta.id}.${ref_type}.bai"), emit: bam
    tuple val(meta), path("*.duplicate_metrics.txt")                                                       , emit: metrics
    path "versions.yml"                                                                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    def gatk = "gatk --java-options \"-Xmx${avail_mem}M -XX:-UsePerfData\""
    def prefix = "${meta.id}.${ref_type}"
    """
    ${gatk} MergeBamAlignment \\
        --VALIDATION_STRINGENCY SILENT \\
        --EXPECTED_ORIENTATIONS FR \\
        --ATTRIBUTES_TO_RETAIN X0 \\
        --ATTRIBUTES_TO_REMOVE NM \\
        --ATTRIBUTES_TO_REMOVE MD \\
        --ALIGNED_BAM ${aligned} \\
        --UNMAPPED_BAM ${unmapped} \\
        --OUTPUT merged.bam \\
        --REFERENCE_SEQUENCE ${ref}/mt.fasta \\
        --PAIRED_RUN true \\
        --SORT_ORDER unsorted \\
        --IS_BISULFITE_SEQUENCE false \\
        --ALIGNED_READS_ONLY false \\
        --CLIP_ADAPTERS false \\
        --MAX_RECORDS_IN_RAM 2000000 \\
        --ADD_MATE_CIGAR true \\
        --MAX_INSERTIONS_OR_DELETIONS -1 \\
        --PRIMARY_ALIGNMENT_STRATEGY MostDistant \\
        --UNMAPPED_READ_STRATEGY COPY_TO_TAG \\
        --ALIGNER_PROPER_PAIR_FLAGS true \\
        --UNMAP_CONTAMINANT_READS true \\
        --ADD_PG_TAG_TO_READS false

    ${gatk} MarkDuplicates \\
        --INPUT merged.bam \\
        --OUTPUT markdup.bam \\
        --METRICS_FILE ${prefix}.duplicate_metrics.txt \\
        --VALIDATION_STRINGENCY SILENT \\
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \\
        --ASSUME_SORT_ORDER queryname \\
        --CLEAR_DT false \\
        --ADD_PG_TAG_TO_READS false

    ${gatk} SortSam \\
        --INPUT markdup.bam \\
        --OUTPUT ${prefix}.bam \\
        --SORT_ORDER coordinate \\
        --CREATE_INDEX true \\
        --MAX_RECORDS_IN_RAM 300000

    rm -f merged.bam markdup.bam

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version 2>&1 | sed -n 's/^The Genome Analysis Toolkit (GATK) v//p')
    END_VERSIONS
    """

    stub:
    def prefix = "${meta.id}.${ref_type}"
    """
    touch ${prefix}.bam ${prefix}.bai ${prefix}.duplicate_metrics.txt

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.6.1.0
    END_VERSIONS
    """
}
