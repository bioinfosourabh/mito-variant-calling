// FilterMutectCalls in mitochondria mode, artefact-site mask, optional NuMT
// filter (needs the median autosomal coverage), low-heteroplasmy filter,
// splitting of multi-allelic sites and a PASS-only VCF.
process FILTER_MT {
    tag "${meta.id}"
    label 'process_single'
    container 'broadinstitute/gatk:4.6.1.0'

    publishDir "${params.outdir}/variants/${meta.id}", mode: params.publish_dir_mode,
        saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(meta), path(vcf), path(tbi), path(stats), val(autosomal_coverage)
    path ref
    path artifact_bed

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf.gz"), path("${meta.id}.filtered.vcf.gz.tbi"), emit: filtered
    tuple val(meta), path("${meta.id}.pass.vcf.gz"), path("${meta.id}.pass.vcf.gz.tbi")        , emit: pass
    path "versions.yml"                                                                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    def gatk = "gatk --java-options \"-Xmx${avail_mem}M -XX:-UsePerfData\""
    def has_mask = artifact_bed ? 'true' : 'false'
    def numt = autosomal_coverage ? 'true' : 'false'
    """
    ${gatk} FilterMutectCalls \\
        --reference ${ref}/mt.fasta \\
        --variant ${vcf} \\
        --stats ${stats} \\
        --mitochondria-mode \\
        --max-alt-allele-count ${params.max_alt_allele_count} \\
        --min-allele-fraction ${params.min_allele_fraction} \\
        --output step1.vcf.gz \\
        ${args}
    current=step1.vcf.gz

    if ${has_mask} && [ -s ${artifact_bed} ]; then
        cp ${artifact_bed} artifact_mask.bed
        ${gatk} IndexFeatureFile --input artifact_mask.bed
        ${gatk} VariantFiltration \\
            --variant \$current \\
            --output step2.vcf.gz \\
            --apply-allele-specific-filters \\
            --mask artifact_mask.bed \\
            --mask-name artifact_prone_site
        current=step2.vcf.gz
    fi

    if ${numt}; then
        ${gatk} NuMTFilterTool \\
            --reference ${ref}/mt.fasta \\
            --variant \$current \\
            --autosomal-coverage ${autosomal_coverage} \\
            --output step3.vcf.gz
        current=step3.vcf.gz
    fi

    ${gatk} MTLowHeteroplasmyFilterTool \\
        --reference ${ref}/mt.fasta \\
        --variant \$current \\
        --max-allowed-low-hets ${params.max_low_het_sites} \\
        --output step4.vcf.gz

    ${gatk} LeftAlignAndTrimVariants \\
        --reference ${ref}/mt.fasta \\
        --variant step4.vcf.gz \\
        --output ${meta.id}.filtered.vcf.gz \\
        --split-multi-allelics \\
        --dont-trim-alleles \\
        --keep-original-ac

    ${gatk} SelectVariants \\
        --variant ${meta.id}.filtered.vcf.gz \\
        --output ${meta.id}.pass.vcf.gz \\
        --exclude-filtered

    rm -f step*.vcf.gz step*.vcf.gz.tbi step*.vcf.gz.filteringStats.tsv

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version 2>&1 | sed -n 's/^The Genome Analysis Toolkit (GATK) v//p')
    END_VERSIONS
    """

    stub:
    """
    echo "" | gzip > ${meta.id}.filtered.vcf.gz
    echo "" | gzip > ${meta.id}.pass.vcf.gz
    touch ${meta.id}.filtered.vcf.gz.tbi ${meta.id}.pass.vcf.gz.tbi

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.6.1.0
    END_VERSIONS
    """
}
