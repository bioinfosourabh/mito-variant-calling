process MITO_REPORT {
    label 'process_single'
    container 'quay.io/biocontainers/python:3.9--1'

    publishDir "${params.outdir}/report", mode: params.publish_dir_mode,
        saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    path vcfs, stageAs: "vcf/*"
    path haplogroups, stageAs: "haplogroups/*"
    path metrics, stageAs: "metrics/*"

    output:
    path "mito_variants.tsv"           , emit: variants
    path "mito_heteroplasmy_matrix.tsv", emit: matrix
    path "mito_summary.tsv"            , emit: summary
    path "mito_summary_mqc.tsv"        , emit: mqc
    path "versions.yml"                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def hg = haplogroups ? "--haplogroups haplogroups/*" : ''
    """
    mito_report.py \\
        --vcf vcf/*.vcf.gz \\
        ${hg} \\
        --metrics metrics/* \\
        --homoplasmy ${params.homoplasmy_threshold} \\
        --outdir .

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch mito_variants.tsv mito_heteroplasmy_matrix.tsv mito_summary.tsv mito_summary_mqc.tsv

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.9.1
    END_VERSIONS
    """
}
