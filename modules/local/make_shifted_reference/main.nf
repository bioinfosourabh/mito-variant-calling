// Standard and shifted references, ShiftBack chain, calling intervals and
// artefact-site BED (bin/make_shifted_mt_reference.py).
process MAKE_SHIFTED_REFERENCE {
    tag "shift_${params.shift}"
    label 'process_single'
    container 'quay.io/biocontainers/python:3.9--1'

    publishDir "${params.outdir}/reference", mode: params.publish_dir_mode,
        saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    path mt_fasta
    path artifact_positions

    output:
    path "mt_ref/standard.fasta"     , emit: standard_fasta
    path "mt_ref/shifted.fasta"      , emit: shifted_fasta
    path "mt_ref/ShiftBack.chain"    , emit: chain
    path "mt_ref/standard.intervals" , emit: standard_intervals
    path "mt_ref/shifted.intervals"  , emit: shifted_intervals
    path "mt_ref/artifact_sites.bed" , emit: artifact_bed
    path "versions.yml"              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def artifacts = artifact_positions ? "--artifact-positions ${artifact_positions}" : ''
    """
    make_shifted_mt_reference.py \\
        --fasta ${mt_fasta} \\
        --outdir mt_ref \\
        --shift ${params.shift} \\
        --control-start ${params.control_region_start} \\
        --control-end ${params.control_region_end} \\
        ${artifacts}

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    // The helper is fast and dependency-free, so stub runs execute it too.
    def artifacts = artifact_positions ? "--artifact-positions ${artifact_positions}" : ''
    """
    make_shifted_mt_reference.py --fasta ${mt_fasta} --outdir mt_ref --shift ${params.shift} \\
        --control-start ${params.control_region_start} --control-end ${params.control_region_end} ${artifacts}

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.9.1
    END_VERSIONS
    """
}
