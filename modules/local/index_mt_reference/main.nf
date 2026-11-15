// BWA index, FASTA index and sequence dictionary for one mitochondrial reference.
process INDEX_MT_REFERENCE {
    tag "${ref_type}"
    label 'process_single'
    container 'quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:1bd8542a8a0b42e0981337910954371d0230828e-0'

    input:
    tuple val(ref_type), path(fasta)

    output:
    tuple val(ref_type), path("${ref_type}_ref"), emit: ref
    path "versions.yml"                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mkdir ${ref_type}_ref
    cp ${fasta} ${ref_type}_ref/mt.fasta
    cd ${ref_type}_ref
    bwa index mt.fasta 2> /dev/null
    samtools faidx mt.fasta
    samtools dict mt.fasta > mt.dict
    cd ..

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        bwa: \$(bwa 2>&1 | sed -n 's/^Version: //p')
        samtools: \$(samtools --version | head -n 1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    mkdir ${ref_type}_ref
    cp ${fasta} ${ref_type}_ref/mt.fasta
    touch ${ref_type}_ref/mt.fasta.{fai,amb,ann,bwt,pac,sa} ${ref_type}_ref/mt.dict

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        bwa: 0.7.18-r1243-dirty
        samtools: 1.20
    END_VERSIONS
    """
}
