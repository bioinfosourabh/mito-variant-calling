// Median autosomal coverage for the NuMT filter, estimated as the median of
// mean depths in 100 kb windows on autosomes (mosdepth on the input BAM).
process AUTOSOMAL_COVERAGE {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/mosdepth:0.3.10--h4e814b3_1'

    publishDir "${params.outdir}/qc/${meta.id}", mode: params.publish_dir_mode,
        saveAs: { fn -> fn.endsWith('autosomal_coverage.txt') ? fn : null }

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta

    output:
    tuple val(meta), path("${meta.id}.autosomal_coverage.txt"), emit: coverage
    path "versions.yml"                                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def ref_cmd = fasta ? "--fasta ${fasta}" : ''
    """
    mosdepth --threads ${task.cpus} --no-per-base --fast-mode --by 100000 ${ref_cmd} ${meta.id} ${bam}
    zcat ${meta.id}.regions.bed.gz \\
        | awk '\$1 ~ /^(chr)?[0-9]+\$/ {print \$4}' \\
        | sort -g \\
        | awk '{v[NR] = \$1} END {
              if (NR == 0) { print "0"; exit }
              print (NR % 2) ? v[(NR + 1) / 2] : (v[NR / 2] + v[NR / 2 + 1]) / 2
          }' > ${meta.id}.autosomal_coverage.txt

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: \$(mosdepth --version 2>&1 | sed 's/^.*mosdepth //')
    END_VERSIONS
    """

    stub:
    """
    echo 30 > ${meta.id}.autosomal_coverage.txt

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: 0.3.10
    END_VERSIONS
    """
}
