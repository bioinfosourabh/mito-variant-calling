// Haplogroup classification with Haplogrep 3. The jar is run from the task
// directory so that the phylogenetic tree can be stored next to it: either
// linked from --haplogrep_trees (offline use) or downloaded by Haplogrep 3
// from its GitHub tree repository on first use.
process HAPLOGREP3 {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/haplogrep3:3.2.2--hdfd78af_0'

    publishDir "${params.outdir}/haplogroups", mode: params.publish_dir_mode,
        saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    tuple val(meta), path(vcf), path(tbi)
    path trees

    output:
    tuple val(meta), path("${meta.id}.haplogrep.txt"), emit: txt
    path "versions.yml"                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def link_trees = trees ? "ln -s ${trees} trees" : ''
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 2048
    """
    hg_dir=\$(dirname "\$(readlink -f "\$(command -v haplogrep3)")")
    cp "\$hg_dir/haplogrep3.jar" "\$hg_dir/haplogrep3.yaml" .
    ${link_trees}

    java -Xmx${avail_mem}M -jar haplogrep3.jar classify \\
        --in ${vcf} \\
        --out ${meta.id}.haplogrep.txt \\
        --tree ${params.haplogrep_tree} \\
        --extend-report

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        haplogrep3: \$(java -jar haplogrep3.jar 2>&1 | sed -n 's/^Haplogrep 3 \\([0-9.]*\\).*/\\1/p')
    END_VERSIONS
    """

    stub:
    """
    printf '"SampleID"\\t"Haplogroup"\\t"Rank"\\t"Quality"\\t"Range"\\n"${meta.id}"\\t"H2a2a1"\\t"1"\\t"1.0"\\t"1-16569"\\n' > ${meta.id}.haplogrep.txt

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        haplogrep3: 3.2.2
    END_VERSIONS
    """
}
