process MAXCOMBAT {

    tag "${meta.id}"

    label 'process_high'
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        '':
        '' }"

    input:
    tuple val(meta), path(count_file, stageAs: "?/*"), path(design_file)
    path maxcombat_config

    output:
    tuple val(meta), path("*.corrected.*"), emit: counts
    tuple val("${task.process}"), val('maxcombat'), eval("maxcombat --version 2>&1 | sed 's/maxcombat //g'"), topic: versions, emit: versions_maxcombat

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args   ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}.corrected"
    def extension = count_file.name.endsWith('.gz') ? "${count_file.baseName.tokenize('.').last()}.gz" : count_file.extension
    """
    maxcombat \\
        --counts $count_file \\
        --design $design_file \\
        --config $maxcombat_config \\
        --cpus ${task.cpus} \\
        --out ${prefix}.${extension} \\
        $args
    """

    stub:
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def extension = count_file.name.endsWith('.gz') ? "${count_file.baseName.tokenize('.').last()}.gz" : count_file.extension
    """
    touch ${prefix}.corrected.${extension}
    """

}
