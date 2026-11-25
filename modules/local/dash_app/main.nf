process DASH_APP {

    label 'process_high'

    conda "${moduleDir}/app/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/fc/fc4abd76b9424d5f5397a6c97e8ed8c2e3a5a454773595204ceb55b39057d812/data':
        'community.wave.seqera.io/library/dash-ag-grid_dash-extensions_dash-iconify_dash-mantine-components_pruned:be6021fe1944629c' }"

    input:
    path all_counts
    path all_genes_summary

    output:
    path("dash_app/"), emit: app
    tuple val("${task.process}"), val('python'),                  eval("python3 --version | sed 's/Python //'"),                                                   topic: versions
    tuple val("${task.process}"), val('dash'),                    eval('python3 -c "import dash; print(dash.__version__)"'),                                       topic: versions
    tuple val("${task.process}"), val('dash-extensions'),         eval('python3 -c "import dash_extensions; print(dash_extensions.__version__)"'),                 topic: versions
    tuple val("${task.process}"), val('dash-mantine-components'), eval('python3 -c "import dash_mantine_components; print(dash_mantine_components.__version__)"'), topic: versions
    tuple val("${task.process}"), val('dash-ag-grid'),            eval('python3 -c "import dash_ag_grid; print(dash_ag_grid.__version__)"'),                       topic: versions
    tuple val("${task.process}"), val('polars'),                  eval('python3 -c "import polars; print(polars.__version__)"'),                                   topic: versions
    tuple val("${task.process}"), val('pandas'),                  eval('python3 -c "import pandas; print(pandas.__version__)"'),                                   topic: versions
    tuple val("${task.process}"), val('pyarrow'),                 eval('python3 -c "import pyarrow; print(pyarrow.__version__)"'),                                 topic: versions
    tuple val("${task.process}"), val('scipy'),                   eval('python3 -c "import scipy; print(scipy.__version__)"'),                                     topic: versions

    script:
    """
    # limiting number of threads to polars / python
    export POLARS_MAX_THREADS=${task.cpus}
    export OMP_NUM_THREADS=${task.cpus}

    mkdir -p dash_app/data
    mv ${all_counts} ${all_genes_summary} dash_app/data
    cp -r ${moduleDir}/app/* dash_app/

    # trying to launch the app
    # if the resulting exit code is not 124 (exit code of timeout) then there is an error
    cd dash_app
    echo "Testing app launch"
    # timeout makes app exit after 10 seconds with exitcode 124
    timeout 10 python -B app.py || exit_code=\$?; [ "\$exit_code" -eq 124 ]
    echo "App launch test finished"
    """

    stub:
    """
    mkdir dash_app/
    """

}
