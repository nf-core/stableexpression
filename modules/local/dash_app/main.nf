process DASH_APP {

    label 'process_high'

    conda "${projectDir}/assets/dash_app/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/04/047ba975648565feb5ab46fe01b9c2ca0377921cc1674ae65450da398203e640/data':
        'community.wave.seqera.io/library/python_pandas_polars_pyarrow_pruned:9b8e0230c5a7236a' }"

    input:
    path all_counts
    path all_genes_summary
    path dash_app_files, name: 'app'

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
    echo "Copying Dash app files in dash_app folder"
    cp -r ${dash_app_files}/* dash_app/

    echo "Copying data in dash_app folder"
    cp ${all_counts} ${all_genes_summary} dash_app/data

    # testing if we can launch the app
    # if the resulting exit code is not 124 (exit code of timeout) then there is an error
    cd dash_app
    echo "Testing app launch"
    # timeout makes app exit after 10 seconds with exitcode 124
    timeout 5 python -B app.py || exit_code=\$?; [ "\$exit_code" -eq 124 ]
    rm -rf file_system_backend

    echo "App launch test finished"
    """

    stub:
    """
    mkdir dash_app/
    """

}
