process TANGLEGRAM {
    conda "${projectDir}/envs/plot.yaml"
    label 'demand_2'

    input:
    path tree1
    path tree2
    val tree1Label
    val tree2Label
    val outputPrefix

    output:
    path "${outputPrefix}.png", emit: tanglegramPng
    path "${outputPrefix}.pdf", emit: tanglegramPdf

    script:
    """
    #!/bin/bash

    python ${projectDir}/bin/tanglegram.py \\
        "${tree1}" "${tree2}" \\
        --labels "${tree1Label}" "${tree2Label}" \\
        --outgroup outgroup \\
        --output-prefix "${outputPrefix}"

    mkdir -p ${params.output}/PLOTS
    cp ${outputPrefix}.png ${outputPrefix}.pdf ${params.output}/PLOTS/
    """
}