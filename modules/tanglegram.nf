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

process TANGLEGRAM_TREE_SET {
    conda "${projectDir}/envs/plot.yaml"
    label 'demand_2'

    input:
    path coreTree
    path thresholdTree
    path ancientTree
    path accessoryTree
    val outputPrefix

    output:
    path "${outputPrefix}.png", emit: tanglegramPng
    path "${outputPrefix}.pdf", emit: tanglegramPdf

    script:
    """
    #!/bin/bash
    set -euo pipefail

    python ${projectDir}/bin/tanglegram.py \\
        "${coreTree}" "${thresholdTree}" "${ancientTree}" "${accessoryTree}" \\
        --labels "Core" "Threshold" "Ancient only" "Accessory" \\
        --outgroup outgroup \\
        --output-prefix "${outputPrefix}"

    mkdir -p ${params.output}/PLOTS
    cp ${outputPrefix}.png ${outputPrefix}.pdf ${params.output}/PLOTS/
    """
}