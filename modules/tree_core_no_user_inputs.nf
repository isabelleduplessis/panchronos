process TREE_CORE_NO_USER_INPUTS {
    conda "${projectDir}/envs/iqtree.yaml"
    label 'demand_5'

    input:
    path ubiquitousMSA, stageAs: 'maskedMatrixGenesUbiquitousMSA.fasta'
    path config, stageAs: 'config.tab'
    val threads

    output:
    path 'core_genome_no_user_inputs.fasta'
    path 'core_genome_no_user_inputs.contree', optional: true
    path 'core_genome_no_user_inputs.iqtree', optional: true
    path 'core_genome_no_user_inputs.log', optional: true
    path 'core_genome_no_user_inputs.treefile', optional: true

    script:
    """
    #!/bin/bash
    set -euo pipefail

    mkdir -p ${params.output}/TREE/

    # Match TREE_CORE's preprocessing so both trees start from the same core alignment.
    awk '/^>/ {
        header = \$0
        getline seq
        if (seq ~ /^[nN-]+\$/) print header
    }' maskedMatrixGenesUbiquitousMSA.fasta > to_remove

    if [[ -s to_remove ]]; then
        awk 'NR==FNR {remove[\$0]; next}
            /^>/ {keep = !(\$0 in remove)}
            keep' to_remove maskedMatrixGenesUbiquitousMSA.fasta > core_genome.fasta
    else
        cp maskedMatrixGenesUbiquitousMSA.fasta core_genome.fasta
    fi

    # The third config column contains the input sample IDs used as FASTA headers.
    awk '\$4 == "A" || \$4 == "M" {print \$3}' config.tab | sort -fu > user_input_samples.txt

    # SeqKit filters records only; retained aligned sequences keep their original length.
    seqkit grep -v -n -i -f user_input_samples.txt core_genome.fasta > core_genome_no_user_inputs.fasta

    iqtree -s core_genome_no_user_inputs.fasta --prefix core_genome_no_user_inputs -T AUTO -B 1000 -m MFP

    cp core_genome_no_user_inputs* ${params.output}/TREE/
    """
}