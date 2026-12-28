process MASK_RECOMBINATION {
    conda "${projectDir}/envs/clonalframeml.yaml"
    label 'demand_5'

    input:
    path geneMsas, stageAs: 'GENE_MSA'
    path matrix, stageAs: 'matrix.tab'
    path coreTree, stageAs: 'core_genome.treefile'

    output:
    path 'core100_gene_files.txt'
    path 'core_genes.xmfa'
    path 'cfml_out.*', emit: recombinationOutputs
    path 'cfml_tree_for_plot.treefile', emit: filteredTree

    script:
    """
    #!/bin/bash

    mkdir -p ${params.output}/RECOMBINATION

    # Keep genes present in every sample in the final presence/absence matrix.
    awk -F '\\t' 'NR > 1 {
        present = 0
        for (i = 2; i <= NF; i++) if (\$i > 0) present++
        if (NF > 1 && present == NF - 1) print \$1 ".fasta"
    }' matrix.tab > core100_gene_files.txt

    if [[ ! -s core100_gene_files.txt ]]; then
        echo "No genes were present in every sample; cannot build the core XMFA alignment." >&2
        exit 1
    fi

    : > core_genes.xmfa
    while IFS= read -r gene_file; do
        if [[ ! -s "GENE_MSA/\$gene_file" ]]; then
            echo "Missing or empty gene MSA: GENE_MSA/\$gene_file" >&2
            exit 1
        fi
        cat "GENE_MSA/\$gene_file" >> core_genes.xmfa
        printf '=\\n' >> core_genes.xmfa
    done < core100_gene_files.txt

    ClonalFrameML core_genome.treefile core_genes.xmfa cfml_out -xmfa_file true -output_filtered true
    iqtree2 -s cfml_out.filtered.fasta -T AUTO -B 1000 -m MFP
    cp cfml_out.filtered.fasta.treefile cfml_tree_for_plot.treefile

    cp core100_gene_files.txt core_genes.xmfa cfml_out.* ${params.output}/RECOMBINATION/
    """
}