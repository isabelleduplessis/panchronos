/*
 * Match protein markers to Panaroo nucleotide clusters and rename all downstream identifiers.
 */

process ANNOTATE_PANGENOME {
    conda "${projectDir}/envs/blast.yaml"
    label 'demand_2'

    input:
    path panSequence
    path initialMatrix
    path alignedGenes, stageAs: 'aligned_gene_sequences/*'
    tuple path(finalGraph), path(geneData)
    path geneList
    path interestGenes
    path annotationScript
    val minQueryCoverage
    val minPercentIdentity

    output:
    path 'annotated/pan_genome_reference.fa', emit: panSequence
    path 'annotated/gene_presence_absence.Rtab', emit: initialMatrix
    path 'annotated/aligned_gene_sequences/*', emit: alignedGenesSeqs
    tuple path('annotated/final_graph.gml'), path('annotated/gene_data.csv'), emit: pangenomeMetadata
    path 'annotated/gene_list.txt', emit: geneList
    path 'annotated/gene_name_mapping.tsv', emit: geneNameMapping

    script:
    """
    #!/bin/bash

    mkdir -p annotated/aligned_gene_sequences "${params.output}/PANGENOME_ANNOT"
    cp "$panSequence" annotated/pan_genome_reference.fa
    cp "$initialMatrix" annotated/gene_presence_absence.Rtab
    cp "$finalGraph" annotated/final_graph.gml
    cp "$geneData" annotated/gene_data.csv
    cp "$geneList" annotated/gene_list.txt
    cp aligned_gene_sequences/* annotated/aligned_gene_sequences/

    python3 "$annotationScript" \
        --reference annotated/pan_genome_reference.fa \
        --queries "$interestGenes" \
        --rtab annotated/gene_presence_absence.Rtab \
        --graph annotated/final_graph.gml \
        --gene-list annotated/gene_list.txt \
        --alignments annotated/aligned_gene_sequences \
        --output annotated \
        --min-query-coverage $minQueryCoverage \
        --min-identity $minPercentIdentity

    cp -r annotated/* "${params.output}/PANGENOME_ANNOT/"
    """
}
