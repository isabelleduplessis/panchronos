/*
 * UPDATE_MATRIX{} will update presence/absence matrix with user data.
 */


process UPDATE_MATRIX {
        conda "${projectDir}/envs/plot.yaml"

        input:
        path pangenomeRtab
        path globalMeanCoverage
        path normalized
        path rawNormalized
        val gCompleteness
        val lowerBound
        val upperBound
        path gene_list

        output:
        path 'matrix.tab', emit: matrix
        path '*_final.csv', emit: finalCsv
        path 'sample_names', emit: sampleNames
        path 'INDEX', emit: index
        path 'gene_completeness_matrix_raw.tab', emit: rawCompletenessMatrix

        script:
        """
        #!/bin/bash

        
        mkdir -p ${params.output}/MATRIX

        awk 'NR==1{print \$0}' $pangenomeRtab > matrix.tab

        #now get only the genes from gene_list
        while read -r gene;do
                awk -v gene="\$gene" 'BEGIN {FS=OFS="\t"} NR > 1 && \$1 == gene' $pangenomeRtab >> filtered.Rtab
        done < $gene_list

        awk 'NR>1 {print \$0}' filtered.Rtab | sort -k 1 -t \$'\t' >> matrix.tab
        awk 'NR>1 {print \$1}' filtered.Rtab | sort -k 1 -t \$'\t' > INDEX


        if [[ -f panchronos_synthetic_reads_global_statistics.tab ]]; then
                awk 'NR>1{print \$0}' panchronos_synthetic_reads_global_statistics.tab > panchronos_synthetic_reads_global_statistics_no_header.tab
                cat panchronos_global_statistics.txt panchronos_synthetic_reads_global_statistics_no_header.tab > panchronos_mixed_global_statistics.tab
                awk 'NR>1 {print \$1}' panchronos_mixed_global_statistics.tab > sample_names

                while read -r name; do
                        echo -e "Gene\tnormalizedCoverage\tcompleteness" > "\${name}"_index.tmp
                        awk -v name="\$name" 'BEGIN {FS=OFS="\t"} \$1 == name {print \$2, \$3, \$NF}' $normalized >> "\${name}_index.tmp"
                done < sample_names

        else
                awk 'NR>1 {print \$1}' $globalMeanCoverage > sample_names

                while read -r name; do
                        echo -e "Gene\tnormalizedCoverage\tcompleteness" > "\${name}"_index.tmp
                        awk -v name="\$name" 'BEGIN {FS=OFS="\t"} \$1 == name {print \$2, \$3, \$NF}' $normalized >> "\${name}_index.tmp"
                done < sample_names
        fi

        for i in *_index.tmp; do
                sed -i -e 's/ /\t/g' "\$i"
                lambda.py "\$i" $gCompleteness $lowerBound $upperBound
        done

        #make completeness matrix
        awk '
        BEGIN {FS=OFS="\t"}
                NR>1 {
                        if (!(\$1 in sample)) {
                                sample[\$1] = 1
                                sample_order[++item_sample]=\$1   #items order index for printing
                        }
                        gene[\$2] = 1
                        samples_gene_completeness[\$1,\$2]=\$NF
                }
        END {
                header="Gene"
                for(i=1;i<=item_sample;i++) {
                        header=header OFS sample_order[i]
                }
                print header
                for(g in gene) {
                        gene_row=""
                        for(i=1;i<=item_sample;i++) {
                                s=sample_order[i]
                                values_per_record=((s,g) in samples_gene_completeness ? samples_gene_completeness[s,g] : 0)
                                gene_row=gene_row OFS values_per_record
                        }
                        print g gene_row
                }
        }' panchronos_normalisation_summary_filtered.tab > gene_completeness_matrix.tab

        # rm _aligned from final matrix
        sed -i -E '1 s/_aligned(\\t|\$)/\\1/g' gene_completeness_matrix.tab

        # Build a separate raw completeness matrix that does not apply completeness or coverage cutoffs.
        sort -u INDEX > raw_gene_list
        awk '
        BEGIN {FS=OFS="\t"}
                FNR==NR {allowed[\$1]=1; next}
                FNR==1 && \$1=="sampleID" {next}
                {
                        sample_name=\$1
                        gene_name=\$2
                        completeness=\$NF
                        if (sample_name != "sampleID" && (gene_name in allowed) && completeness ~ /^[0-9]+([.][0-9]+)?\$/) {
                                if (!(sample_name in sample)) {
                                        sample[sample_name]=1
                                        sample_order[++item_sample]=sample_name
                                }
                                gene[gene_name]=1
                                samples_gene_completeness[sample_name,gene_name]=completeness
                        }
                }
        END {
                header="Gene"
                for(i=1;i<=item_sample;i++) header=header OFS sample_order[i]
                print header
                for(g in allowed) {
                        gene_row=""
                        for(i=1;i<=item_sample;i++) {
                                s=sample_order[i]
                                value=((s,g) in samples_gene_completeness ? samples_gene_completeness[s,g] : 0)
                                gene_row=gene_row OFS value
                        }
                        print g gene_row
                }
        }' raw_gene_list $rawNormalized > gene_completeness_matrix_raw.tab

        sed -i -E '1 s/_aligned(\\t|\$)/\\1/g' gene_completeness_matrix_raw.tab

        cp gene_completeness_matrix.tab ${params.output}/MATRIX/
        cp gene_completeness_matrix_raw.tab ${params.output}/MATRIX/
        """
}
