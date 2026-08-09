process GET_SAMPLES {
    cpus 1
    label 'online'

    publishDir "${launchDir}/data", mode: 'copy'

    input:
    path(ena_csv)

    output:
    path "samples/*/*.fastq.gz"

    script:
    """
    download_data.py --csv ${ena_csv}

    mv workflow_runs samples

    # Remove data subdirectory if it exists and move files up one level
    for d in samples/AD_winter_study_*; do
        if [ -d "\$d/data" ]; then
            mv "\$d/data/"* "\$d/" 2>/dev/null || true
            rmdir "\$d/data" 2>/dev/null || true
        fi
    done
    """
    stub:
    """
    mkdir winter_study_run1ls
    mkdir winter_study_run2
    """
}


process KRAKEN2 {
    tag {sample + ' ' + run}

    publishDir "${params.outDir}/kraken2/kraken2_reports", mode: 'copy'

    cpus 1
    memory 64

    input:
    tuple val(sample), val(run), path(fasta)

    output:
    tuple val(sample), val(run), path("${sample}_${run}_read_tax.txt"), emit: read_tax
    tuple val(sample), val(run), path("${sample}_${run}_kraken2_report.txt"), emit: reports
    tuple val(sample), val(run), path("${sample}_${run}_classification.txt"), emit: classif

    script:
    """
    kraken2 $fasta \
        --db ${params.kraken2_db} \
        --threads ${task.cpus} \
        --report ${sample}_${run}_kraken2_report.txt \
        --output ${sample}_${run}_classification.txt
        # --report ${sample}_${run}_kraken2_report.tsv
        

    echo "readID taxID" > ${sample}_${run}_read_tax.txt
    awk '{print \$2,\$3}' ${sample}_${run}_kraken2_report.txt >> ${sample}_${run}_read_tax.txt
    """
    stub:
    """
    touch ${sample}_${run}_classification.txt
    touch ${sample}_${run}_kraken2_report.txt
    touch ${sample}_${run}_read_tax.txt
    """
}

// Adapted from https://gitlab.com/ModernisingMedicalMicrobiology/bioinformatics-onboarding/-/blob/main/tutorials/metagenomics/analysis.py?ref_type=heads
process KRAKEN2_ANALYSIS {
    publishDir "${params.outDir}/kraken2/analysis/", mode: 'copy'

    input:
    path('*')
    path('*')
    path(panel_map)

    output:
    path('heatmap.png'), emit: heatmap
    path("species_matrix.csv"), emit: species_mat
    path("domains.csv"), emit: domains
    path("filtered_report.csv"), emit: report
    path("species_matrix_filt.csv")

    script:
    """
    ls | head -n 3
    # The arguments are the patterns that match the kraken2 reports, and the map file
    python3 ${projectDir}/bin/kraken2_analysis.py "*classification.txt" "*report.txt" ${panel_map}
    """
}

process KRAKEN2_REPORT_ANALYSIS {
    publishDir "${params.outDir}/analysis/${classifier}", mode: 'copy'

    input:
    path('*')
    path(panel_map)
    val(classifier)

    output:
    path("${classifier}_k2_heatmap.png"), emit: heatmap
    path("${classifier}_k2_species_matrix.csv"), emit: species_mat
    path("${classifier}_k2_domains.csv"), emit: domains
    path("${classifier}_k2_filtered_report.csv"), emit: report
    path("${classifier}_k2_species_matrix_filt.csv"), emit: species_mat_filt

    script:
    """
    ls | head -n 3

    # If there exists any report.tsv files, rename them to report.txt
    for f in *_report.tsv; do
        [ -e "\$f" ] || continue
        mv "\$f" "\${f%.tsv}.txt"
    done

    # The arguments are the patterns that match the kraken2 reports, and the map file
    python3 ${projectDir}/bin/kraken2_report_analysis.py "*report.txt" ${panel_map}

    mv heatmap.png ${classifier}_k2_heatmap.png
    mv species_matrix.csv ${classifier}_k2_species_matrix.csv
    mv domains.csv ${classifier}_k2_domains.csv
    mv filtered_report.csv ${classifier}_k2_filtered_report.csv
    mv species_matrix_filt.csv ${classifier}_k2_species_matrix_filt.csv
    """
}

process ADD_KRAKEN2_RESULTS {

    publishDir "${params.outDir}/kraken2/analysis/", mode: 'copy'
    
    input:
    path(kraken2_results)
    path(panel_map)
    path(mapping_results)

    output:
    path("kraken2_with_panel_pathogen.csv")

    script:
    """
    ls
    python3 ${projectDir}/bin/add_kraken2_results.py ${kraken2_results} ${panel_map} ${mapping_results}
    touch test.txt
    """
}

process ADD_K2_REPORT_RESULTS {

    publishDir "${params.outDir}/analysis", mode: 'copy'
    
    input:
    path("*")
    path(panel_map)
    path(mapping_results)

    output:
    path("k2_classifier_results.csv")

    script:
    """
    python3 ${projectDir}/bin/add_k2_results.py *k2_filtered_report.csv ${mapping_results} ${panel_map}
    """
}

// process KREPORT_BASES {
//     tag {barcode}

//     publishDir "$params.output/classifications/${barcode}/", mode: 'copy'

//     input:
//     tuple val(barcode), val(batchID), file('cent.txt'), val(centname), path('ktaxonomy.txt')

//     output:
//     tuple val(barcode), val(batchID), file("${barcode}_${batchID}_bases.txt"), emit: reports

//     script:
//     """
//     create_kreport.py -i cent.txt -t ktaxonomy.txt \
//         -o ${barcode}_bases.txt -c ${params.classifier}
//     """

//     stub:
//     """
//     touch ${barcode}_bases.txt
//     """
// }

// process COMBINE_MULTI_KREPORTS {
//     tag {barcode}
//     errorStrategy 'ignore'

//     publishDir "$params.output/${params.outdir}/kreports/${task.process.replaceAll(":","_").toLowerCase()}"

//     input:
//     tuple val(barcode), val(batchID), file("${barcode}_?????.txt")

//     output:
//     tuple val(barcode), file("${barcode}.txt")

//     script:
//     """
//     combine_kreports.py -r ${barcode}_*.txt \
//         -o ${barcode}.txt --only-combined
//     """
//     stub:
//     """
//     touch ${barcode}.txt
//     """
// }

// // this will mix barcodes in current formation
// process PROPOGATE_CLASSIFICATIONS {
//     tag {barcode}

//     publishDir "$params.output/classifications/${barcode}/", mode: 'copy'

//     input: 
//     val data

//     output:
//     path "*_read_tax.txt"
    
//     script:
//     new_input = data.getAt(-1)
//     if (data.size() > 3)
//         { old_input = data.getAt(-2) }
//             else { old_input='empty.txt' }
//     barcode = data.getAt(0)
//     batchID = data.getAt(1)
//     """
//     touch empty.txt
//     cat $old_input $new_input > ${barcode}_${task.index}_read_tax.txt
//     """
//     stub:
//     """
//     echo "Task $task.index inputs: $data" > out_${task.index}.txt
//     """
// }

process KAIJU {
    tag {barcode + ' ' + run}

    publishDir "${params.outDir}/kaiju/kaiju_reports", mode: 'copy'

    cpus 4
    memory 32

    input:
    tuple val(barcode), val(run), path(fastq)

    output:
    tuple val(barcode), val(run), path("${barcode}_${run}_kaiju.out"), emit: 'report'
    tuple val(barcode), val(run), path("${barcode}_${run}_kaiju_summary.tsv"), emit: 'summary'

    script:
    """
    kaiju -v -z $task.cpus -t ${params.kaiju_db}/nodes.dmp -f ${params.kaiju_db}/viruses/kaiju_db_viruses.fmi -i ${fastq} -o ${barcode}_${run}_kaiju.out
    kaiju2table -e -l species -r species -t ${params.kaiju_db}/nodes.dmp -n ${params.kaiju_db}/names.dmp -o ${barcode}_${run}_kaiju_summary.tsv ${barcode}_${run}_kaiju.out
    # kaiju-addTaxonNames -t nodes.dmp -n names.dmp -i kaiju.out -o kaiju.names.out
    """
}

process KAIJU2KRAKEN2 {
    tag {barcode + ' ' + run}

    publishDir "${params.outDir}/kaiju/kaiju_reports", mode: 'copy'

    // cpus 4
    // memory 32

    input:
    tuple val(barcode), val(run), path(kaiju_out)

    output:
    tuple val(barcode), val(run), path("${barcode}_${run}_kaiju_kreport.txt"), emit: 'kreport'

    script:
    """
    kraken_maker.py -i ${kaiju_out} -t ${params.kaiju_db}/nodes.dmp -n ${params.kaiju_db}/names.dmp -f ${params.metaDir}/id_nodes -a ${projectDir}/bin/taxa_parser.awk > ${barcode}_${run}_kaiju_kreport.txt
    """
}


process CENTRIFUGER {
    tag {barcode + ' ' + run}

    publishDir "${params.outDir}/centrifuger/centrifuger_reports", mode: 'copy'

    cpus 4
    memory 32

    input:
    tuple val(barcode), val(run), path(fastq)

    output:
    tuple val(barcode), val(run), file("${barcode}_${run}_centr_classification.tsv"), emit: classif
    tuple val(barcode), val(run), file("${barcode}_${run}_centr_report.tsv"), emit: centr_report 
    tuple val(barcode), val(run), file("${barcode}_${run}_centr_mp_report.tsv"), emit: mp_report
    tuple val(barcode), val(run), file("${barcode}_${run}_centr_kreport.txt"), emit: kreport
                                                                         
    script:                                                                     
    """                                                                     
    centrifuger -u ${fastq} \
        -t ${task.cpus} \
        -k 1 \
        -x ${params.centrifuger_db}/centrifuger \
        > ${barcode}_${run}_centr_classification.tsv

    centrifuger-quant -x ${params.centrifuger_db}/centrifuger \
    -c ${barcode}_${run}_centr_classification.tsv --output-format 0 > ${barcode}_${run}_centr_report.tsv

    centrifuger-quant -x ${params.centrifuger_db}/centrifuger \
    -c ${barcode}_${run}_centr_classification.tsv --output-format 1 > ${barcode}_${run}_centr_mp_report.tsv

    #centrifuger-quant -x ${params.centrifuger_db}/centrifuger \
    #-c ${barcode}_${run}_centr_classification.tsv --output-format 3 > ${barcode}_${run}_centr_k2_report.txt
 
    centrifuger-kreport \
    -x ${params.centrifuger_db}/centrifuger \
    ${barcode}_${run}_centr_classification.tsv \
    > ${barcode}_${run}_centr_kreport.txt

    # Usage: centrifuger-kreport -x <index name> OPTIONS <centrifuge output file(s)>

    ## (0:centrifuge,default, 1:Metaphlan, 2:CAMI, 3:kraken-report)                                  
    """       
}

process CENTRIFUGE {
    tag {barcode + ' ' + run}

    publishDir "${params.outDir}/centrifuge/centrifuge_reports", mode: 'copy'

    cpus 4
    memory 32

    input:
    tuple val(barcode), val(run), path(fastq)

    output:
    tuple val(barcode), val(run), file("${barcode}_${run}.cent.tsv"), emit: classif 
    tuple val(barcode), val(run), file("${barcode}_${run}.report.tsv"), emit: report 
    tuple val(barcode), val(run), file("${barcode}_${run}_cent_kreport.txt"), emit: kreport
    tuple val(barcode), val(run), file("${barcode}_${run}_cent_species.tsv"), emit: species_report

    script:                                                                     
    """                                                                     
    centrifuge \
      -x ${params.centrifuge_db}/viruses_db \
      -U ${fastq} \
      -p ${task.cpus} \
      --report-file ${barcode}_${run}.report.tsv \
      -S ${barcode}_${run}.cent.tsv   

    centrifuge-kreport -x ${params.centrifuge_db}/viruses_db ${barcode}_${run}.report.tsv > ${barcode}_${run}_cent_kreport.txt         

    awk -F '\t' '\$4=="S"' ${barcode}_${run}_cent_kreport.txt  > ${barcode}_${run}_cent_species.tsv                                     
    """       

}
	
process METAPHLAN {
    tag {barcode + ' ' + run}

    publishDir "${params.outDir}/metaphlan/metaphlan_reports", mode: 'copy'

    cpus 4
    memory 32

    input:
    tuple val(barcode), val(run), path(fastq)

    output:
    tuple val(barcode), val(run), file("${barcode}_${run}_profiled.txt"), emit: classif 

    script:                                                                     
    """                                                                  
    #metaphlan ${fastq} \
    #--input_type fastq \
    #--long_reads \
    #--nproc ${task.cpus} \
    #--db_dir ${params.metaphlan_db} \
    #-o ${barcode}_${run}_profiled.txt     

    metaphlan ${fastq} \
    --long_reads --input_type fastq \
    -o ${barcode}_${run}_profiled.txt  \
    --db_dir ${params.metaphlan_db}                     
    """       
}

process SYLPH {
    tag {barcode + ' ' + run}

    publishDir "${params.outDir}/sylph/sylph_results", mode: 'copy'

    cpus 4
    memory 32

    input:
    tuple val(barcode), val(run), path(fastq)

    output:
    tuple val(barcode), val(run), file("${barcode}_${run}_results.tsv"), emit: results
    tuple val(barcode), val(run), file("${barcode}_${run}_tax.sylphmpa"), emit: tax, optional: true
    tuple val(barcode), val(run), file("${barcode}_${run}_species.tsv"), emit: species, optional: true

    script:                                                                     
    """     
    # Default min number of kmers is 50, adjust to 20 for viruses                                                          
    sylph profile ${params.sylph_db} \
    ${fastq} \
    --min-number-kmers 5 \
    -t ${task.cpus} > ${barcode}_${run}_results.tsv       

    sylph-tax taxprof ${barcode}_${run}_results.tsv -t /home/melody/dbs/sylph/IMGVR_4.1_metadata.tsv.gz -o ${barcode}_${run}_tax_
    
    shopt -s nullglob

    files=(*_tax*.sylphmpa)

    if [ \${#files[@]} -eq 0 ]; then
        echo "No matching files found"
    else
        for f in "\${files[@]}"; do
            new="\${f%%_tax*}_tax.sylphmpa"
            mv "\$f" "\$new"

            echo "Total lines:"
            wc -l ${barcode}_${run}_tax.sylphmpa

            echo "Species lines:"
            grep -c "s__" "${barcode}_${run}_tax.sylphmpa" || true

            grep -v '^#' ${barcode}_${run}_tax.sylphmpa \
            | grep -F '|s__' \
            | grep -Fv '|t__' \
            > ${barcode}_${run}_species.tsv || true
        done
    fi

    """       
}

process DIAMOND {

    tag {barcode + ' ' + run}

    publishDir "${params.outDir}/diamond_megan6/diamond", mode: 'copy'

    cpus 4
    memory 32

    input:
    tuple val(barcode), val(run), path(fastq)

    output:
    tuple val(barcode), val(run), file("out/*"), emit: classif 

    script:                                                                     
    """
    # Create output directory for DIAMOND alignments
    mkdir out

    diamond blastx --db ${params.diamond_db}/nr -q ${fastq} \
    --frameshift 15 --range-culling --top 10 \
    -o out/${barcode}_${run}_profiled.daa -f 100 --masking 0              
    """       

}

process MEGAN6 {

    tag {barcode + ' ' + run}

    publishDir "${params.outDir}/diamond_megan6/megan6_reports", mode: 'copy'

    cpus 4
    memory 28

    input:
    tuple val(barcode), val(run), path(profiled)

    output:
    tuple val(barcode), val(run), file("${barcode}_${run}_profiled.meg.daa"), emit: classif 
    tuple val(barcode), val(run), file("${barcode}_${run}.c2c.txt"), emit: c2c

    script:                                                                     
    """
    daa-meganizer \
    -i ${profiled} \
    -mdb ${params.diamond_db}/megan-map-Feb2022.db \
    --longReads \
    --lcaAlgorithm longReads \
    --lcaCoveragePercent 51 \
    --readAssignmentMode alignedBases     

    mv ${profiled} ${barcode}_${run}_profiled.meg.daa

    daa2info \
    -i ${barcode}_${run}_profiled.meg.daa \
    -o ${barcode}_${run}.c2c.txt \
    -c2c Taxonomy \
    -n \
    -r
    """       
}

process MEGAN6_REPORTS {

    tag {barcode + ' ' + run}

    publishDir "${params.outDir}/diamond_megan6/megan6_reports", mode: 'copy'

    input:
    tuple val(barcode), val(run), path(c2c), path(fastq)

    output:
    tuple val(barcode), val(run), file("${barcode}_${run}.megan-c2c.kreport.txt"), emit: kreport
    tuple val(barcode), val(run), file("${barcode}_${run}.megan-c2c.mpa.txt"), emit: mpa

    script:                                                                     
    """
    # Count number of reads in fastq
    read_count=\$(awk 'NR % 4 == 1 {count++} END {print count}' "${fastq}")

    # c = ncolumns in ctc
    Convert_MEGAN-RMA-NCBI-c2c_to_kreport-mpa.py -i ${c2c} -c 'three' -l ${barcode}_${run} -r \$read_count
    """       
}

// process MEGAN7 {

//     tag {barcode + ' ' + run}

//     publishDir "${params.outDir}/diamond_megan6/diamond_megan6_reports", mode: 'copy'

//     cpus 4
//     memory 32

//     input:
//     tuple val(barcode), val(run), path(fastq)

//     output:
//     tuple val(barcode), val(run), file("meganizer-out/*"), emit: classif 

//     script:                                                                     
//     """
//     # Create output directory for DIAMOND alignments
//     mkdir out

//     diamond blastx --db ${params.diamond_db}/nr -q ${fastq} \
//     --frameshift 15 --range-culling --top 10 \
//     -o out/${barcode}_${run}_profiled.daa -f 100 --masking 0

//     daa-meganizer \
//     -i out/${barcode}_${run}_profiled.daa \
//     -mdb ${params.diamond_db}/megan-map-Feb2022.db
                  
//     """       

// }

// process MERGE_META {
//     conda "$params.envs/biopython"
//     publishDir "$outdir", mode: 'copy'

//     input:
//     tuple val(barcode), path('kaiju_out.tsv'), path('k2_classification.tsv'), path('k2_report.tsv')
//     val(outdir)

//     output:
//     tuple val(barcode), path("${barcode}_merged_meta.tsv"), emit: 'meta'

//     script:
//     """
//     python3 $params.bin/combine_meta_classification.py kaiju_out.tsv k2_classification.tsv k2_report.tsv ${barcode}_merged_meta.tsv
//     """
// }

