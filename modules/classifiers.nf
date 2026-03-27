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

    publishDir "${params.outDir}/kraken2", mode: 'copy'

    // cpus 4
    // memory 64
    cpus 1
    //memory 128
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
    publishDir "${params.outDir}/kraken2", mode: 'copy'

    input:
    path('*')
    path('*')

    output:
    path('heatmap.png'), emit: heatmap
    path("species_matrix.csv"), emit: species_mat
    path("domains.csv"), emit: domains

    script:
    """
    # ls | head -n 3
    # The arguments are the patterns that match the kraken2 reports
    python3 ${projectDir}/bin/kraken2_analysis.py "*classification.txt" "*report.txt"
    """
}

process KREPORT_BASES {
    tag {barcode}

    publishDir "$params.output/classifications/${barcode}/", mode: 'copy'

    input:
    tuple val(barcode), val(batchID), file('cent.txt'), val(centname), path('ktaxonomy.txt')

    output:
    tuple val(barcode), val(batchID), file("${barcode}_${batchID}_bases.txt"), emit: reports

    script:
    """
    create_kreport.py -i cent.txt -t ktaxonomy.txt \
        -o ${barcode}_bases.txt -c ${params.classifier}
    """

    stub:
    """
    touch ${barcode}_bases.txt
    """
}

process COMBINE_MULTI_KREPORTS {
    tag {barcode}
    errorStrategy 'ignore'

    publishDir "$params.output/${params.outdir}/kreports/${task.process.replaceAll(":","_").toLowerCase()}"

    input:
    tuple val(barcode), val(batchID), file("${barcode}_?????.txt")

    output:
    tuple val(barcode), file("${barcode}.txt")

    script:
    """
    combine_kreports.py -r ${barcode}_*.txt \
        -o ${barcode}.txt --only-combined
    """
    stub:
    """
    touch ${barcode}.txt
    """
}

// this will mix barcodes in current formation
process PROPOGATE_CLASSIFICATIONS {
    tag {barcode}

    publishDir "$params.output/classifications/${barcode}/", mode: 'copy'

    input: 
    val data

    output:
    path "*_read_tax.txt"
    
    script:
    new_input = data.getAt(-1)
    if (data.size() > 3)
        { old_input = data.getAt(-2) }
            else { old_input='empty.txt' }
    barcode = data.getAt(0)
    batchID = data.getAt(1)
    """
    touch empty.txt
    cat $old_input $new_input > ${barcode}_${task.index}_read_tax.txt
    """
    stub:
    """
    echo "Task $task.index inputs: $data" > out_${task.index}.txt
    """
}

// process KRAKEN2 {
//     conda "$params.envs/bracken"
//     cpus=1
//     publishDir "$outdir", mode: 'copy'

//     input:
//     tuple val(barcode), path(reads)
//     val(outdir)
//     val(confidence_theshold)

//     output:
//     tuple val(barcode), path("${barcode}_classification.tsv"), emit: classification
//     tuple val(barcode), path("${barcode}_kraken2_report.tsv"), emit: report
//     tuple val(barcode), path("${barcode}_bracken_report.tsv"), emit: bracken_report

//     script:
//     """
//     kraken2 --threads $task.cpus --db $params.kraken_db $reads --confidence $confidence_theshold \
//         --output ${barcode}_classification.tsv --report ${barcode}_kraken2_report.tsv
//     bracken -d $params.kraken_db -i ${barcode}_kraken2_report.tsv -o ${barcode}_bracken_report.tsv
//     """
// }

process KAIJU {
    conda "$params.envs/kaiju"
    cpus=1
    publishDir "$outdir", mode: 'copy'

    input:
    tuple val(barcode), path(reads)
    val(outdir)

    output:
    tuple val(barcode), path("${barcode}_kaiju_summary.tsv"), emit: 'summary'
    tuple val(barcode), path("${barcode}_kaiju_out.tsv"), emit: 'output'

    script:
    """
    kaiju -v -z $task.cpus -t $params.kaiju_db/nodes.dmp -f $params.kaiju_db/viruses/kaiju_db_viruses.fmi -i $reads > ${barcode}_kaiju_out.tsv
    kaiju2table -v -e -l 'family,genus,species' -r species -t $params.kaiju_db/nodes.dmp -n $params.kaiju_db/names.dmp -o ${barcode}_kaiju_summary.tsv ${barcode}_kaiju_out.tsv
    """
}

process MERGE_META {
    conda "$params.envs/biopython"
    publishDir "$outdir", mode: 'copy'

    input:
    tuple val(barcode), path('kaiju_out.tsv'), path('k2_classification.tsv'), path('k2_report.tsv')
    val(outdir)

    output:
    tuple val(barcode), path("${barcode}_merged_meta.tsv"), emit: 'meta'

    script:
    """
    python3 $params.bin/combine_meta_classification.py kaiju_out.tsv k2_classification.tsv k2_report.tsv ${barcode}_merged_meta.tsv
    """
}

