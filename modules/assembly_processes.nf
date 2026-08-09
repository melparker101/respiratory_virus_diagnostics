// include { FLYE             } from './modules/assembly_processes.nf'
// include { MINIMAP2_MAP     } from './modules/assembly_processes.nf'
// include { MEDAKA           } from './modules/assembly_processes.nf'
// include { EXTRACT_UNMAPPED } from './modules/assembly_processes.nf'
// include { COMBINE_FASTA    } from './modules/assembly_processes.nf'


process NANOQ{
    tag {barcode + ' ' + run}

    label 'short'

    publishDir "${params.outDir}/nanoq", mode: 'copy'

    input:
    tuple val(barcode), val(run), path('unfiltered_reads.fastq.gz')

    output:
    tuple val(barcode), val(run), path("${barcode}_${run}_report.tsv"), emit: 'tsv'
    tuple val(barcode), val(run), path("${barcode}_${run}.fastq.gz"), emit: fq

    script:
    """
    nanoq -i unfiltered_reads.fastq.gz \
    -l 300 -q 10 \
    -r ${barcode}_${run}_report.txt \
    -o ${barcode}_${run}.fastq.gz 

    echo -e "number of reads\t number of base pairs\t N50 read length\t longest read\t shortest reads\t mean read length\t median read length\t mean read quality\t median read quality" > ${barcode}_${run}_report.tsv
    cat ${barcode}_${run}_report.txt | tr ' ' '\t' >> ${barcode}_${run}_report.tsv
    """
    stub:
    """
    touch ${barcode}_${run}.fastq.gz
    touch ${barcode}_${run}_report.txt
    """
}

process NANOPLOT {
    tag {barcode + ' ' + run}

    label 'short'

    publishDir "${params.outDir}/nanoplot", mode: 'copy'

    input:
    tuple val(barcode), val(run), path('reads.fastq.gz')

    output:
    tuple val(barcode), val(run), path("${barcode}_${run}")

    script:
    """
    NanoPlot -o ${barcode}_${run} --fastq reads.fastq.gz
    """
    stub:
    """
    touch ${barcode}_${run}.html
    """
}

process FLYE {
    tag {barcode + ' ' + run}
    cpus 4

    label 'short'

    // publishDir "${params.outDir}/assemblies/flye", mode: 'copy', pattern: 'assembly/assembly.fasta', saveAs: { filename -> "${barcode}_${run}.fasta"} 
    // publishDir "${params.outDir}/assemblies/flye", mode: 'copy', pattern: 'assembly/assembly_graph.gfa', saveAs: { filename -> "${barcode}_${run}.gfa"}
    // publishDir "${params.outDir}/assemblies/flye", mode: 'copy', pattern: 'assembly/n_contigs.tsv', saveAs: { filename -> "${barcode}_${run}_ncontigs.tsv"}
    // publishDir "${params.outDir}/assemblies/flye", mode: 'copy', pattern: 'assembly/assembly_info.txt', saveAs: { filename -> "${barcode}_${run}_info.txt"}
    
    input:
    tuple val(barcode), val(run), file('reads.fastq.gz')

    output:
    tuple val(barcode), val(run), file('assembly/assembly.fasta'), emit: fasta
    tuple val(barcode), val(run), file('assembly/assembly_graph.gfa'), emit: gfa
    tuple val(barcode), val(run), file('assembly/n_contigs.tsv'), emit: n_contigs
    tuple val(barcode), val(run), file('assembly/assembly_info.tsv'), emit: info
    tuple val(barcode), val(run), file('assembly/assembly_info.txt'), emit: txt

    script:
    """
    flye -o assembly \
    --keep-haplotypes \
	--meta \
    --min-overlap 1000 \
	--threads ${task.cpus} \
	--nano-hq reads.fastq.gz

    echo "Flye assembly completed for sample: ${barcode}_${run}"

    # Process the assembly info file to add the "sample" column and save as TSV
    awk -v sample="${barcode}_${run}" 'BEGIN { OFS="\t"; print "sample", "contig", "length", "coverage", "circular", "repeat", "mult", "alt_group", "graph_path" }
    NR>1 { print sample, \$0 }' assembly/assembly_info.txt > assembly/assembly_info.tsv

    # Create the n_contigs.txt file with the sample name and contig count
    n_contigs=\$((\$(wc -l < assembly/assembly_info.tsv) - 1))
    n_circular=\$((\$(awk -F'\t' 'NR > 1 && \$5 == "Y" { count++ } END { print count }' assembly/assembly_info.tsv) ))
    pc_circular=\$(awk "BEGIN {print (\$n_contigs > 0) ? \$n_circular / \$n_contigs * 100 : 0}")

    echo -e "sample\tn_contigs\tn_circular\tpc_circular" > assembly/n_contigs.tsv
    echo -e "${barcode}_${run}\t\$n_contigs\t\$n_circular\t\$pc_circular" >> assembly/n_contigs.tsv
    """
    stub:
    """
    mkdir assembly
    touch assembly/assembly.fasta
    touch assembly/assembly.gfa
    touch assembly/assembly_info.txt
    touch assembly/assembly_info.tsv
    """
}