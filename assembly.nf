include { FLYE             } from './modules/assembly_processes.nf'
include { NANOPLOT         } from './modules/assembly_processes.nf'
include { NANOQ            } from './modules/assembly_processes.nf'
include { DIAMOND          } from './modules/classifiers.nf'
// include { MINIMAP2_MAP     } from './modules/assembly_processes.nf'
// include { MEDAKA           } from './modules/assembly_processes.nf'
// include { EXTRACT_UNMAPPED } from './modules/assembly_processes.nf'
// include { COMBINE_FASTA    } from './modules/assembly_processes.nf'

// params.reads       = "long_reads.fastq"
// params.preset       = "map-ont"
// params.medaka_model = "r1041_e82_400bps_sup_v5.0.0"  // match your actual basecaller/chemistry
// params.outdir       = "results"

// ch_reads = Channel.fromPath(params.reads)

workflow assembly {

    take:
        ch_reads
    
    main:
    // 1. Assembly (Flye handles overlap/layout/graph/internal polish in one step)
    NANOPLOT(ch_reads)

    NANOQ(ch_reads)
    //FLYE(NANOQ.out.fq)
    //ch_draft = FLYE.out.fasta
    DIAMOND(NANOQ.out.fq)

    ch_diamond = DIAMOND.out

    // // 2. Medaka polishing pass
    // ch_polished = MEDAKA(ch_reads, ch_draft, params.medaka_model)

    // // 3. Map reads to final polished assembly
    // ch_aln = MINIMAP2_MAP(ch_reads, ch_polished)

    // // 4. Extract reads that didn't map (leftover / unassembled)
    // ch_unmapped = EXTRACT_UNMAPPED(ch_aln)

    // // 5. Combine polished contigs + leftover reads
    // ch_combined = COMBINE_FASTA(ch_polished, ch_unmapped)

    // ch_combined.view()
    emit:
    diamond = ch_diamond
}


// Raw reads
//     ↓
// miniasm
//     ↓
// Contigs
//     ↓
// Racon polishing
//     ↓
// Polished contigs
//     ↓
// Map original reads back
//     ↓
// Extract unmapped reads
//     ↓
// Polished contigs + unmapped reads
//     ↓
// DIAMOND
//     ↓
// MEGAN


    // BLASTN(read_fastas, "$params.refs/primers.fasta")

    // // Split reads into batches of n=2500 as SISPA_TRIM_PRIMER is slow when n is large
    // reads.splitFastq(by: 2500, file: true, elem: [1])
    //         .map{ fileTuple -> tuple(fileTuple[0], file(fileTuple[1]).baseName, fileTuple[1])}
    //         .set { batch_fq }

    // //SPLIT_READS_BY_PRIMER(batch_fq.combine(BLASTN.out, by: 0))
    // //SISPA_TRIM_PRIMER(reads.join(BLASTN.out))

    // SISPA_TRIM_PRIMER(batch_fq.combine(BLASTN.out, by: 0))

    // //SISPA_TRIM_PRIMER.out.fastq.view()

    // // Group the SISPA_TRIM_PRIMER outputs into their original samples
    // SISPA_TRIM_PRIMER.out.fastq  // This is non-primer reads and pseudoreads together
    //     .groupTuple()
    //     .set { grouped_trimming_fastq }

    // SISPA_TRIM_PRIMER.out.read_stats
    //     .groupTuple()
    //     .set { grouped_trimming_read_stats }

    // SISPA_TRIM_PRIMER.out.failed
    //     .groupTuple()
    //     .set { grouped_trimming_failed }

    // // Merge SISPA_TRIM_PRIMER outputs back into orgiginal samples
    // SISPA_MERGE_TRIMMING_OUTPUTS( grouped_trimming_fastq, grouped_trimming_read_stats, grouped_trimming_failed )
