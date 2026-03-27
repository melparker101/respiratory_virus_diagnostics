#!/usr/bin/env nextflow

// enable dsl2
nextflow.enable.dsl=2

// Include modules:
include {GET_SAMPLES} from './modules/classifiers.nf'
include {KRAKEN2} from './modules/classifiers.nf'
include {KRAKEN2_ANALYSIS} from './modules/classifiers.nf'

// Channels
Channel
    .fromPath("${launchDir}/data/metadata/ena_webin_reports.csv")
    .set { ch_ena_csv }

workflow  {

    main:

        GET_SAMPLES(ch_ena_csv)

        // GET_SAMPLES.out
        //     .map { f ->
        //         def fileObj = file(f)
        //         def run = fileObj.parent.name
        //         def barcode = fileObj.name.replaceAll(/\.fastq\.gz$/, '')
        //         tuple(run, barcode, fileObj)
        //     }
        //     .set { ch_samples }

        GET_SAMPLES.out
            .flatten()
            .map(file -> tuple(file.simpleName, file.getParent().getName(), file))
            .set { ch_samples }  // [barcode, run, path]

        //ch_samples.take(5).view()

        // Kracken2
        KRAKEN2(ch_samples)

        KRAKEN2.out.reports
            .map{ it -> it[2]}
            .collect()
            .set{ kraken2_reports }

        KRAKEN2.out.classif
            .map{ it -> it[2]}
            .collect()
            .set{ kraken2_classif }

        KRAKEN2_ANALYSIS(kraken2_reports, kraken2_classif)
}

        // //Set up
        // Channel.fromPath("${params.medakaModelDir}/*")
        //     .collect()
        //     .set{ ch_medakaModels }
            
        // ch_medakaModels.view()

        // Channel.fromPath("${params.clinMeta}/*.csv")
        //     .collect() 
        //     .set{ ch_clinMeta }

        // Channel.fromPath("${params.resourceDir}/keep_list.txt")
        //     .collect() 
        //     .set{ ch_keep }

        // Channel.fromPath("${params.clinMeta}/resequenced_samples.tsv")
        // .collect() 
        // .set{ ch_reseqSamples }