#!/usr/bin/env nextflow

// enable dsl2
nextflow.enable.dsl=2

// Include modules:
include {GET_SAMPLES} from './modules/classifiers.nf'
include {KRAKEN2} from './modules/classifiers.nf'
include {KRAKEN2_ANALYSIS} from './modules/classifiers.nf'
include {ADD_KRAKEN2_RESULTS} from './modules/classifiers.nf'
include {KAIJU} from './modules/classifiers.nf'
include {CENTRIFUGE} from './modules/classifiers.nf'
include {CENTRIFUGER} from './modules/classifiers.nf'
include {METAPHLAN} from './modules/classifiers.nf'
include {SYLPH} from './modules/classifiers.nf'
//include {DIAMOND} from './modules/classifiers.nf'
include {MEGAN6} from './modules/classifiers.nf'
include {MEGAN6_REPORTS} from './modules/classifiers.nf'
include {KAIJU2KRAKEN2} from './modules/classifiers.nf'

// Analysis
include {KRAKEN2_REPORT_ANALYSIS as KRAKEN2_K2_REPORT_ANALYSIS} from './modules/classifiers.nf'
include {KRAKEN2_REPORT_ANALYSIS as CENTRIFUGE_K2_REPORT_ANALYSIS} from './modules/classifiers.nf'
include {KRAKEN2_REPORT_ANALYSIS as CENTRIFUGER_K2_REPORT_ANALYSIS} from './modules/classifiers.nf'
include {KRAKEN2_REPORT_ANALYSIS as KAIJU_K2_REPORT_ANALYSIS} from './modules/classifiers.nf'
include {ADD_K2_REPORT_RESULTS} from './modules/classifiers.nf'

// Other workflows
include {assembly} from './assembly.nf'

// Channels
Channel
    .fromPath("${launchDir}/data/metadata/ena_webin_reports.csv")
    .set { ch_ena_csv }

Channel
    .fromPath("${launchDir}/data/metadata/panel_species_map.tsv")
    .set{ ch_panel_map }

Channel
    .fromPath("${launchDir}/data/external/mapping_pipeline_results.csv")
    .set{ ch_mapping_results }

workflow  {

    main:

        GET_SAMPLES(ch_ena_csv)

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



        // Kaiju
        KAIJU(ch_samples)

        // Centrifuger
        CENTRIFUGER(ch_samples)

        // Centrifuge
        CENTRIFUGE(ch_samples)

        // Metaphlan
        //METAPHLAN(ch_samples)

        SYLPH(ch_samples)

        //DIAMOND(ch_samples)

        //MEGAN6(DIAMOND.out)

        //MEGAN6_REPORTS(MEGAN6.out.c2c.combine(ch_samples, by: [0, 1]))


        // Analysis

        // Kraken2 type reports

        KAIJU2KRAKEN2(KAIJU.out.report)

        CENTRIFUGE.out.kreport
            .map{ it -> it[2]}
            .collect()
            .set{ cent_k2_reports }

        CENTRIFUGER.out.kreport
            .map{ it -> it[2]}
            .collect()
            .set{ centr_k2_reports }

        KAIJU2KRAKEN2.out.kreport
            .map{ it -> it[2]}
            .collect()
            .set{ kaiju_k2_reports }


        KRAKEN2_K2_REPORT_ANALYSIS(kraken2_reports, ch_panel_map, 'kraken2')
        CENTRIFUGE_K2_REPORT_ANALYSIS(cent_k2_reports, ch_panel_map, 'centrifuge')
        CENTRIFUGER_K2_REPORT_ANALYSIS(centr_k2_reports, ch_panel_map, 'centrifuger')
        KAIJU_K2_REPORT_ANALYSIS(kaiju_k2_reports, ch_panel_map, 'kaiju')
        // need a new script

        ch_k2_results = KRAKEN2_K2_REPORT_ANALYSIS.out.report
            .mix(CENTRIFUGE_K2_REPORT_ANALYSIS.out.report)
            .mix(CENTRIFUGER_K2_REPORT_ANALYSIS.out.report)
            .mix(KAIJU_K2_REPORT_ANALYSIS.out.report)  
            .collect()

        //ch_k2_results.view()

        ADD_K2_REPORT_RESULTS(ch_k2_results, ch_panel_map, ch_mapping_results)

        //ADD_KRAKEN2_RESULTS(KRAKEN2_ANALYSIS.out.report, ch_panel_map, ch_mapping_results)

        assembly(ch_samples)

    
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