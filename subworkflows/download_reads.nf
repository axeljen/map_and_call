#!/usr/bin/env nextflow

// ═══════════════════════════════════════════════════════════════════════════════
//                   SUBWORKFLOW: DOWNLOAD_READS
//
// Purpose: Download DNA sequencing reads from SRA
// ═══════════════════════════════════════════════════════════════════════════════

// ─────────────────────────────────────────────────────────────────────────────
// Module imports
// ─────────────────────────────────────────────────────────────────────────────
include { sratools_fastq_dump } from '../modules/sratools/sratools_fastq_dump'
include { ena_fastq_download } from '../modules/ena/ena_fastq_download'

workflow DOWNLOAD_READS {
    take:
    sra_ids           // tuple: [sample_id, lane, data_type, library, sra_id]
    
    main:
    
    ena = ena_fastq_download(sra_ids)
    fallback_ids = ena.fallback.map { sample_id, lane, datatype, library, sra_id, failure ->
        tuple(sample_id, lane, datatype, library, sra_id)
    }
    sra = sratools_fastq_dump(fallback_ids)


    emit:
    fastq_files = ena.reads.mix(sra.reads)
}
