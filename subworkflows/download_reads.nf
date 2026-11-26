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
include { fastq_dl } from '../modules/fastq_dl/fastq_dl'

workflow DOWNLOAD_READS {
    take:
    sra_ids           // tuple: [sample_id, lane, data_type, library, sra_id]
    
    main:
    
    if (params.read_download_method == 'fastq-dl') {
        fastq_dl(sra_ids)
        reads = fastq_dl.out.reads
    } else if (params.read_download_method == 'sratools') {
        sratools_fastq_dump(sra_ids)
        reads = sratools_fastq_dump.out.reads
    } else {
        error "Invalid --read_download_method '${params.read_download_method}': use 'fastq-dl' or 'sratools'."
    }


    emit:
    fastq_files = reads
}
