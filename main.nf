#!/usr/bin/env nextflow
/*
 * mito-variant-calling
 * Mitochondrial SNV/indel and heteroplasmy calling with the GATK
 * mitochondria-mode approach (standard + shifted chrM alignment).
 *
 * https://github.com/bioinfosourabh/mito-variant-calling
 */

include { MITO_VARIANTS                   } from './workflows/mito_variants'
include { validateParams; pipelineSummary } from './subworkflows/local/utils_pipeline'

workflow {
    main:
    validateParams("${projectDir}/nextflow_schema.json")
    log.info(pipelineSummary())

    MITO_VARIANTS()

    workflow.onComplete = {
        def status = workflow.success ? 'completed successfully' : 'failed'
        log.info("Pipeline ${status}. Duration: ${workflow.duration}. Results: ${params.outdir}")
    }
}
