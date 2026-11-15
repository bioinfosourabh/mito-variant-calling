//
// Mitochondrial short-variant calling following the GATK best-practice
// mitochondria workflow: extract chrM reads, realign to the standard and an
// 8 kb-shifted chrM, Mutect2 --mitochondria-mode on both, lift the shifted
// calls back, merge, filter, and report heteroplasmy levels and haplogroups.
//
include { readSamplesheet         } from '../subworkflows/local/utils_pipeline'
include { SAMTOOLS_INDEX          } from '../modules/local/samtools_index'
include { EXTRACT_MT_CONTIG       } from '../modules/local/extract_mt_contig'
include { MAKE_SHIFTED_REFERENCE  } from '../modules/local/make_shifted_reference'
include { INDEX_MT_REFERENCE      } from '../modules/local/index_mt_reference'
include { EXTRACT_MT_READS        } from '../modules/local/extract_mt_reads'
include { BWA_MEM_MT              } from '../modules/local/bwa_mem_mt'
include { MERGE_MARKDUP           } from '../modules/local/merge_markdup'
include { COLLECT_WGS_METRICS     } from '../modules/local/collect_wgs_metrics'
include { MUTECT2_MT              } from '../modules/local/mutect2_mt'
include { LIFTOVER_MERGE          } from '../modules/local/liftover_merge'
include { AUTOSOMAL_COVERAGE      } from '../modules/local/autosomal_coverage'
include { FILTER_MT               } from '../modules/local/filter_mt'
include { HAPLOGREP3              } from '../modules/local/haplogrep3'
include { MITO_REPORT             } from '../modules/local/mito_report'
include { MULTIQC                 } from '../modules/local/multiqc'

workflow MITO_VARIANTS {
    main:
    ch_versions = channel.empty()
    ch_mqc      = channel.empty()

    def samples = readSamplesheet(params.input)
    def has_cram = samples.any { s -> s[1].name.endsWith('.cram') }

    // Genome reference: needed to extract chrM (unless --mt_fasta) and for CRAM input.
    def fasta = params.fasta ? file(params.fasta, checkIfExists: true) : []
    def fai   = params.fasta ? file("${params.fasta}.fai") : []
    def dict  = params.fasta ? file(params.fasta.toString().replaceAll(/\.(fa|fasta|fna)(\.gz)?$/, '.dict')) : []
    if (has_cram && !(fasta && fai.exists() && dict.exists())) {
        error("CRAM input needs --fasta with its .fai and .dict next to it")
    }

    //
    // Mitochondrial references
    //
    ch_mt_input = channel.empty()
    if (params.mt_fasta) {
        ch_mt_input = channel.value(file(params.mt_fasta, checkIfExists: true))
    } else {
        EXTRACT_MT_CONTIG(fasta, fai.exists() ? fai : [])
        ch_mt_input = EXTRACT_MT_CONTIG.out.fasta
        ch_versions = ch_versions.mix(EXTRACT_MT_CONTIG.out.versions)
    }
    def artifacts = params.artifact_positions ? file(params.artifact_positions, checkIfExists: true) : []
    MAKE_SHIFTED_REFERENCE(ch_mt_input, artifacts)
    ch_versions = ch_versions.mix(MAKE_SHIFTED_REFERENCE.out.versions)

    INDEX_MT_REFERENCE(
        MAKE_SHIFTED_REFERENCE.out.standard_fasta.map { f -> ['standard', f] }
            .mix(MAKE_SHIFTED_REFERENCE.out.shifted_fasta.map { f -> ['shifted', f] })
    )
    ch_ref = INDEX_MT_REFERENCE.out.ref                         // [type, ref_dir]
    ch_versions = ch_versions.mix(INDEX_MT_REFERENCE.out.versions.first())
    ch_std_ref = ch_ref.filter { type, _dir -> type == 'standard' }.map { _type, dir -> dir }.first()
    ch_intervals = MAKE_SHIFTED_REFERENCE.out.standard_intervals.map { f -> ['standard', f] }
        .mix(MAKE_SHIFTED_REFERENCE.out.shifted_intervals.map { f -> ['shifted', f] })

    //
    // Input BAM indexes
    //
    ch_input = channel.fromList(samples).branch { _meta, _bam, idx ->
        indexed: idx
        missing: true
    }
    SAMTOOLS_INDEX(ch_input.missing.map { meta, bam, _idx -> [meta, bam] })
    ch_bam = ch_input.indexed.mix(SAMTOOLS_INDEX.out.bam)
    ch_versions = ch_versions.mix(SAMTOOLS_INDEX.out.versions.first())

    //
    // Extract chrM reads and realign them to both references
    //
    EXTRACT_MT_READS(ch_bam, has_cram ? fasta : [], has_cram ? fai : [], has_cram ? dict : [])
    ch_versions = ch_versions.mix(EXTRACT_MT_READS.out.versions.first())

    BWA_MEM_MT(EXTRACT_MT_READS.out.reads.map { meta, _ubam, fq -> [meta, fq] }.combine(ch_ref))
    ch_versions = ch_versions.mix(BWA_MEM_MT.out.versions.first())

    ch_merge_in = BWA_MEM_MT.out.bam
        .map { meta, type, aligned -> [meta.id, meta, type, aligned] }
        .combine(EXTRACT_MT_READS.out.reads.map { meta, ubam, _fq -> [meta.id, ubam] }, by: 0)
        .map { _id, meta, type, aligned, ubam -> [type, meta, aligned, ubam] }
        .combine(ch_ref, by: 0)
        .map { type, meta, aligned, ubam, dir -> [meta, type, aligned, ubam, dir] }
    MERGE_MARKDUP(ch_merge_in)
    ch_mqc = ch_mqc.mix(MERGE_MARKDUP.out.metrics.map { _meta, f -> f })
    ch_versions = ch_versions.mix(MERGE_MARKDUP.out.versions.first())

    ch_std_bam = MERGE_MARKDUP.out.bam.filter { _meta, type, _bam, _bai -> type == 'standard' }
    COLLECT_WGS_METRICS(ch_std_bam.map { meta, _type, bam, bai -> [meta, bam, bai] }.combine(ch_std_ref))
    ch_mqc = ch_mqc.mix(COLLECT_WGS_METRICS.out.metrics.map { _meta, f -> f })
    ch_versions = ch_versions.mix(COLLECT_WGS_METRICS.out.versions.first())

    //
    // Mutect2 on both alignments, liftover and merge
    //
    ch_m2_in = MERGE_MARKDUP.out.bam
        .map { meta, type, bam, bai -> [type, meta, bam, bai] }
        .combine(ch_ref.join(ch_intervals), by: 0)
        .map { type, meta, bam, bai, dir, iv -> [meta, type, bam, bai, dir, iv] }
    MUTECT2_MT(ch_m2_in)
    ch_versions = ch_versions.mix(MUTECT2_MT.out.versions.first())

    ch_std_vcf = MUTECT2_MT.out.vcf.filter { _m, t, _v, _i, _s -> t == 'standard' }.map { m, _t, v, i, s -> [m, v, i, s] }
    ch_sh_vcf  = MUTECT2_MT.out.vcf.filter { _m, t, _v, _i, _s -> t == 'shifted' }.map { m, _t, v, i, s -> [m, v, i, s] }
    LIFTOVER_MERGE(ch_std_vcf.join(ch_sh_vcf), ch_std_ref, MAKE_SHIFTED_REFERENCE.out.chain)
    ch_versions = ch_versions.mix(LIFTOVER_MERGE.out.versions.first())

    //
    // Autosomal coverage for the NuMT filter: from the sample sheet, or estimated
    //
    ch_cov = ch_bam.map { meta, _bam, _idx -> [meta, meta.autosomal_coverage] }
    if (params.estimate_autosomal_coverage) {
        ch_cov_split = ch_bam.branch { meta, _bam, _idx ->
            given: meta.autosomal_coverage
            estimate: true
        }
        AUTOSOMAL_COVERAGE(ch_cov_split.estimate, has_cram ? fasta : [])
        ch_cov = ch_cov_split.given.map { meta, _bam, _idx -> [meta, meta.autosomal_coverage] }
            .mix(AUTOSOMAL_COVERAGE.out.coverage.map { meta, f -> [meta, f.text.trim()] })
        ch_versions = ch_versions.mix(AUTOSOMAL_COVERAGE.out.versions.first())
    }

    FILTER_MT(LIFTOVER_MERGE.out.vcf.join(ch_cov), ch_std_ref, MAKE_SHIFTED_REFERENCE.out.artifact_bed)
    ch_versions = ch_versions.mix(FILTER_MT.out.versions.first())

    //
    // Haplogroups and cohort report
    //
    ch_haplogroups = channel.value([])
    if (params.run_haplogrep) {
        def trees = params.haplogrep_trees ? file(params.haplogrep_trees, checkIfExists: true) : []
        HAPLOGREP3(FILTER_MT.out.pass, trees)
        ch_haplogroups = HAPLOGREP3.out.txt.map { _meta, f -> f }.collect()
        ch_versions = ch_versions.mix(HAPLOGREP3.out.versions.first())
    }

    MITO_REPORT(
        FILTER_MT.out.filtered.map { _meta, vcf, _tbi -> vcf }.collect(sort: { a, b -> a.name <=> b.name }),
        ch_haplogroups,
        COLLECT_WGS_METRICS.out.metrics.map { _meta, f -> f }.collect(sort: { a, b -> a.name <=> b.name })
    )
    ch_mqc = ch_mqc.mix(MITO_REPORT.out.mqc)
    ch_versions = ch_versions.mix(MITO_REPORT.out.versions)

    ch_versions
        .unique { f -> f.text }
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info", sort: true, newLine: true)

    if (!params.skip_multiqc) {
        MULTIQC(ch_mqc.collect(), file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true))
    }

    emit:
    summary = MITO_REPORT.out.summary
}
