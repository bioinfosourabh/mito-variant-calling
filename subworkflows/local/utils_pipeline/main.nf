//
// Sample-sheet parsing, parameter validation and run summary.
//

// Sample sheet: sample,bam[,autosomal_coverage]. BAM or CRAM; relative paths
// are resolved against the sample sheet's directory.
def readSamplesheet(String path) {
    def csv = file(path, checkIfExists: true)
    def rows = csv.splitCsv(header: true, strip: true)
    if (!rows) {
        error("Sample sheet ${path} has no rows")
    }
    def missing = ['sample', 'bam'].findAll { c -> !rows[0].containsKey(c) }
    if (missing) {
        error("Sample sheet ${path} is missing column(s): ${missing.join(', ')}")
    }
    def seen = [] as Set
    return rows.withIndex().collect { row, i ->
        def line = i + 2
        if (!(row.sample ==~ /^[A-Za-z0-9][A-Za-z0-9._-]*$/)) {
            error("Sample sheet line ${line}: invalid sample name '${row.sample}'")
        }
        if (!seen.add(row.sample)) {
            error("Sample sheet line ${line}: duplicate sample '${row.sample}'")
        }
        def value = row.bam
        if (!value || !(value.endsWith('.bam') || value.endsWith('.cram'))) {
            error("Sample sheet line ${line}: bam must be a .bam or .cram file, got '${value}'")
        }
        def bam = (value ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/ || value.startsWith('/')) ? file(value) : csv.parent.resolve(value)
        if (!bam.exists()) {
            error("Sample sheet line ${line}: file not found: ${bam}")
        }
        def cov = row.autosomal_coverage ?: ''
        if (cov && !(cov ==~ /^[0-9]+(\.[0-9]+)?$/)) {
            error("Sample sheet line ${line}: autosomal_coverage must be a number, got '${cov}'")
        }
        def idx = [file("${bam}.bai"), file("${bam}.crai"), file(bam.toString().replaceAll(/\.(bam|cram)$/, '.bai'))].find { f -> f.exists() }
        [[id: row.sample, autosomal_coverage: cov], bam, idx]
    }
}

def validateParams(String schema_path) {
    def errors = []
    def schema = new groovy.json.JsonSlurper().parse(new File(schema_path))
    def props = [:]
    schema['$defs'].each { _group, definition -> props.putAll(definition.properties) }
    params.each { name, _value ->
        if (!props.containsKey(name) && !name.toString().contains('-')) {
            log.warn("Parameter --${name} is not defined in nextflow_schema.json and will be ignored")
        }
    }
    props.each { name, spec ->
        def value = params[name]
        if (value == null) {
            return
        }
        def allowed = spec['enum']
        if (allowed && !(value in allowed)) {
            errors.add("--${name} must be one of ${allowed.join(', ')} (got '${value}')")
        }
        if (spec.type == 'integer' && !(value instanceof Integer)) {
            errors.add("--${name} must be an integer (got '${value}')")
        }
        if (spec.type == 'boolean' && !(value instanceof Boolean)) {
            errors.add("--${name} must be true or false (got '${value}')")
        }
    }
    ['input', 'outdir'].each { p ->
        if (!params[p]) {
            errors.add("--${p} is required")
        }
    }
    if (!params.fasta && !params.mt_fasta) {
        errors.add("--fasta (genome reference of the BAMs) or --mt_fasta (mitochondrial sequence only) is required")
    }
    if (errors) {
        error("Invalid parameters:\n  - " + errors.join("\n  - "))
    }
}

def pipelineSummary() {
    def keys = ['input', 'outdir', 'fasta', 'mt_fasta', 'mt_contig', 'shift', 'min_allele_fraction',
                'estimate_autosomal_coverage', 'run_haplogrep', 'haplogrep_tree']
    def width = keys.collect { k -> k.size() }.max()
    def lines = keys.collect { k -> "  ${k.padRight(width)} : ${params[k] == null ? '-' : params[k]}" }
    def rule = '-' * 60
    return (["${workflow.manifest.name} v${workflow.manifest.version}", rule] + lines + [rule]).join('\n')
}
