#!/usr/bin/env nextflow
/*
 * wf-phage: Nanopore bacteriophage isolate assembly, packaging and annotation
 *
 *   concatenate reads -> (optional host read removal) -> QC + filtering (chopper, NanoPlot)
 *   -> subsample (Filtlong) -> Flye -> Racon (0-3 rounds) -> Medaka
 *   -> circularity / terminal repeat / concatemer check
 *   -> dnaapler (reorient to terL) -> PhageTerm (termini & packaging)
 *   -> CheckV (completeness / quality) -> Pharokka (Phanotate + PHROGs/CARD/VFDB HMMER/MMseqs2)
 *   -> HTML report
 */
nextflow.enable.dsl = 2

include { CONCAT_READS; HOST_REMOVAL; READ_STATS as RAW_STATS; READ_STATS as DEHOST_STATS; READ_STATS as FILT_STATS;
          NANOPLOT; FILTER_READS; SUBSAMPLE_READS } from './modules/local/reads'
include { ESTIMATE_GENOME_SIZE; FLYE; RACON_ROUND as RACON_1; RACON_ROUND as RACON_2; RACON_ROUND as RACON_3;
          MEDAKA; CIRCULARITY; DNAAPLER; COVERAGE_DEPTH; COVERAGE_STATS } from './modules/local/assembly'
include { PHAGETERM; CHECKV; PHAROKKA } from './modules/local/annotation'
include { REPORT } from './modules/local/report'
include { REPRESENTATIVE; COLLECT_GENOMES; SIMILARITY_BLAST; SIMILARITY_STATS } from './modules/local/compare'


// ---------------------------------------------------------------- helpers
def isFastq(f) { f.isFile() && f.name ==~ /.*\.(fastq|fq)(\.gz)?$/ }

def listFastq(dir) {
    def out = []
    dir.eachFile { f -> if (isFastq(f)) out << f }
    return out.sort { it.name }
}

def readSampleSheet(path) {
    def f = file(path, checkIfExists: true)
    def lines = f.readLines().findAll { it.trim() }
    def header = lines[0].split(',')*.trim()
    if (!('barcode' in header) || !('alias' in header)) {
        error "Sample sheet must have 'barcode' and 'alias' columns (found: ${header})"
    }
    def bi = header.indexOf('barcode'), ai = header.indexOf('alias')
    def gi = header.indexOf('genome_size')   // optional per-sample expected size
    def m = [:]
    lines.drop(1).each { l ->
        def c = l.split(',', -1)*.trim()
        def size = (gi >= 0 && gi < c.size())
            ? parseSize(c[gi], "Sample sheet: genome_size for barcode ${c[bi]}")
            : null
        m[c[bi]] = [alias: c[ai], size: size]
    }
    return m
}


// Parses a genome size written as 170000, 170k or 1.2m. Returns null for
// 'auto' or blank, meaning "work it out from the reads".
def parseSize(value, where) {
    if (value == null) return null
    def v = value.toString().trim().toLowerCase().replaceAll(/[, _]/, '')
    if (v == '' || v == 'auto') return null
    def mult = v.endsWith('k') ? 1000 : (v.endsWith('m') ? 1000000 : 1)
    if (mult > 1) v = v[0..-2]
    if (!(v ==~ /\d+(\.\d+)?/)) {
        error "${where}: '${value}' is not a genome size. Use a number (170000), a short form (170k), or 'auto'."
    }
    def size = (v.toDouble() * mult) as long
    if (size < 1000) error "${where}: '${value}' is below 1 kb."
    return size
}


// Checks a database folder really is the database it is meant to be, so a
// wrong path fails loudly instead of silently skipping annotation.
def checkDb(path, option, marker, what) {
    def d = file(path, checkIfExists: true)
    if (!d.isDirectory()) error "--${option} must be a folder, not a file: ${path}"
    if (!file("${d}/${marker}").exists()) {
        error """--${option} does not look like ${what}: ${path}
  (expected to find '${marker}' inside it)
  Point this option at the folder created by its installer."""
    }
    return d
}

// Returns a list of [sample_name, [fastq files], expected_genome_size]
def collectInputs() {
    if (!params.fastq) error "Please provide --fastq (a FASTQ file, a folder of FASTQs, or a folder of barcode sub-folders)."
    def input = file(params.fastq, checkIfExists: true)
    def samples = []

    if (input.isFile()) {
        if (!isFastq(input)) error "--fastq file is not a FASTQ: ${input}"
        samples << [params.sample ?: input.name.replaceAll(/\.(fastq|fq)(\.gz)?$/, ''), [input], null]
    } else {
        def top = listFastq(input)
        def subdirs = []
        input.eachDir { d -> subdirs << d }
        subdirs = subdirs.sort { it.name }
        if (top) {
            samples << [params.sample ?: input.name, top, null]
        } else {
            subdirs.each { d ->
                if (d.name == 'unclassified' && !params.analyse_unclassified) return
                def fq = listFastq(d)
                if (fq) samples << [d.name, fq, null]
            }
        }
    }
    if (!samples) error "No FASTQ files found under ${params.fastq}"

    if (params.sample_sheet) {
        def sheet = readSampleSheet(params.sample_sheet)
        def missing = sheet.keySet().findAll { bc -> !samples.find { it[0] == bc } }
        if (missing) log.warn "Barcodes in sample sheet with no reads: ${missing.join(', ')}"
        samples = samples.findAll { sheet.containsKey(it[0]) }
                         .collect { [sheet[it[0]].alias, it[1], sheet[it[0]].size] }
        if (!samples) error "None of the barcodes in the sample sheet were found in ${params.fastq}"
    }
    if (params.sample && samples.size() > 1) {
        samples = samples.findAll { it[0] == params.sample }
        if (!samples) error "Sample '${params.sample}' not found in input"
    }
    // where the sheet gave no size, fall back to the global setting; a null
    // size here means the workflow measures it from the reads
    def global = parseSize(params.approx_genome_size, '--approx_genome_size')
    return samples.collect { [it[0], it[1], it[2] ?: global] }
}


// ---------------------------------------------------------------- workflow
workflow {
    if (params.help) {
        log.info """
        wf-phage v${workflow.manifest.version}
        Example:
          nextflow run ${workflow.manifest.name} --fastq fastq_pass/ \\
             --checkv_db /dbs/checkv-db-v1.5 --pharokka_db /dbs/pharokka_db -profile standard
        See README.md / nextflow_schema.json for all options.
        """.stripIndent()
        return
    }

    def samples = collectInputs()
    log.info "wf-phage: ${samples.size()} sample(s): ${samples.collect { it[0] }.join(', ')}"
    // Fail early and clearly on a wrong database path (a mistyped path used to
    // skip annotation silently and the report just showed empty columns).
    def checkv_db   = params.checkv_db   ? checkDb(params.checkv_db,   'checkv_db',   'genome_db',          'the CheckV database')   : null
    def pharokka_db = params.pharokka_db ? checkDb(params.pharokka_db, 'pharokka_db', 'phrog_annot_v4.tsv', 'the Pharokka database') : null
    if (!checkv_db)   log.warn "No --checkv_db given: CheckV will be skipped."
    if (!pharokka_db) log.warn "No --pharokka_db given: Pharokka annotation will be skipped."

    def sizes = samples.collect { "${it[0]}=${it[2] ?: 'measure from reads'}" }.join(', ')
    log.info "Genome sizes: ${sizes}"

    reads_in = Channel.fromList(samples.collect { [it[0], it[1]] })
    def given = samples.findAll { it[2] != null }.collect { [it[0], it[2]] }
    def toMeasure = samples.findAll { it[2] == null }.collect { it[0] } as Set

    // 1. concatenate
    raw = CONCAT_READS(reads_in).reads

    // QC on the reads exactly as they came off the sequencer
    raw_stats = RAW_STATS(raw.map { s, r -> [s, r, 'raw'] })
    nanoplot  = NANOPLOT(raw)

    // 2. optional host read removal
    if (params.host_reference) {
        raw = HOST_REMOVAL(raw, file(params.host_reference, checkIfExists: true)).reads
        raw_stats = raw_stats.mix(DEHOST_STATS(raw.map { s, r -> [s, r, 'dehosted'] }))
    }

    // 3. filtering
    filtered   = FILTER_READS(raw).reads
    filt_stats = FILT_STATS(filtered.map { s, r -> [s, r, 'filtered'] })

    // 4. work out how big each genome is, then subsample to the target coverage
    size_given = Channel.fromList(given)
    size_est   = toMeasure
        ? ESTIMATE_GENOME_SIZE(filtered.filter { s, r -> s in toMeasure }).estimate
              .map { s, f -> [s, f.text.readLines()[1].split('\t')[1] as long] }
        : Channel.empty()
    size_ch = size_given.mix(size_est)
    size_ch.subscribe { s, n ->
        log.info(n > 0 ? "${s}: using genome size ${n} bp" : "${s}: genome size unknown - assembling from all reads")
    }

    subsampled = SUBSAMPLE_READS(filtered.join(size_ch)).reads

    // 5. assemble
    FLYE(subsampled)
    draft = FLYE.out.assembly

    // 6. Racon rounds (0-3) then Medaka
    def rounds = params.racon_rounds as int
    if (rounds > 3) error "--racon_rounds must be between 0 and 3"
    if (rounds >= 1) draft = RACON_1(draft.join(subsampled), 1).assembly
    if (rounds >= 2) draft = RACON_2(draft.join(subsampled), 2).assembly
    if (rounds >= 3) draft = RACON_3(draft.join(subsampled), 3).assembly

    polished = MEDAKA(draft.join(subsampled)).assembly

    // 7. circularity / DTR / concatemer check (uses Flye's assembly_info)
    circ = CIRCULARITY(polished.join(FLYE.out.info))

    // 8. reorient to terL
    final_genome = DNAAPLER(polished).genome

    // 8b. read depth across the final genome: flat depth is reference-free
    //     evidence that nothing was collapsed, which completeness cannot show
    coverage = COVERAGE_STATS(COVERAGE_DEPTH(final_genome.join(filtered)).depth)

    // 8c. one representative genome per sample, and all of them in one file
    rep = REPRESENTATIVE(final_genome)
    all_genomes = COLLECT_GENOMES(rep.genome.map { s, f -> f }.collect(),
                                  rep.table.collect()).fasta

    // 8d. all-vs-all intergenomic similarity across the run
    similarity = Channel.empty()
    if (params.run_similarity) {
        blast_hits = SIMILARITY_BLAST(all_genomes)
        similarity = SIMILARITY_STATS(all_genomes, blast_hits.hits).matrix
    }

    // 9. termini + packaging (all filtered reads, not the subsample)
    phageterm = params.run_phageterm \
        ? PHAGETERM(final_genome.join(filtered)).summary
        : Channel.empty()

    // 10. CheckV
    checkv = checkv_db \
        ? CHECKV(final_genome, checkv_db).summary
        : Channel.empty()

    // 11. Pharokka (Phanotate gene calling + PHROG/CARD/VFDB searches; optional custom HMMs)
    pharokka = pharokka_db \
        ? PHAROKKA(final_genome,
                   pharokka_db,
                   params.pharokka_custom_hmm ? file(params.pharokka_custom_hmm, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")).tables
        : Channel.empty()

    // 12. report: gather every per-sample table into one folder for the report script
    report_inputs = raw_stats.mix(filt_stats)
        .mix(toMeasure ? ESTIMATE_GENOME_SIZE.out.estimate.map { s, f -> f } : Channel.empty())
        .mix(FLYE.out.info.map { s, f -> f })
        .mix(circ.map { s, f -> f })
        .mix(DNAAPLER.out.status.map { s, f -> f })
        .mix(COVERAGE_STATS.out.summary)
        .mix(similarity)
        .mix(phageterm.map { s, f -> f })
        .mix(checkv.map { s, f -> f })
        .mix(pharokka.map { s, len, func, png -> [len, func, png] }.flatten())
        .collect()

    versions = CONCAT_READS.out.versions
        .mix(NANOPLOT.out.versions, FILTER_READS.out.versions, SUBSAMPLE_READS.out.versions,
             FLYE.out.versions, MEDAKA.out.versions, DNAAPLER.out.versions)
        .mix(params.racon_rounds as int >= 1 ? RACON_1.out.versions : Channel.empty())
        .mix(params.run_phageterm ? PHAGETERM.out.versions : Channel.empty())
        .mix(params.checkv_db ? CHECKV.out.versions : Channel.empty())
        .mix(params.pharokka_db ? PHAROKKA.out.versions : Channel.empty())
        .mix(params.run_similarity ? SIMILARITY_BLAST.out.versions : Channel.empty())
        .map { f -> f.text }
        .unique()
        .collectFile(name: 'versions.txt', sort: true, newLine: false)

    def p = params.findAll { k, v -> !(v instanceof Map) && !(k in ['help', 'version']) }
    params_json = Channel.of(groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(p)))
        .collectFile(name: 'params.json')

    REPORT(
        report_inputs,
        versions,
        params_json,
        Channel.of(samples.collect { it[0] }.join(','))
    )
}

workflow.onComplete {
    log.info(workflow.success
        ? "wf-phage finished. Report: ${params.out_dir}/wf-phage-report.html"
        : "wf-phage failed - see ${params.out_dir}/execution/ and .nextflow.log")
}
