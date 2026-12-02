#!/usr/bin/env nextflow
// P2 of docs/pfam_mode_plan.md: the pfam mode against libraries whose genomes are known (README.md beside this file).
// Per library: strided pairs at each dose -> six-frame ORFs -> kfpfam + HMMER -> pfam fits; the undosed pairs are also
// aligned to the genomes, and every fit is scored against them. Last: the go / no-go over all libraries.
nextflow.enable.dsl = 2

// The reads from FIRE, as raw-reads-analysis-pipeline's DOWNLOAD_FROM_FIRE does: once per run, for every dose.
process FIRE {
    tag "$run"
    label 'small'
    secret 'FIRE_ACCESS_KEY'
    secret 'FIRE_SECRET_KEY'
    container "${ workflow.containerEngine == 'singularity' ?
        'oras://community.wave.seqera.io/library/boto3:1.35.37--a82b4d378d332259' :
        'community.wave.seqera.io/library/pip_boto3:501beb4bd409b3e1' }"
    input:
    tuple val(run), val(url1), val(url2)
    output:
    tuple val(run), path("${url1.tokenize('/').last()}"), path("${url2.tokenize('/').last()}")
    script:
    """
    fire_fetch.py $url1 $url2
    """
}

// Every Nth pair over the whole run, never a head slice (observations.subset). Named by number, so the alignment
// and the search speak of the same reads. Standard additions go in here, before any step can select on them.
process READS {
    tag "$run $dose"
    label 'small'
    // the undosed reads, for keep/: the dosed ones are redone from them exactly (`pfam.read_pairs --dose`, seeded per read)
    publishDir { "${params.outdir}/keep/$run" }, mode: 'copy', saveAs: { dose == '0' ? it : null }
    input:
    tuple val(run), val(every), path(r1), path(r2), val(dose)
    output:
    tuple val(run), val(dose), path("${run}.kept_1.fastq.gz"), path("${run}.kept_2.fastq.gz")
    script:
    // .kept: an output named as the staged input would be written through its link, onto the source
    def limit = params.max_pairs ? "--max-pairs ${params.max_pairs}" : ''
    """
    python -m sequencing_error_model.sources.pfam reads $r1 $r2 --every-n $every $limit --dose $dose --output ${run}.kept
    """
}

// The stop information the reads carry, before anything expensive runs (plan section 7). A library of dark-cycle
// artefact searches for days and biases the rate down, and neither shows up as an error, so the run stops instead.
process SCREEN {
    tag "$run $dose"
    label 'small'
    publishDir { "${params.outdir}/screen" }, mode: 'copy'
    input:
    tuple val(run), val(dose), path(r1), path(r2)
    output:
    tuple val(run), val(dose), path("${run}.${dose}.screen.json")
    script:
    """
    python -m sequencing_error_model.sources.pfam screen $r1 $r2 --output ${run}.${dose}.screen.json
    """
}

process ORFS {
    tag "$run $dose"
    label 'small'
    input:
    tuple val(run), val(dose), path(r1), path(r2)
    output:
    tuple val(run), val(dose), path('orfs.faa')
    script:
    """
    python -m sequencing_error_model.sources.pfam orfs $r1 $r2 --output orfs.faa
    """
}

// kfpfam's Mode A, HMMER at E <= 1000: hits far below any anchor, which the exposure needs. Never a GA-cut table.
// The candidates are several times the ORFs' size, so they stay inside the task.
// One shard of a library's ORFs (params.shard_orfs), or all of them: each shard is its own `filter join`, against the
// FASTA it was given, so pairs.py's order holds within it. MERGE puts the shards back. Nothing downstream reads a
// column that depends on which ORFs a model was searched with (sources/pfam.py read_hits: orf, acc, from, cigar).
process SEARCH {
    tag { "$run $dose ${orfs.baseName}" }
    label 'search'
    input:
    tuple val(run), val(dose), path(orfs)
    path prep
    path index
    path hmm
    path pairs_py
    output:
    tuple val(run), val(dose), path("pairs.${orfs.baseName}.tsv")
    script:
    """
    export RAYON_NUM_THREADS=$task.cpus FILTER_MIN_GAPPED=${params.gapped}
    # Which stage the wall clock went on, in .command.err: the two are costed separately and tuned separately.
    t=\$SECONDS
    ${params.filter_bin} join $prep $index ${params.bar} ${params.gate} 400000 $orfs candidates.tsv
    echo "filter join: \$((SECONDS - t))s, \$(wc -l < candidates.tsv) candidates on \$(grep -c '^>' $orfs) ORFs" >&2
    t=\$SECONDS
    ${params.pyhmmer_python} $pairs_py $hmm $prep/models.tsv $orfs candidates.tsv ${params.gapped} $task.cpus pairs.${orfs.baseName}.tsv
    echo "pairs.py: \$((SECONDS - t))s on $task.cpus cpus" >&2
    rm candidates.tsv
    """
}

// The shards' hits as one table, header once. Lexicographic by shard name: an arbitrary row order, but the same one
// every run, and no consumer reads the file in order.
process MERGE {
    tag "$run $dose"
    label 'small'
    // Kept on HPC for later analyses (plan sections 12-13), not brought back. ponytail: uncompressed; gzip if space binds
    publishDir { "${params.outdir}/keep/$run/$dose" }, mode: 'copy'
    input:
    tuple val(run), val(dose), path(parts)
    output:
    tuple val(run), val(dose), path('pairs.tsv')
    script:
    """
    set -o pipefail
    ls pairs.*.tsv | sort > shards
    head -1 \$(head -1 shards) > pairs.tsv
    while read -r f; do tail -n +2 "\$f" >> pairs.tsv; done < shards
    echo "\$(wc -l < shards) shards, \$(( \$(wc -l < pairs.tsv) - 1 )) pairs" >&2
    """
}

process FIT {
    tag "$run $name"
    label 'fit'
    publishDir { "${params.outdir}/fits/$run" }, mode: 'copy'
    input:
    tuple val(run), val(dose), path(r1), path(r2), path(pairs), val(name), val(anchors)
    path prep
    output:
    tuple val(run), path(name), emit: spec
    path "${name}.json"
    script:
    """
    python -m sequencing_error_model.sources.pfam fit $r1 $r2 --pairs $pairs --prep $prep --anchors $anchors \\
        --quality-every ${params.quality_every} --t1 ${params.t1} --t2 ${params.t2} --output $name > ${name}.json
    """
}

process ALIGN {
    tag "$run"
    label 'align'
    publishDir { "${params.outdir}/keep/$run" }, mode: 'copy'
    input:
    tuple val(run), val(dose), path(r1), path(r2), path(genomes)
    output:
    tuple val(run), path('aligned.sam')
    script:
    """
    minimap2 -ax sr -t $task.cpus --secondary=no $genomes $r1 $r2 > aligned.sam
    """
}

process SCORE {
    tag "$run"
    label 'score'
    publishDir "${params.outdir}/score", mode: 'copy'
    input:
    tuple val(run), path(r1), path(r2), path(pairs), path(sam), path(genomes), path(specs)
    path prep
    output:
    path "${run}.json"
    script:
    def named = specs.collect { "${it.name}=${it}" }.join(' ')
    """
    python -m sequencing_error_model.pfam_truth score $r1 $r2 --pairs $pairs --prep $prep --sam $sam \\
        --reference $genomes --t1 ${params.t1} --t2 ${params.t2} --spec $named --output ${run}.json
    """
}

// Reported beside the verdict, never judged (plan section 12): the truth, where there is a SAM, is for the undosed reads.
process LOCUS {
    tag "$run $dose"
    label 'locus'
    publishDir { "${params.outdir}/locus" }, mode: 'copy'
    input:
    tuple val(run), val(dose), path(r1), path(r2), path(pairs), path(truth)
    path prep
    output:
    path "${run}.${dose}.json"
    script:
    def known = truth ? "--sam ${truth[0]} --reference ${truth[1]}" : ''
    """
    python -m sequencing_error_model.pfam_locus $r1 $r2 --pairs $pairs --prep $prep $known \\
        --t1 ${params.t1} --t2 ${params.t2} --output ${run}.${dose}.json
    """
}

process VERDICT {
    label 'small'
    publishDir params.outdir, mode: 'copy'
    input:
    path reports
    path loci
    output:
    path 'verdict.*'
    script:
    """
    python -m sequencing_error_model.pfam_truth verdict $reports --loci $loci --output verdict
    """
}

// P2b (plan section 7): the redesign, from the stop fit, the locus labels and the locus mixture; judged by P2b's rule.
// The scripts are docs/ prototypes, staged into the task (the image binds src/ only).
process CELLS {
    tag "$run"
    label 'locus'
    input:
    tuple val(run), path(r1), path(r2), path(pairs)
    path prep
    path scripts
    output:
    tuple val(run), path("${run}.cells.npz")
    script:
    """
    python pfam_contrast_proto.py table $r1 $r2 --pairs $pairs --prep $prep --t1 ${params.t1} --t2 ${params.t2} \\
        --output ${run}.cells.npz
    """
}

process REDESIGN {
    tag "$run"
    label 'locus'
    publishDir "${params.outdir}/p2b", mode: 'copy'
    input:
    tuple val(run), path(score), path(table), path(locus)
    path scripts
    output:
    path "${run}.redesign.json"
    script:
    // .redesign: SCORE's output is <run>.json too, and an output of that name would be written through the staged
    // link onto SCORE's own copy, which has no `cells` for the next run to read (as READS guards against above).
    // `verdict` names a library by everything before the first dot, so the suffix costs nothing there.
    """
    python pfam_redesign_proto.py $score $table --locus $locus --mix ${params.mix} --shape ${params.shape} \\
        --compare --output ${run}.redesign.json
    """
}

process VERDICT_P2B {
    label 'small'
    publishDir params.outdir, mode: 'copy'
    input:
    path runs
    path scripts
    output:
    path 'verdict_p2b.*'
    script:
    """
    python pfam_redesign_proto.py verdict $runs --output verdict_p2b
    """
}

def fastq(url) {
    return params.fastq_dir ? file("${params.fastq_dir}/${url.tokenize('/').last()}", checkIfExists: true) : file(url)
}

workflow {
    def need = ['prep', 'index', 'hmm', 'pairs_py'].findAll { !params[it] }
    if (need) error "set params.${need.join(', params.')} (site.config)"
    def prep = file(params.prep, type: 'dir', checkIfExists: true)
    def index = file(params.index, checkIfExists: true)
    def hmm = file(params.hmm, checkIfExists: true)
    def pairs_py = file(params.pairs_py, checkIfExists: true)
    def keep = params.only ? params.only.toString().tokenize(',') : null
    def rows = channel.fromPath(params.runs, checkIfExists: true).splitCsv(header: true)
        .filter { keep == null || it.run in keep }
    // P2b's rule judges no standard additions, so it runs none: a third of P2's search
    def doses = params.p2b ? [] : params.doses.toString().tokenize(',')
    // The spec's name says what it is: `both`, `stops` and `overlap` undosed, `doseX` the standard additions.
    def fits = [['0', 'both', 'both'], ['0', 'stops', 'stops'], ['0', 'overlap', 'overlap']] +
        doses.collect { [it, "dose$it".toString(), 'both'] }

    def fastqs = params.fire && !params.fastq_dir
        ? FIRE(rows.map { r -> [r.run, r.r1, r.r2] })
        : rows.map { r -> [r.run, fastq(r.r1), fastq(r.r2)] }
    def reads = READS(rows.map { r -> [r.run, r.every_n] }.join(fastqs).combine(channel.fromList(['0'] + doses)))
    // Gate on the undosed reads: a dose adds substitutions, which only ever makes a stopless read less stopless.
    // The threshold is the plan's, agreed before P2b's data; the run stops rather than quietly judging fewer
    // libraries, because the rule counts libraries and dropping one silently would move its bar.
    def passed = SCREEN(reads.filter { it[1] == '0' }).map { run, _dose, js ->
        def got = new groovy.json.JsonSlurper().parse(js) as Map
        def part = got.stopless as double
        if (part > (params.max_stopless as double)) {
            throw new IllegalStateException(
                "$run: ${(part * 100).round(1)} % of its reads carry no stop codon in any of their six frames " +
                "(gc ${(got.gc as double).round(3)}, ratio ${got.ratio}), over --max_stopless ${params.max_stopless}. " +
                "That is instrument artefact, not sequence: such reads still yield a full-length ORF in every frame, " +
                "so they add exposure the stop anchor can never place a stop in, and bias the rate down. Leave the " +
                "library out of the runs CSV and record it in docs/pfam_mode_plan.md section 7, as ERR16012166 was. " +
                "Do not lower this threshold after seeing a result.")
        }
        [run, part]
    }
    // combine, not join: it matches on the key without consuming, so every dose of a passing library goes through
    def orfs = ORFS(reads.combine(passed, by: 0).map { run, dose, r1, r2, _part -> [run, dose, r1, r2] })
    // Shards run on their own nodes, so a library's wall time is its shard's, not the whole library's. ORFs per shard,
    // not a shard count: that holds each task's cost steady across libraries. Unset searches each library in one task.
    // The head job does the splitting, so it reads each orfs.faa once; it keeps one sequence per line, which pairs.py needs.
    def shards = params.shard_orfs ? orfs.splitFasta(elem: 2, by: params.shard_orfs as int, file: true) : orfs
    // Each library's shard count, known once ORFS has run: with it as a groupKey, a library's hits merge as soon as its own
    // shards are in. A plain groupTuple would hold every library's fits and scoring behind the slowest library's search.
    def counts = shards.groupTuple(by: [0, 1]).map { run, dose, fs -> [run, dose, fs.size()] }
    def hits = SEARCH(shards, prep, index, hmm, pairs_py).combine(counts, by: [0, 1])
        .map { run, dose, part, n -> [groupKey([run, dose], n), part] }
        .groupTuple()
        .map { key, parts -> [key[0], key[1], parts] }
    def pairs = MERGE(hits)
    def ready = reads.join(pairs, by: [0, 1])
    def specs = FIT(ready.combine(channel.fromList(fits)).filter { it[1] == it[5] }
        .map { run, dose, r1, r2, p, _d, name, anchors -> [run, dose, r1, r2, p, name, anchors] }, prep).spec

    def genomes = rows.map { r ->
        if (!params.genomes[r.genomes]) error "${r.run}: no params.genomes.${r.genomes} (site.config)"
        [r.run, file(params.genomes[r.genomes], checkIfExists: true)]
    }
    def undosed = ready.filter { it[1] == '0' }
    def sam = ALIGN(reads.filter { it[1] == '0' }.combine(genomes, by: 0))
    SCORE(undosed.map { run, _d, r1, r2, p -> [run, r1, r2, p] }
        .join(sam).join(genomes).join(specs.groupTuple(size: fits.size(), remainder: true)), prep)
    def with_truth = undosed.combine(sam.join(genomes), by: 0)
        .map { run, dose, r1, r2, p, s, g -> [run, dose, r1, r2, p, [s, g]] }
    def without = ready.filter { it[1] != '0' }.map { it + [[]] }
    LOCUS(with_truth.mix(without), prep)
    VERDICT(SCORE.out.collect(), LOCUS.out.collect())

    if (params.p2b) {
        // each step is staged only what it imports, so editing one prototype does not invalidate the others' cache:
        // CELLS builds the big table and must survive a change to the redesign, which is the one being iterated on.
        def docs = "${projectDir}/../../docs"
        def for_cells = ['pfam_contrast_proto.py']
            .collect { name -> file("${docs}/${name}", checkIfExists: true) }
        def scripts = ['pfam_redesign_proto.py', 'pfam_contrast_proto.py', 'pfam_p2_cells.py']
            .collect { name -> file("${docs}/${name}", checkIfExists: true) }
        // --tables reuses tables a previous run already built, which is the whole cost of P2b's tail. The staging
        // split above protects them from here on, but it cannot protect the ones built before it existed.
        def tables = params.tables
            ? Channel.fromPath("${params.tables}/*.cells.npz", checkIfExists: true).map { f -> [f.simpleName, f] }
            : CELLS(undosed.map { run, _d, r1, r2, p -> [run, r1, r2, p] }, prep, for_cells)
        def scores = SCORE.out.map { f -> [f.name - '.json', f] }
        def loci = LOCUS.out.filter { f -> f.name.endsWith('.0.json') }.map { f -> [f.name - '.0.json', f] }
        VERDICT_P2B(REDESIGN(scores.join(tables).join(loci), scripts).collect(), scripts)
    }
}
