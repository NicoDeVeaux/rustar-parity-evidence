// Held-out parity grading of ruSTAR against STAR 2.7.11b: data and options outside ruSTAR's own parity suite.
// See README.md. Every arm writes exit.txt; grade_star.py grades every file in each output directory.

params.outdir = null
params.rustar_repo = 'https://github.com/scverse/rustar-aligner.git'
params.rustar_commit = '3158cd3ad9c87eeb0d850add5aa5335d0a3db829'
params.star_url = 'https://github.com/alexdobin/STAR/releases/download/2.7.11b/STAR_2.7.11b.zip'
params.genome_url = 'https://ftp.ensembl.org/pub/release-110/fasta/caenorhabditis_elegans/dna/Caenorhabditis_elegans.WBcel235.dna.toplevel.fa.gz'
params.gtf_url = 'https://ftp.ensembl.org/pub/release-110/gtf/caenorhabditis_elegans/Caenorhabditis_elegans.WBcel235.110.gtf.gz'
params.reads_base = 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR715/007/SRR7155097/SRR7155097'
params.pairs = 500000
params.threads = 8
// Reuse r1.fq.gz/r2.fq.gz from an earlier FETCH_READS instead of downloading; same count and pairing checks apply.
params.reads_dir = null
// Comma-separated case names to run (default: all). Keep pe_default: the controls and selftest use it.
params.cases = null

process FETCH_REFERENCE {
    container 'community.wave.seqera.io/library/samtools_seqtk_python_curl_pruned:f57dee8e26fdbd57'
    publishDir "${params.outdir}/inputs", mode: 'copy', pattern: '*.txt'
    output:
    tuple path('genome.fa'), path('genes.gtf'), emit: ref
    path 'reference_sha256.txt'
    script:
    """
    curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 ${params.genome_url} | gunzip > genome.fa
    curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 ${params.gtf_url} | gunzip > genes.gtf
    test \$(grep -c '^>' genome.fa) -ge 6
    sha256sum genome.fa genes.gtf > reference_sha256.txt
    """
}

process FETCH_READS {
    container 'community.wave.seqera.io/library/samtools_seqtk_python_curl_pruned:f57dee8e26fdbd57'
    publishDir "${params.outdir}/inputs", mode: 'copy', pattern: '*.txt'
    input:
    path src, stageAs: 'src/*'
    output:
    tuple path('r1.fq.gz'), path('r2.fq.gz'), emit: reads
    path 'reads_sha256.txt'
    script:
    def n = params.pairs * 4
    """
    for m in 1 2; do
      if [ -e src/r\$m.fq.gz ]; then
        cp src/r\$m.fq.gz r\$m.fq.gz
      else
        { curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 ${params.reads_base}_\$m.fastq.gz | gunzip | head -n ${n} || true; } | gzip > r\$m.fq.gz
      fi
      test \$(gunzip -c r\$m.fq.gz | wc -l) -eq ${n}
    done
    # mates must stay paired: same read names, line for line
    paste <(gunzip -c r1.fq.gz | awk 'NR%4==1{print \$1}') <(gunzip -c r2.fq.gz | awk 'NR%4==1{print \$1}') \\
      | awk '{sub(/\\/[12]\$/,"",\$1); sub(/\\/[12]\$/,"",\$2); if (\$1!=\$2) {print "unpaired: " \$0; exit 1}}'
    sha256sum r1.fq.gz r2.fq.gz > reads_sha256.txt
    """
}

process BUILD_RUSTAR {
    container 'docker.io/library/rust:1.91-bookworm'
    cpus 8
    memory '16 GB'
    publishDir "${params.outdir}/tools", mode: 'copy'
    output:
    path 'rustar-aligner', emit: bin
    path 'rustar-version.txt'
    script:
    """
    git clone -q ${params.rustar_repo} src
    git -C src checkout -q ${params.rustar_commit}
    (cd src && cargo build --release --locked -j ${task.cpus})
    cp src/target/release/rustar-aligner .
    { rustc --version; cargo --version; ./rustar-aligner --version; sha256sum rustar-aligner; } > rustar-version.txt
    """
}

process GET_STAR {
    container 'community.wave.seqera.io/library/samtools_seqtk_python_curl_pruned:f57dee8e26fdbd57'
    publishDir "${params.outdir}/tools", mode: 'copy'
    output:
    path 'STAR', emit: bin
    path 'star-version.txt'
    script:
    """
    curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 -o star.zip ${params.star_url}
    unzip -q star.zip
    cp STAR_2.7.11b/Linux_x86_64_static/STAR STAR
    chmod +x STAR
    { ./STAR --version; sha256sum star.zip STAR; } > star-version.txt
    """
}

process INDEX {
    tag "${tool}_${kind}"
    container 'docker.io/library/rust:1.91-bookworm'
    cpus 8
    memory '16 GB'
    publishDir "${params.outdir}/index", mode: 'copy'
    input:
    tuple val(tool), val(kind), path(bin), path(genome), path(gtf)
    output:
    tuple val(tool), val(kind), path("${tool}_${kind}"), emit: idx
    script:
    def annot = kind == 'gtf' ? "--sjdbGTFfile ${gtf} --sjdbOverhang 100" : ''
    """
    mkdir ${tool}_${kind}
    ./${bin} --runMode genomeGenerate --runThreadN ${task.cpus} --genomeDir ${tool}_${kind} \\
      --genomeFastaFiles ${genome} ${annot} --genomeSAindexNbases 12 --outFileNamePrefix ${tool}_${kind}/
    """
}

process ALIGN {
    tag "${name}_${arm}"
    container 'docker.io/library/rust:1.91-bookworm'
    cpus { threads }
    memory '12 GB'
    publishDir "${params.outdir}/runs", mode: 'copy'
    input:
    tuple val(name), val(kind), val(se), val(extra), val(arm), val(tool), val(threads), path(bin), path(index), path(r1), path(r2), path(gtf)
    output:
    tuple val(name), val(arm), path("${name}__${arm}"), emit: out
    script:
    def reads = se ? "${r1}" : "${r1} ${r2}"
    def opts = (extra instanceof Map ? extra[tool] : extra).replace('--sjdbGTFfile GTF', "--sjdbGTFfile ${gtf}")
    """
    o=${name}__${arm}
    mkdir \$o
    cmd="./${bin} --runThreadN ${threads} --genomeDir ${index} --readFilesIn ${reads} --readFilesCommand zcat --outFileNamePrefix \$o/ ${opts}"
    echo "\$cmd" > \$o/cmd.txt
    set +e
    \$cmd > \$o/stdout.txt 2> \$o/stderr.txt
    echo \$? > \$o/exit.txt
    set -e
    rm -rf \$o/_STARtmp
    """
}

process GRADE_ALIGN {
    tag "${label}"
    container 'community.wave.seqera.io/library/samtools_seqtk_python_curl_pruned:f57dee8e26fdbd57'
    cpus 2
    memory '24 GB'
    publishDir "${params.outdir}/grades", mode: 'copy'
    input:
    tuple val(label), path(gold, stageAs: 'gold/*'), path(cand, stageAs: 'cand/*')
    path grader
    output:
    path "${label}.json", emit: json
    path "${label}.diff.tsv", optional: true, emit: diff
    script:
    """
    python3 ${grader} align ${gold} ${cand} ${label} ${label}.json
    """
}

process GRADE_INDEX {
    tag "${label}"
    container 'community.wave.seqera.io/library/samtools_seqtk_python_curl_pruned:f57dee8e26fdbd57'
    memory '8 GB'
    publishDir "${params.outdir}/grades", mode: 'copy'
    input:
    tuple val(label), path(gold, stageAs: 'gold/*'), path(cand, stageAs: 'cand/*')
    path grader
    output:
    path "${label}.json"
    script:
    """
    python3 ${grader} index ${gold} ${cand} ${label} ${label}.json
    """
}

process SELFTEST {
    container 'community.wave.seqera.io/library/samtools_seqtk_python_curl_pruned:f57dee8e26fdbd57'
    memory '24 GB'
    publishDir "${params.outdir}/grades", mode: 'copy'
    input:
    path gold, stageAs: 'gold/*'
    path grader
    output:
    path 'selftest.json'
    script:
    """
    python3 ${grader} selftest ${gold} selftest.json
    """
}

// Everything a reader needs to check the verdicts, without the multi-GB alignments: grades, every differing record,
// input and tool checksums, and each run's command, exit status, log and small tables.
process EVIDENCE {
    container 'community.wave.seqera.io/library/samtools_seqtk_python_curl_pruned:f57dee8e26fdbd57'
    memory '4 GB'
    publishDir "${params.outdir}", mode: 'copy'
    input:
    path grades, stageAs: 'evidence/grades/*'
    path summary, stageAs: 'evidence/*'
    path meta, stageAs: 'evidence/inputs/*'
    path runs, stageAs: 'runs/*'
    output:
    path 'evidence.tar.gz'
    script:
    """
    for d in runs/*/; do
      n=\$(basename \$d); mkdir -p evidence/runs/\$n
      for f in cmd.txt exit.txt stderr.txt Log.final.out SJ.out.tab ReadsPerGene.out.tab Chimeric.out.junction; do
        [ -e \$d/\$f ] && cp -L \$d/\$f evidence/runs/\$n/ || true
      done
    done
    tar -chzf evidence.tar.gz evidence
    """
}

process SUMMARY {
    container 'community.wave.seqera.io/library/samtools_seqtk_python_curl_pruned:f57dee8e26fdbd57'
    publishDir "${params.outdir}", mode: 'copy'
    input:
    path grades
    output:
    path 'summary.tsv'
    script:
    """
    python3 - <<'EOF'
import json, glob
rows = []
for p in sorted(glob.glob('*.json')):
    r = json.load(open(p))
    bad = [f['file'] + ':' + f['status'] for f in r.get('files', []) if f['status'] in ('FAIL', 'UNKNOWN')]
    rows.append('\\t'.join([r['label'], r['verdict'], ','.join(bad) or '-']))
open('summary.tsv', 'w').write('label\\tverdict\\tnot_passing\\n' + '\\n'.join(rows) + '\\n')
EOF
    """
}

workflow {
    if (!params.outdir) { error 'Set --outdir' }
    // name, index (gtf | nogtf), single-end?, extra options: one string for both tools, or [star: ..., rustar: ...]
    // where the tools spell the same setting differently.
    def CASES = [
        ['pe_default',   'gtf',   false, ''],
        ['se_default',   'gtf',   true,  ''],
        ['pe_endtoend',  'gtf',   false, '--alignEndsType EndToEnd'],
        ['pe_ext5p',     'gtf',   false, '--alignEndsType Extend5pOfRead1'],
        ['pe_multi',     'gtf',   false, '--outSAMprimaryFlag AllBestScore --outSAMmultNmax 3 --outFilterMultimapNmax 50 --outSAMattributes NH HI AS nM NM MD jM jI XS MC'],
        ['pe_unmapped',  'gtf',   false, '--outReadsUnmapped Fastx --outSAMunmapped Within KeepPairs'],
        ['pe_sortwig',   'gtf',   false, '--outSAMtype BAM SortedByCoordinate --outWigType bedGraph --quantMode GeneCounts'],
        ['pe_overlap',   'gtf',   false, '--peOverlapNbasesMin 10'],
        ['pe_clip',      'gtf',   false, '--clip3pNbases 2 2 --clip5pNbases 3 3'],
        // ruSTAR takes one adapter for both mates; STAR wants one per mate.
        ['pe_clip_adapter', 'gtf', false, [star:   '--clip3pAdapterSeq AGATCGGAAGAGC AGATCGGAAGAGC --clip3pAdapterMMp 0.1 0.1',
                                           rustar: '--clip3pAdapterSeq AGATCGGAAGAGC --clip3pAdapterMMp 0.1']],
        ['pe_sjdbfly',   'nogtf', false, '--sjdbGTFfile GTF --sjdbOverhang 100'],
        ['pe_filters',   'gtf',   false, '--outFilterMismatchNoverLmax 0.04 --outFilterScoreMinOverLread 0.5 --outFilterMatchNminOverLread 0.5 --alignIntronMax 10000 --alignMatesGapMax 10000 --outSJfilterOverhangMin 30 12 12 12 --outFilterIntronMotifs RemoveNoncanonical --outSAMstrandField intronMotif'],
        ['pe_2pass',     'gtf',   false, '--twopassMode Basic --quantMode TranscriptomeSAM GeneCounts --outSAMtype BAM Unsorted'],
        ['pe_rg',        'gtf',   false, '--outSAMattrRGline ID:rg1 SM:s1 LB:l1 --outSAMattributes All --outSAMtype BAM Unsorted'],
        ['pe_chim',      'gtf',   false, '--chimSegmentMin 12 --chimOutType Junctions --chimMultimapNmax 10'],
    ]
    // Controls: STAR with one option changed, graded against pe_default. Each must FAIL.
    def CONTROLS = [
        ['ctl_mismatch2',  'gtf', false, '--outFilterMismatchNmax 2'],
        ['ctl_intron1000', 'gtf', false, '--alignIntronMax 1000 --alignMatesGapMax 1000'],
    ]
    // arm name, tool, threads
    def ARMS = [['star_a', 'star', params.threads], ['star_b', 'star', params.threads], ['star_t1', 'star', 1],
                ['rustar', 'rustar', params.threads], ['rustar_t1', 'rustar', 1]]
    FETCH_REFERENCE()
    FETCH_READS(params.reads_dir ? channel.value(files("${params.reads_dir}/r{1,2}.fq.gz")) : channel.value([]))
    BUILD_RUSTAR()
    GET_STAR()

    def tools = BUILD_RUSTAR.out.bin.map { b -> ['rustar', b] }.mix(GET_STAR.out.bin.map { b -> ['star', b] })
    def index_jobs = tools
        .combine(Channel.of('gtf', 'nogtf'))
        .combine(FETCH_REFERENCE.out.ref)
        .map { tool, b, kind, fa, gtf -> [tool, kind, b, fa, gtf] }
    INDEX(index_jobs)

    // Index parity: ruSTAR's index against STAR's, byte for byte.
    def idx_by_kind = INDEX.out.idx.map { tool, kind, d -> [kind, tool, d] }.groupTuple()
        .map { kind, ts, ds -> ["index_${kind}", ds[ts.indexOf('star')], ds[ts.indexOf('rustar')]] }
    def grader = file("${projectDir}/bin/grade_star.py")
    GRADE_INDEX(idx_by_kind, grader)

    // Every arm aligns against STAR's index, so alignment is graded apart from index building.
    def star_idx = INDEX.out.idx.filter { tool, kind, d -> tool == 'star' }.map { tool, kind, d -> [kind, d] }
    def bins = tools.toList().map { l -> l.collectEntries { t, b -> [(t): b] } }
    def wanted = params.cases ? params.cases.tokenize(',') : null
    def jobs = Channel.fromList(CASES.findAll { c -> !wanted || c[0] in wanted } + CONTROLS)
        .flatMap { c -> (c[0].startsWith('ctl_') ? [ARMS[0]] : ARMS).collect { a -> c + a } }
        .combine(star_idx)
        .filter { row -> row[1] == row[7] }
        .combine(bins)
        .combine(FETCH_READS.out.reads)
        .combine(FETCH_REFERENCE.out.ref)
        .map { row -> [row[0], row[1], row[2], row[3], row[4], row[5], row[6], row[9][row[5]], row[8], row[10], row[11], row[13]] }
    ALIGN(jobs)

    def outs = ALIGN.out.out.map { name, arm, d -> [name, arm, d] }
    def by_case = outs.groupTuple().map { name, arms, dirs -> [name, [arms, dirs].transpose().collectEntries()] }
    def pairs = by_case.flatMap { name, m ->
        if (name.startsWith('ctl_')) { return [] }
        [["${name}__rustar_vs_star_a", m.star_a, m.rustar],
         ["${name}__rustar_vs_star_t1", m.star_t1, m.rustar],
         ["${name}__rustar_t1_vs_star_t1", m.star_t1, m.rustar_t1],
         ["${name}__rustar_vs_rustar_t1", m.rustar_t1, m.rustar],
         ["${name}__calib_star_b_vs_star_a", m.star_a, m.star_b],
         ["${name}__calib_star_t1_vs_star_a", m.star_a, m.star_t1]]
    }
    def default_a = outs.filter { n, a, d -> n == 'pe_default' && a == 'star_a' }.map { n, a, d -> d }
    def controls = outs.filter { n, a, d -> n.startsWith('ctl_') }
        .combine(default_a)
        .map { n, a, d, gold -> ["${n}__vs_pe_default_star_a", gold, d] }
    GRADE_ALIGN(pairs.mix(controls), grader)
    SELFTEST(default_a, grader)
    SUMMARY(GRADE_ALIGN.out.json.mix(GRADE_INDEX.out, SELFTEST.out).collect())
    EVIDENCE(GRADE_ALIGN.out.json.mix(GRADE_ALIGN.out.diff, GRADE_INDEX.out, SELFTEST.out).collect(),
             SUMMARY.out,
             FETCH_REFERENCE.out[1].mix(FETCH_READS.out[1], BUILD_RUSTAR.out[1], GET_STAR.out[1]).collect(),
             ALIGN.out.out.map { n, a, d -> d }.collect())
}
