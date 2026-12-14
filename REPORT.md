# ruSTAR held-out parity: report

ruSTAR at commit `3158cd` reproduces STAR 2.7.11b very closely on held-out *C. elegans* data, but not record for record. Both genome indexes are byte-identical. Single-end output is identical. In 13 of 14 paired-end cases, 99.996–99.999% of alignment records are identical. ruSTAR gives the same output at 8 and 1 threads.

The differences come from five causes, each narrow and reproducible:

1. Annotated introns longer than `--alignIntronMax`: STAR keeps them, ruSTAR soft-clips.
2. Which of two equal-score alignments is primary when an insertion can sit at two places in a homopolymer. The same 5 read pairs differ in every paired-end case.
3. The proper-pair flag on overlapping mates that protrude past each other, with `--peOverlapNbasesMin` set (6,049 reads, 98.79% of records identical).
4. Option parsing: ruSTAR takes one value for `--clip3pAdapterSeq` and `--clip3pAdapterMMp` where STAR wants one per mate, and accepts a one-value `--clip5pNbases` that STAR rejects.
5. With adapter clipping, 2 pairs that STAR aligns as mate 1 only are left unmapped by ruSTAR.

How the run is set up is in [pipeline/README.md](pipeline/README.md); the pipeline and grader are in [pipeline/](pipeline/). Figures below are from run 3, except the two clipping cases, which come from run 4 (run with only those cases and `pe_default`); runs 1, 2 and 4 gave the same results as run 3 for every case whose options did not change. All raw evidence (grades, differing records, logs, input hashes) is in this repository under `run3/` and `run4/`.

## Inputs

| | Pin |
|---|---|
| ruSTAR | `scverse/rustar-aligner` `3158cd3ad9c87eeb0d850add5aa5335d0a3db829`, `cargo build --release --locked`, `rust:1.91-bookworm` |
| STAR | 2.7.11b release binary, `Linux_x86_64_static` |
| Genome | WBcel235, Ensembl 110 toplevel FASTA and GTF |
| Reads | SRR7155097 (HiSeq 4000, 2×150), first 500,000 pairs |
| Index | `--genomeSAindexNbases 12 --sjdbOverhang 100`, with and without GTF |

Hashes of every input and binary: [inputs/](run3/inputs/).

## Results by case

Similarity is the share of STAR's alignment records that ruSTAR reproduces exactly (every SAM field and tag) in the case's main alignment file. Per-file detail is in [Appendix A](#appendix-a-per-file-detail).

| Case | Options beyond defaults | Alignment similarity to STAR | Other files that differ | Cause | Obvious fix? |
|---|---|---|---|---|---|
| `se_default` | single-end | 100%, no records differ | none | n/a | n/a |
| `pe_default` | none | 99.9990%, 10 of 1,001,242 records differ | none | [2](#2-primary-choice-among-equal-score-alignments) | Probably: match STAR's tie order |
| `pe_endtoend` | `--alignEndsType EndToEnd` | 99.9990%, 10 of 988,796 records differ | `Log.final.out`: unmapped-reason split | [2](#2-primary-choice-among-equal-score-alignments), [5](#5-unmapped-reason-counts-in-endtoend-mode) | Probably, for each |
| `pe_ext5p` | `--alignEndsType Extend5pOfRead1` | 99.9990%, 10 of 1,001,232 records differ | none | [2](#2-primary-choice-among-equal-score-alignments) | Probably |
| `pe_unmapped` | `--outReadsUnmapped Fastx --outSAMunmapped Within KeepPairs` | 99.9990%, 10 of 1,008,948 records differ | none (unmapped FASTQs identical) | [2](#2-primary-choice-among-equal-score-alignments) | Probably |
| `pe_sortwig` | sorted BAM, bedGraph, `GeneCounts` | 99.9990%, 10 of 1,001,242 records differ | the two `Signal.UniqueMultiple` bedGraphs, by a few lines | [2](#2-primary-choice-among-equal-score-alignments) | Probably |
| `pe_sjdbfly` | GTF given at mapping time | 99.9990%, 10 of 1,001,242 records differ | none | [2](#2-primary-choice-among-equal-score-alignments) | Probably |
| `pe_chim` | chimeric detection | 99.9990%, 10 of 1,001,242 records differ | none (`Chimeric.out.junction` identical) | [2](#2-primary-choice-among-equal-score-alignments) | Probably |
| `pe_2pass` | `--twopassMode Basic`, `TranscriptomeSAM`, BAM | 99.9990%, 10 of 1,001,310 records differ | none beyond STAR's own variation (see [calibration](#calibration)) | [2](#2-primary-choice-among-equal-score-alignments) | Probably |
| `pe_multi` | `AllBestScore`, `outSAMmultNmax 3`, extra tags | 99.9980%, 20 of 1,000,954 records differ | none | [2](#2-primary-choice-among-equal-score-alignments) | Probably |
| `pe_rg` | read group, `--outSAMattributes All`, BAM | 99.9980%, 20 of 1,001,242 records differ | none | [2](#2-primary-choice-among-equal-score-alignments) | Probably |
| `pe_filters` | stricter filters, `--alignIntronMax 10000` | 99.9960%, 40 of 1,002,639 records differ | `Log.final.out`, `SJ.out.tab` | [1](#1-annotated-introns-beyond---alignintronmax) | Yes: exempt annotated junctions from the limit, as STAR does |
| `pe_overlap` | `--peOverlapNbasesMin 10` | 98.79%, 12,234 of 1,008,566 records differ | `Log.final.out`: indel length averages | [3](#3-proper-pair-flag-on-protruding-overlapping-mates) | Likely: one flag rule |
| `pe_clip` | `--clip3pNbases 2 2 --clip5pNbases 3 3` | 99.9990%, 10 of 985,498 records differ | none | [2](#2-primary-choice-among-equal-score-alignments) (3 of the 5 pairs), plus one multimapper whose mates are paired across loci differently | Probably |
| `pe_clip_adapter` | `--clip3pAdapterSeq AGATCGGAAGAGC`, `--clip3pAdapterMMp 0.1`, spelled per tool ([4](#4-option-parsing)) | 99.9988%, 12 of 1,007,954 records differ | `Log.final.out`, `SJ.out.tab` (one count) | [2](#2-primary-choice-among-equal-score-alignments), [6](#6-single-mate-alignments-after-adapter-clipping) | Not obvious yet |

## Calibration

| Check | Result |
|---|---|
| Index, with and without GTF | byte-identical |
| STAR 8 threads vs STAR 8 threads | identical in every case in runs 1 and 3; in run 2 only `pe_2pass` `Aligned.toTranscriptome.out.bam` differed |
| STAR 1 thread vs 8 threads | identical except `pe_2pass` `Aligned.toTranscriptome.out.bam`: 70.2% identical, 525,096 of 1,760,170 records (131,274 of 451,798 reads) differ, all only in primary flag and `HI` |
| ruSTAR 8 threads vs 1 thread | identical in all cases |
| Three full runs | same verdicts for every case whose options did not change |
| Control: `--outFilterMismatchNmax 2` | detected as different (SAM, `Log.final.out`, `SJ.out.tab`) |
| Control: `--alignIntronMax 1000 --alignMatesGapMax 1000` | detected as different (SAM, `Log.final.out`, `SJ.out.tab`) |
| `grade_star.py selftest` (6 planted faults, 2 harmless changes) | all caught; harmless changes accepted |

STAR's transcriptome BAM is not reproducible even against itself: which transcript alignment is primary depends on thread scheduling (ruSTAR's DIVERGENCE.md §1.1 describes this). ruSTAR's transcriptome BAM is identical to STAR's 1-thread output and differs from STAR's 8-thread output exactly as STAR's own 1-thread output does.

## Findings

### 1. Annotated introns beyond `--alignIntronMax`

Case `pe_filters` sets `--alignIntronMax 10000 --alignMatesGapMax 10000`. The GTF annotates a 13,622 bp intron at I:1770070–1783691. STAR still aligns across it; ruSTAR soft-clips instead.

| Read | STAR | ruSTAR |
|---|---|---|
| SRR7155097.230969 mate 2 | `147M13622N3M`, AS 299 | `148M2S`, AS 296 |
| SRR7155097.232176 mate 2 | `5M13622N125M1074N20M`, AS 302 | `6M144S`, AS 155 |

17 read pairs are affected (40 of 1,002,639 records). `SJ.out.tab` lacks the junction and two neighbouring junctions change unique counts by 1–2. `Log.final.out` reports 492,691 uniquely mapped reads instead of 492,688 and 543,259 splices instead of 543,271.

In STAR, `alignIntronMax` limits gaps found during stitching; annotated (sjdb) junctions are inserted into the genome and are not subject to it. ruSTAR appears to apply the limit to annotated junctions too. Reproduce with the `pe_filters` options on WBcel235 and reads spanning I:1770070–1783691. Records: [pe_filters diff](run3/grades/pe_filters__rustar_vs_star_a.diff.tsv).

### 2. Primary choice among equal-score alignments

The same 5 read pairs (SRR7155097.281760, .281761, .358680, .358681, .358682) differ in every paired-end case except `pe_clip`, where clipping leaves only the last three tied. Each has two alignments at the same locus with the same MAPQ and score, differing only in where a 1 bp insertion sits in a homopolymer, for example `2S122M1I25M` and `2S123M1I24M` at I:1953349. STAR makes the first primary (`HI:i:1`); ruSTAR makes the second primary. The other three pairs are at I:2392705 (`4M500N123M1I22M` vs `4M500N124M1I21M`). Positions, scores and gene counts are unaffected. Records: [pe_default diff](run3/grades/pe_default__rustar_vs_star_a.diff.tsv).

### 3. Proper-pair flag on protruding overlapping mates

With `--peOverlapNbasesMin 10`, 6,049 reads differ. In 493 of the first 500 recorded, the only difference is SAM flag bit 0x2 (properly paired): STAR writes `161`/`81`, ruSTAR `163`/`83`. They are pairs whose mates overlap and protrude past each other, for example SRR7155097.100080 with mate 1 reverse at I:535972 and mate 2 forward at I:535973. Positions, CIGARs and MAPQ are the same, and so are `Log.final.out`'s mapped-read and splice counts; only the indel length averages differ (deletion 1.07 vs 1.30, insertion 1.06 vs 1.04). The remaining 7 of the 500 are multimappers whose primary locus differs. Records: [pe_overlap diff](run3/grades/pe_overlap__rustar_vs_star_a.diff.tsv).

### 4. Option parsing

ruSTAR takes a single value for `--clip3pAdapterSeq`, `--clip3pAdapterMMp` and `--clip3pAfterAdapterNbases`, applied to both mates. Given STAR's per-mate form `--clip3pAdapterSeq AGATCGGAAGAGC AGATCGGAAGAGC` it fails with `error: unexpected argument 'AGATCGGAAGAGC' found` and exits with code 2 before aligning ([stderr, run 3](run3/runs/pe_clip__rustar/stderr.txt)). STAR 2.7.11b requires the per-mate form for paired-end input: it rejects a single-value `--clip5pNbases 3` ("has to contain 2 values to match the number of mates", exit 102), which ruSTAR accepts. `--clip5pNbases` and `--clip3pNbases` take one or two values in ruSTAR, so per-mate N-base clipping is written the same way for both tools. Both tools reject the `ch` attribute without BAM output, with the same message. A pipeline that passes STAR's per-mate adapter options to ruSTAR unchanged will fail at startup.

Run 4 compares clipping with each tool given its own spelling of the same setting (`pe_clip_adapter`).

### 5. Unmapped-reason counts in EndToEnd mode

In `pe_endtoend`, both tools leave the same number of reads unmapped (10,031), but classify them differently: STAR reports 535 "too many mismatches" and 9,496 "too short", ruSTAR 98 and 9,933. The SAM differs only in the 5 pairs of finding 2.

### 6. Single-mate alignments after adapter clipping

In `pe_clip_adapter`, 7 reads differ: the 5 pairs of finding 2, and SRR7155097.376023 and .376024. For those two, STAR writes mate 1 alone (flag 89, `58M552N90M2S` at I:2608251, mate unmapped); ruSTAR leaves the pair unmapped. `Log.final.out` matches that: 2 fewer uniquely mapped reads and 2 more "unmapped: other" in ruSTAR, and 2 fewer splices, and the I:2608309–2608860 junction in `SJ.out.tab` has a maximum overhang of 149 instead of 151. Why the pair is dropped is not yet traced; the second mate is likely clipped short by the adapter. Records: [pe_clip_adapter diff](run4/grades/pe_clip_adapter__rustar_vs_star_a.diff.tsv).

## Not covered

- STARsolo, which ruSTAR lists as a known residual.
- Human or mouse genomes, long reads, and runs with more than 500,000 pairs.
- Speed and memory. Platform task times are recorded, but tasks shared spot instances, so they are not a benchmark.
- `jM`/`jI` are compared as part of the full SAM line, not as typed arrays.

## Reproduce

```sh
nextflow run pipeline/main.nf --outdir <dir>
```

The run writes `evidence.tar.gz`, the bundle published in this repository. Run summaries are in [run1/](run1/), [run2/](run2/), [run3/](run3/) and [run4/](run4/).

## Appendix A: per-file detail

Records are SAM lines; a read pair contributes one record per mate per alignment. "Differ" counts STAR's records that ruSTAR does not reproduce exactly. Every row links to its grade file; differing records are in the `.diff.tsv` beside it (up to 500 reads per file).

| Case | File | STAR | ruSTAR | Differ | Reads affected | Similarity |
|---|---|---|---|---|---|---|
| [`pe_default`](run3/grades/pe_default__rustar_vs_star_a.json) | `Aligned.out.sam` | 1,001,242 | 1,001,242 | 10 | 5 | 99.9990% |
| [`pe_endtoend`](run3/grades/pe_endtoend__rustar_vs_star_a.json) | `Aligned.out.sam` | 988,796 | 988,796 | 10 | 5 | 99.9990% |
| | `Log.final.out` | 33 lines | 33 lines | 4 lines | n/a | 29 of 33 lines match |
| [`pe_ext5p`](run3/grades/pe_ext5p__rustar_vs_star_a.json) | `Aligned.out.sam` | 1,001,232 | 1,001,232 | 10 | 5 | 99.9990% |
| [`pe_unmapped`](run3/grades/pe_unmapped__rustar_vs_star_a.json) | `Aligned.out.sam` | 1,008,948 | 1,008,948 | 10 | 5 | 99.9990% |
| [`pe_sortwig`](run3/grades/pe_sortwig__rustar_vs_star_a.json) | `Aligned.sortedByCoord.out.bam` | 1,001,242 | 1,001,242 | 10 | 5 | 99.9990% |
| | `Signal.UniqueMultiple.str1.out.bg` | 133,869 lines | 133,864 lines | 10 lines | same 5 | 99.9925% |
| | `Signal.UniqueMultiple.str2.out.bg` | 149,332 lines | 149,329 lines | 6 lines | same 5 | 99.9960% |
| [`pe_sjdbfly`](run3/grades/pe_sjdbfly__rustar_vs_star_a.json) | `Aligned.out.sam` | 1,001,242 | 1,001,242 | 10 | 5 | 99.9990% |
| [`pe_chim`](run3/grades/pe_chim__rustar_vs_star_a.json) | `Aligned.out.sam` | 1,001,242 | 1,001,242 | 10 | 5 | 99.9990% |
| [`pe_2pass`](run3/grades/pe_2pass__rustar_vs_star_a.json) | `Aligned.out.bam` | 1,001,310 | 1,001,310 | 10 | 5 | 99.9990% |
| | `Aligned.toTranscriptome.out.bam` | 1,760,170 | 1,760,170 | 525,096 | 131,274 | 70.2%, same as STAR 1 thread vs 8; identical to STAR 1 thread |
| [`pe_multi`](run3/grades/pe_multi__rustar_vs_star_a.json) | `Aligned.out.sam` | 1,000,954 | 1,000,954 | 20 | 5 | 99.9980% |
| [`pe_rg`](run3/grades/pe_rg__rustar_vs_star_a.json) | `Aligned.out.bam` | 1,001,242 | 1,001,242 | 20 | 5 | 99.9980% |
| [`pe_filters`](run3/grades/pe_filters__rustar_vs_star_a.json) | `Aligned.out.sam` | 1,002,639 | 1,002,633 | 40 | 17 | 99.9960% |
| | `SJ.out.tab` | 2,648 lines | 2,646 lines | 5 lines | 17 | 99.81% |
| | `Log.final.out` | 33 lines | 33 lines | 5 lines | 17 | 28 of 33 lines match |
| [`pe_overlap`](run3/grades/pe_overlap__rustar_vs_star_a.json) | `Aligned.out.sam` | 1,008,566 | 1,008,566 | 12,234 | 6,049 | 98.79% |
| | `Log.final.out` | 33 lines | 33 lines | 2 lines | n/a | 31 of 33 lines match |
| [`pe_clip`](run4/grades/pe_clip__rustar_vs_star_a.json) | `Aligned.out.sam` | 985,498 | 985,498 | 10 | 4 | 99.9990% |
| [`pe_clip_adapter`](run4/grades/pe_clip_adapter__rustar_vs_star_a.json) | `Aligned.out.sam` | 1,007,954 | 1,007,952 | 12 | 7 | 99.9988% |
| | `Log.final.out` | 33 lines | 33 lines | 5 lines | 2 | 28 of 33 lines match |
| | `SJ.out.tab` | 2,652 lines | 2,652 lines | 1 line | 2 | 99.96% |

Files not listed are identical, including every `SJ.out.tab` and `ReadsPerGene.out.tab` outside `pe_filters`, the unique-only bedGraphs, `Chimeric.out.junction` and the unmapped FASTQs. `Log.final.out` timing and speed lines are excluded from comparison.
