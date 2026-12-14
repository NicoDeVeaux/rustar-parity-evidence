# ruSTAR held-out parity run

Applies the ruSTAR runbook on data and options outside ruSTAR's own parity suite (`test/parity_suite.sh`): *C. elegans* WBcel235 (Ensembl 110) with the first 500,000 pairs of SRR7155097, and 14 option sets, most of them not in that suite.

Each case runs five arms: STAR 2.7.11b release binary twice at 8 threads (`star_a`, `star_b`), STAR at 1 thread (`star_t1`), ruSTAR at 8 and 1 threads (`rustar`, `rustar_t1`). All arms align against STAR's index; ruSTAR's own index is graded separately, byte for byte. Two controls (STAR with one option changed) must FAIL against `pe_default`, and `grade_star.py selftest` plants faults in a real output that must FAIL.

`bin/grade_star.py` is written independently of ruSTAR's `test/parity_compare.py`. Every file in either output directory is graded: alignments as a per-read multiset of full SAM lines plus the `@HD`/`@SQ`/`@RG` header, tables as line multisets (`ReadsPerGene.out.tab` also in order), `Log.final.out` without its four timing lines, `Unmapped.out.mate*` as read records, anything else byte for byte. A file on one side only FAILs; exclusions are listed in the script with reasons.

```sh
nextflow run pipeline/main.nf --outdir <dir>
```

Results land in `<outdir>/summary.tsv` and `<outdir>/grades/*.json`.
