# ruSTAR parity evidence

**Start with [REPORT.md](REPORT.md).**

The report on ruSTAR's output parity with STAR 2.7.11b, the pipeline and grader that produced it ([pipeline/](pipeline/)), and the raw evidence. ruSTAR is [scverse/rustar-aligner](https://github.com/scverse/rustar-aligner) at `3158cd`.

`run3/` is one full run of `pipeline/main.nf`; `run1/` and `run2/` hold the summaries of two earlier full runs. `run4/` reruns only `pe_default` and the two clipping cases, `pe_clip` and `pe_clip_adapter`, with the same layout:

| Path | What |
|---|---|
| `summary.tsv` | one verdict per comparison (PASS, FAIL, UNKNOWN) and the files that did not pass |
| `grades/<case>__<pair>.json` | per-file verdicts and counts from `grade_star.py` |
| `grades/<case>__<pair>.diff.tsv` | the differing SAM records, both sides, for up to 500 differing reads |
| `runs/<case>__<arm>/` | each aligner run's command line, exit code, stderr, `Log.final.out`, `SJ.out.tab` and, where produced, `ReadsPerGene.out.tab` and `Chimeric.out.junction` |
| `inputs/` | SHA-256 of the reference and reads, and the tool versions and binary hashes |

Arms: `star_a` and `star_b` are STAR at 8 threads, `star_t1` STAR at 1 thread, `rustar` and `rustar_t1` ruSTAR at 8 and 1 threads. `calib_*` pairs compare STAR with itself; `ctl_*` are controls that must differ.
