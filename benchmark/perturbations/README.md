# DDX42 and U2AF1/SRSF2: independent evidence from two more perturbations

Results are in `results/ddx42/` and `results/u2af1_srsf2/`; the manuscript reports them in the Results sections
"A second perturbation with an inactive-enantiomer control shows the same pattern" and "Where input does not shift,
coarser input gains power", and in Fig. 5d–f.

| Dataset | GEO | What is deposited | Counts used |
|---|---|---|---|
| DDX42 eCLIP (HCT116 DDX42-dTAG; DMSO, WX-02-23, WX-02-43, pladienolide B; 2 IP + 2 input each) | GSE220185 | Skipper crosslink-site bigWigs per library and strand | exact crosslink-site counts (`crosslink` mode) |
| DDX42 RNA-seq rMATS tables | GSE220845 | rMATS `*.MATS.JC.txt.gz` per comparison | splicing truth |
| U2AF1 S34F / SRSF2 P95L vs WT eCLIP (iPSC-derived HSPCs, 2 IP + 2 input each) | GSE164666 | RPM-scaled read-coverage bigWigs | approximate read counts (`coverage` mode) |

## Steps

```bash
# 0. put the 32 + 32 bigWigs from the GEO series in tracks/; windows.tsv.gz is the 100-nt window table (eclip/ref)
python3 tracks_to_windows.py windows.tsv.gz manifest_ddx42.tsv crosslink counts_ddx42
python3 tracks_to_windows.py windows.tsv.gz manifest_u2af1_srsf2.tsv coverage counts_u2s
python3 build_contrasts.py windows.tsv.gz counts_ddx42 ddx42 -:DMSO:WX-2-43 -:WX-2-43:WX-2-23 -:DMSO:PladB
python3 build_contrasts.py windows.tsv.gz counts_u2s u2s U2AF1:WT:S34F SRSF2:WT:P95L
python3 shift_contrasts.py ddx42 ddx42_shift_summary.tsv
python3 shift_contrasts.py u2s u2s_shift_summary.tsv
FLIPPER=/path/to/flipper bash run_methods.sh ddx42      # ~25 min R + ~80 min Python on 2 cores
FLIPPER=/path/to/flipper bash run_methods.sh u2s
python3 splice_site_context.py GRCh38.primary_assembly.genome.fa gencode.v49.primary_assembly.annotation.gtf.gz ss3_context.tsv.gz
python3 score_ddx42.py ddx42 <dir with GSE220845 rMATS tables> ddx42
python3 score_u2af1.py u2s ss3_context.tsv.gz u2af1
```

`build_contrasts.py` writes a balanced mock for every contrast; the paper scores the mocks of WX-2-23 vs WX-2-43 and
PladB vs DMSO (the near-null WX-2-43 vs DMSO is itself the null), so its mock is optional.

## Provenance and checks

The analyses were first run as notebook cells; these scripts are those cells written out. The scoring scripts were
re-run on the saved method outputs and reproduce the reported tables (call counts and shifted-feature
shares exactly; AUROC exactly; bootstrap intervals to the third decimal, since the original cells drew bootstrap
resamples from a shared random stream). `tracks_to_windows.py` reproduced the saved counts of one DDX42 and one U2AF1 library exactly (11,738,065 and 5,212,495 sites/reads in windows), and one DDX42 window's count matched its bigWig (25,529). `results/ddx42/ddx42_score_truth.tsv` is the script's output; its bootstrap intervals can differ from the manuscript figure's by up to 0.002.

Software for these runs: Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, statsmodels 0.15.0,
pyBigWig 0.3.30; R 4.5.3, DESeq2 1.50.2, edgeR 4.10.7, DEWSeq 1.24.0; Flipper at commit b591a10. The PUF60, NONO and
ENCODE analyses used R 4.3.3, DESeq2 1.42.0, edgeR 4.0.16 and DEWSeq 1.17.1.

Limitations: DDX42 counts are the authors' Skipper processing, not this repository's read pipeline. U2AF1/SRSF2
counts are coverage divided by mean read length, i.e. approximate read counts, not crosslink sites. SRSF2 P95L
libraries are shallow (one IP has 0.7 M reads) and its replicate mock shifts more than the real contrast; the
paper does not interpret it.
