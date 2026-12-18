# CLIP-DART-Claude

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25362107.svg)](https://doi.org/10.5281/zenodo.25362107)

**D**ecomposed, **A**daptive-**R**esolution **T**est for differential RNA-binding-protein (RBP) occupancy from eCLIP / CLIP-seq window counts.

CLIP-DART tests, for every window, the change in IP signal *per unit of available substrate RNA* between two conditions:

```
delta_w = [log2 IP_trt - log2 IP_ctrl] - [log2 SUBSTRATE_trt - log2 SUBSTRATE_ctrl]
```

This is the same estimand as the assay x condition interaction used by Flipper and by DESeq2/edgeR interaction models. The difference is how it is estimated:

1. **Separate arms.** IP and size-matched-input (SMI) libraries are fitted as separate negative-binomial GLMs, each with its own empirical-Bayes dispersions. The dispersion EB is selection-free: a bin-pooled Cox-Reid trend plus a marginal-likelihood prior variance.
2. **Adaptive-resolution substrate.** The input fold-change of a window is split into the rest-of-gene change plus a window-share ("usage") change. The usage change is fitted with a conditional NB model, so the lysate effect shared within a gene cancels. It is then shrunk by a hierarchical adaptive-shrinkage prior, with heterogeneity variance per gene. Genes without detectable within-gene substrate shifts borrow gene-level input (Flipper "INg"-like). Genes with shifts keep window-level input.
3. **Lysate-paired covariance.** IP and input from the same lysate share fluctuations. Their covariance is estimated with an unbiased read-proportion cross-moment, binned by depth, and subtracted from the contrast variance. It applies only when IP and input are paired by `condition` + `replicate`. Since v0.2 it is **opt-in** (`--pair-covariance`): it adds power in simulation but produced false calls in a real-count null.
4. **Calibrated test (v0.2).** p-values are robust empirical-Bayes p-values (Armstrong, Kolesár & Plagborg-Møller 2022). They stay valid under the bias that shrinking the substrate estimate introduces. They use a Student-t reference with Satterthwaite degrees of freedom for the estimated dispersions.

See `docs/METHODS.md` for the full model, the derivations and the benchmark results, including where CLIP-DART does **not** control FDR.

## Reproducing the manuscript

The benchmark scripts are in `benchmark/` and the result tables in `results/`. The DDX42 and U2AF1/SRSF2 analyses (0.3.0) are described in `benchmark/perturbations/README.md`. Large inputs (window counts, per-method outputs) are in the Zenodo data deposit: https://doi.org/10.5281/zenodo.25392409.

## Install

```bash
pip install -e .            # numpy, scipy, pandas
pip install -e .[test]      # + pytest
```

## Input

`counts.tsv`: one row per window. It must have `window_id` and `gene_id`, plus one integer column per library. Optional annotation (`gene_name`, `feature_type_top`, `chr`, `start`, `end`, `strand`) is carried through to the output.

`samples.tsv`:

| sample | condition | assay | replicate |
|---|---|---|---|
| DMSO_IP_1 | DMSO | IP | 1 |
| DMSO_IN_1 | DMSO | IN | 1 |
| ... | | | |

`assay` is `IP` or `IN` (aliases: `CLIP`, `INPUT`, `SMI`). `replicate` pairs an IP with the input from the same lysate. At least 2 IP and 2 input libraries are needed per condition. Skipper output can be converted with `benchmark/real/prepare_nono.py` as a template.

## Run

```bash
clipdart run --counts counts.tsv --samples samples.tsv \
             --control DMSO --treatment 10R \
             --out results.tsv --gene-out genes.tsv
```

Key options:

| option | default | meaning |
|---|---|---|
| `--substrate` | `adaptive` | `adaptive`, `gene` (gene-level input), `window` (window-level input) or `none` (IP-only test) |
| `--prior-level` | `gene` | heterogeneity prior per gene (hierarchical) or per window |
| `--substrate-inference` | `robust` | `robust` EB p-values, or `posterior` (v0.1 plug-in; anti-conservative) |
| `--reference` | `t` | `t` (Satterthwaite df) or `normal` (v0.1) |
| `--pair-covariance` | off | subtract the lysate-shared IP/input covariance (v0.1 default; more power in simulation, false calls in a real-count null) |
| `--ip-norm` | `mor` | IP size factors: median-of-ratios over all windows, or `background` (low-enrichment windows; keeps global binding shifts) |
| `--min-ip-count` | 10 | minimum total IP reads for a window to be tested |
| `--batch-col` | none | sample-sheet column with a batch factor |
| `--eb-method` | `marginal` | dispersion EB; `deseq2` = DESeq2 recipe (ablation) |

Output columns (selection): `log2FC_binding` (delta), `lfcSE_binding`, `pvalue`, `padj` (BH with DESeq2-style independent filtering on IP base mean), `log2FC_IP`, `log2FC_substrate`, `substrate_window_weight` (0 = gene-level input used, 1 = window-level), `log2FC_usage`. A `*.diagnostics.json` file records every fitted hyper-parameter: dispersion trends, priors, the shared lysate variances and size factors.

### Check input share shifts first

Before choosing an input resolution, measure how often exons, introns and windows change their share of input
between the two conditions. Only the input libraries are used:

```bash
clipdart shift-check --counts counts.tsv --samples samples.tsv \
                     --control DMSO --treatment 10R --outdir shift
```

It writes `feature_shifts.tsv.gz`, `window_shifts.tsv.gz` and `shift_summary.json`, and prints the estimated
fraction of parts whose share changes more than 2-fold (deconvolved, so sampling noise is removed). In the
semi-synthetic benchmark, gene- and feature-level input already gave a false-discovery proportion of 0.13–0.26 at a 0.10 target
when 1% of parts shifted; when the fraction is above about 2%, only window-level input kept FDR. On simulated
input with no shifts the estimator reports ≤ 0.1%, and with 6.2% true shifts 4.9%; the edgeR-based estimate
used earlier over-reported window shifts (6.4% with none planted). Use `--block-col` to pair inputs (for
example by RBP when pooling many experiments).

Simulate a dataset with known truth:

```bash
clipdart simulate --outdir sim --seed 1 --set n_rep=3 frac_iso_genes=0.2
```

## Tests

```bash
pytest -q        # 26 tests; one cross-checks against R/DESeq2 if installed
```

## Reproducing the benchmark

Requirements: R >= 4.3 with DESeq2, edgeR, DEWSeq (installed from source), dplyr, tidyr, tibble, glue, ggplot2, plus a clone of https://github.com/YeoLab/flipper. Flipper's own `tools/utils.R` is sourced unchanged.

```bash
python benchmark/run_benchmark.py --out results/sim --reps 8 --jobs 2 --keep \
       --flipper-tools flipper/tools
python benchmark/real/prepare_nono.py flipper data/nono   # data/nono/counts.tsv.gz is included; gunzip it or regenerate
python benchmark/real/run_real.py --data data/nono --out results/real --flipper-tools flipper/tools
python benchmark/scaling.py --out results/scaling --flipper-tools flipper/tools
python benchmark/summarize.py --sim results/sim --real results/real --scaling results/scaling \
       --out results/summary
```

Seeds are fixed (`1000 * scenario_index + replicate`). Truth tables are written beside each dataset and read only by `benchmark/metrics.py`, after every method has finished.

## Status

Research software, version 0.2.0. v0.2 changed the defaults to fix FDR inflation found in v0.1 (see `docs/METHODS.md`, Test and multiplicity). Benchmarks so far use simulations and one public two-condition eCLIP dataset (NONO, chr22). Independent validation on further real datasets is still needed; see the limitations in `docs/METHODS.md`.
