---
title: "Supplementary Data"
subtitle: "Input resolution, not the statistical test, determines differential eCLIP results"
geometry: margin=2cm
mainfont: DejaVu Serif
sansfont: DejaVu Sans
monofont: DejaVu Sans Mono
fontsize: 10pt
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
  - \usepackage{caption}
  - \captionsetup[figure]{labelformat=empty,justification=raggedright,singlelinecheck=false,font=small}
---

**Contents.** Supplementary Figures S1–S7; Supplementary Note 1 (CLIP-DART); Supplementary Note 2 (correction of GSE280898 sample labels). Supplementary Tables 1 and 2 are provided as a separate spreadsheet (Supplementary_Tables.xlsx).

Method names. Window-level input: DEWSeq, DESeq2 interaction (paired, per-lysate effects), edgeR quasi-likelihood interaction, NB GLM (window). Exon- or intron-level ("feature") input: NB GLM (feature), Flipper INf. Gene-level input: NB GLM (gene), Flipper INg. Adaptive: CLIP-DART v0.1 and v0.2. IP-only tests (DESeq2 and edgeR on IP alone) target a different estimand and appear only in Supplementary Figures S1 and S2.

\newpage

# Supplementary Figures

![](FigS1_runtime_memory.pdf){width=100%}

**Supplementary Figure S1. Runtime and memory.** (**A**) Wall-clock time and (**B**) peak resident memory of each method at 5,450, 20,357 and 83,009 tested windows (NONO-derived datasets), each method running alone on one core. Time includes start-up. At 83,009 windows, times ranged from 19 s (edgeR, IP only) to 52 s (CLIP-DART v0.1) and peak memory from 540 MB (CLIP-DART, window input only) to 1,212 MB (DEWSeq and Flipper INf). Colour, input resolution; grey, IP-only tests.

\newpage

![](FigS2_simulation.pdf){width=100%}

**Supplementary Figure S2. Simulation benchmark.** Means over replicate datasets in each of ten simulated settings (five to eight datasets per setting). (**A**) AUPRC over all tested windows in the seven settings with planted binding changes. (**B**) True-positive rate at Benjamini–Hochberg 0.10 for three replicate numbers. (**C**) False discovery proportion at BH 0.10 (target 0.10). (**D**) Mean false calls per dataset at BH 0.10 in three global-null settings, in which no binding change was planted, so every call is false. CLIP-DART v0.1 had the highest AUPRC at baseline among the default methods (0.48 versus 0.38 for Flipper INg) but exceeded the FDR target (FDP 0.13–0.20); its ablations are described in Supplementary Note 1. IP-only tests detect expression changes as well as binding changes, hence their high FDP for this estimand.

\newpage

![](FigS3_encode_pooled.pdf){width=100%}

**Supplementary Figure S3. Input share shifts in ENCODE size-matched inputs.** (**A**) Percentage of exons and introns (filled) and windows (open) whose input share changed more than two-fold, estimated by shift-check in pooled designs: all 30 K562 inputs versus all 30 HepG2 inputs, and each cell line's inputs split 15 versus 15. (**B**) Median standard error of the per-part change in log₂ share in each two-versus-two design (points) and in the pooled designs (ticks). (**C**) Each of the 14 same-line two-versus-two designs (pairs of RBP experiments), sorted by the window rate; dashed line, 2%. Six of 14 exceeded 2% of windows, and one reached 19.8%.

\newpage

![](FigS4_decoy_types.pdf){width=100%}

**Supplementary Figure S4. Where false calls come from in the semi-synthetic benchmark.** Real PUF60 counts with planted binding changes and planted input share shifts in 4% of exons and introns and 2% of windows (decoys); means of three seeds. Each panel gives the percentage of windows of one type called at BH 0.10: (**A**) windows in exons or introns whose input share was shifted; (**B**) windows whose own input share was shifted; (**C**) windows whose gene expression changed with no binding or share change; (**D**) unchanged windows. Gene-level and adaptive methods called 9.5–13.8% of windows in shifted exons and introns and 12.9–18.2% of shifted windows; window-level methods called none. Colour, input resolution.

\newpage

![](FigS5_puf60_calls.pdf){width=100%}

**Supplementary Figure S5. PUF60 cell-line contrasts: call sets and normalization sensitivity.** Paired NB GLM at window, exon/intron and gene input; calls at BH 0.05. Top row, MCF10A versus MDA-MB-231; bottom row, MDA-MB-436 versus SUM149. (**A, D**) Gains (right) and losses (left, paler). (**B, E**) Percentage of gains (filled) and losses (open) in introns; dashed line, a 5% sample of tested windows. (**C, F**) Calls as reported, re-estimated without change, after re-centring the log₂ fold-change distribution on zero, and after re-centring with independent filtering; "shift", the median log₂ fold change removed by re-centring. Re-centring with filtering lowered exon/intron- and gene-level calls by 20–25% and left window-level calls within 2%; the ordering by input resolution was unchanged. Balanced mocks gave zero calls under every variant.

\newpage

![](FigS6_gse280898_labels.pdf){width=88%}

**Supplementary Figure S6. Correction of GSE280898 sample labels.** Libraries are named by their deposited GEO titles; numbers in brackets are the last three digits of the SRR accession (SRR31195xxx). All are from MDA-MB-231 cells. (**A**) Pearson correlation of log₂(CPM + 1) over 1,634,941 windows (at least 20 reads summed over 26 libraries). The "V5 IP" runs correlate with endogenous PUF60 eCLIP (r = 0.73–0.79); the "WT-PUF60-V5 IP" runs do not (0.29–0.32) and resemble input (0.50–0.58 with "V5 IN"). (**B**) Intronic windows ranked by IP/input enrichment, in deciles; percentage whose 3′ end lies 0–50 nt upstream of an annotated 3′ splice site. "V5 IP" and "WT-PUF60-V5 IP" are both compared with "V5 IN". The "V5 IP" runs follow endogenous PUF60 (12.1% and 14.6% of the 5,000 most enriched intronic windows); the "WT-PUF60-V5 IP" runs show no signature (0.8%). (**C**) Spearman correlation between the enrichment in each of the authors' deposited enriched-window tables (Skipper output, GEO GSE280898) and our enrichment for each IP, over windows matched by midpoint. The table named "V5" matches the "V5 IP" runs (ρ = 0.62) and the "L140P" table the L140P runs (ρ = 0.63). Column labels give the share of each table's 5,000 most enriched windows that end 0–100 nt upstream of a 3′ splice site.

\newpage

![](FigS7_nono_lysate.pdf){width=100%}

**Supplementary Figure S7. Shared lysate fluctuations of IP and input in NONO eCLIP.** NONO eCLIP on chromosome 22 (DMSO versus covalent ligand 10R; two IP and two size-matched input libraries per condition). (**A, B**) Replicate log₂ difference (replicate 1 minus replicate 2) of a window's input against that of the rest of its gene's input, and (**D, E**) of the window's IP against its input, for windows with at least 10 reads in every library used (n = 53 in DMSO, 95 in 10R); r, Pearson correlation. (**C**) Negative-binomial dispersion of IP and input at four mean depths. Inset text, shared variance ω² estimated from the cross-moment of within-condition read proportions (Supplementary Note 1). Fluctuations shared between libraries of one lysate are what CLIP-DART's optional covariance term subtracts.

\newpage

# Supplementary Note 1. CLIP-DART

CLIP-DART is the adaptive method we developed. It is reported here, and kept out of the main comparison, so that the benchmark does not rest on a method of the authors' own.

## Model

CLIP-DART estimates the same quantity as the other methods, $\delta_w = \Delta\log_2 \mathrm{IP} - \Delta\log_2 \mathrm{input}$ for window w, as the difference of separately fitted arms:

$$\delta_w = \beta_{IP,w} - \theta_w, \qquad \theta_w = \beta_{-w} + u_w .$$

1. **IP arm.** $y_{wj} \sim \mathrm{NB}(s_j \mu_w e^{\beta_{IP,w} c_j}, \alpha^{IP}_w)$, with median-of-ratios size factors over all windows.
2. **Rest-of-gene input arm.** A negative-binomial GLM on the gene's input counts minus the window's own (disjoint reads), with the gene-level dispersion. It gives $b_{-w}$ with variance $s^2_g$.
3. **Window-usage arm.** A conditional negative-binomial model of the window's input counts with the rest-of-gene count of the same library as exposure, $y_{wk} \sim \mathrm{NB}(r_k e^{a_w + u_w c_k}, \alpha^U_w)$. A lysate effect shared by window and gene cancels exactly. It gives $d_w$ with variance $s^2_d$ plus a Poisson term for the exposure. A stacked DEXSeq-style design was tried first; its Cox–Reid dispersion was biased upward for sparse windows (0.094 against a true 0.02 at 1.5 reads per window), so the conditional form is used.
4. **Gene-level adaptive prior.** Because share shifts arise from gene-level events that move blocks of windows, heterogeneity is treated as a property of the gene: $u_w \mid g \sim N(0, T_g)$, $T_g \sim \sum_k \pi_k \delta(\tau^2_k)$ on a grid $\tau^2 \in \{0, 0.01, \dots, 40.96\}$ log₂². The weights maximise $\sum_g \log \sum_k \pi_k \prod_{w \in g} N(d_w; 0, \tau^2_k + s^2_{d,w})$, a convex problem solved by EM.
5. **Substrate posterior (v0.1).** With $B_k = \tau^2_k / (\tau^2_k + s^2_d)$, $E[\theta_w] = b_{-w} + B_k d_w$ and $\mathrm{Var} = s^2_g + B_k s^2_d$, mixed over the gene's posterior component weights. $\tau^2 \to 0$ gives gene-level input and $\tau^2 \to \infty$ window-level input; each window reports its weight on window-level input, $E[B]$.
6. **Lysate-shared covariance (optional).** For count matrices A and B aligned by lysate and built from disjoint reads, independent noise drops out of the cross-moment of within-condition read proportions, $E[\sum_j \pi_j r_{Aj} r_{Bj}] \approx \omega^2_{AB}(1 - \sum_j \pi_j^2)$ with $r_{Aj} = (y_{Aj}/N_A - \pi_j)/\pi_j$. $\omega^2$ between IP and rest-of-gene input is estimated in five depth bins, capped at 0.95 times the smaller variance and subtracted from the contrast variance.
7. **Test.** $z = \hat\delta / \mathrm{SE}$, $\mathrm{Var}(\hat\delta) = s^2_{IP} + \mathrm{Var}(\hat\theta) - 2\,\mathrm{Cov}(\hat\beta_{IP}, b_{-w})$; Benjamini–Hochberg after independent filtering on IP mean; gene-level p-values by Cauchy combination.

**Dispersions.** All arms use Cox–Reid profile likelihoods on a 61-point grid with one mean refit. The trend comes from bin-pooled likelihoods; the prior variance maximises the grid-integrated marginal likelihood, followed by a MAP estimate, and rows more than two prior SDs above the trend keep their own estimate. On the NONO input the DESeq2 recipe overstated replicate variance about two-fold for sparse windows; it remains available as an ablation.

## From v0.1 to v0.2

In simulation, v0.1 ranked windows best of all methods but exceeded its FDR target (FDP 0.13–0.20 at 0.10; Supplementary Figure S2). Almost all of the excess came from null windows whose input share really changed: at baseline 4.7% of them had p < 0.01, against 0.8% of other null windows (10.6% with gene-level input, 0.8% with window-level input). We traced the excess to three sources and re-ran every simulated dataset with each fix switched on separately:

1. **Plug-in posterior for the substrate.** Shrinking a window's usage towards its gene biases the substrate whenever the share really changes, and the posterior variance does not cover that bias. v0.2 uses linear shrinkage with the robust empirical-Bayes p-value of Armstrong, Kolesár and Plagborg-Møller, the worst case over all usage shifts whose second moment matches the fitted prior.
2. **Normal reference with estimated dispersions.** v0.2 uses a Student t reference with Satterthwaite degrees of freedom combined across the three variance components.
3. **Subtracted covariance.** It is estimated from the same few replicates and its uncertainty is not propagated; v0.2 makes it optional and off by default.

| 53 simulated datasets | Median FDP (BH 0.10) | Median TPR | Median AUPRC | Null datasets with any call |
|---|---|---|---|---|
| v0.1: posterior, normal, covariance | 0.181 | 0.247 | 0.478 | 15/15 |
| robust, normal, covariance | 0.131 | 0.190 | 0.471 | 6/15 |
| robust, t, covariance | 0.090 | 0.160 | 0.466 | 5/15 |
| v0.2 default: robust, t, no covariance | 0.021 | 0.015 | 0.422 | 1/15 |
| Paired DESeq2 interaction (reference) | 0.103 | 0.082 | 0.315 | — |

Medians over the seven non-null settings of per-setting means. With the covariance term, v0.2 was close to nominal in simulation. It is off by default because on an unplanted real-count null (PUF60, replicate 1 versus replicate 2 across four cell lines) it produced 8 calls at BH 0.05 and 11 at BH 0.10, against none for every method without it; nine of the 11 had fewer than 45 input reads summed over eight libraries, where the covariance is poorly estimated. The simulator builds a shared lysate effect in by construction (Supplementary Figure S7 shows such effects in real NONO data), so it rewards this term more than real data do.

## Results on real counts

In the semi-synthetic benchmark, v0.1 behaved like gene-level input: FDP 0.03 without shifts, 0.24 at 1%, 0.49 at 4%/2% and 0.60 at the rate measured between two PUF60 cell lines (main Figure 3). v0.2 followed the same course up to 4%/2% (FDP 0.46) but at the measured rate made almost no calls (8 per dataset; TPR 0.1%). On the PUF60 cell-line contrasts v0.1 made 12,197 and 7,000 calls and v0.2 0 and 246; on PUF60 wild type versus L140P both ranked windows at the 3′ splice sites of skipped exons like the other methods (AUROC 0.61; main Figure 5B); and on U2AF1 S34F they ranked CAG over UAG sites with gene- and feature-level methods (AUROC 0.59; main Figure 5F). With two replicates per condition, the share shifts that matter could not be detected reliably from input, so adaptive resolution did not escape the trade-off described in the main text.

**Limitations.** The simulator was written alongside CLIP-DART and contains the structures it models; that may favour it even though truth is never passed to any method. Independent simulators were not run.

\newpage

# Supplementary Note 2. Correction of GSE280898 sample labels

GSE280898 holds eCLIP of V5-tagged wild-type PUF60 and the L140P mutant expressed in MDA-MB-231 cells, with V5 IPs of untagged cells as controls. In GEO and ENA, the runs titled "V5 IP" (SRR31195386, SRR31195384) are the V5-tagged wild-type PUF60 IPs, and the runs titled "WT-PUF60-V5 IP" (SRR31195394, SRR31195392) are the V5 IPs of untagged cells. Three concordant lines of evidence support this:

1. **Correlation with endogenous PUF60 eCLIP.** The "V5 IP" runs correlate with endogenous PUF60 eCLIP from the same cells (r = 0.73–0.79) and carry its 3′ splice-site signature: 12.1% of their 5,000 most enriched intronic windows end 0–50 nt upstream of a 3′ splice site, against 14.6% for endogenous PUF60 and 0.8% for the "WT-PUF60-V5 IP" runs. The "WT-PUF60-V5 IP" runs correlate weakly with endogenous PUF60 (r = 0.29–0.32) and more with input (0.50–0.58 with "V5 IN") (Supplementary Figure S6A, B).
2. **The authors' own enriched-window tables.** The deposited Skipper table named "V5" matches the "V5 IP" runs (Spearman ρ = 0.62, against 0.27 for the "WT-PUF60-V5 IP" runs) and has the strongest 3′ splice-site signal of the three tables (42% of its 5,000 most enriched windows end 0–100 nt upstream of a 3′ splice site, against 12% for "WT-PUF60" and 6% for "L140P"), as the paper reports for wild-type PUF60. The "L140P" table matches the L140P runs (ρ = 0.63), which confirms the matching approach (Supplementary Figure S6C).
3. **A complete design.** "V5 IN" (SRR31195362, SRR31195360) is then the wild-type arm's size-matched input, so each arm has its IP and input.

All analyses use the corrected sample sheet (results/puf60_l140p/samplesheet_relabelled.tsv in the code archive). We have asked the depositors to confirm.
