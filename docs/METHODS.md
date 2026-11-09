# CLIP-DART-Claude: methods

This file holds the review, the problem statement and the full model. Benchmark results, with every number traced to `results/summary/*.tsv`, `results/real/*` and `results/scaling/scaling.tsv`, are written up in the accompanying manuscript document. Headline: CLIP-DART had a higher AUPRC than every competing method in all 7 simulated settings (median 0.48 vs 0.38 for Flipper), but its observed FDR was 0.13-0.20 at a nominal 0.10. Global nulls gave 2.8-8.8 false calls per dataset, against 14-113 with gene-level input. Use `--substrate window` when strict FDR control matters.

## 1. Critical review of differential CLIP-seq methods

Existing tools answer different questions. They are only comparable once the estimand is fixed.

| Method | Unit | Model | Substrate control | Estimand tested |
|---|---|---|---|---|
| DESeq2 / edgeR on IP only | window or peak | NB GLM, ~condition | none | change in IP signal; binding and substrate changes are confounded |
| DESeq2 / edgeR interaction | window | NB GLM, ~assay × condition | window-level input in the same model | change in IP/input ratio (binding per substrate) |
| DEWSeq (Schwarzl et al., NAR 2024) | sliding window | DESeq2, one-sided right-tailed Wald, Bonferroni over overlapping windows, then BH | window-level SMI | built for IP-vs-SMI *enrichment* in one condition; applied to the interaction coefficient it can only report gains |
| Flipper (Flanagan, Xu & Yeo, bioRxiv 2026) | Skipper window | DESeq2, ~Reps + IP × Trt, fitType = "local" | gene-level (INg) or feature-level (INf) input counts substituted into each window row | change in IP/input ratio, with input at a fixed coarse resolution |
| dCLIP (Wang et al., Genome Biol 2014) | bin | two-condition HMM | none | change in CLIP signal; the Flipper authors excluded it because of many calls on null contrasts |
| QNB (Liu et al., BMC Bioinf 2017; MeRIP-seq) | peak | four NB distributions with separate IP/input dispersions | input | change in IP/input ratio; prior art for arm-specific dispersions |

**Unresolved statistical limitation.** Methods with the right estimand differ in one decision: the *resolution* at which substrate (input) abundance is measured. The Flipper authors note that window-level SMI is too sparse to estimate expression change reliably, and that summing input over the gene gains power at the cost of resolution. That choice is made once, by the user, for every window. No method estimates from the data whether a given gene's substrate change is uniform along the gene.

The choice is also coupled to an unmodelled covariance. In eCLIP the IP and SMI libraries of a replicate come from the same lysate, and every window of a gene shares that lysate's expression fluctuation. Count GLMs treat these libraries as conditionally independent. Flipper's `Reps` term absorbs only a library-wide replicate effect, not a gene-specific one.

**Evidence on real data** (public NONO eCLIP, chr22, DMSO vs 10R, 2+2 libraries per condition):

* Replicate fluctuations are shared. Correlations of replicate log-differences (windows with ≥ 10 reads in every library; n = 53 and 95 windows): window input vs rest-of-gene input 0.20 and 0.52; window IP vs window input from the same lysate 0.29 and 0.54. The read-proportion estimator gives a shared variance ω² of 0.155 ± 0.004 log₂² between a window's input and the rest of its gene (15,764 windows), and 0.122 ± 0.008 between IP and input (11,274 windows).
* Because of that sharing, a naive window-vs-gene comparison of input fold-changes treating the two as independent gives mean z² = 0.49 and median 0.18 (1 and 0.455 expected). Any within-gene heterogeneity is masked by double-counted variance.
* The arms have differently shaped dispersion trends. The IP dispersion rises with depth (0.13 at a mean of 10 reads, 0.50 at 300); the input dispersion is flat (≈ 0.26). A single dispersion per window across both library types — what interaction GLMs fit — cannot represent both.

**Consequences.** Gene-level substrate methods are biased for windows whose substrate share changes (isoform switching, APA, intron retention), which produces false discoveries. Window-level methods are unbiased but sparse. Both mis-state the variance of the contrast.

## 2. Proposed approach (CLIP-DART)

CLIP-DART targets that gap with three components:

1. Separate IP and input arms with selection-free empirical-Bayes dispersions.
2. A decomposition of the window substrate change into a rest-of-gene change and a window-share change, estimated so that shared lysate effects cancel, with a **gene-level hierarchical adaptive-shrinkage prior** that decides the substrate resolution per gene from the data.
3. A depth-binned estimate of the lysate-shared IP/input covariance, removed from the contrast variance.

Components 1 and 3 have precedents (QNB's separate dispersions; paired designs). Component 2 combines DEXSeq-style usage modelling with ash-style empirical Bayes. As far as I could find, it has not been applied to choosing substrate resolution in differential CLIP analysis. That is a statement about a literature search, not a novelty guarantee.

## 3. Model

### Data and estimand

For window *w* of gene *g*, IP libraries *j* and size-matched input (SMI) libraries *k* are observed in two conditions, *c* ∈ {0, 1}. IP and input libraries are paired when they come from the same lysate: same condition and same `replicate`. The estimand is the change in IP signal per unit of available substrate:

δ_w = (log₂ IP₁ − log₂ IP₀) − (log₂ S₁ − log₂ S₀) = β_IP,w − θ_w

Here S is the expected substrate (input) abundance of the window, β_IP,w is the condition log₂ fold-change of the IP mean, and θ_w is that of the substrate. This is the estimand of the assay × condition interaction in Flipper and in DESeq2/edgeR interaction models. It is not the estimand of IP-only differential tests (β_IP,w), which mix binding and substrate changes, nor of DEWSeq's per-condition enrichment test.

### Arm 1: IP

y_wj ~ NB(s_j μ_w exp(β_IP,w c_j), α_w^IP), with library size factors s_j from median-of-ratios over all windows ("poscounts" geometric mean). An optional `background` mode computes them over low-enrichment windows, which preserves global binding shifts.

### Arm 2: substrate at adaptive resolution

Input size factors come from gene-summed input counts. The window's substrate change is decomposed as

θ_w = β_−w + u_w

* **Rest-of-gene change β_−w.** An NB GLM on the gene's input counts minus the window's own (disjoint reads), with the gene-level EB dispersion. Estimate b_−w, variance s²_g.
* **Window-share ("usage") change u_w.** A conditional NB GLM on the window's input counts with the rest-of-gene count of the same library as exposure: y_wk ~ NB(r_k exp(a_w + u_w c_k), α_w^U). The lysate effect shared by the window and its gene cancels exactly. Estimate d_w, variance s²_d, plus the Poisson term Σ_k h_k²/r_k for the sampling noise of the exposure.

This is the quantity tested by differential exon usage methods (DEXSeq). A stacked window/rest-of-gene design with one nuisance coefficient per library biased the Cox–Reid dispersion upward for sparse windows (pooled estimate 0.094 against a true 0.02 at a mean of 1.5 reads); the conditional form avoided that and was used instead.

**Hierarchical adaptive-shrinkage prior.** Within-gene substrate shifts come from gene-level events (isoform switching, alternative polyadenylation, intron retention) that move blocks of windows together. Heterogeneity is therefore a property of the gene:

u_w | g ~ N(0, T_g),   T_g ~ Σ_k π_k δ(τ²_k),

on a fixed grid τ² ∈ {0, 0.01, 0.02, …, 40.96} log₂². The weights π are fitted across genes by EM, which maximises Σ_g log Σ_k π_k Π_{w∈g} N(d_w; 0, τ²_k + s²_d,w). This is convex in π, so EM reaches the global optimum.

**Posterior.** Given component k with shrinkage B_k = τ²_k/(τ²_k + s²_d), E[θ_w] = b_−w + B_k d_w and Var = s²_g + B_k s²_d. These are mixed over the gene's posterior component probabilities (law of total variance).

τ² → 0 recovers gene-level input (Flipper INg). τ² → ∞ recovers window-level input, b_−w + d_w. The reported `substrate_window_weight` = E[B] says where on that continuum each window landed. Windows without rest-of-gene reads (single-window genes) fall back to window-level input. Windows without input reads use the gene-level estimate plus the prior variance of u.

### Arm 3: lysate-shared covariance

IP and input from one lysate share expression fluctuation. The contrast δ cancels that shared part, but separately fitted arms count it twice. For count matrices A and B aligned by lysate and built from disjoint reads, every independent noise source drops out of the cross-moment of within-condition read proportions:

E[Σ_j π_j r_Aj r_Bj] ≈ ω²_AB (1 − Σ_j π_j²),   r_Aj = (y_Aj/N_A − π_j)/π_j,

where π_j is the library's share of size factors within the condition. Unlike log-scale residual covariances, this does not shrink toward zero at low counts (to first order in the shared effect). ω²_AB is estimated in five depth bins, because on real data it grows with depth. It is converted to the covariance of the two fold-change estimates with the OLS contrast weights, Σ_j h_IP,j h_IN,j. It is capped at 0.95 × the smaller variance and subtracted. Since v0.2 this is opt-in (`--pair-covariance`), see below:

Var(δ̂_w) = s²_IP,w + Var(θ̂_w) − 2 Cov(β̂_IP,w, b_−w).

### Dispersion empirical Bayes (all arms)

For each arm:

1. Cox–Reid adjusted profile likelihoods are computed on a 61-point log-dispersion grid, with means re-fitted once at the updated dispersions.
2. The mean trend is estimated from **bin-pooled** likelihoods: in each of up to 30 mean bins, the common dispersion maximising the summed likelihood. This uses every row, including rows whose own estimate sits at the lower bound. A parametric curve a₀ + a₁/μ is fitted if it tracks the bins; otherwise a smoothed local trend is used.
3. The variance of the log-normal prior around the trend is chosen by maximising the grid-integrated marginal likelihood.
4. MAP dispersions are computed; rows more than 2 prior SD above the trend keep their own estimate.

The DESeq2 recipe — trend on rows with estimate > 100 × minimum, prior variance MAD² − ψ′((m−p)/2), floored at 0.25 — is available as `--eb-method deseq2`. On the NONO input libraries it overstated the replicate variance of sparse windows about 2-fold, because excluding rows at the boundary biases the trend upward when there are few replicates.

### Test and multiplicity (v0.2)

The statistic is t_w = δ̂_w / SE(δ̂_w). Version 0.1 compared it with a normal reference and used the plug-in posterior mean and variance of the substrate. On 53 simulated datasets that inflated the false discovery proportion to 0.181 (median over settings) at a nominal 0.10. Three causes were identified, and v0.2 changes the default for each:

1. **Robust empirical-Bayes p-values for the substrate** (`--substrate-inference robust`, default). The shrunk usage estimate B d_w is biased by up to (1 − B) times the true usage shift, and the posterior variance does not cover that bias. v0.2 uses the linear shrinkage B = τ²_g / (τ²_g + s²_d), with τ²_g the gene-posterior mean of the heterogeneity variance. It then computes the robust EB p-value of Armstrong, Kolesár & Plagborg-Møller (2022, *Econometrica*): the worst-case p-value over all bias distributions whose second moment is m₂ = (1 − B)² τ²_g / SE². This is the supremum over two-point distributions, evaluated on a grid. It is valid for any distribution of usage shifts with that second moment. It is **not** valid against shifts much larger than the prior implies (see the semi-synthetic results).
2. **Student-t reference** (`--reference t`, default). The dispersions are estimated. Each arm's variance gets Satterthwaite degrees of freedom (m − p + d₀) / f², where d₀ = 2 ψ′⁻¹(prior variance) is the prior df of the log-dispersion and f = αμ / (1 + αμ) is the overdispersion share of the variance. The components are then combined across the IP, rest-of-gene and usage terms.
3. **Lysate-shared covariance is opt-in** (`--pair-covariance`). The subtraction is estimated from the same replicates, and its uncertainty is not propagated. In a real-count null (replicate 1 vs replicate 2 of four PUF60 cell lines, nothing planted), it produced 8 calls at BH 0.05, whereas the independent version produced 0. Nine of its 11 calls at BH 0.10 had fewer than 45 input reads summed over eight libraries; there the subtracted covariance is poorly estimated.

| 53 simulated datasets (7 non-null settings + 15 global nulls) | Median FDP at 0.10 | Median TPR | Median AUPRC | Null datasets with ≥ 1 call |
|---|---|---|---|---|
| v0.1 (posterior, normal, covariance) | 0.181 | 0.247 | 0.478 | 15/15 |
| robust + t + covariance | 0.090 | 0.160 | 0.466 | 5/15 |
| **v0.2 default (robust + t, no covariance)** | **0.021** | **0.015** | **0.422** | **1/15** |

Medians over the 7 non-null settings of per-setting means (`results/fdrfix/`).

The simulator generates lysate-shared covariance by construction, so it rewards the covariance term. The real-count null does not support using it by default.

BH adjustment uses DESeq2-style independent filtering on the IP base mean, taking the smallest filter quantile that achieves ≥ 95% of the maximal number of rejections. Gene-level results combine window p-values with the Cauchy combination (ACAT), which is valid under arbitrary dependence.

### Input share-shift diagnostic (`clipdart shift-check`)

This uses input libraries only. For each part, a feature against the rest of its gene or a window against the rest of its feature, and each input library, y = log₂((a + ½)/(b + ½)) with binomial variance v = (1/(a + ½) + 1/(b + ½))/ln²2. y is fitted by weighted least squares on condition (plus block dummies if `--block-col` is given), with weights 1/(v + σ²). The extra-binomial variance σ² is estimated separately in 10 depth bins by the Paule–Mandel equation: mean weighted RSS per residual df = 1. The condition effects θ̂ and their standard errors are deconvolved by EM into a normal scale mixture π₀δ₀ + Σₖ πₖN(0, τₖ²), with τ ∈ {0.1·2⁰, …, 0.1·2⁶} log₂. The output is the estimated fraction with |θ| > 0.5, 1 and 2, plus per-part BH-adjusted p-values.

Validation on simulated input at real PUF60 C2 depths, with 10% of parts shifted by N(0, 2²):

| Level | True P(\|θ\|>1) | shift-check | edgeR QL interaction (SE = \|logFC\|/√F) |
|---|---|---|---|
| Window, no shifts | 0 | 0.001 | 0.064 |
| Window | 0.062 | 0.049 | 0.144 |
| Feature, no shifts | 0 | 0 | 0 |
| Feature | 0.061 | 0.060 | 0.060 |

The F-derived standard error understates uncertainty for sparse windows, so the edgeR-based rates used in an earlier draft overstated window shifts. Measured PUF60 rates (P(|θ| > 1), feature / window): C1 0.158 / 0.086, C2 0.059 / 0.044, mocks < 10⁻⁵.

### Implementation

Python ≥ 3.10 with NumPy, SciPy and pandas. All GLMs are fitted in batch (vectorised IRLS with ridge precision only on non-nuisance coefficients, to keep separation cases finite). Command-line interface: `clipdart run | shift-check | simulate`. Twenty-six unit tests, including agreement with R/DESeq2 (log₂FC correlation > 0.99 on a shared design).
