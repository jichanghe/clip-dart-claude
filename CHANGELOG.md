# Changelog

## 0.3.2 (2026-12-17)
- Supplementary Figure S6 (evidence for the GSE280898 label correction) added to `results/figures_nar/supplementary/` and
  Supplementary_Data.pdf; `benchmark/figures/figS6.py` draws it and prints every value, `s6_matrix.py` builds its input.
- Supplementary Note 2 and `results/puf60_l140p/README.md` now give the values S6 computes (they replace earlier values
  computed with a different window set): "V5 IP" r = 0.73-0.79 with endogenous PUF60, 12.1% of top 5,000 intronic windows
  at 3' splice sites vs 0.8% for "WT-PUF60-V5 IP"; "V5" table rho = 0.62 with the "V5 IP" runs, 42% of its top 5,000
  windows end 0-100 nt upstream of a 3' splice site.

## 0.3.1 (2026-12-17)
- NAR figures: main Figures 1-5 and Supplementary Figures S1-S5, S7 as vector PDFs, Supplementary_Data.pdf
  (figures, legends, Supplementary Notes 1-2) and Supplementary_Tables.xlsx, in `results/figures_nar/`.
- `benchmark/figures/make_figures.py` redraws all of them from `results/` (needs a Flipper clone for S7).
- `fig5.py`: upper-case panel letters (NAR style).
- Figure 2A: shift-check validation rerun on simulated input at real PUF60 depths (`benchmark/figures/fig2a_validation.py`,
  `results/fig2a_validation.tsv`); all six values are now measured.
- Supplementary Table 1 lists the ENCODE accessions (added after 0.3.2; manifest in benchmark/encode/manifest.tsv).

## 0.3.0 (2026-12-17)
- New independent-evidence analyses (`benchmark/perturbations/`, `results/ddx42/`, `results/u2af1_srsf2/`):
  DDX42 eCLIP under SF3B1-targeting compounds with an inactive-enantiomer near-null (GSE220185, GSE220845) and
  U2AF1 S34F / SRSF2 P95L eCLIP in isogenic progenitors with a 3' splice-site sequence truth (GSE164666).
- `tracks_to_windows.py`: window counts from per-library bigWigs (raw crosslink counts, or RPM-scaled coverage
  converted back to approximate read counts).
- Fig. 5 script (`benchmark/perturbations/fig5.py`); CITATION.cff and .zenodo.json.
- No change to the `clipdart` model or `shift-check`.

## 0.2.0
- Robust empirical-Bayes p-values with a Satterthwaite t reference; corrected shift-check; PUF60 L140P analysis with
  corrected GSE280898 sample labels; ENCODE input analysis.
