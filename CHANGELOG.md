# Changelog

## 0.3.1 (2026-12-17)
- NAR figures: main Figures 1-5 and Supplementary Figures S1-S5, S7 as vector PDFs, Supplementary_Data.pdf
  (figures, legends, Supplementary Notes 1-2) and Supplementary_Tables.xlsx, in `results/figures_nar/`.
- `benchmark/figures/make_figures.py` redraws all of them from `results/` (needs a Flipper clone for S7).
- `fig5.py`: upper-case panel letters (NAR style).
- Not yet included: Supplementary Figure S6 (needs the PUF60 V5 window counts) and ENCODE accessions in Table 1.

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
