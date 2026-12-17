# Changelog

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
