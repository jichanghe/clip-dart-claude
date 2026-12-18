# NAR figures

`python3 make_figures.py REPO_ROOT OUT_DIR FLIPPER_REPO` redraws main Figures 1-5, Supplementary Figures S1-S5 and S7,
Supplementary_Data.pdf (needs pandoc with xelatex) and Supplementary_Tables.xlsx from the tables in `results/`.
FLIPPER_REPO is a clone of https://github.com/YeoLab/flipper; its NONO example supplies the counts for S7.
The steps are the analysis cells that drew the figures, in order: earlier drafts of a figure are overwritten by later
steps. The archived outputs are in `results/figures_nar/`; files redrawn here differ from them only in font, because
the archived set used a house figure style.

Figure 1A uses illustrative counts, not data. Figure 2A plots the shift-check validation values recorded in the
manuscript; the validation run's own table was not kept and will be added when it is rerun.

Supplementary Figure S6: `python3 s6_matrix.py COUNTS_DIR` merges the per-library GSE280899 window counts, then
`python3 figS6.py COUNTS SAMPLESHEET WINDOWS SS3 SKIPPER_DIR OUT.pdf` draws the figure (see its docstring).
