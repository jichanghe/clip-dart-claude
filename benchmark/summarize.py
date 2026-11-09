#!/usr/bin/env python3
"""Aggregate benchmark scores into tables and figures.

    python benchmark/summarize.py --sim results/sim --real results/real \
        --scaling results/scaling --out results/summary
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

# reference palette (dataviz skill, light mode); focal methods get hues in a
# fixed order, every other method is neutral grey and identified by label.
FOCAL = {"dart": "#2a78d6", "flipper_INg": "#eb6834", "flipper_INf": "#e87ba4",
         "deseq2_int_paired": "#1baf7a", "dart_window": "#eda100"}
GREY = "#a3a29b"
INK, INK2, GRID = "#1f1f1e", "#5f5e58", "#e6e5df"
LABEL = {
    "dart": "CLIP-DART (default)", "dart_indep": "DART, IP/input independent",
    "dart_wprior": "DART, window-level prior", "dart_gene": "DART, gene-level substrate",
    "dart_window": "DART, window-level substrate", "dart_deseq2eb": "DART, DESeq2-style EB",
    "deseq2_ip": "DESeq2 IP-only", "edger_ip": "edgeR IP-only", "deseq2_int": "DESeq2 interaction",
    "deseq2_int_paired": "DESeq2 interaction, paired", "edger_int": "edgeR-QL interaction",
    "dewseq": "DEWSeq (one-sided)", "flipper_INg": "Flipper (INg)", "flipper_INf": "Flipper (INf)",
}
ORDER = list(LABEL)
SCEN_LABEL = {
    "baseline_n3": "Baseline (n=3)", "n2": "n=2", "n4": "n=4",
    "no_isoform_shift": "No within-gene substrate shifts", "high_isoform_shift": "40% of genes shifted",
    "no_shared_lysate": "No shared lysate effect", "lognormal_outliers": "Lognormal noise + outliers",
    "null_baseline_n3": "Global null (n=3)", "null_n2": "Global null (n=2)",
    "null_high_isoform": "Global null, 40% genes shifted",
}


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def agg(df: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    g = df.groupby(["scenario", "method"])[cols]
    m = g.mean().add_suffix("_mean")
    s = g.std().add_suffix("_sd")
    n = g.size().rename("n_reps")
    return pd.concat([m, s, n], axis=1).reset_index()


def dot_panel(ax, sub: pd.DataFrame, col: str, ref: float | None, title: str, xlim=None):
    sub = sub.set_index("method").reindex([m for m in ORDER if m in sub["method"].values])
    y = np.arange(len(sub))[::-1]
    for yi, (m, r) in zip(y, sub.iterrows()):
        c = FOCAL.get(m, GREY)
        mu, sd = r[f"{col}_mean"], r[f"{col}_sd"]
        ax.plot([mu - sd, mu + sd], [yi, yi], color=c, lw=2, solid_capstyle="round")
        ax.scatter([mu], [yi], s=34, color=c, edgecolor="white", linewidth=1.5, zorder=3)
    if ref is not None:
        ax.axvline(ref, color=INK2, lw=1, ls=(0, (3, 3)))
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[m] for m in sub.index], fontsize=8, color=INK)
    ax.set_title(title, fontsize=9, color=INK, loc="left")
    if xlim:
        ax.set_xlim(*xlim)
    style(ax)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", required=True)
    ap.add_argument("--real")
    ap.add_argument("--scaling")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    sc = pd.read_csv(Path(a.sim) / "scores.tsv", sep="\t")
    dart_f = Path(a.sim) / "scores_dart.tsv"
    if dart_f.exists():  # DART re-runs replace earlier DART rows
        dd = pd.read_csv(dart_f, sep="\t")
        sc = pd.concat([sc[~sc.method.str.startswith("dart")], dd[dd.method.str.startswith("dart")]])
    if "failed" in sc.columns:
        fails = sc[sc["failed"] == 1].groupby(["scenario", "method"]).size()
        fails.to_csv(out / "failures.tsv", sep="\t")
        sc = sc[sc["failed"] != 1]
    cols = ["fdp_0.05", "tpr_0.05", "fdp_0.1", "tpr_0.1", "calls_0.1", "fp_0.1", "any_fp_0.05", "any_fp_0.1",
            "auroc", "auprc", "null_p_lt_0.05", "null_p_lt_0.01", "null_iso_p_lt_0.01",
            "null_noniso_p_lt_0.01", "rmse_db", "bias_db", "pearson_db", "rmse_all", "sign_err_tp_0.1",
            "rmse_vs_ip_lfc", "runtime_sec"]
    cols = [c for c in cols if c in sc.columns]
    A = agg(sc, cols)
    A.to_csv(out / "simulation_summary.tsv", sep="\t", index=False, float_format="%.4g")

    nonnull = [s for s in SCEN_LABEL if not s.startswith("null") and s in A.scenario.values]
    nulls = [s for s in SCEN_LABEL if s.startswith("null") and s in A.scenario.values]

    # Figure 1: FDP and TPR at nominal FDR 0.1, one row per non-null scenario
    fig, axes = plt.subplots(len(nonnull), 2, figsize=(9.5, 2.9 * len(nonnull)), squeeze=False)
    for i, s in enumerate(nonnull):
        sub = A[A.scenario == s]
        dot_panel(axes[i, 0], sub, "fdp_0.1", 0.1, f"{SCEN_LABEL[s]} - observed FDR at nominal 0.10", (0, 1))
        dot_panel(axes[i, 1], sub, "tpr_0.1", None, "power (TPR) at nominal 0.10", (0, 0.6))
        axes[i, 1].set_yticklabels([])
    fig.tight_layout()
    fig.savefig(out / "fig1_fdr_power.png", dpi=160)
    plt.close(fig)

    # Figure 2: ranking (AUPRC) and effect-size error
    fig, axes = plt.subplots(len(nonnull), 2, figsize=(9.5, 2.9 * len(nonnull)), squeeze=False)
    for i, s in enumerate(nonnull):
        sub = A[A.scenario == s]
        dot_panel(axes[i, 0], sub, "auprc", None, f"{SCEN_LABEL[s]} - AUPRC", (0, 0.8))
        dot_panel(axes[i, 1], sub, "rmse_db", None, "RMSE of log2FC vs true binding change (DB windows)", (0, 3))
        axes[i, 1].set_yticklabels([])
    fig.tight_layout()
    fig.savefig(out / "fig2_auprc_effect.png", dpi=160)
    plt.close(fig)

    # Figure 3: global nulls - false calls and p-value calibration
    if nulls:
        fig, axes = plt.subplots(len(nulls), 2, figsize=(9.5, 2.9 * len(nulls)), squeeze=False)
        for i, s in enumerate(nulls):
            sub = A[A.scenario == s]
            dot_panel(axes[i, 0], sub, "any_fp_0.1", None,
                      f"{SCEN_LABEL[s]}: datasets with any false call", (-0.02, 1.02))
            dot_panel(axes[i, 1], sub, "null_p_lt_0.05", 0.05, "fraction of p < 0.05 (nominal 0.05)", (0, 0.2))
            axes[i, 1].set_yticklabels([])
        fig.tight_layout()
        fig.savefig(out / "fig3_global_null.png", dpi=160)
        plt.close(fig)

    # compact markdown tables
    def md(df: pd.DataFrame) -> str:
        return df.to_markdown(index=False, floatfmt=".3f") if hasattr(df, "to_markdown") else df.to_string()
    lines = ["# Simulation summary (mean over replicates; sd in simulation_summary.tsv)\n"]
    for s in nonnull + nulls:
        sub = A[A.scenario == s].set_index("method").reindex(ORDER).dropna(how="all").reset_index()
        keep = ["method", "n_reps", "fdp_0.1_mean", "tpr_0.1_mean", "fdp_0.05_mean", "tpr_0.05_mean",
                "auroc_mean", "auprc_mean", "null_p_lt_0.05_mean", "null_iso_p_lt_0.01_mean",
                "null_noniso_p_lt_0.01_mean", "rmse_db_mean", "any_fp_0.1_mean", "fp_0.1_mean"]
        keep = [k for k in keep if k in sub.columns]
        lines.append(f"\n## {SCEN_LABEL[s]} (`{s}`)\n")
        lines.append(sub[keep].round(3).to_string(index=False))
    (out / "simulation_tables.txt").write_text("\n".join(lines))

    if a.real:
        r = pd.read_csv(Path(a.real) / "summary.tsv", sep="\t")
        r.to_csv(out / "real_summary.tsv", sep="\t", index=False)
    if a.scaling and (Path(a.scaling) / "scaling.tsv").exists():
        s = pd.read_csv(Path(a.scaling) / "scaling.tsv", sep="\t")
        s.to_csv(out / "scaling_summary.tsv", sep="\t", index=False)
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.6))
        for ax, col, ttl in ((axes[0], "fit_sec", "fit time, seconds (excl. start-up)"),
                             (axes[1], "maxrss_mb", "peak memory (MB)")):
            for m, g in s.groupby("method"):
                g = g.sort_values("n_tested")
                c = FOCAL.get(m, GREY)
                ax.plot(g.n_tested, g[col], color=c, lw=2 if m in FOCAL else 1, marker="o", ms=4,
                        ls="-" if m in FOCAL or m.startswith("dart") else (0, (3, 2)),
                        label=LABEL.get(m, m))
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlabel("windows tested", fontsize=8, color=INK2)
            ax.set_title(ttl, fontsize=9, color=INK, loc="left")
            style(ax)
            ax.grid(axis="y", color=GRID, lw=0.8)
        h, l = axes[0].get_legend_handles_labels()
        fig.legend(h, l, loc="lower center", ncol=4, fontsize=7, frameon=False)
        fig.tight_layout(rect=(0, 0.16, 1, 1))
        fig.savefig(out / "fig4_scaling.png", dpi=160)
        plt.close(fig)


if __name__ == "__main__":
    main()
