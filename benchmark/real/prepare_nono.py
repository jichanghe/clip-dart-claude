"""Convert the public Flipper/Skipper NONO eCLIP example (chr22, DMSO vs 10R,
2 IP + 2 size-matched-input replicates per condition) into CLIP-DART input.

Source: https://github.com/YeoLab/flipper  (example/example_skipper_run)

Usage: python prepare_nono.py <flipper_repo_dir> <out_dir>
Writes counts.tsv, samples.tsv and, for reference, Flipper's shipped
example result table (all_windows.tsv) copied unchanged.
"""
import shutil
import sys
from pathlib import Path

import pandas as pd


def main(repo: str, out: str) -> None:
    repo, out = Path(repo), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    run = repo / "example" / "example_skipper_run"
    tab = run / "secondary_results" / "counts" / "genome" / "tables"
    d = pd.read_csv(tab / "DMSO.tsv.gz", sep="\t")
    t = pd.read_csv(tab / "10R.tsv.gz", sep="\t")
    keycols = ["chr", "start", "end", "name", "strand"]
    m = d.merge(t.drop(columns=["score", "gc"]), on=keycols, how="inner")
    anno = pd.read_csv(run / "example_anno.tsv.gz", sep="\t",
                       usecols=["name", "gene_id", "gene_name", "base_feature_id", "feature_type_top"])
    m = m.merge(anno, on="name", how="inner")
    sample_cols = [c for c in m.columns if "_IP_" in c or "_IN_" in c]
    counts = m[["name", "gene_id", "gene_name", "base_feature_id", "feature_type_top",
                "chr", "start", "end", "strand"] + sample_cols].rename(columns={"name": "window_id"})
    counts["window_id"] = counts["window_id"].astype(str)
    counts.to_csv(out / "counts.tsv", sep="\t", index=False)
    rows = []
    for c in sample_cols:
        cond, assay, rep = c.split("_")
        rows.append({"sample": c, "condition": cond, "assay": assay, "replicate": int(rep)})
    pd.DataFrame(rows).to_csv(out / "samples.tsv", sep="\t", index=False)
    shipped = repo / "example" / "example_output" / "tables" / "all_windows.tsv"
    if shipped.exists():
        shutil.copy(shipped, out / "flipper_shipped_all_windows.tsv")
    print(f"{len(counts)} windows, {counts.gene_id.nunique()} genes, samples: {sample_cols}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
