#!/usr/bin/env python3
"""ENCODE eCLIP size-matched inputs (K562 and HepG2) -> per-window input counts -> one small archive.

Only the size-matched input (SMInput) libraries are used: they are what input normalisation acts on, and they
are enough to measure how often a feature's or window's share of input changes between the two cell lines.

Run inside the eclip-counts conda environment (needs pandas, numpy, pysam), with the windows file made by
eclip_pipeline (make_windows.py):

  python encode_input_shift.py select --n 30 --work encode_shift
  python encode_input_shift.py count  --work encode_shift --windows eclip/ref/windows.tsv.gz
  python encode_input_shift.py export --work encode_shift --windows eclip/ref/windows.tsv.gz \
         --dest /mnt/c/Users/jicha/Downloads

select   queries the ENCODE portal for RBPs with released eCLIP in BOTH K562 and HepG2, takes a fixed random
         sample of --n targets (seed 1), and finds the GRCh38 alignment BAM of each experiment's input
         control.  Writes <work>/manifest.tsv and prints the total download size.  Check it before counting.
count    for each manifest row: download the BAM, count crosslink sites per window in both orientations,
         keep the orientation with more sites in gene windows, delete the BAM.  Resumable: finished
         libraries are skipped, so it can be stopped and restarted at any time.
export   writes <dest>/encode_inputs_slim.tar.gz (windows with >= 10 input sites summed over all libraries,
         feature and gene sums over all windows, sample sheet).  Typically a few tens of MB.

Counting follows eclip_pipeline/count_crosslinks.py: crosslink = 1 nt upstream of the informative read's 5'
end; paired-end ENCODE3 libraries use read 2; unmapped/secondary/supplementary/MAPQ 0 reads are skipped.
ENCODE BAMs are already PCR-deduplicated, so no UMI dedup is done.
"""
import argparse
import json
import random
import sys
import tarfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

PORTAL = "https://www.encodeproject.org"
LINES = ("K562", "HepG2")
UA = {"User-Agent": "encode-input-shift/1.0", "Accept": "application/json"}


def get_json(path):
    url = path if path.startswith("http") else PORTAL + path
    for attempt in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                return json.load(r)
        except Exception as e:  # noqa: BLE001
            if attempt == 4:
                raise
            print(f"  retry {url}: {e}", file=sys.stderr)
            time.sleep(5 * (attempt + 1))


def search_experiments(line):
    q = urllib.parse.urlencode([
        ("type", "Experiment"), ("assay_title", "eCLIP"), ("status", "released"),
        ("biosample_ontology.term_name", line), ("format", "json"), ("limit", "all"),
        ("field", "accession"), ("field", "target.label"), ("field", "possible_controls"),
        ("field", "control_type")])
    out = {}
    for e in get_json("/search/?" + q)["@graph"]:
        lab = (e.get("target") or {}).get("label")
        if not lab or e.get("control_type") or not e.get("possible_controls"):
            continue
        ctl = e["possible_controls"][0]
        ctl = ctl["@id"] if isinstance(ctl, dict) else ctl
        out.setdefault(lab, []).append(dict(experiment=e["accession"], control=ctl.strip("/").split("/")[-1]))
    return out


def control_bam(ctl_acc):
    exp = get_json(f"/experiments/{ctl_acc}/?format=json&frame=embedded")
    bams = [f for f in exp.get("files", [])
            if f.get("file_format") == "bam" and f.get("output_type") == "alignments"
            and f.get("assembly") == "GRCh38" and f.get("status") == "released"]
    if not bams:
        return None
    bams.sort(key=lambda f: (not f.get("preferred_default", False), -(f.get("file_size") or 0)))
    f = bams[0]
    return dict(file=f["accession"], url=PORTAL + f["href"], size_gb=round((f.get("file_size") or 0) / 1e9, 2),
                run_type=f.get("run_type", ""), n_bams=len(bams))


def cmd_select(a):
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    found = {line: search_experiments(line) for line in LINES}
    shared = sorted(set(found["K562"]) & set(found["HepG2"]))
    print(f"targets with eCLIP in K562: {len(found['K562'])}, HepG2: {len(found['HepG2'])}, both: {len(shared)}")
    random.Random(1).shuffle(shared)
    rows = []
    for t in shared:
        if len({r["target"] for r in rows}) >= a.n:
            break
        pair = []
        for line in LINES:
            e = found[line][t][0]
            b = control_bam(e["control"])
            if b is None:
                break
            pair.append(dict(target=t, line=line, experiment=e["experiment"], control=e["control"], **b))
        if len(pair) == 2:
            rows += pair
            print(f"  {t}: {pair[0]['file']} ({pair[0]['size_gb']} GB), {pair[1]['file']} ({pair[1]['size_gb']} GB)")
    m = pd.DataFrame(rows)
    m["lib"] = m["target"] + "_" + m["line"]
    m.to_csv(work / "manifest.tsv", sep="\t", index=False)
    print(f"{m.target.nunique()} targets, {len(m)} input BAMs, {m.size_gb.sum():.0f} GB to download "
          f"(one at a time; each is deleted after counting) -> {work / 'manifest.tsv'}")


def load_index(windows):
    win = pd.read_csv(windows, sep="\t", usecols=["window_id", "chr", "start", "end", "strand"])
    idx = {}
    for (ch, st), g in win.groupby(["chr", "strand"]):
        g = g.sort_values("start")
        idx[(ch, st)] = (g["start"].to_numpy(), g["end"].to_numpy(), g.index.to_numpy())
    return win, idx


def assign(idx, n_win, sites):
    counts = np.zeros(n_win, dtype=np.int64)
    for key, pos in sites.items():
        if key not in idx or not pos:
            continue
        starts, ends, rows = idx[key]
        u, w = np.unique(np.asarray(pos, dtype=np.int64), return_counts=True)
        maxlen = int((ends - starts).max())
        lo = np.searchsorted(starts, u - maxlen, side="right")
        hi = np.searchsorted(starts, u, side="right")
        for k in range(int((hi - lo).max()) if u.size else 0):
            j = lo + k
            ok = j < hi
            jj = np.where(ok, j, 0)
            ok &= (starts[jj] <= u) & (u < ends[jj])
            np.add.at(counts, rows[jj[ok]], w[ok])
    return counts


def count_bam(path, idx, n_win, min_mapq=1):
    import pysam
    sense, anti = {}, {}
    st = dict(total=0, used=0, filtered=0)
    with pysam.AlignmentFile(path, "rb") as bam:
        for r in bam.fetch(until_eof=True):
            st["total"] += 1
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < min_mapq \
                    or (r.is_paired and not r.is_read2):
                st["filtered"] += 1
                continue
            rev = r.is_reverse
            xl = r.reference_end if rev else r.reference_start - 1
            if xl < 0:
                st["filtered"] += 1
                continue
            ch = r.reference_name
            sense.setdefault((ch, "-" if rev else "+"), []).append(xl)
            # opposite orientation: read antisense to the RNA, 5' end of the RNA at the other end of the read
            xa = r.reference_start - 1 if rev else r.reference_end
            if xa >= 0:
                anti.setdefault((ch, "+" if rev else "-"), []).append(xa)
            st["used"] += 1
    cs, ca = assign(idx, n_win, sense), assign(idx, n_win, anti)
    flip = ca.sum() > cs.sum()
    st.update(in_windows_sense=int(cs.sum()), in_windows_antisense=int(ca.sum()), orientation="antisense" if flip else "sense")
    return (ca if flip else cs), st


def download(url, dest):
    tmp = dest.with_suffix(".part")
    for attempt in range(5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA["User-Agent"]})
            with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as fh:
                while True:
                    b = r.read(1 << 22)
                    if not b:
                        break
                    fh.write(b)
            tmp.rename(dest)
            return
        except Exception as e:  # noqa: BLE001
            print(f"  download retry ({e})", file=sys.stderr)
            time.sleep(10 * (attempt + 1))
    raise SystemExit(f"download failed: {url}")


def cmd_count(a):
    work = Path(a.work)
    m = pd.read_csv(work / "manifest.tsv", sep="\t")
    (work / "counts").mkdir(exist_ok=True)
    win, idx = load_index(a.windows)
    for i, r in m.iterrows():
        out = work / "counts" / f"{r.lib}.tsv.gz"
        if out.exists():
            continue
        t0 = time.time()
        bam = work / f"{r.file}.bam"
        print(f"[{i + 1}/{len(m)}] {r.lib}: downloading {r.file} ({r.size_gb} GB)", flush=True)
        if not bam.exists():
            download(r.url, bam)
        c, st = count_bam(bam, idx, len(win))
        nz = c > 0
        pd.DataFrame({"window_id": win.window_id.to_numpy()[nz], r.lib: c[nz]}).to_csv(out, sep="\t", index=False)
        (work / "counts" / f"{r.lib}.stats.json").write_text(json.dumps(st))
        if not a.keep_bams:
            bam.unlink()
        print(f"   {st['used']:,} sites, {st['in_windows_sense']:,} sense / {st['in_windows_antisense']:,} antisense "
              f"in windows -> {st['orientation']}  ({(time.time() - t0) / 60:.1f} min)", flush=True)
    print("COUNT DONE")


def cmd_export(a):
    work = Path(a.work)
    m = pd.read_csv(work / "manifest.tsv", sep="\t")
    done = [r for r in m.itertuples() if (work / "counts" / f"{r.lib}.tsv.gz").exists()]
    if not done:
        raise SystemExit("nothing counted yet")
    win = pd.read_csv(a.windows, sep="\t", usecols=["window_id", "gene_id", "gene_name", "feature_type_top", "feature_id"])
    win = win.drop_duplicates("window_id").reset_index(drop=True)
    pos = pd.Index(win.window_id)
    libs = [r.lib for r in done]
    X = np.zeros((len(win), len(libs)), dtype=np.int32)  # one preallocated matrix, filled column by column
    stats = []
    t0 = time.time()
    for j, r in enumerate(done):
        c = pd.read_csv(work / "counts" / f"{r.lib}.tsv.gz", sep="\t")
        k = pos.get_indexer(c["window_id"])
        ok = k >= 0
        X[k[ok], j] = c[r.lib].to_numpy()[ok]
        stats.append(dict(lib=r.lib, **json.loads((work / "counts" / f"{r.lib}.stats.json").read_text())))
        print(f"  loaded {j + 1}/{len(done)} {r.lib} ({time.time() - t0:.0f} s)", flush=True)
    M = pd.concat([win, pd.DataFrame(X, columns=libs)], axis=1)
    print("  writing tables ...", flush=True)
    out = work / "encode_inputs_slim"; out.mkdir(exist_ok=True)
    M.groupby("feature_id")[libs].sum().to_csv(out / "input_sums_feature.tsv.gz", sep="\t")
    M.groupby("gene_id")[libs].sum().to_csv(out / "input_sums_gene.tsv.gz", sep="\t")
    keep = M[libs].sum(axis=1) >= a.min_total
    M.loc[keep, ["window_id", "gene_id", "gene_name", "feature_type_top", "feature_id"] + libs].to_csv(
        out / "windows_input_counts.tsv.gz", sep="\t", index=False)
    s = m[m.lib.isin(libs)].merge(pd.DataFrame(stats), on="lib")
    s.to_csv(out / "samplesheet.tsv", sep="\t", index=False)
    dest = Path(a.dest) / "encode_inputs_slim.tar.gz"
    with tarfile.open(dest, "w:gz") as tf:
        tf.add(out, arcname="encode_inputs_slim")
    print(f"{len(libs)} libraries ({s.target.nunique()} targets), {int(keep.sum()):,} windows -> {dest} "
          f"({dest.stat().st_size / 1e6:.1f} MB)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("select"); s.add_argument("--n", type=int, default=30); s.add_argument("--work", required=True)
    s.set_defaults(f=cmd_select)
    c = sub.add_parser("count"); c.add_argument("--work", required=True); c.add_argument("--windows", required=True)
    c.add_argument("--keep-bams", action="store_true"); c.set_defaults(f=cmd_count)
    e = sub.add_parser("export"); e.add_argument("--work", required=True); e.add_argument("--windows", required=True)
    e.add_argument("--dest", required=True); e.add_argument("--min-total", type=int, default=10)
    e.set_defaults(f=cmd_export)
    a = ap.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
