"""Sum per-library, strand-specific bigWig tracks into the 100-nt windows.

usage: python3 tracks_to_windows.py WINDOWS.tsv.gz MANIFEST.tsv MODE OUTDIR

MANIFEST.tsv columns: srr, protein, condition, assay (IP|input), replicate, pos_bw, neg_bw
MODE
  crosslink  tracks hold raw crosslink-site counts per nucleotide (Skipper 'unscaled' bigWigs, e.g. GSE220185);
             window count = sum of the track over the window.
  coverage   tracks hold read coverage scaled to reads per million (e.g. GSE164666 '*.norm.{pos,neg}.bw').
             The scale s = 1e6/N is the smallest non-zero |value|; N reads = 1e6/s; integer coverage = |value|/s.
             window count = round(window coverage / mean aligned read length), with
             mean read length = total integer coverage / N.  These are approximate read counts, not crosslink sites.
Writes OUTDIR/counts.npy (windows x libraries, int32, row order of WINDOWS) and OUTDIR/samplesheet.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

win_f, man_f, mode, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
assert mode in ("crosslink", "coverage")
out.mkdir(parents=True, exist_ok=True)
W = pd.read_csv(win_f, sep="\t", usecols=["chr", "start", "end", "strand"],
                dtype={"chr": "category", "start": np.int64, "end": np.int64, "strand": "category"})
st, en = W.start.values.astype(float), W.end.values.astype(float)
grp = {k: np.asarray(ix) for k, ix in W.groupby(["chr", "strand"], observed=True).indices.items()}
man = pd.read_csv(man_f, sep="\t")


def cum(iv, scale):
    a = np.array(iv, dtype=np.float64)
    s, e, v = a[:, 0], a[:, 1], np.abs(a[:, 2]) / scale
    return s, e, v, np.concatenate([[0], np.cumsum(v * (e - s))])


def cum_at(x, S):
    s, e, v, full = S
    k = np.searchsorted(s, x, side="left") - 1
    out_ = np.zeros(len(x)); ok = k >= 0; kk = k[ok]
    out_[ok] = full[kk] + v[kk] * (np.minimum(x[ok], e[kk]) - s[kk])
    return out_


def track_scale(bws):
    m = np.inf
    for b in bws:
        for c in ("chr1", "chr2"):
            iv = b.intervals(c, 0, 50_000_000)
            if iv:
                v = np.abs(np.array(iv)[:, 2]); v = v[v > 0]
                if v.size:
                    m = min(m, v.min())
    return m


cols, meta = [], []
for r in man.itertuples():
    b = {"+": pyBigWig.open(r.pos_bw), "-": pyBigWig.open(r.neg_bw)}
    scale = 1.0 if mode == "crosslink" else track_scale(b.values())
    acc = np.zeros(len(W)); tot = 0.0
    for sd in "+-":
        for c in b[sd].chroms():
            iv = b[sd].intervals(c)
            if not iv:
                continue
            S = cum(iv, scale); tot += S[3][-1]
            ix = grp.get((c, sd))
            if ix is not None:
                acc[ix] = cum_at(en[ix], S) - cum_at(st[ix], S)
    if mode == "crosslink":
        cnt = np.rint(acc).astype(np.int32); reads, rl = int(round(tot)), np.nan
    else:
        reads = 1e6 / scale; rl = tot / reads
        cnt = np.rint(acc / rl).astype(np.int32)
    cols.append(cnt)
    meta.append(dict(srr=r.srr, protein=r.protein, condition=r.condition, assay=r.assay, replicate=r.replicate,
                     total=int(round(reads)), mean_read_len=round(rl, 1), total_in_windows=int(cnt.sum())))
    print(meta[-1], flush=True)
np.save(out / "counts.npy", np.column_stack(cols))
pd.DataFrame(meta).to_csv(out / "samplesheet.tsv", sep="\t", index=False)
