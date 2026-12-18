"""Merge per-library window counts (one <SRR>.counts.tsv per library, same window order) into one matrix,
keeping windows with >= 20 reads summed over libraries.  usage: python3 s6_matrix.py COUNTS_DIR"""
import gzip, glob, os, sys
d = sys.argv[1]
files = sorted(glob.glob(f"{d}/SRR*.counts.tsv"))
names = [os.path.basename(f).split(".")[0] for f in files]
hs = [open(f) for f in files]
for h in hs: h.readline()
out = gzip.open(f"{d}/puf60_window_counts_min20.tsv.gz", "wt")
out.write("window_id\t" + "\t".join(names) + "\n")
n = kept = 0
for lines in zip(*hs):
    parts = [l.rstrip("\n").split("\t") for l in lines]
    wid = parts[0][0]
    if any(p[0] != wid for p in parts): sys.exit(f"window order differs at line {n+2}")
    v = [int(p[1]) for p in parts]
    n += 1
    if sum(v) >= 20:
        kept += 1; out.write(wid + "\t" + "\t".join(map(str, v)) + "\n")
out.close()
print(n, "windows read,", kept, "kept,", len(names), "libraries")
