"""Genomic sequence at every annotated 3' splice site (standard library only; run where the genome is).

usage: python3 splice_site_context.py GENOME.fa(.fai beside it) GENCODE.gtf.gz OUT.tsv.gz
Writes chr, strand, ss3 (0-based first transcribed base of the exon that follows an intron), the last 20 nt of the
intron (transcript orientation) and the first 3 nt of the exon. Used in the manuscript with GRCh38 primary assembly and
GENCODE v49 (409,907 sites).
"""
import collections
import gzip
import sys

fa_f, gtf_f, out_f = sys.argv[1:4]
fai = {l.split("\t")[0]: tuple(int(x) for x in l.split("\t")[1:5]) for l in open(fa_f + ".fai")}
fa = open(fa_f, "rb")


def seq(c, s, e):
    ln, off, lb, lw = fai[c]; s = max(s, 0); e = min(e, ln); out = []
    for p in range(s, e):
        fa.seek(off + (p // lb) * lw + p % lb); out.append(fa.read(1))
    return b"".join(out).decode().upper()


rc = str.maketrans("ACGTN", "TGCAN")
ex = collections.defaultdict(list)
for l in gzip.open(gtf_f, "rt"):
    if l[0] == "#":
        continue
    f = l.split("\t")
    if f[2] != "exon":
        continue
    ex[f[8].split('transcript_id "')[1].split('"')[0]].append((f[0], f[6], int(f[3]), int(f[4])))
seen = set(); n = 0
with gzip.open(out_f, "wt") as o:
    o.write("chr\tstrand\tss3\tintron_end20\texon_start3\n")
    for E in ex.values():
        E.sort(key=lambda x: x[2]); c, st = E[0][0], E[0][1]
        if c not in fai:
            continue
        for (_, _, s, e) in (E[1:] if st == "+" else E[:-1]):
            ss3 = s - 1 if st == "+" else e - 1
            if (c, st, ss3) in seen:
                continue
            seen.add((c, st, ss3))
            if st == "+":
                up, dn = seq(c, ss3 - 20, ss3), seq(c, ss3, ss3 + 3)
            else:
                up = seq(c, ss3 + 1, ss3 + 21).translate(rc)[::-1]; dn = seq(c, ss3 - 2, ss3 + 1).translate(rc)[::-1]
            o.write(f"{c}\t{st}\t{ss3}\t{up}\t{dn}\n"); n += 1
print("3prime splice sites written:", n)
