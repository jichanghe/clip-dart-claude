# PUF60 wild type vs L140P (GSE280898 eCLIP, GSE280897 rMATS)

Relabelling: in GEO/ENA, the runs titled "V5 IP" (SRR31195386, SRR31195384) are the V5-tagged wild-type PUF60 IPs and the runs
titled "WT-PUF60-V5 IP" (SRR31195394, SRR31195392) are the V5 IPs of untagged cells. Evidence (Supplementary Figure S6, benchmark/figures/figS6.py): (1) the "V5 IP" runs correlate with endogenous PUF60 eCLIP
from the same cells (r = 0.73-0.79) and carry its 3' splice-site signature (12.1% of their top 5,000 intronic windows end 0-50 nt
upstream of a 3'SS, vs 14.6% for endogenous PUF60 and 0.8% for the "WT-PUF60-V5 IP" runs, which correlate 0.29-0.32 with
endogenous PUF60 and 0.50-0.58 with input); (2) the authors' Skipper table named "V5" matches the "V5 IP" runs (Spearman 0.62,
vs 0.27 for the "WT-PUF60-V5 IP" runs) and has the strongest 3' splice-site signal (42% of its top 5,000 windows end 0-100 nt
upstream of a 3'SS, vs 12% for "WT-PUF60" and 6% for "L140P"), as the paper reports for wild-type PUF60; the "L140P" table
matches the L140P runs (0.63); (3) "V5 IN" (SRR31195362, SRR31195360) is then the wild-type arm's input, so the design is
complete. See samplesheet_relabelled.tsv.

Files: score_truth.tsv (all methods; RNA-seq and sequence truths), calls_on_input_shifts.tsv, shift_summary_*.json, truth_rmats.tsv.gz.
