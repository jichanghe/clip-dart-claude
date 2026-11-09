# PUF60 wild type vs L140P (GSE280898 eCLIP, GSE280897 rMATS)

Relabelling: in GEO/ENA, the runs titled "V5 IP" (SRR31195386, SRR31195384) are the V5-tagged wild-type PUF60 IPs and the runs
titled "WT-PUF60-V5 IP" (SRR31195394, SRR31195392) are the V5 IPs of untagged cells. Evidence: (1) the "V5 IP" runs correlate
with endogenous PUF60 eCLIP (r = 0.77) and carry its 3' splice-site signature (10% of the top 5,000 intronic windows vs 0.8-1.0%);
the "WT-PUF60-V5 IP" runs look like input (r = 0.65 with input); (2) the authors' Skipper table named "V5" matches the "V5 IP"
runs (Spearman 0.79) and has the strongest 3' splice-site signal (64.5% of its top 5,000 windows within 100 nt of a 3'SS), as the
paper reports for wild-type PUF60; (3) "V5 IN" (SRR31195362, SRR31195360) is then the wild-type arm's input, so the design is
complete. See samplesheet_relabelled.tsv.

Files: score_truth.tsv (all methods; RNA-seq and sequence truths), calls_on_input_shifts.tsv, shift_summary_*.json, truth_rmats.tsv.gz.
