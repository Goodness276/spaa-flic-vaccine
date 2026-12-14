import os
import subprocess
import pandas as pd
import numpy as np
from Bio import SeqIO, AlignIO

os.makedirs("results/P1/refined", exist_ok=True)

df = pd.read_csv("results/P1/pilin_presence_absence.tsv", sep="\t")

# Deduplicate GCA_ / GCF_ assembly pairs (prefer GCF_ RefSeq when both exist)
df["asm_num"] = df["accession"].str.replace(r"^GC[AF]_", "", regex=True)
df["is_gcf"] = df["accession"].str.startswith("GCF_")
df = df.sort_values(["asm_num", "is_gcf"], ascending=[True, False]).drop_duplicates("asm_num").copy()

# Exact country matching for West Africa (avoids "somalia" matching "mali")
west_africa_countries = {
    "nigeria", "ghana", "senegal", "benin", "togo", "mali", "niger",
    "cameroon", "ivory coast", "cote d'ivoire", "burkina faso", "guinea",
    "sierra leone", "liberia", "gambia", "mauritania", "cape verde", "guinea-bissau"
}
def check_wa(loc):
    if pd.isna(loc):
        return False
    country = str(loc).split(":")[0].strip().lower()
    return country in west_africa_countries

df["is_west_africa"] = df["geo_location"].apply(check_wa)
df["is_nigeria"] = df["geo_location"].fillna("").str.split(":").str[0].str.strip().str.lower() == "nigeria"

summary_rows = []
for pilin in ["SpaA", "SpaD", "SpaH"]:
    def true_status(row):
        if row[f"{pilin}_status"] == "intact" and row[f"{pilin}_pident"] >= 60.0:
            return "intact_ortholog"
        elif row[f"{pilin}_status"] == "intact" and row[f"{pilin}_pident"] < 60.0:
            return "paralog_hit(<60%)"
        return row[f"{pilin}_status"]

    df[f"{pilin}_refined_status"] = df.apply(true_status, axis=1)
    orth_accs = set(df[df[f"{pilin}_refined_status"] == "intact_ortholog"]["accession"])

    raw_faa = f"results/P1/hits/{pilin}_intact.faa"
    ref_faa = f"results/P1/refined/{pilin}_orthologs.faa"
    kept_recs = [r for r in SeqIO.parse(raw_faa, "fasta") if r.id in orth_accs]
    SeqIO.write(kept_recs, ref_faa, "fasta")

    n_orth = len(kept_recs)
    pct_present = round(100.0 * n_orth / len(df), 2) if len(df) else 0.0

    weighted_id = 0.0
    n_clusters = 0
    if n_orth >= 3:
        clu_prefix = f"results/P1/refined/{pilin}_clu"
        tmp_dir = f"results/P1/refined/tmp_{pilin}"
        subprocess.run(["mmseqs", "easy-cluster", ref_faa, clu_prefix, tmp_dir,
                        "--min-seq-id", "0.99", "-c", "0.90", "--cov-mode", "0"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        clu_tsv = pd.read_csv(f"{clu_prefix}_cluster.tsv", sep="\t", header=None, names=["rep", "member"])
        weights = clu_tsv["rep"].value_counts().to_dict()
        n_clusters = len(weights)

        rep_faa = f"{clu_prefix}_rep_seq.fasta"
        aln_faa = f"results/P1/refined/{pilin}_aln.faa"
        trim_faa = f"results/P1/refined/{pilin}_trim.faa"
        subprocess.run(f"mafft --auto --quiet {rep_faa} > {aln_faa}", shell=True, check=True)
        subprocess.run(["trimal", "-in", aln_faa, "-out", trim_faa, "-gt", "0.8"], check=True)

        aln = AlignIO.read(trim_faa, "fasta")
        rep_w = np.array([weights.get(r.id, 1) for r in aln], dtype=float)
        total_w = rep_w.sum()

        start_col = 50 if aln.get_alignment_length() > 150 else 0
        end_col = aln.get_alignment_length() - 35 if aln.get_alignment_length() > 150 else aln.get_alignment_length()

        site_cons = []
        for col_idx in range(start_col, end_col):
            col_chars = [aln[i, col_idx] for i in range(len(aln))]
            aa_weights = {}
            for ch, w in zip(col_chars, rep_w):
                if ch != "-":
                    aa_weights[ch] = aa_weights.get(ch, 0.0) + w
            if aa_weights:
                site_cons.append(max(aa_weights.values()) / total_w)
        weighted_id = round(100.0 * np.mean(site_cons), 2) if site_cons else 0.0

    tox_pos = df[df["tox_status"] == "tox+"]
    tox_neg = df[df["tox_status"] == "tox-"]
    wa_df = df[df["is_west_africa"]]
    ng_df = df[df["is_nigeria"]]

    pct_tox_pos = round(100.0 * (tox_pos[f"{pilin}_refined_status"] == "intact_ortholog").sum() / len(tox_pos), 2) if len(tox_pos) else 0.0
    pct_tox_neg = round(100.0 * (tox_neg[f"{pilin}_refined_status"] == "intact_ortholog").sum() / len(tox_neg), 2) if len(tox_neg) else 0.0
    pct_wa = round(100.0 * (wa_df[f"{pilin}_refined_status"] == "intact_ortholog").sum() / len(wa_df), 2) if len(wa_df) else np.nan
    pct_ng = round(100.0 * (ng_df[f"{pilin}_refined_status"] == "intact_ortholog").sum() / len(ng_df), 2) if len(ng_df) else np.nan

    gate_pass = (pct_present >= 90.0) and (weighted_id >= 90.0)
    summary_rows.append({
        "Pilin": pilin,
        "Unique_Assemblies": len(df),
        "Intact_Orthologs": n_orth,
        "Global_Presence_%": pct_present,
        "99%_Clusters": n_clusters,
        "Weighted_Mature_Identity_%": weighted_id,
        "Tox+_Presence_%": pct_tox_pos,
        "Tox-_Presence_%": pct_tox_neg,
        "West_Africa_N": len(wa_df),
        "West_Africa_Presence_%": pct_wa,
        "Nigeria_N": len(ng_df),
        "Nigeria_Presence_%": pct_ng,
        "Gate_1_Pass": "PASS" if gate_pass else "FAIL"
    })

df.drop(columns=["asm_num", "is_gcf"]).to_csv("results/P1/refined/pilin_presence_absence_refined.tsv", sep="\t", index=False)
df_sum = pd.DataFrame(summary_rows)
df_sum.to_csv("results/P1/refined/gate1_summary_refined.tsv", sep="\t", index=False)

report_md = f"""# Phase 1 Refined Report: Deduplicated Ortholog Survey & Gate 1 Evaluation
**Unique QC-Filtered Assemblies Evaluated:** {len(df)} (after deduplicating GCA_/GCF_ pairs; tox+: {(df['tox_status']=='tox+').sum()}, tox-: {(df['tox_status']=='tox-').sum()})  
**West Africa Genomes:** {df['is_west_africa'].sum()} (Niger, Gambia) | **Nigeria Genomes:** {df['is_nigeria'].sum()}  
**Ortholog Filter:** >=60% amino-acid identity, 90-110% length coverage, zero internal stop codons (excludes cross-pilin paralogs).

## Refined Gate 1 Summary Table
{df_sum.to_markdown(index=False)}
"""

with open("results/P1/refined/gate1_report_refined.md", "w") as f:
    f.write(report_md)

print("\n" + "="*70)
print(report_md)
print("="*70)
