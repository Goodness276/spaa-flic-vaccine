import os
import glob
import subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
import pandas as pd
import numpy as np
from Bio import SeqIO, AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

os.makedirs("results/P1/blast_db", exist_ok=True)
os.makedirs("results/P1/hits", exist_ok=True)
os.makedirs("results/P1/aln", exist_ok=True)
os.makedirs("results/P1/trees", exist_ok=True)

# Fetch diphtheria toxin reference (P00588) to classify tox+ vs tox- genomes
subprocess.run("curl -s https://rest.uniprot.org/uniprotkb/P00588.fasta > data/refs/Tox_ref.faa", shell=True, check=True)
subprocess.run("cat data/refs/pilins_ref.faa data/refs/Tox_ref.faa > data/refs/all_queries.faa", shell=True, check=True)

ID_MAP = {
    "Q6NF81": "SpaA",
    "Q6NK05": "SpaD",
    "Q6NEP5": "SpaH",
    "P00588": "Tox"
}

# Load metadata and apply genome QC (1.5 - 3.5 Mb expected for C. diphtheriae, N50 >= 10 kb)
meta = pd.read_csv("results/P1/genome_metadata_raw.tsv", sep="\t")
meta.columns = [c.strip().lower().replace(" ", "_") for c in meta.columns]
len_col = [c for c in meta.columns if "total_sequence_length" in c][0]
n50_col = [c for c in meta.columns if "contig_n50" in c][0]
acc_col = [c for c in meta.columns if "accession" in c][0]
geo_col = [c for c in meta.columns if "geographic_location" in c][0]

meta_qc = meta[(meta[len_col] >= 1_500_000) & (meta[len_col] <= 3_500_000) & (meta[n50_col] >= 10_000)].copy()
meta_qc.to_csv("results/P1/genome_metadata_qc.tsv", sep="\t", index=False)
print(f"Genomes passing assembly QC: {len(meta_qc)} / {len(meta)}")

fna_map = {}
for fna in glob.glob("data/raw/cdiphtheriae_ncbi/ncbi_dataset/data/GC*/*.fna"):
    acc = os.path.basename(os.path.dirname(fna))
    fna_map[acc] = fna

def process_genome(row_dict):
    acc = row_dict[acc_col]
    fna = fna_map.get(acc)
    if not fna:
        return None
    db_prefix = f"results/P1/blast_db/{acc}"
    blast_out = f"results/P1/blast_db/{acc}.tsv"
    if not os.path.exists(blast_out):
        subprocess.run(["makeblastdb", "-in", fna, "-dbtype", "nucl", "-out", db_prefix],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        subprocess.run([
            "tblastn", "-query", "data/refs/all_queries.faa", "-db", db_prefix,
            "-evalue", "1e-10", "-max_target_seqs", "5",
            "-outfmt", "6 qseqid sseqid pident length qlen slen sstart send sframe sseq",
            "-out", blast_out
        ], check=True)

    best = {}
    if os.path.exists(blast_out) and os.path.getsize(blast_out) > 0:
        df_b = pd.read_csv(blast_out, sep="\t", header=None,
                           names=["qseqid", "sseqid", "pident", "length", "qlen", "slen", "sstart", "send", "sframe", "sseq"])
        for _, b in df_b.iterrows():
            uacc = b["qseqid"].split("|")[1]
            target = ID_MAP[uacc]
            cov = b["length"] / b["qlen"]
            if target not in best or (cov * b["pident"]) > (best[target]["cov"] * best[target]["pident"]):
                best[target] = {
                    "pident": b["pident"],
                    "cov": cov,
                    "sseq": str(b["sseq"]).replace("-", ""),
                    "sframe": b["sframe"]
                }

    geo = str(row_dict[geo_col]) if pd.notna(row_dict[geo_col]) else "Unknown"
    is_nigeria = "nigeria" in geo.lower()
    west_africa_terms = [
        "nigeria", "ghana", "senegal", "benin", "togo", "mali", "niger",
        "cameroon", "ivory coast", "cote d'ivoire", "burkina", "guinea",
        "sierra leone", "liberia", "gambia"
    ]
    is_west_africa = any(w in geo.lower() for w in west_africa_terms)

    rec_row = {
        "accession": acc,
        "geo_location": geo,
        "is_nigeria": is_nigeria,
        "is_west_africa": is_west_africa,
        "tox_status": "tox+" if ("Tox" in best and best["Tox"]["cov"] >= 0.80 and best["Tox"]["pident"] >= 80.0) else "tox-"
    }

    seqs_found = {}
    for pilin in ["SpaA", "SpaD", "SpaH"]:
        if pilin not in best:
            rec_row[f"{pilin}_status"] = "absent"
            rec_row[f"{pilin}_pident"] = 0.0
            rec_row[f"{pilin}_cov"] = 0.0
        else:
            hit = best[pilin]
            seq_aa = hit["sseq"]
            has_internal_stop = "*" in seq_aa[:-1]
            cov = hit["cov"]
            if 0.90 <= cov <= 1.10 and not has_internal_stop:
                status = "intact"
                seqs_found[pilin] = SeqRecord(Seq(seq_aa.rstrip("*")), id=acc, description=f"{geo}|{rec_row['tox_status']}")
            elif has_internal_stop:
                status = "pseudogene_stop"
            else:
                status = "partial_or_frameshift"
            rec_row[f"{pilin}_status"] = status
            rec_row[f"{pilin}_pident"] = round(hit["pident"], 2)
            rec_row[f"{pilin}_cov"] = round(cov * 100, 2)

    return rec_row, seqs_found

print("Running parallel tBLASTn across QC-filtered genomes...")
records = []
intact_seqs = {"SpaA": [], "SpaD": [], "SpaH": []}
rows_list = meta_qc.to_dict(orient="records")

with ProcessPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
    futures = [ex.submit(process_genome, r) for r in rows_list]
    done_cnt = 0
    for fut in as_completed(futures):
        res = fut.result()
        done_cnt += 1
        if done_cnt % 250 == 0 or done_cnt == len(rows_list):
            print(f"  Processed {done_cnt}/{len(rows_list)} genomes...")
        if res is not None:
            rec_row, seqs_found = res
            records.append(rec_row)
            for p, srec in seqs_found.items():
                intact_seqs[p].append(srec)

df_res = pd.DataFrame(records).sort_values("accession")
df_res.to_csv("results/P1/pilin_presence_absence.tsv", sep="\t", index=False)

summary_stats = []
for pilin in ["SpaA", "SpaD", "SpaH"]:
    faa_path = f"results/P1/hits/{pilin}_intact.faa"
    SeqIO.write(intact_seqs[pilin], faa_path, "fasta")
    n_intact = len(intact_seqs[pilin])
    pct_present = round(100.0 * n_intact / len(df_res), 2) if len(df_res) > 0 else 0.0

    weighted_id = 0.0
    n_clusters = 0
    if n_intact >= 3:
        clu_prefix = f"results/P1/hits/{pilin}_clu"
        tmp_dir = f"results/P1/hits/tmp_{pilin}"
        subprocess.run(["mmseqs", "easy-cluster", faa_path, clu_prefix, tmp_dir,
                        "--min-seq-id", "0.99", "-c", "0.90", "--cov-mode", "0"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        clu_tsv = pd.read_csv(f"{clu_prefix}_cluster.tsv", sep="\t", header=None, names=["rep", "member"])
        weights = clu_tsv["rep"].value_counts().to_dict()
        n_clusters = len(weights)

        rep_faa = f"{clu_prefix}_rep_seq.fasta"
        aln_faa = f"results/P1/aln/{pilin}_aln.faa"
        trim_faa = f"results/P1/aln/{pilin}_trim.faa"
        subprocess.run(f"mafft --auto --quiet {rep_faa} > {aln_faa}", shell=True, check=True)
        subprocess.run(["trimal", "-in", aln_faa, "-out", trim_faa, "-gt", "0.8"], check=True)

        aln = AlignIO.read(trim_faa, "fasta")
        rep_ids = [r.id for r in aln]
        rep_w = np.array([weights.get(rid, 1) for rid in rep_ids], dtype=float)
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

        if n_clusters >= 4:
            subprocess.run(["iqtree", "-s", trim_faa, "-m", "LG+G", "-B", "1000", "-T", "AUTO",
                            "-pre", f"results/P1/trees/{pilin}"],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

    tox_pos = df_res[df_res["tox_status"] == "tox+"]
    tox_neg = df_res[df_res["tox_status"] == "tox-"]
    wa_df = df_res[df_res["is_west_africa"]]
    ng_df = df_res[df_res["is_nigeria"]]

    pct_tox_pos = round(100.0 * (tox_pos[f"{pilin}_status"] == "intact").sum() / len(tox_pos), 2) if len(tox_pos) else 0.0
    pct_tox_neg = round(100.0 * (tox_neg[f"{pilin}_status"] == "intact").sum() / len(tox_neg), 2) if len(tox_neg) else 0.0
    pct_wa = round(100.0 * (wa_df[f"{pilin}_status"] == "intact").sum() / len(wa_df), 2) if len(wa_df) else np.nan
    pct_ng = round(100.0 * (ng_df[f"{pilin}_status"] == "intact").sum() / len(ng_df), 2) if len(ng_df) else np.nan

    gate_pass = (pct_present >= 90.0) and (weighted_id >= 90.0)
    summary_stats.append({
        "Pilin": pilin,
        "Total_QC_Genomes": len(df_res),
        "Intact_Count": n_intact,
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

df_sum = pd.DataFrame(summary_stats)
df_sum.to_csv("results/P1/gate1_summary.tsv", sep="\t", index=False)

spaa_row = df_sum[df_sum["Pilin"] == "SpaA"].iloc[0]
passing_pilins = df_sum[df_sum["Gate_1_Pass"] == "PASS"]["Pilin"].tolist()

if spaa_row["Gate_1_Pass"] == "PASS":
    decision = "GO: SpaA passes Gate 1 (>=90% presence and >=90% weighted mature identity). Proceed to Phase 2 with SpaA."
elif len(passing_pilins) > 0:
    decision = f"SWITCH OR ADD: SpaA failed Gate 1, but {', '.join(passing_pilins)} passed. Consult supervisor to switch/add antigen before Phase 2."
else:
    decision = "STOP / REVIEW: None of SpaA, SpaD, or SpaH met both >=90% presence and >=90% weighted identity. Review lineage-specific conservation before proceeding."

report_md = f"""# Phase 1 Report: Pilin Target Conservation & Gate 1 Evaluation
**Organism:** *Corynebacterium diphtheriae* (NCBI Taxon 1717)  
**Total Downloaded Assemblies:** {len(meta)}  
**QC-Filtered Genomes Evaluated:** {len(df_res)} (tox+: {(df_res['tox_status']=='tox+').sum()}, tox-: {(df_res['tox_status']=='tox-').sum()})  
**West Africa Genomes:** {df_res['is_west_africa'].sum()} | **Nigeria Genomes:** {df_res['is_nigeria'].sum()}

## Gate 1 Summary Table
{df_sum.to_markdown(index=False)}

## Gate 1 Decision
**{decision}**

## Regional & Epidemiological Notes
- Where Nigeria / West Africa sample counts (`West_Africa_N`, `Nigeria_N`) are small (<10), regional percentages reflect limited public NCBI sequencing representation rather than true regional prevalence.
- Generated files: `results/P1/pilin_presence_absence.tsv`, `results/P1/gate1_summary.tsv`, `results/P1/aln/*_trim.faa`, `results/P1/trees/*.treefile`.
"""

with open("results/P1/gate1_report.md", "w") as f:
    f.write(report_md)

print("\n" + "="*70)
print(report_md)
print("="*70)
