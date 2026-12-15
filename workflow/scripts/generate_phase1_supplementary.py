#!/usr/bin/env python3
"""
Fetch full NCBI Datasets v2 BioSample/assembly metadata and merge with Phase 1
refined pilin ortholog calls to generate Supplementary Tables S1, S2, and S3.
"""
import glob
import json
import os
import re
import time
import urllib.request
import pandas as pd


def main():
    os.makedirs("results/P1/supplementary", exist_ok=True)

    accs = set()
    for path in glob.glob("results/P1/**/*.tsv", recursive=True) + glob.glob("results/P1/**/*.csv", recursive=True):
        if "supplementary" in path:
            continue
        with open(path, encoding="utf-8", errors="ignore") as f:
            accs.update(re.findall(r"GC[AF]_\d+\.\d+", f.read()))
    accs = sorted(accs)

    records = []
    batch_size = 200
    for i in range(0, len(accs), batch_size):
        batch = accs[i:i + batch_size]
        url = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/dataset_report"
        payload = json.dumps({"accessions": batch, "page_size": 1000}).encode("utf-8")
        req = urllib.request.Request(
            url, data=payload,
            headers={"Content-Type": "application/json", "Accept": "application/json"}
        )
        with urllib.request.urlopen(req, timeout=60) as resp:
            data = json.loads(resp.read().decode("utf-8"))

        for rep in data.get("reports", []):
            org = rep.get("organism", {})
            infraspec = org.get("infraspecific_names", {})
            asm_info = rep.get("assembly_info", {})
            asm_stats = rep.get("assembly_stats", {})
            biosample = asm_info.get("biosample", {})
            attrs = {a.get("name", "").lower(): a.get("value", "") for a in biosample.get("attributes", [])}
            geo_raw = attrs.get("geo_loc_name", "") or attrs.get("geographic location (country and/or sea)", "")
            country = geo_raw.split(":")[0].strip() if geo_raw else "Missing"

            records.append({
                "assembly_accession": rep.get("accession", ""),
                "paired_accession": rep.get("paired_accession", ""),
                "bioproject": asm_info.get("bioproject_accession", ""),
                "biosample": biosample.get("accession", ""),
                "organism_name": org.get("organism_name", ""),
                "strain": infraspec.get("strain", "") or infraspec.get("isolate", "") or attrs.get("strain", "") or attrs.get("isolate", ""),
                "country": country,
                "geo_loc_full": geo_raw,
                "collection_date": attrs.get("collection_date", ""),
                "host": attrs.get("host", ""),
                "isolation_source": attrs.get("isolation_source", ""),
                "assembly_level": asm_info.get("assembly_level", ""),
                "submission_date": asm_info.get("release_date", ""),
                "submitter": asm_info.get("submitter", ""),
                "total_sequence_length": asm_stats.get("total_sequence_length", ""),
                "number_of_contigs": asm_stats.get("number_of_contigs", ""),
                "contig_n50": asm_stats.get("contig_n50", ""),
                "gc_percent": asm_stats.get("gc_percent", "")
            })
        time.sleep(0.35)

    df_meta = pd.DataFrame(records).drop_duplicates(subset=["assembly_accession"])
    df_meta.to_csv("results/P1/supplementary/ncbi_genome_biosample_metadata.tsv", sep="\t", index=False)

    df_ref = pd.read_csv("results/P1/refined/pilin_presence_absence_refined.tsv", sep="\t")
    df_raw = pd.read_csv("results/P1/genome_metadata_raw.tsv", sep="\t")

    west_africa = {
        "Benin", "Burkina Faso", "Cabo Verde", "Cape Verde", "Cote d'Ivoire", "Ivory Coast",
        "Gambia", "The Gambia", "Ghana", "Guinea", "Guinea-Bissau", "Liberia", "Mali",
        "Mauritania", "Niger", "Nigeria", "Senegal", "Sierra Leone", "Togo"
    }

    s1 = pd.merge(df_ref, df_meta, left_on="accession", right_on="assembly_accession", how="left")
    s1["country_recovered"] = s1["country"].fillna("Missing").replace("", "Missing")
    s1["is_nigeria_recovered"] = s1["country_recovered"].str.lower() == "nigeria"
    s1["is_west_africa_recovered"] = s1["country_recovered"].isin(west_africa)

    front_cols = [
        "accession", "paired_accession", "bioproject", "biosample", "organism_name", "strain",
        "country_recovered", "geo_loc_full", "is_west_africa_recovered", "is_nigeria_recovered",
        "collection_date", "host", "isolation_source", "assembly_level",
        "total_sequence_length", "number_of_contigs", "contig_n50", "gc_percent",
        "tox_status", "SpaA_refined_status", "SpaA_pident", "SpaA_cov",
        "SpaD_refined_status", "SpaD_pident", "SpaD_cov",
        "SpaH_refined_status", "SpaH_pident", "SpaH_cov"
    ]
    remaining_cols = [c for c in s1.columns if c not in front_cols]
    s1 = s1[front_cols + remaining_cols]
    s1.to_csv("results/P1/supplementary/Supplementary_Table_S1_Unique_Genomes_1265.tsv", sep="\t", index=False)

    raw_acc_col = df_raw.columns[0]
    s2 = pd.merge(df_raw, df_meta, left_on=raw_acc_col, right_on="assembly_accession", how="left")
    s2["retained_in_unique_1265"] = s2[raw_acc_col].isin(set(df_ref["accession"]))
    s2.to_csv("results/P1/supplementary/Supplementary_Table_S2_All_Retrieved_Assemblies_1923.tsv", sep="\t", index=False)

    geo_summary = (
        s1.groupby("country_recovered", dropna=False)
        .agg(
            Unique_Genomes=("accession", "count"),
            Tox_Positive=("tox_status", lambda x: (x == "tox+").sum()),
            Tox_Negative=("tox_status", lambda x: (x == "tox-").sum()),
            Intact_SpaA=("SpaA_refined_status", lambda x: (x == "intact_ortholog").sum()),
            Intact_SpaD=("SpaD_refined_status", lambda x: (x == "intact_ortholog").sum()),
            Intact_SpaH=("SpaH_refined_status", lambda x: (x == "intact_ortholog").sum()),
        )
        .reset_index()
        .rename(columns={"country_recovered": "Country"})
        .sort_values(by="Unique_Genomes", ascending=False)
    )
    geo_summary["Intact_SpaA_%"] = (geo_summary["Intact_SpaA"] / geo_summary["Unique_Genomes"] * 100).round(2)
    geo_summary.to_csv("results/P1/supplementary/Supplementary_Table_S3_Geographic_Distribution.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
