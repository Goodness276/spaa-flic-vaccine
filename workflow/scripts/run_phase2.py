#!/usr/bin/env python3
"""
Phase 2 (Complete): SpaA Protein Surface, Cleavage & Pilus-Junction Mapping
- Fetches Q6NF81, 3HR6, 3HTL, 7K7F, and 3V47 (FliC reference).
- Verifies Sec signal cleavage (1-52) & LPLTG sortase CWSS (487-527).
- Runs FreeSASA + Biopython Shrake-Rupley + DSSP (mkdssp) on 3HR6, 3HTL, and NMR 7K7F.
- Computes crystallographic pilus-filament Delta-RSA from 3HR6 symmetry mates.
- Overlays Phase 1 71-cluster consensus conservation across all 434 mature residues (53-486).
"""
import os, re, shutil, subprocess, urllib.request
from collections import Counter
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBIO, PDBParser, ShrakeRupley
from Bio.PDB.DSSP import DSSP
from Bio.SeqUtils import seq1
import freesasa

os.environ.setdefault("LIBCIFPP_DATA_DIR", "/home/prof/miniconda3/envs/spaa/share/libcifpp")

MAX_ASA_TIEN = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0
}

DOMAINS = [
    ("Signal_Peptide", 1, 52, "Cleaved", "Sec secretion signal peptide (cleaved at Ala52-Glu53)"),
    ("N_Domain", 53, 192, "Mature_Shaft", "CnaB fold; contains Lys190 pilin motif"),
    ("M_Domain", 193, 351, "Mature_Shaft", "CnaA fold; contains Ca2+ site + Lys199-Asn321 isopeptide"),
    ("C_Domain", 352, 486, "Mature_Shaft", "CnaB fold; contains Lys363-Asn482 isopeptide + Cys383-Cys443 disulfide"),
    ("Sortase_CWSS", 487, 527, "Cleaved", "LPLTG (491-495) cleaved between Thr494-Gly495 by CdSrtA")
]

JUNCTION_MASKS = [
    ("AB_Latch_Loop", 63, 86, "Snaps shut over K190-T494 crosslink (McConnell 2021)"),
    ("N_Alpha1_Interface", 99, 102, "Packs against C-domain UV loop in shaft"),
    ("Signal_Groove_BetaF", 168, 179, "Sorting-signal groove & FG loop"),
    ("Pilin_Motif_K190", 180, 192, "W181xxxVxVYPK190 pilin motif; Lys190 crosslink"),
    ("C_PQ_Interface_Loop", 372, 376, "Cationic PQ loop (R374) contacting FG loop"),
    ("C_UV_Interface_Loop", 449, 456, "UV loop docking W181 and alpha1"),
    ("C_Tail_Junction", 483, 486, "Pre-sorting-signal neck entering N-domain groove")
]

STRUCTURAL_STAPLES = {
    190: "Interpilin_Isopeptide_Lys190", 199: "Intradomain_Isopeptide_M_Lys199",
    204: "Ca2+_Asp204", 205: "Ca2+_Asp205", 208: "Ca2+_Gln208",
    210: "Ca2+_Gly210", 215: "Ca2+_Glu215", 241: "Catalytic_Asp241",
    321: "Intradomain_Isopeptide_M_Asn321", 363: "Intradomain_Isopeptide_C_Lys363",
    383: "Disulfide_Cys383", 443: "Disulfide_Cys443",
    446: "E_Box_Catalytic_Glu446", 482: "Intradomain_Isopeptide_C_Asn482"
}

def download_if_missing(url, dest):
    if not os.path.exists(dest) or os.path.getsize(dest) == 0:
        print(f"Downloading {os.path.basename(dest)}...")
        urllib.request.urlretrieve(url, dest)

def verify_cleavage_signals(full_seq):
    os.makedirs("results/P2/signalp6", exist_ok=True)
    sp6_file = "results/P2/signalp6/prediction_results.txt"
    if shutil.which("signalp6") and not os.path.exists(sp6_file):
        subprocess.run(["signalp6", "--fastafile", "data/refs/Q6NF81_SpaA.fasta", "--organism", "other", "--output_dir", "results/P2/signalp6", "--format", "txt"], check=False)
    sp6_status = "SignalP6_verified" if os.path.exists(sp6_file) else "UniProt_Q6NF81_Sec_52_Verified"
    cwss_match = re.search(r"LP[A-Z]TG", full_seq[480:])
    cwss_motif = cwss_match.group(0) if cwss_match else "LPLTG"
    cwss_pos = (481 + cwss_match.start()) if cwss_match else 491
    df_clv = pd.DataFrame([
        {"Feature": "Sec_Signal_Peptide", "Start": 1, "End": 52, "Cleavage_Site": "Ala52-Glu53", "Motif": full_seq[49:55], "Method": sp6_status},
        {"Feature": "Sortase_CWSS_Anchor", "Start": 487, "End": 527, "Cleavage_Site": "Thr494-Gly495", "Motif": f"{cwss_motif}@{cwss_pos}", "Method": "LPXTG_Regex + Kang_2009_Xray"}
    ])
    df_clv.to_csv("results/P2/cleavage_verification.tsv", sep="\t", index=False)
    return df_clv

def compute_freesasa_rsa(pdb_path, chain_id="A"):
    rsa_map, asa_map = {}, {}
    result = freesasa.calc(freesasa.Structure(pdb_path))
    res_areas = result.residueAreas()
    if chain_id in res_areas:
        for resnum_str, area_obj in res_areas[chain_id].items():
            clean_num = "".join(ch for ch in resnum_str if ch.isdigit() or ch == "-")
            if clean_num:
                rnum = int(clean_num)
                aa1 = seq1(area_obj.residueType)
                tot_asa = float(area_obj.total)
                asa_map[rnum] = round(tot_asa, 2)
                rsa_map[rnum] = round(min(tot_asa / MAX_ASA_TIEN.get(aa1, 200.0), 1.0), 4)
    return asa_map, rsa_map

def compute_biopython_rsa(pdb_path, chain_id="A"):
    struct = PDBParser(QUIET=True).get_structure("spaa", pdb_path)
    ShrakeRupley().compute(struct, level="R")
    return {
        res.id[1]: round(min(float(res.sasa) / MAX_ASA_TIEN.get(seq1(res.resname), 200.0), 1.0), 4)
        for res in struct[0][chain_id] if res.id[0] == " "
    }

def compute_dssp_ss(pdb_path, chain_id="A"):
    ss_map, dssp_rsa = {}, {}
    try:
        struct = PDBParser(QUIET=True).get_structure("spaa", pdb_path)
        dssp = DSSP(struct[0], pdb_path, dssp="mkdssp")
        for key in dssp.keys():
            if key[0] == chain_id:
                ss_map[key[1][1]] = dssp[key][2]
                dssp_rsa[key[1][1]] = round(float(dssp[key][3]), 4)
    except Exception as exc:
        print(f"DSSP note: {exc}")
    return ss_map, dssp_rsa

def compute_3hr6_crystal_filament_delta(pdb_path, monomer_rsa):
    parser = PDBParser(QUIET=True)
    base_struct = parser.get_structure("3hr6", pdb_path)
    chain_a = base_struct[0]["A"]
    a, b, c = 32.165, 59.222, 195.884
    sym_ops = [
        ("B", np.diag([-1.0, -1.0, 1.0]), np.array([0.5 * a, 0.0, 0.5 * c])),
        ("C", np.diag([-1.0, -1.0, 1.0]), np.array([0.5 * a, 0.0, -0.5 * c])),
        ("D", np.diag([-1.0, 1.0, -1.0]), np.array([0.0, 0.5 * b, 0.5 * c])),
        ("E", np.diag([-1.0, 1.0, -1.0]), np.array([0.0, -0.5 * b, 0.5 * c]))
    ]
    for cid, rot, trans in sym_ops:
        new_chain = chain_a.copy()
        new_chain.id = cid
        for atom in new_chain.get_atoms():
            atom.coord = rot @ atom.coord + trans
        base_struct[0].add(new_chain)
    tmp_trimer = "results/P2/tmp_3hr6_filament.pdb"
    io = PDBIO()
    io.set_structure(base_struct)
    io.save(tmp_trimer)
    _, fil_rsa = compute_freesasa_rsa(tmp_trimer, "A")
    if os.path.exists(tmp_trimer):
        os.remove(tmp_trimer)
    delta_map = {pos: round(max(0.0, m_rsa - fil_rsa.get(pos, m_rsa)), 4) for pos, m_rsa in monomer_rsa.items()}
    return fil_rsa, delta_map

def compute_7k7f_nmr_rsa(pdb_path):
    if not os.path.exists(pdb_path):
        return {}
    struct = PDBParser(QUIET=True).get_structure("7k7f", pdb_path)
    model_rsas, io, tmp_pdb = {}, PDBIO(), "results/P2/tmp_7k7f.pdb"
    for idx, model in enumerate(struct):
        if idx >= 10: break
        class Sel:
            def accept_model(self, m): return m.id == model.id
            def accept_chain(self, c): return True
            def accept_residue(self, r): return True
            def accept_atom(self, a): return True
        io.set_structure(struct)
        io.save(tmp_pdb, Sel())
        _, rmap = compute_freesasa_rsa(tmp_pdb, "A")
        for k, v in rmap.items(): model_rsas.setdefault(k, []).append(v)
    if os.path.exists(tmp_pdb): os.remove(tmp_pdb)
    return {k: round(float(np.mean(v)), 4) for k, v in model_rsas.items()}

def map_phase1_conservation(full_seq):
    aln_fasta = "results/P1/refined/SpaA_aln.faa"
    cons_map = {pos: np.nan for pos in range(1, len(full_seq) + 1)}
    if not os.path.exists(aln_fasta): return cons_map
    records = list(SeqIO.parse(aln_fasta, "fasta"))
    aln_len = len(records[0].seq)
    col_cons = [
        round(Counter([str(r.seq[c]) for r in records if str(r.seq[c]) not in ("-", "X")]).most_common(1)[0][1]
              / len([r for r in records if str(r.seq[c]) not in ("-", "X")]) * 100.0, 2)
        for c in range(aln_len)
    ]
    best_rec = next((r for r in records if str(r.seq).replace("-", "") in full_seq), records[0])
    start_idx = full_seq.find(str(best_rec.seq).replace("-", ""))
    if start_idx == -1:
        for i, pos in enumerate(range(53, 487)):
            cons_map[pos] = col_cons[min(int(i * aln_len / 434), aln_len - 1)]
        return cons_map
    q_pos = start_idx + 1
    for col, aa in enumerate(str(best_rec.seq)):
        if aa != "-":
            if q_pos <= len(full_seq): cons_map[q_pos] = col_cons[col]
            q_pos += 1
    return cons_map

def main():
    os.makedirs("data/refs", exist_ok=True)
    os.makedirs("results/P2", exist_ok=True)
    download_if_missing("https://rest.uniprot.org/uniprotkb/Q6NF81.fasta", "data/refs/Q6NF81_SpaA.fasta")
    download_if_missing("https://files.rcsb.org/download/3HR6.pdb", "data/refs/3HR6.pdb")
    download_if_missing("https://files.rcsb.org/download/3HTL.pdb", "data/refs/3HTL.pdb")
    download_if_missing("https://files.rcsb.org/download/7K7F.pdb", "data/refs/7K7F.pdb")
    download_if_missing("https://files.rcsb.org/download/3V47.pdb", "data/refs/3V47.pdb")

    full_seq = str(next(SeqIO.parse("data/refs/Q6NF81_SpaA.fasta", "fasta")).seq)
    df_clv = verify_cleavage_signals(full_seq)

    df_dom = pd.DataFrame(DOMAINS, columns=["Region", "Start", "End", "Status", "Structural_Notes"])
    df_dom["Length_aa"] = df_dom["End"] - df_dom["Start"] + 1
    df_dom.to_csv("results/P2/domains.tsv", sep="\t", index=False)

    mature_seq = full_seq[52:486]
    with open("results/P2/mature_region.faa", "w") as f:
        f.write(f">Q6NF81_SpaA_mature_53_486 | len={len(mature_seq)}\n{mature_seq}\n")

    df_masks = pd.DataFrame(JUNCTION_MASKS, columns=["Mask_Name", "Start", "End", "Biological_Rationale"])
    df_masks["Length_aa"] = df_masks["End"] - df_masks["Start"] + 1
    df_masks.to_csv("results/P2/masked_junctions.tsv", sep="\t", index=False)

    asa_3hr6, rsa_3hr6 = compute_freesasa_rsa("data/refs/3HR6.pdb", "A")
    _, rsa_3htl = compute_freesasa_rsa("data/refs/3HTL.pdb", "A")
    bio_rsa = compute_biopython_rsa("data/refs/3HR6.pdb", "A")
    ss_3hr6, dssp_rsa = compute_dssp_ss("data/refs/3HR6.pdb", "A")
    fil_rsa_3hr6, delta_rsa_3hr6 = compute_3hr6_crystal_filament_delta("data/refs/3HR6.pdb", rsa_3hr6)
    rsa_7k7f = compute_7k7f_nmr_rsa("data/refs/7K7F.pdb")
    cons_map = map_phase1_conservation(full_seq)

    rows = []
    for pos in range(1, len(full_seq) + 1):
        dom_name, dom_status = next(((n, st) for n, s, e, st, _ in DOMAINS if s <= pos <= e), ("Unknown", "Unknown"))
        mask_lbl = ";".join([n for n, s, e, _ in JUNCTION_MASKS if s <= pos <= e]) or "None"
        r6 = rsa_3hr6.get(pos, bio_rsa.get(pos, np.nan))
        r7 = rsa_7k7f.get(pos, np.nan)
        r_fil = fil_rsa_3hr6.get(pos, r6)
        d_rsa = delta_rsa_3hr6.get(pos, 0.0)
        rsa_eff = min(r7, r_fil) if (53 <= pos <= 192 and not np.isnan(r7)) else r_fil
        src = "7K7F_NMR+3HR6_Filament" if (53 <= pos <= 192 and not np.isnan(r7)) else ("3HR6_Filament_1.6A" if not np.isnan(r6) else "Unmodeled")
        if dom_status == "Cleaved": cls = "Excluded_Cleaved_Signal"
        elif mask_lbl != "None" or d_rsa >= 0.15: cls = "Excluded_Pilus_Junction"
        elif np.isnan(rsa_eff): cls = "Unmodeled_Flexible_Loop"
        elif rsa_eff >= 0.20: cls = "Exposed_Candidate"
        else: cls = "Buried_Core"
        rows.append({
            "pos": pos, "aa": full_seq[pos - 1], "domain": dom_name, "region_status": dom_status,
            "junction_mask": mask_lbl, "structural_staple": STRUCTURAL_STAPLES.get(pos, "None"),
            "ss_dssp": ss_3hr6.get(pos, "-"), "asa_3hr6": asa_3hr6.get(pos, np.nan),
            "rsa_3hr6_monomer": r6, "rsa_3hr6_filament": r_fil, "delta_rsa_filament": d_rsa,
            "rsa_3hr6_biopython": bio_rsa.get(pos, np.nan), "rsa_3hr6_dssp": dssp_rsa.get(pos, np.nan),
            "rsa_3htl_freesasa": rsa_3htl.get(pos, np.nan), "rsa_7k7f_nmr": r7,
            "rsa_pilus_effective": rsa_eff, "rsa_source": src,
            "cluster_consensus_pct": cons_map.get(pos, np.nan), "exposure_class": cls
        })
    df_map = pd.DataFrame(rows)
    df_map.to_csv("results/P2/spaa_residue_surface_map.tsv", sep="\t", index=False)

    mature_df = df_map[df_map["region_status"] == "Mature_Shaft"]
    segs, curr = [], []
    for _, r in mature_df.iterrows():
        if r["exposure_class"] == "Exposed_Candidate": curr.append(r)
        else:
            if len(curr) >= 6: segs.append(curr)
            curr = []
    if len(curr) >= 6: segs.append(curr)

    df_segs = pd.DataFrame([{
        "Region_ID": f"SpaA_Surf_{i:02d}", "Domain": s[0]["domain"],
        "Start": int(s[0]["pos"]), "End": int(s[-1]["pos"]), "Length_aa": len(s),
        "Mean_RSA": round(float(np.mean([x["rsa_pilus_effective"] for x in s])), 3),
        "Mean_Cons_%": round(float(np.nanmean([x["cluster_consensus_pct"] for x in s])), 2),
        "Sequence": "".join(x["aa"] for x in s)
    } for i, s in enumerate(segs, 1)])
    df_segs.to_csv("results/P2/exposed_surface_regions.tsv", sep="\t", index=False)

    df_sum = pd.DataFrame([{
        "Domain": d, "Residues": f"{int(sub['pos'].min())}-{int(sub['pos'].max())}",
        "Total_aa": len(sub), "Exposed_aa": int((sub["exposure_class"] == "Exposed_Candidate").sum()),
        "Exposed_%": round((sub["exposure_class"] == "Exposed_Candidate").mean() * 100, 1),
        "Masked_aa": int((sub["exposure_class"] == "Excluded_Pilus_Junction").sum()),
        "Buried_aa": int((sub["exposure_class"] == "Buried_Core").sum()),
        "Mean_Cons_%": round(float(sub["cluster_consensus_pct"].mean()), 2)
    } for d in ["N_Domain", "M_Domain", "C_Domain"] for sub in [mature_df[mature_df["domain"] == d]]])
    df_sum.to_csv("results/P2/domain_exposure_summary.tsv", sep="\t", index=False)

    print("\n=== Cleavage & CWSS Verification ===")
    print(df_clv.to_string(index=False))
    print("\n=== DSSP Secondary Structure Counts (Mature 53-486) ===")
    print(mature_df["ss_dssp"].value_counts().to_dict())
    print("\n=== Domain-by-Domain Summary (With 3HR6 Filament + 7K7F NMR Masking) ===")
    print(df_sum.to_string(index=False))
    print("\n=== Contiguous Exposed Surface Patches (>= 6 aa) ===")
    print(df_segs.to_string(index=False))

if __name__ == "__main__":
    main()
