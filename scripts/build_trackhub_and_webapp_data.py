#!/usr/bin/env python3
"""Build GRCh38 UCSC Track Hub binaries and static Web App data bundles for GATA2.

Reads exclusively verified primary data tables and minimized PDB structures from
01_Journal_Submission_Bundle_FINAL and writes:
  1. GRCh38 UCSC Track Hub binary tracks (.bb bigBed 9 with itemRgb; .bw bigWig)
  2. UCSC Hub configuration files (hub.txt, genomes.txt, GRCh38/trackDb.txt)
  3. Compact static JSON datasets and lightweight 3D PDB copies for webapp/
  4. Automated read-back validation of every generated bigBed and bigWig track.
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import shutil
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import pybigtools

ROOT = Path("/Users/sebinho1/Documents/gata2")
BUNDLE = ROOT / "01_Journal_Submission_Bundle_FINAL"
DATA_DIR = BUNDLE / "05_Supplementary_Data_Files_S1_to_S8"
STRUCT_DIR = BUNDLE / "06_Analysis_Code_and_3D_Structures"
REPO = ROOT / "gata2-ucsc-trackhub-2026"
GRCH38_DIR = REPO / "GRCh38"
WEB_DATA_DIR = REPO / "webapp" / "data"
WEB_PDB_DIR = REPO / "webapp" / "pdb"
CHROM_SIZES_PATH = Path(__file__).resolve().parent / "hg38.chrom.sizes"

# Verified 1-based closed GRCh38 CDS exon intervals on minus strand (5' -> 3')
# MANE Select ENST00000341105.7 / NM_032638.5 (1,443 bp CDS = 480 aa + stop)
CDS_EXONS_MINUS_1BASED: List[Tuple[str, int, int]] = [
    ("Exon2", 128487031, 128486803),  # 229 bp (c.1..229)
    ("Exon3", 128486368, 128485727),  # 642 bp (c.230..871)
    ("Exon4", 128484005, 128483860),  # 146 bp (c.872..1017)
    ("Exon5", 128481944, 128481819),  # 126 bp (c.1018..1143)
    ("Exon6", 128481318, 128481019),  # 300 bp (c.1144..1443)
]

GATA2_GENE_START_1 = 128479427
GATA2_GENE_END_1 = 128493185


def load_chrom_sizes(path: Path) -> Dict[str, int]:
    chroms: Dict[str, int] = {}
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) >= 2:
                chroms[parts[0]] = int(parts[1])
    return chroms


def build_cds_map() -> Tuple[Dict[int, int], Dict[int, List[int]]]:
    """Map 1-based cDNA pos (1..1443) -> 1-based GRCh38 chr3 pos, and codon (1..480) -> genomic bases."""
    cdna_to_genomic: Dict[int, int] = {}
    c_pos = 1
    for _name, start_hi, end_lo in CDS_EXONS_MINUS_1BASED:
        for gpos in range(start_hi, end_lo - 1, -1):
            cdna_to_genomic[c_pos] = gpos
            c_pos += 1
    assert len(cdna_to_genomic) == 1443, f"Expected 1443 bp CDS, got {len(cdna_to_genomic)}"

    codon_to_bases: Dict[int, List[int]] = {}
    for aa in range(1, 481):
        c1 = (aa - 1) * 3 + 1
        bases = sorted([cdna_to_genomic[c1], cdna_to_genomic[c1 + 1], cdna_to_genomic[c1 + 2]])
        codon_to_bases[aa] = bases
    return cdna_to_genomic, codon_to_bases


def hgvs_c_to_interval_0based(hgvs_c: str, cdna_map: Dict[int, int]) -> Tuple[str, int, int]:
    """Convert verified NM_032638.5 HGVS c. string to 0-based half-open (chrom, start0, end0)."""
    s = hgvs_c.strip()
    if s == "c.1-?_1443+?del":
        return ("chr3", GATA2_GENE_START_1 - 1, GATA2_GENE_END_1)

    # Intronic range deletion: e.g. c.1017+512_1017+539del...
    m = re.match(r"^c\.(\d+)([+-])(\d+)_(\d+)([+-])(\d+)", s)
    if m:
        b1, s1, o1, b2, s2, o2 = (
            int(m.group(1)),
            m.group(2),
            int(m.group(3)),
            int(m.group(4)),
            m.group(5),
            int(m.group(6)),
        )
        # Minus strand: + offset decreases genomic coordinate, - offset increases it
        g1 = cdna_map[b1] - o1 if s1 == "+" else cdna_map[b1] + o1
        g2 = cdna_map[b2] - o2 if s2 == "+" else cdna_map[b2] + o2
        lo, hi = min(g1, g2), max(g1, g2)
        return ("chr3", lo - 1, hi)

    # Single intronic variant: e.g. c.1017+572C>T, c.1017+1G>A, c.1144-1G>A
    m = re.match(r"^c\.(\d+)([+-])(\d+)", s)
    if m:
        b1, s1, o1 = int(m.group(1)), m.group(2), int(m.group(3))
        g1 = cdna_map[b1] - o1 if s1 == "+" else cdna_map[b1] + o1
        return ("chr3", g1 - 1, g1)

    # Coding range: e.g. c.1063_1065delACA, c.1034_1035ins...
    m = re.match(r"^c\.(\d+)_(\d+)", s)
    if m:
        g1, g2 = cdna_map[int(m.group(1))], cdna_map[int(m.group(2))]
        lo, hi = min(g1, g2), max(g1, g2)
        return ("chr3", lo - 1, hi)

    # Single coding position: e.g. c.1192C>T, c.189delC, c.996dupC
    m = re.match(r"^c\.(\d+)", s)
    if m:
        g1 = cdna_map[int(m.group(1))]
        return ("chr3", g1 - 1, g1)

    raise ValueError(f"Could not parse HGVS c.: {hgvs_c}")


def sanitize_bed_name(text: str) -> str:
    clean = re.sub(r"\s+", "_", text.strip())
    clean = re.sub(r"[^A-Za-z0-9_.\-:>+=/()]", "", clean)
    return clean[:80]


def codon_range_to_exonic_intervals(
    aa_start: int, aa_end: int, codon_to_bases: Dict[int, List[int]]
) -> List[Tuple[int, int]]:
    """Return merged contiguous 0-based half-open intervals covering codons aa_start..aa_end without spanning introns."""
    all_bases: List[int] = []
    for aa in range(aa_start, aa_end + 1):
        all_bases.extend(codon_to_bases[aa])
    all_bases = sorted(set(all_bases))
    intervals: List[Tuple[int, int]] = []
    seg_start = all_bases[0]
    seg_prev = all_bases[0]
    for b in all_bases[1:]:
        if b == seg_prev + 1:
            seg_prev = b
        else:
            intervals.append((seg_start - 1, seg_prev))
            seg_start = b
            seg_prev = b
    intervals.append((seg_start - 1, seg_prev))
    return intervals


def write_bigbed(
    out_path: Path,
    chrom_sizes: Dict[str, int],
    records: List[Tuple[str, int, int, str, int, str, int, int, str]],
) -> int:
    """Sort and write BED9 entries as UCSC bigBed."""
    chrom_order = {c: i for i, c in enumerate(chrom_sizes.keys())}
    used_chroms = sorted(set(r[0] for r in records), key=lambda c: chrom_order[c])
    sub_chroms = {c: chrom_sizes[c] for c in used_chroms}

    sorted_recs = sorted(records, key=lambda r: (chrom_order[r[0]], r[1], r[2], r[3]))
    vals = []
    for chrom, start, end, name, score, strand, thick_s, thick_e, rgb in sorted_recs:
        assert 0 <= start < end <= sub_chroms[chrom], f"Invalid interval {chrom}:{start}-{end}"
        assert 0 <= score <= 1000
        rest = f"{sanitize_bed_name(name)}\t{score}\t{strand}\t{thick_s}\t{thick_e}\t{rgb}"
        vals.append((chrom, start, end, rest))

    bw = pybigtools.open(str(out_path), "w")
    bw.write(sub_chroms, vals)
    return len(vals)


def write_bigwig(
    out_path: Path,
    chrom_sizes: Dict[str, int],
    base_values: Dict[str, Dict[int, float]],
) -> int:
    """Merge identical adjacent 1-based base values into non-overlapping sorted 0-based bigWig intervals."""
    chrom_order = {c: i for i, c in enumerate(chrom_sizes.keys())}
    used_chroms = sorted(base_values.keys(), key=lambda c: chrom_order[c])
    sub_chroms = {c: chrom_sizes[c] for c in used_chroms}

    intervals: List[Tuple[str, int, int, float]] = []
    for chrom in used_chroms:
        pos_map = base_values[chrom]
        sorted_pos = sorted(pos_map.keys())
        if not sorted_pos:
            continue
        seg_start = sorted_pos[0]
        seg_prev = sorted_pos[0]
        seg_val = round(float(pos_map[seg_start]), 4)
        for p in sorted_pos[1:]:
            v = round(float(pos_map[p]), 4)
            if p == seg_prev + 1 and v == seg_val:
                seg_prev = p
            else:
                intervals.append((chrom, seg_start - 1, seg_prev, seg_val))
                seg_start = p
                seg_prev = p
                seg_val = v
        intervals.append((chrom, seg_start - 1, seg_prev, seg_val))

    # Strict overlap & bounds check
    for idx, (chrom, s, e, val) in enumerate(intervals):
        assert 0 <= s < e <= sub_chroms[chrom], f"Bad bw interval {chrom}:{s}-{e}"
        assert math.isfinite(val), f"Non-finite value at {chrom}:{s}-{e}"
        if idx > 0 and intervals[idx - 1][0] == chrom:
            assert intervals[idx - 1][2] <= s, f"Overlap in bw: {intervals[idx - 1]} vs {(chrom, s, e, val)}"

    bw = pybigtools.open(str(out_path), "w")
    bw.write(sub_chroms, intervals)
    return len(intervals)


def route_ps3_assay(resnum: int, domain: str, min_dna: float, min_zn: float) -> Tuple[str, str]:
    """Deterministic functional assay recommendation grounded in structural findings."""
    cys4_zf1 = {295, 298, 316, 319}
    cys4_zf2 = {349, 352, 370, 373}
    if resnum in cys4_zf1 or resnum in cys4_zf2 or min_zn <= 2.6:
        return (
            "Cys4 Zn2+ Integrity (CD / DSF / PAR Zn-Release)",
            "Direct zinc-coordinating cysteine or immediate Cys4 pocket; evaluate zinc stoichiometry and fold stability before DNA affinity.",
        )
    if "ZF1" in domain:
        return (
            "Human ZF1 Cofactor Assay (FOG1 / LMO4) + Palindromic DNA",
            "ZF1 somatic and germline substitutions modulate cofactor contacts and composite DNA engagement; prioritize human LMO4/FOG1 binding over single-site EMSA alone.",
        )
    if "Basic C-Tail" in domain or "C-Tail" in domain or resnum >= 389 and resnum <= 404:
        return (
            "Palindromic / PROX1 -11 kb DNA Binding + Nuclear Localization",
            "Basic C-tail/NLS contacts the DNA minor groove and mediates nuclear import; test full-length GATA2 on palindromic WGATAR and PROX1 -11 kb probes plus subcellular localization.",
        )
    if "ZF2" in domain and min_dna <= 5.0:
        return (
            "Paired Single-Site (PROX1 -11 kb) & Tandem WGATAR DNA Binding",
            "ZF2 DNA-interface residue; quantify binding across both single-site lymphatic (PROX1 -11 kb) and tandem hematopoietic WGATAR elements.",
        )
    if "ZF2" in domain or "Linker" in domain:
        return (
            "ZF2 Folding Stability (DSF) + Myeloid / Lymphatic Reporter",
            "ZF2 core or inter-finger linker residue; measure thermal stability, residual DNA binding, and hematopoietic vs. lymphatic transactivation.",
        )
    return (
        "Splicing / mRNA Stability (Minigene / RT-qPCR) First",
        "Disordered flanking region (pLDDT low, outside ZF1-ZF2 core); rule out cryptic splicing or allele-specific RNA loss before protein-level missense assays.",
    )


def main() -> None:
    GRCH38_DIR.mkdir(parents=True, exist_ok=True)
    WEB_DATA_DIR.mkdir(parents=True, exist_ok=True)
    WEB_PDB_DIR.mkdir(parents=True, exist_ok=True)

    chrom_sizes = load_chrom_sizes(CHROM_SIZES_PATH)
    cdna_map, codon_to_bases = build_cds_map()

    # Spot-check key known coordinates against Table_S2D and score_gata2_variants.py
    assert cdna_map[1192] == 128481270, f"p.Arg398Trp c.1192 expected 128481270, got {cdna_map[1192]}"
    assert cdna_map[1061] == 128481901, f"p.Thr354Met c.1061 expected 128481901, got {cdna_map[1061]}"
    assert cdna_map[351] == 128486247, f"c.351C>G expected 128486247, got {cdna_map[351]}"
    assert hgvs_c_to_interval_0based("c.1017+572C>T", cdna_map) == ("chr3", 128483287, 128483288)
    print("Coordinate cross-checks PASSED (c.1192, c.1061, c.351, c.1017+572).")

    # =========================================================================
    # 1. Track 1: GATA2_Domains_and_Enhancers_GRCh38.bb
    # =========================================================================
    domain_specs = [
        ("N-TAD_IDR_aa1-159", 1, 159, "100,116,139", 400),
        ("Central_IDR_aa160-292", 160, 292, "148,163,184", 450),
        ("ZF1_Domain_aa293-322", 293, 322, "217,119,6", 900),
        ("InterFinger_Linker_aa323-348", 323, 348, "124,58,237", 800),
        ("ZF2_Domain_aa349-388", 349, 388, "220,38,38", 1000),
        ("Basic_CTail_NLS_aa389-404", 389, 404, "190,18,60", 950),
        ("C-Terminal_IDR_aa405-480", 405, 480, "100,116,139", 400),
    ]
    domain_bed: List[Tuple[str, int, int, str, int, str, int, int, str]] = []
    for label, aa1, aa2, rgb, score in domain_specs:
        ivs = codon_range_to_exonic_intervals(aa1, aa2, codon_to_bases)
        for idx, (s0, e0) in enumerate(ivs, 1):
            seg_name = label if len(ivs) == 1 else f"{label}_part{idx}"
            domain_bed.append(("chr3", s0, e0, seg_name, score, "-", s0, e0, rgb))

    # Add verified Cys4 zinc-coordinating codons (ZF1: 295,298,316,319; ZF2: 349,352,370,373)
    for c_aa, finger in [(295, "ZF1"), (298, "ZF1"), (316, "ZF1"), (319, "ZF1"), (349, "ZF2"), (352, "ZF2"), (370, "ZF2"), (373, "ZF2")]:
        bases = codon_to_bases[c_aa]
        s0, e0 = min(bases) - 1, max(bases)
        domain_bed.append(("chr3", s0, e0, f"Cys{c_aa}_{finger}_ZnLigand", 1000, "-", s0, e0, "15,118,110"))

    # Add verified GATA2 (-110 kb, TSS, +9.5 kb, 3' cRE1-cRE3 HCFP1) & PROX1 (-11 kb) regulatory elements
    enhancer_recs = [
        ("chr3", 128603814, 128604063, "GATA2_-110kb_G2DHE_Myeloid_Enhancer", 950, ".", 128603814, 128604063, "37,99,235"),
        ("chr3", 128603814, 128603824, "G2DHE_Tandem_WGATAR_TGATAGATAG", 1000, "+", 128603814, 128603824, "29,78,216"),
        ("chr3", 128604057, 128604063, "G2DHE_Composite_TGATAA_Ebox", 1000, "+", 128604057, 128604063, "29,78,216"),
        ("chr3", 128492799, 128493600, "GATA2_Promoter_TSS_Region", 850, "-", 128493185, 128493220, "79,70,229"),
        ("chr3", 128483269, 128483360, "GATA2_+9.5kb_Intron4_Enhancer_Window", 1000, "-", 128483287, 128483348, "147,51,234"),
        ("chr3", 128483310, 128483316, "GATA2_+9.5kb_Core_AGATAA_Motif", 1000, "-", 128483310, 128483316, "126,34,206"),
        ("chr3", 128483287, 128483293, "GATA2_+9.5kb_ETS_Motif_c1017+572", 1000, "-", 128483287, 128483293, "126,34,206"),
        ("chr3", 128468246, 128468777, "GATA2_3p_cRE3_HCFP1_Neuronal_Enhancer", 900, "-", 128468246, 128468777, "109,40,217"),
        ("chr3", 128459314, 128459554, "GATA2_3p_cRE2_HCFP1_NR2F1_Silencer", 1000, "-", 128459416, 128459455, "185,28,28"),
        ("chr3", 128457173, 128457553, "GATA2_3p_cRE1_Dual_Neuronal_Myeloid_Enhancer", 900, "-", 128457173, 128457553, "109,40,217"),
        ("chr1", 213977499, 213978000, "PROX1_-11kb_Lymphatic_Valve_Enhancer", 1000, "+", 213977561, 213977567, "13,148,136"),
        ("chr1", 213977561, 213977567, "PROX1_-11kb_Single_AGATAA_Core", 1000, "+", 213977561, 213977567, "15,118,110"),
    ]
    domain_bed.extend(enhancer_recs)
    n_dom = write_bigbed(GRCH38_DIR / "GATA2_Domains_and_Enhancers_GRCh38.bb", chrom_sizes, domain_bed)
    print(f"Wrote GATA2_Domains_and_Enhancers_GRCh38.bb: {n_dom} intervals")

    # Track 7 (v2.0.0): Clinical HCFP1 3' cRE2 NR2F1 Silencer SNVs (7 variants, Tenney et al. 2023)
    hcfp_csv = ROOT / "03_BCJ_Submission_Package_v3_FINAL/04_Main_and_Supplementary_Tables_CSV/Table_S8E.csv"
    hcfp_bed: List[Tuple[str, int, int, str, int, str, int, int, str]] = []
    hcfp_web: List[dict] = []
    with hcfp_csv.open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            ch, pos_s, alleles = r["GRCh38_Variant"].split(":")
            pos1 = int(pos_s)
            is_a = "Cluster_A" in r["Cluster"]
            rgb = "185,28,28" if is_a else "217,119,6"
            avi = float(r["AVI_Phred"])
            sc = int(round(min(1000.0, avi * 40.0)))
            lbl = f"HCFP1_{r['Family']}_{r['Cluster']}_{alleles}|AVI={avi:.1f}"
            hcfp_bed.append((ch, pos1 - 1, pos1, lbl, sc, "-", pos1 - 1, pos1, rgb))
            hcfp_web.append(dict(r))
    n_hcfp = write_bigbed(GRCH38_DIR / "GATA2_HCFP1_cRE2_Silencer_SNVs_GRCh38.bb", chrom_sizes, hcfp_bed)
    print(f"Wrote GATA2_HCFP1_cRE2_Silencer_SNVs_GRCh38.bb: {n_hcfp} intervals")
    with (WEB_DATA_DIR / "hcfp1_7snvs.json").open("w", encoding="utf-8") as fh:
        json.dump(hcfp_web, fh, indent=2)

    # =========================================================================
    # 2. Track 2: GATA2_Clinical_and_gnomAD_Variants_GRCh38.bb (N=68 Registry)
    # =========================================================================
    with (DATA_DIR / "Table_S1_Variant_Registry_N68.json").open("r", encoding="utf-8") as fh:
        s1_json = json.load(fh)

    reg_bed: List[Tuple[str, int, int, str, int, str, int, int, str]] = []
    reg_web: List[dict] = []
    for c in s1_json["cases"]:
        chrom, s0, e0 = hgvs_c_to_interval_0based(c["hgvs_c"], cdna_map)
        subcat = c.get("subcat", "")
        vtype = c.get("var_type", "")
        is_path = bool(c.get("true_pathogenic"))
        if not is_path:
            rgb = "13,148,136"  # Teal: gnomAD benign control
            grp = "gnomAD_Benign_Control"
        elif "Somatic" in subcat:
            rgb = "234,88,12"  # Orange: Somatic AML ZF1/ZF2 driver
            grp = "Somatic_AML_Driver"
        elif "Enhancer" in subcat or "Synonymous" in subcat or "splice" in vtype:
            rgb = "147,51,234"  # Purple: Regulatory / Enhancer / Splice / RNA-loss
            grp = "Regulatory_or_Splice"
        elif "Null" in subcat or vtype in ("nonsense", "frameshift", "whole_gene_deletion"):
            rgb = "153,27,27"  # Dark crimson: Null / PTV
            grp = "Germline_Null_PTV"
        elif "TAD" in c["case_id"]:
            rgb = "217,119,6"  # Amber: N-TAD VUS
            grp = "Germline_TAD_VUS"
        else:
            rgb = "220,38,38"  # Crimson: Germline ZF2 / C-Tail / Linker pathogenic
            grp = "Germline_ZF2_CTail_Pathogenic"

        oof_pct = c.get("loco_cv_evaluation", {}).get("oof_C_effective_pct", 100.0)
        score = int(round(max(0.0, min(1000.0, (100.0 - float(oof_pct)) * 10.0))))
        label = f"{c['case_id']}|{c['hgvs_p'] if c['hgvs_p'] != 'p.?' else c['hgvs_c']}|{grp}"
        reg_bed.append((chrom, s0, e0, label, score, "-", s0, e0, rgb))

        reg_web.append(
            {
                "case_id": c["case_id"],
                "hgvs_c": c["hgvs_c"],
                "hgvs_p": c["hgvs_p"],
                "var_type": vtype,
                "resnum": c.get("resnum"),
                "subcat": subcat,
                "group": grp,
                "true_pathogenic": is_path,
                "clinvar_id": c.get("clinvar_id") or "",
                "clinvar_class": c.get("clinvar_germline_classification") or "",
                "primary_source": c.get("primary_source") or "",
                "cadd": c.get("cadd"),
                "revel": c.get("revel"),
                "am": c.get("am"),
                "oof_c_eff": oof_pct,
                "oof_pred": bool(c.get("loco_cv_evaluation", {}).get("oof_Predicted_Pathogenic")),
                "avi_phred": c.get("alphagenome_avi_phred"),
                "chrom": chrom,
                "start1": s0 + 1,
                "end1": e0,
            }
        )

    n_reg = write_bigbed(GRCH38_DIR / "GATA2_Clinical_and_gnomAD_Variants_GRCh38.bb", chrom_sizes, reg_bed)
    print(f"Wrote GATA2_Clinical_and_gnomAD_Variants_GRCh38.bb: {n_reg} intervals")

    # =========================================================================
    # 3. Track 3: GATA2_WithinDomain_Benchmark_GRCh38.bb (Kotmayer 2025 19 vs 40)
    # =========================================================================
    with (DATA_DIR / "Table_S4B_Kotmayer2025_Matched_Within_Domain_Validation.json").open("r", encoding="utf-8") as fh:
        s4b = json.load(fh)

    wd_bed: List[Tuple[str, int, int, str, int, str, int, int, str]] = []
    wd_web: List[dict] = []
    for pv in s4b["patient_missense_variants"]:
        if not pv.get("in_zf_ctail_domain") or pv.get("in_bench68"):
            continue
        chrom, s0, e0 = hgvs_c_to_interval_0based(pv["cdna"], cdna_map)
        is_plp = pv["acmg_class"] in ("Pathogenic", "Likely pathogenic", "P", "LP")
        rgb = "220,38,38" if is_plp else "217,119,6"
        sc = int(round((pv.get("alphamissense") or 0.5) * 1000))
        tag = f"Kotmayer2025_{pv['vid']}_{pv['acmg_class'].replace(' ', '_')}"
        wd_bed.append((chrom, s0, e0, tag, sc, "-", s0, e0, rgb))
        wd_web.append(
            {
                "cohort": "Kotmayer_2025_Patient",
                "vid": pv["vid"],
                "hgvs_c": pv["cdna"],
                "hgvs_p": pv["aa"],
                "resnum": pv["resnum"],
                "acmg_class": pv["acmg_class"],
                "revel": pv.get("revel"),
                "cadd": pv.get("cadd"),
                "am": pv.get("alphamissense"),
                "d3d": pv.get("gata2_d3d"),
                "min_dist_A": pv.get("min_dna_or_cys4_dist_A"),
                "start1": s0 + 1,
            }
        )

    for gv in s4b["gnomad_in_domain_40_controls"]:
        chrom, s0, e0 = hgvs_c_to_interval_0based(gv["cdna"], cdna_map)
        sc = int(round((gv.get("alphamissense") or 0.1) * 1000))
        tag = f"gnomAD_ZF_Ctrl_{gv['vid']}"
        wd_bed.append((chrom, s0, e0, tag, sc, "-", s0, e0, "13,148,136"))
        wd_web.append(
            {
                "cohort": "gnomAD_v4_Within_ZF_Control",
                "vid": gv["vid"],
                "hgvs_c": gv["cdna"],
                "hgvs_p": gv["aa"],
                "resnum": gv["resnum"],
                "acmg_class": "Population_Control",
                "revel": gv.get("revel"),
                "cadd": gv.get("cadd"),
                "am": gv.get("alphamissense"),
                "d3d": gv.get("gata2_d3d"),
                "min_dist_A": gv.get("min_dna_or_cys4_dist_A"),
                "start1": s0 + 1,
            }
        )

    n_wd = write_bigbed(GRCH38_DIR / "GATA2_WithinDomain_Benchmark_GRCh38.bb", chrom_sizes, wd_bed)
    print(f"Wrote GATA2_WithinDomain_Benchmark_GRCh38.bb: {n_wd} intervals")

    # =========================================================================
    # 4. Track 4: GATA2_AlphaGenome_1452_AVI_Phred.bw
    # =========================================================================
    avi_by_pos: Dict[str, Dict[int, float]] = defaultdict(dict)
    snv_web: List[dict] = []
    with (DATA_DIR / "Table_S2D_AlphaGenome_1452_Window_Scan_Full.csv").open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            chrom = r["chromosome"].strip()
            pos = int(r["position"])
            avi = float(r["avi_phred"])
            if pos not in avi_by_pos[chrom] or avi > avi_by_pos[chrom][pos]:
                avi_by_pos[chrom][pos] = avi
            snv_web.append(
                {
                    "w": r["window"],
                    "v": r["variant"],
                    "pos": pos,
                    "ref": r["ref"],
                    "alt": r["alt"],
                    "avi": round(avi, 2),
                    "mod": r["top_modality"],
                    "imp": round(float(r["top_feature_importance"]), 3),
                }
            )
    n_avi_bw = write_bigwig(GRCH38_DIR / "GATA2_AlphaGenome_1452_AVI_Phred.bw", chrom_sizes, avi_by_pos)
    print(f"Wrote GATA2_AlphaGenome_1452_AVI_Phred.bw: {n_avi_bw} intervals ({len(snv_web)} SNVs)")

    # =========================================================================
    # 5 & 6. Tracks 5 & 6 + 9,120 Substitution Atlas Web JSON
    # =========================================================================
    am_scores_per_codon: Dict[int, List[float]] = defaultdict(list)
    prox_per_codon: Dict[int, float] = {}

    # Compact columnar/array encoding for 9,120 rows so webapp loads instantaneously (<800 KB)
    # Schema keys stored once in atlas_9120.json["cols"]
    atlas_cols = [
        "r",    # resnum (int)
        "v",    # protein_variant e.g. R398W
        "p",    # hgvs_p e.g. p.Arg398Trp
        "d",    # short domain code
        "snv",  # is_snv_accessible_in_hg38 (0/1)
        "pl",   # pLDDT
        "dna",  # min_dna_dist_A
        "zn",   # min_zn_dist_A
        "d3d",  # D_3D_damage_heuristic
        "ceff", # C_effective_pct_benchmark_rule
        "am",   # AlphaMissense_official_score
        "amc",  # AlphaMissense_official_class (LP/Amb/LB)
        "gn",   # in_gnomad_v4 (0/1)
        "ac",   # gnomad_v4_ac (int)
        "gpos", # median 1-based GRCh38 codon pos (chr3)
        "ps3",  # short PS3 assay code
    ]
    domain_short_map = {
        "N-Terminal Transactivation Domain (N-TAD IDR)": "N-TAD IDR",
        "Central Negative Regulatory / Conserved Motif IDR": "Central IDR",
        "N-Terminal Zinc Finger (ZF1: Cofactor & Tandem-DNA)": "ZF1",
        "Inter-Zinc-Finger Linker": "Linker",
        "C-Terminal Zinc Finger (ZF2: Major-Groove DNA Core)": "ZF2",
        "Basic C-Tail & Minor-Groove Clamp / NLS": "Basic C-Tail / NLS",
        "C-Terminal Intrinsically Disordered Region (C-IDR)": "C-Terminal IDR",
    }
    am_class_short = {
        "likely_pathogenic": "LP",
        "ambiguous": "Amb",
        "likely_benign": "LB",
    }

    atlas_rows: List[list] = []
    with (DATA_DIR / "Table_S2A_GATA2_9120_Computational_Substitution_Atlas.csv").open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            resnum = int(r["resnum"])
            dom_full = r["domain"].strip()
            dom_short = domain_short_map.get(dom_full, dom_full)
            plddt = round(float(r["plddt"]), 1)
            d_dna = round(float(r["min_dna_dist_A"]), 2)
            d_zn = round(float(r["min_zn_dist_A"]), 2)
            d3d = round(float(r["D_3D_damage_heuristic"]), 3)
            ceff = round(float(r["C_effective_pct_benchmark_rule"]), 1)
            am_val = round(float(r["AlphaMissense_official_score"]), 4) if r["AlphaMissense_official_score"] else None
            amc = am_class_short.get(r["AlphaMissense_official_class"].strip(), r["AlphaMissense_official_class"].strip())
            in_gn = 1 if str(r["in_gnomad_v4"]).strip().lower() in ("1", "true") else 0
            gn_ac = int(float(r["gnomad_v4_ac"])) if r["gnomad_v4_ac"] else 0
            snv = 1 if str(r["is_snv_accessible_in_hg38"]).strip() in ("1", "True", "true") else 0

            if am_val is not None:
                am_scores_per_codon[resnum].append(am_val)
            min_d = min(d_dna, d_zn)
            prox_per_codon[resnum] = 0.0 if min_d >= 90.0 else round(1.0 / (1.0 + min_d / 5.0), 4)

            ps3_short, _ps3_desc = route_ps3_assay(resnum, dom_short, d_dna, d_zn)
            g_mid = codon_to_bases[resnum][1]

            atlas_rows.append(
                [
                    resnum,
                    r["protein_variant"].strip(),
                    r["hgvs_p"].strip(),
                    dom_short,
                    snv,
                    plddt,
                    d_dna,
                    d_zn,
                    d3d,
                    ceff,
                    am_val,
                    amc,
                    in_gn,
                    gn_ac,
                    g_mid,
                    ps3_short,
                ]
            )

    am_bw_bases: Dict[str, Dict[int, float]] = {"chr3": {}}
    prox_bw_bases: Dict[str, Dict[int, float]] = {"chr3": {}}
    for aa in range(1, 481):
        mean_am = sum(am_scores_per_codon[aa]) / len(am_scores_per_codon[aa]) if am_scores_per_codon[aa] else 0.0
        prox_v = prox_per_codon.get(aa, 0.0)
        for gpos in codon_to_bases[aa]:
            am_bw_bases["chr3"][gpos] = mean_am
            prox_bw_bases["chr3"][gpos] = prox_v

    n_am_bw = write_bigwig(GRCH38_DIR / "GATA2_AlphaMissense_Mean_Score.bw", chrom_sizes, am_bw_bases)
    n_prox_bw = write_bigwig(GRCH38_DIR / "GATA2_3D_Structural_Proximity.bw", chrom_sizes, prox_bw_bases)
    print(f"Wrote GATA2_AlphaMissense_Mean_Score.bw: {n_am_bw} intervals")
    print(f"Wrote GATA2_3D_Structural_Proximity.bw: {n_prox_bw} intervals")

    # =========================================================================
    # 7. Write static JSON files for webapp/data/
    # =========================================================================
    with (WEB_DATA_DIR / "atlas_9120.json").open("w", encoding="utf-8") as fh:
        json.dump({"cols": atlas_cols, "rows": atlas_rows}, fh, separators=(",", ":"))

    with (WEB_DATA_DIR / "snv_1452.json").open("w", encoding="utf-8") as fh:
        json.dump(snv_web, fh, separators=(",", ":"))

    with (WEB_DATA_DIR / "registry_68.json").open("w", encoding="utf-8") as fh:
        json.dump(reg_web, fh, separators=(",", ":"))

    with (WEB_DATA_DIR / "within_domain_59.json").open("w", encoding="utf-8") as fh:
        json.dump(wd_web, fh, separators=(",", ":"))

    # Energetics + Emberger + Enhancers + Single-cell summary bundle
    energetics_rows = []
    with (DATA_DIR / "Table_S3_OpenMM_Energetics_Contacts_SASA.csv").open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            energetics_rows.append(dict(r))

    emberger_rows = []
    with (DATA_DIR / "Table_S8D_Biophysical_Missense_Class_vs_Emberger_Lymphedema.csv").open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            emberger_rows.append(dict(r))

    enhancer_rows = []
    with (DATA_DIR / "Table_S8B_GATA2_and_PROX1_Enhancer_Motif_Topologies.csv").open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            enhancer_rows.append(dict(r))

    kitagawa_rows = []
    with (DATA_DIR / "Table_S10E_Kitagawa_Lineage_vs_WithinLineage.csv").open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            kitagawa_rows.append(dict(r))

    donor_pu1_rows = []
    with (DATA_DIR / "Table_S10D_Donor_Level_PU1_Expression.csv").open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            donor_pu1_rows.append(dict(r))

    with (WEB_DATA_DIR / "summary_tables.json").open("w", encoding="utf-8") as fh:
        json.dump(
            {
                "energetics": energetics_rows,
                "emberger": emberger_rows,
                "enhancers": enhancer_rows,
                "kitagawa": kitagawa_rows,
                "donor_pu1": donor_pu1_rows,
            },
            fh,
            indent=2,
        )

    # =========================================================================
    # 8. Copy lightweight 3D PDB files into webapp/pdb/ for 3Dmol.js
    # =========================================================================
    pdb_sources = [
        ("explicit_zn_cym4_control_pdb/GATA2_4HCA_ExplicitZn_WT.pdb", "GATA2_4HCA_ExplicitZn_WT.pdb"),
        ("explicit_zn_cym4_control_pdb/GATA2_4HCA_ExplicitZn_R398W.pdb", "GATA2_4HCA_ExplicitZn_R398W.pdb"),
        ("explicit_zn_cym4_control_pdb/GATA2_4HCA_ExplicitZn_T354M.pdb", "GATA2_4HCA_ExplicitZn_T354M.pdb"),
        ("explicit_zn_cym4_control_pdb/GATA2_4HCA_ExplicitZn_R396W.pdb", "GATA2_4HCA_ExplicitZn_R396W.pdb"),
        ("explicit_zn_cym4_control_pdb/GATA2_4HCA_ExplicitZn_R361P.pdb", "GATA2_4HCA_ExplicitZn_R361P.pdb"),
        ("explicit_zn_cym4_control_pdb/GATA2_4HCA_ExplicitZn_L321F.pdb", "GATA2_4HCA_ExplicitZn_L321F.pdb"),
        ("explicit_zn_cym4_control_pdb/GATA2_4HC7_ExplicitZn_WT.pdb", "GATA2_4HC7_ExplicitZn_WT.pdb"),
        ("explicit_zn_cym4_control_pdb/GATA2_4HC7_ExplicitZn_R396W.pdb", "GATA2_4HC7_ExplicitZn_R396W.pdb"),
        ("minimized_3d_structures_pdb_and_cif/GATA2_DNA_C373R.pdb", "GATA2_DNA_C373R.pdb"),
    ]
    for rel_src, dst_name in pdb_sources:
        shutil.copy2(STRUCT_DIR / rel_src, WEB_PDB_DIR / dst_name)
    # Copy newly modeled v3 explicit-Zn clinical PDBs (R361L, R361H, R361C, T354K, R398Q)
    v3_pdb_dir = ROOT / "03_BCJ_Submission_Package_v3_FINAL/models_v3_explicit_zn"
    v3_pdbs = sorted(v3_pdb_dir.glob("GATA2_4HCA_ExplicitZn_*.pdb"))
    for vp in v3_pdbs:
        shutil.copy2(vp, WEB_PDB_DIR / vp.name)
    print(f"Copied {len(pdb_sources) + len(v3_pdbs)} lightweight PDB structures to webapp/pdb/")

    # Export v3 functional benchmark JSON for webapp transparency
    fn_csv = ROOT / "03_BCJ_Submission_Package_v3_FINAL/results_v3/v3_noncircular_functional_benchmark_variants.csv"
    with fn_csv.open("r", encoding="utf-8") as fh:
        fn_rows = list(csv.DictReader(fh))
    with (WEB_DATA_DIR / "functional_benchmark_19.json").open("w", encoding="utf-8") as fh:
        json.dump(fn_rows, fh, indent=2)

    # =========================================================================
    # 9. Read-back verification of ALL binary .bb and .bw tracks
    # =========================================================================
    print("\n=== Read-Back Validation ===")
    for bb_name, expect_n in [
        ("GATA2_Domains_and_Enhancers_GRCh38.bb", n_dom),
        ("GATA2_Clinical_and_gnomAD_Variants_GRCh38.bb", n_reg),
        ("GATA2_WithinDomain_Benchmark_GRCh38.bb", n_wd),
        ("GATA2_HCFP1_cRE2_Silencer_SNVs_GRCh38.bb", n_hcfp),
    ]:
        with pybigtools.open(str(GRCH38_DIR / bb_name), "r") as rdr:
            total = 0
            for ch in rdr.chroms():
                total += sum(1 for _ in rdr.records(ch))
            assert total == expect_n, f"{bb_name}: read {total} != wrote {expect_n}"
            print(f"  PASS {bb_name}: {total} records across {list(rdr.chroms().keys())}")

    # Spot-check bigWig values at canonical coordinates
    with pybigtools.open(str(GRCH38_DIR / "GATA2_AlphaGenome_1452_AVI_Phred.bw"), "r") as rdr:
        # Intron 4 +9.5 kb peak chr3:128483314 (0-based 128483313..128483314)
        vals = list(rdr.records("chr3", 128483313, 128483314))
        assert vals and abs(vals[0][2] - 33.5514) < 0.01, f"Unexpected peak AVI: {vals}"
        print(f"  PASS GATA2_AlphaGenome_1452_AVI_Phred.bw: +9.5 kb peak = {vals[0][2]:.2f}")

    with pybigtools.open(str(GRCH38_DIR / "GATA2_AlphaMissense_Mean_Score.bw"), "r") as rdr:
        # Codon 398 chr3:128481269..128481270
        vals = list(rdr.records("chr3", 128481269, 128481270))
        assert vals and vals[0][2] > 0.85, f"Unexpected R398 mean AM: {vals}"
        print(f"  PASS GATA2_AlphaMissense_Mean_Score.bw: codon 398 mean AM = {vals[0][2]:.4f}")

    with pybigtools.open(str(GRCH38_DIR / "GATA2_3D_Structural_Proximity.bw"), "r") as rdr:
        vals = list(rdr.records("chr3", 128481269, 128481270))
        assert vals and vals[0][2] > 0.5, f"Unexpected R398 3D proximity: {vals}"
        print(f"  PASS GATA2_3D_Structural_Proximity.bw: codon 398 proximity = {vals[0][2]:.4f}")

    print("\nALL TRACK HUB BINARIES AND WEB DATA BUNDLES GENERATED & VERIFIED.")


if __name__ == "__main__":
    main()
