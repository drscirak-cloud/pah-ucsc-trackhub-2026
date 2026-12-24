#!/usr/bin/env python3
"""Build GRCh38 UCSC Track Hub binaries and static Web Portal data bundles for human PAH.

Reads verified primary tables and starting tetramer coordinates from the PAH workspace
and outputs:
  1. GRCh38/hg38 UCSC Track Hub binaries (.bb bigBed 9 with itemRgb; .bw bigWig)
  2. UCSC Hub configuration files (hub.txt, genomes.txt, GRCh38/trackDb.txt, docs)
  3. Compact JSON data bundles and lightweight 3D PDB copies for webapp/
  4. Automated read-back validation of every generated bigBed and bigWig track.

License: Academic & Non-Commercial Research Use Only (CC BY-NC-SA 4.0).
Commercial use (including integration into commercial software, diagnostic apps,
or proprietary databases) requires prior written authorization from Ulm University Medical Center.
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

PAH_ROOT = Path("/Users/sebinho1/Documents/PAH")
PKG = PAH_ROOT / "HighImpact_Submission_Package_2026"
TABLES = PKG / "05_Tables_CSV_XLSX"
STRUCT_DIR = PAH_ROOT / "structures/pah/wt_biotetramer_v4"
BIOPKU_JSON = PAH_ROOT / "external_validation_biopku_apv/BIOPKU_APV_vs_3Zone_Benchmark_Summary.json"

REPO = PAH_ROOT / "pah-ucsc-trackhub-2026"
GRCH38_DIR = REPO / "GRCh38"
WEB_DATA_DIR = REPO / "webapp/data"
WEB_PDB_DIR = REPO / "webapp/pdb"
CHROM_SIZES_SRC = Path("/Users/sebinho1/Documents/gata2/gata2-ucsc-trackhub-2026/scripts/hg38.chrom.sizes")
CHROM_SIZES_DST = REPO / "scripts/hg38.chrom.sizes"

SITE_URL = "https://drscirak-cloud.github.io/pah-ucsc-trackhub-2026"

# Verified 1-based closed GRCh38 coding exon intervals for human PAH on chr12 minus strand (5' -> 3')
# MANE Select NM_000277.3 / ENST00000553106.6 / ENSP00000448059 / UniProt P00439
# Total CDS = 1,359 bp (452 codons + 3 bp stop codon)
CDS_EXONS_MINUS_1BASED: List[Tuple[int, int, int]] = [
    (1, 102917130, 102917071),   # 60 bp (c.1..60)
    (2, 102912898, 102912791),   # 108 bp (c.61..168)
    (3, 102894918, 102894735),   # 184 bp (c.169..352)
    (4, 102877550, 102877462),   # 89 bp (c.353..441)
    (5, 102866663, 102866596),   # 68 bp (c.442..509)
    (6, 102855332, 102855136),   # 197 bp (c.510..706)
    (7, 102852950, 102852815),   # 136 bp (c.707..842)
    (8, 102851756, 102851687),   # 70 bp (c.843..912)
    (9, 102846951, 102846895),   # 57 bp (c.913..969)
    (10, 102844431, 102844336),  # 96 bp (c.970..1065)
    (11, 102843779, 102843646),  # 134 bp (c.1066..1199)
    (12, 102840515, 102840400),  # 116 bp (c.1200..1315)
    (13, 102839218, 102839175),  # 44 bp (c.1316..1359, incl. TAA stop)
]

PAH_VIEW_START = 102836500
PAH_VIEW_END = 102918500

# Verified Himmelreich & Blau (JIMD 2026;49:e70220, Table 4 & Fig. 6) clinical BH4-response rates
HIMMELREICH_BLAU_2026_TOP16 = [
    ("c.782G>A", "R261Q", "p.Arg261Gln", 452, 34.3),
    ("c.1222C>T", "R408W", "p.Arg408Trp", 388, 2.1),
    ("c.1241A>G", "Y414C", "p.Tyr414Cys", 340, 89.1),
    ("c.143T>C", "L48S", "p.Leu48Ser", 274, 62.8),
    ("c.194T>C", "I65T", "p.Ile65Thr", 181, 11.6),
    ("c.1169A>G", "E390G", "p.Glu390Gly", 176, 100.0),
    ("c.1208C>T", "A403V", "p.Ala403Val", 156, 100.0),
    ("c.1162G>A", "V388M", "p.Val388Met", 147, 52.4),
    ("c.842C>T", "P281L", "p.Pro281Leu", 145, 1.4),
    ("c.898G>T", "A300S", "p.Ala300Ser", 127, 100.0),
    ("c.728G>A", "R243Q", "p.Arg243Gln", 126, 0.8),
    ("c.1042C>G", "L348V", "p.Leu348Val", 90, 32.2),
    ("c.473G>A", "R158Q", "p.Arg158Gln", 84, 2.4),
    ("c.204A>T", "R68S", "p.Arg68Ser", 82, 70.7),
    ("c.838G>A", "E280K", "p.Glu280Lys", 60, 1.7),
    ("c.722G>A", "R241H", "p.Arg241His", 53, 77.4),
]

ZONE_RGB = {
    "Zone_IA": "188,60,41",      # Crimson (<= 8 A inner pocket)
    "Zone_IB": "217,95,2",       # Burnt orange (8-12 A proximal shell)
    "Zone_IIA": "0,70,139",      # Navy (ACT regulatory domain)
    "Zone_IIB": "13,148,136",    # Teal (dimer/tetramer interface / >= 385)
    "Zone_IIC": "100,116,139",   # Slate (distal scaffold / N-tail)
    "Zone_III": "146,64,14",     # Dark amber (core / Arg408 hinge collapse)
}


def zone_short(z: str) -> str:
    for p in ("Zone_IA", "Zone_IB", "Zone_IIA", "Zone_IIB", "Zone_IIC", "Zone_III"):
        if z.startswith(p):
            return p
    return "Zone_IIC"


def load_chrom_sizes(path: Path) -> Dict[str, int]:
    chroms: Dict[str, int] = {}
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) >= 2:
                chroms[parts[0]] = int(parts[1])
    return chroms


def build_cds_map() -> Tuple[Dict[int, int], Dict[int, List[int]], Dict[int, int]]:
    cdna_to_genomic: Dict[int, int] = {}
    cdna_to_exon: Dict[int, int] = {}
    c_pos = 1
    for ex_num, start_hi, end_lo in CDS_EXONS_MINUS_1BASED:
        for gpos in range(start_hi, end_lo - 1, -1):
            cdna_to_genomic[c_pos] = gpos
            cdna_to_exon[c_pos] = ex_num
            c_pos += 1
    assert len(cdna_to_genomic) == 1359, f"Expected 1359 bp CDS, got {len(cdna_to_genomic)}"

    codon_to_bases: Dict[int, List[int]] = {}
    codon_to_exon: Dict[int, int] = {}
    for aa in range(1, 453):
        c1 = (aa - 1) * 3 + 1
        bases = sorted([cdna_to_genomic[c1], cdna_to_genomic[c1 + 1], cdna_to_genomic[c1 + 2]])
        codon_to_bases[aa] = bases
        codon_to_exon[aa] = cdna_to_exon[c1 + 1]
    return cdna_to_genomic, codon_to_bases, codon_to_exon


def sanitize_bed_name(text: str) -> str:
    clean = re.sub(r"\s+", "_", text.strip())
    clean = re.sub(r"[^A-Za-z0-9_.\-:>+=/()]", "", clean)
    return clean[:80]


def split_contiguous_0based(bases: List[int]) -> List[Tuple[int, int]]:
    sb = sorted(set(bases))
    out: List[Tuple[int, int]] = []
    s = sb[0]
    prev = sb[0]
    for b in sb[1:]:
        if b == prev + 1:
            prev = b
        else:
            out.append((s - 1, prev))
            s = b
            prev = b
    out.append((s - 1, prev))
    return out


def write_bigbed(
    out_path: Path,
    chrom_sizes: Dict[str, int],
    records: List[Tuple[str, int, int, str, int, str, int, int, str]],
) -> int:
    chrom_order = {c: i for i, c in enumerate(chrom_sizes.keys())}
    used_chroms = sorted(set(r[0] for r in records), key=lambda c: chrom_order[c])
    sub_chroms = {c: chrom_sizes[c] for c in used_chroms}
    sorted_recs = sorted(records, key=lambda r: (chrom_order[r[0]], r[1], r[2], r[3]))
    vals = []
    for chrom, start, end, name, score, strand, thick_s, thick_e, rgb in sorted_recs:
        assert 0 <= start < end <= sub_chroms[chrom], f"Bad interval {chrom}:{start}-{end}"
        assert 0 <= score <= 1000
        rest = f"{sanitize_bed_name(name)}\t{score}\t{strand}\t{thick_s}\t{thick_e}\t{rgb}"
        vals.append((chrom, start, end, rest))
    bw = pybigtools.open(str(out_path), "w")
    bw.write(sub_chroms, vals)
    # Read-back check
    rb = pybigtools.open(str(out_path))
    n_read = sum(1 for _ in rb.records("chr12"))
    assert n_read == len(vals), f"Read-back mismatch in {out_path.name}: {n_read} != {len(vals)}"
    return len(vals)


def write_bigwig(
    out_path: Path,
    chrom_sizes: Dict[str, int],
    base_values: Dict[str, Dict[int, float]],
) -> int:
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

    for idx, (chrom, s, e, val) in enumerate(intervals):
        assert 0 <= s < e <= sub_chroms[chrom]
        assert math.isfinite(val)
        if idx > 0 and intervals[idx - 1][0] == chrom:
            assert intervals[idx - 1][2] <= s

    bw = pybigtools.open(str(out_path), "w")
    bw.write(sub_chroms, intervals)
    rb = pybigtools.open(str(out_path))
    n_read = sum(1 for _ in rb.records("chr12"))
    assert n_read == len(intervals), f"Read-back mismatch in {out_path.name}: {n_read} != {len(intervals)}"
    return len(intervals)


def fnum(val: str):
    if val is None or val == "" or val == "N/A":
        return None
    return round(float(val), 2)


def main() -> None:
    GRCH38_DIR.mkdir(parents=True, exist_ok=True)
    WEB_DATA_DIR.mkdir(parents=True, exist_ok=True)
    WEB_PDB_DIR.mkdir(parents=True, exist_ok=True)
    (REPO / "scripts").mkdir(parents=True, exist_ok=True)

    if not CHROM_SIZES_DST.exists():
        shutil.copy2(CHROM_SIZES_SRC, CHROM_SIZES_DST)
    chrom_sizes = load_chrom_sizes(CHROM_SIZES_DST)
    cdna_map, codon_bases, codon_exon = build_cds_map()

    # Load primary verified tables
    with (TABLES / "PAH_452Residues_6HYC_BioMol1_Structural_Atlas.csv").open(newline="", encoding="utf-8") as f:
        res_rows = list(csv.DictReader(f))
    assert len(res_rows) == 452

    with (TABLES / "PAH_All8588_Theoretical_Missense_3Zone_Atlas.csv").open(newline="", encoding="utf-8") as f:
        atlas_rows = list(csv.DictReader(f))
    assert len(atlas_rows) == 8588

    with (TABLES / "JIMD_Supplementary_Table_S6.csv").open(newline="", encoding="utf-8") as f:
        s6_rows = list(csv.DictReader(f))
    with (TABLES / "JIMD_Supplementary_Table_S7.csv").open(newline="", encoding="utf-8") as f:
        s7_rows = list(csv.DictReader(f))
    with (TABLES / "JIMD_Supplementary_Table_S11_BIOPKU_APV_PerVariant.csv").open(newline="", encoding="utf-8") as f:
        s11_rows = list(csv.DictReader(f))
    with (TABLES / "JIMD_Supplementary_Table_S13_Clinical_Genotype_Series.csv").open(newline="", encoding="utf-8") as f:
        s13_rows = list(csv.DictReader(f))
    biopku_summary = json.loads(BIOPKU_JSON.read_text(encoding="utf-8"))

    # Index COS-7 deduplicated single-variant rows (first occurrence per variant)
    cos7_by_var: Dict[str, dict] = {}
    for r in s6_rows:
        if r["Variant_Class"] == "Missense" and r["Source_Table_Occurrence"] == "1":
            cos7_by_var[r["Variant"]] = r
    assert len(cos7_by_var) == 57, f"Expected 57 unique COS-7 missense variants, got {len(cos7_by_var)}"

    apv_by_var: Dict[str, dict] = {r["Variant"]: r for r in s11_rows}
    hb16_by_var: Dict[str, Tuple[str, str, int, float]] = {
        v: (cdna, hgvs3, n_car, rate) for cdna, v, hgvs3, n_car, rate in HIMMELREICH_BLAU_2026_TOP16
    }

    # Index 15 clinical cases by 3-letter HGVS protein variant
    clin_cases_by_hgvs3: Dict[str, List[str]] = defaultdict(list)
    for r in s13_rows:
        for col in ("Allele_1_HGVS", "Allele_2_HGVS"):
            for m in re.findall(r"p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}", r[col]):
                clin_cases_by_hgvs3[m].append(r["Case_ID"])

    # ------------------------------------------------------------
    # 1. BUILD UCSC BIGBED & BIGWIG TRACKS (GRCh38 / hg38)
    # ------------------------------------------------------------
    # Track 1: Structural domains, key active-site landmarks & residue-level zones
    domain_recs = []
    landmarks = [
        (1, 33, "Domain_N_Autoregulatory_Tail_1-33", "100,116,139"),
        (34, 110, "Domain_ACT_Regulatory_34-110", "0,70,139"),
        (111, 410, "Domain_Catalytic_111-410", "71,85,105"),
        (411, 452, "Domain_Oligomerization_Bundle_411-452", "13,148,136"),
        (23, 23, "Landmark_Ser23_NTail_Anchor", "106,76,123"),
        (137, 142, "Landmark_Tyr138_Loop_137-142_1J8U", "180,83,9"),
        (249, 249, "Landmark_Leu249_Pterin_Wall", "188,60,41"),
        (254, 254, "Landmark_Phe254_PiStacking", "188,60,41"),
        (285, 285, "Landmark_His285_FeII_Triad", "153,27,27"),
        (286, 286, "Landmark_Glu286_WaterBridge_HBond", "188,60,41"),
        (290, 290, "Landmark_His290_FeII_Triad", "153,27,27"),
        (330, 330, "Landmark_Glu330_FeII_Triad", "153,27,27"),
        (408, 408, "Landmark_Arg408_Hinge_Anchor", "146,64,14"),
    ]
    for a1, a2, label, rgb in landmarks:
        bs = []
        for aa in range(a1, a2 + 1):
            bs.extend(codon_bases[aa])
        for s0, e0 in split_contiguous_0based(bs):
            domain_recs.append(("chr12", s0, e0, label, 900, "-", s0, e0, rgb))

    # Residue-level zone blocks (merge consecutive codons in same structural zone within same exon)
    res_zone_by_aa = {}
    bw_prox: Dict[str, Dict[int, float]] = {"chr12": {}}
    bw_dlig: Dict[str, Dict[int, float]] = {"chr12": {}}
    bw_pack: Dict[str, Dict[int, float]] = {"chr12": {}}

    for r in res_rows:
        aa = int(float(r["Residue_Pos"]))
        zs = zone_short(r["Residue_Structural_Zone"])
        res_zone_by_aa[aa] = zs
        d_lig = fnum(r["d_Ligand_Mean_A"])
        pack = fnum(r["IntraSubunit_Packing_HeavyAtoms_8A"])
        for gpos in codon_bases[aa]:
            if d_lig is not None:
                bw_dlig["chr12"][gpos] = d_lig
                bw_prox["chr12"][gpos] = round(1.0 / (1.0 + d_lig / 12.0), 4)
            if pack is not None:
                bw_pack["chr12"][gpos] = pack

    # Emit per-codon zone bars
    for r in res_rows:
        aa = int(float(r["Residue_Pos"]))
        zs = res_zone_by_aa[aa]
        d_str = r["d_Ligand_Mean_A"] or "NA"
        name = f"{r['WT_AA']}{aa}_{zs}_dLig{d_str}A"
        rgb = ZONE_RGB[zs]
        for s0, e0 in split_contiguous_0based(codon_bases[aa]):
            domain_recs.append(("chr12", s0, e0, name, 700, "-", s0, e0, rgb))

    n_t1 = write_bigbed(GRCH38_DIR / "PAH_Domains_and_3Zone_Architecture_GRCh38.bb", chrom_sizes, domain_recs)

    # Track 2: 57 COS-7 single-variant benchmarks
    cos7_recs = []
    for v, r in cos7_by_var.items():
        aa = int(float(r["Residue_Pos"]))
        resp = r["Responder_Study_2pp_20uM"] == "True"
        dlig = fnum(r["d_Ligand_Mean_A"])
        d20 = float(r["Delta_20uM_pp"])
        if resp:
            rgb, sc = "21,128,61", 1000   # Green responder
        elif dlig is not None and dlig <= 12.0:
            rgb, sc = "188,60,41", 800    # Crimson proximal non-responder
        else:
            rgb, sc = "100,116,139", 500  # Slate distal non-responder
        label = f"{r['HGVS_Protein_NP_000268_1']}_d20={d20:+.1f}pp_dLig={dlig if dlig is not None else 'NA'}A"
        for s0, e0 in split_contiguous_0based(codon_bases[aa]):
            cos7_recs.append(("chr12", s0, e0, label, sc, "-", s0, e0, rgb))
    n_t2 = write_bigbed(GRCH38_DIR / "PAH_COS7_Sepiapterin_Benchmark_GRCh38.bb", chrom_sizes, cos7_recs)

    # Track 3: 16 clinical BH4 alleles + clinical sepiapterin series missense alleles
    clin_recs = []
    for cdna, var, hgvs3, n_car, rate in HIMMELREICH_BLAU_2026_TOP16:
        aa = int(re.search(r"\d+", var).group(0))
        rgb = "21,128,61" if rate >= 50.0 else ("184,104,15" if rate >= 10.0 else "188,60,41")
        label = f"{hgvs3}_BH4={rate:.1f}%_n={n_car}"
        for s0, e0 in split_contiguous_0based(codon_bases[aa]):
            clin_recs.append(("chr12", s0, e0, label, int(min(1000, rate * 10)), "-", s0, e0, rgb))
    for hgvs3, cids in sorted(clin_cases_by_hgvs3.items()):
        aa = int(re.search(r"\d+", hgvs3).group(0))
        label = f"SepCase_{hgvs3}_{len(cids)}pts"
        for s0, e0 in split_contiguous_0based(codon_bases[aa]):
            clin_recs.append(("chr12", s0, e0, label, 850, "-", s0, e0, "0,70,139"))
    n_t3 = write_bigbed(GRCH38_DIR / "PAH_Clinical_BH4_and_Sepiapterin_Alleles_GRCh38.bb", chrom_sizes, clin_recs)

    # Tracks 4-6: bigWig continuous biophysical profiles
    n_w1 = write_bigwig(GRCH38_DIR / "PAH_Cofactor_Proximity_Score_GRCh38.bw", chrom_sizes, bw_prox)
    n_w2 = write_bigwig(GRCH38_DIR / "PAH_Cofactor_Distance_A_GRCh38.bw", chrom_sizes, bw_dlig)
    n_w3 = write_bigwig(GRCH38_DIR / "PAH_Packing_Density_8A_GRCh38.bw", chrom_sizes, bw_pack)

    print(f"[TRACKS OK] BB1={n_t1}, BB2={n_t2}, BB3={n_t3}, BW_prox={n_w1}, BW_dlig={n_w2}, BW_pack={n_w3}")

    # ------------------------------------------------------------
    # 2. WRITE UCSC TRACK HUB MANIFESTS (hub.txt, genomes.txt, trackDb.txt)
    # ------------------------------------------------------------
    (REPO / "hub.txt").write_text(
        "hub PAH_Sepiapterin_Structural_Atlas_2026\n"
        "shortLabel PAH 3D Variant Atlas\n"
        "longLabel Human PAH (NM_000277.3 / P00439) 8,569-Variant Cofactor Proximity Atlas, COS-7 Sepiapterin & Clinical BH4 Benchmarks (GRCh38/hg38, Academic Non-Commercial CC BY-NC-SA 4.0)\n"
        "genomesFile genomes.txt\n"
        "email sebahattin.cirak@uni-ulm.de\n"
        "descriptionUrl description.html\n",
        encoding="utf-8",
    )
    (REPO / "genomes.txt").write_text(
        "genome hg38\n"
        "trackDb GRCh38/trackDb.txt\n"
        f"defaultPos chr12:{PAH_VIEW_START}-{PAH_VIEW_END}\n",
        encoding="utf-8",
    )
    (GRCH38_DIR / "trackDb.txt").write_text(
        """track PAH_Domains_and_3Zone_Architecture
bigDataUrl PAH_Domains_and_3Zone_Architecture_GRCh38.bb
shortLabel PAH Zones & Domains
longLabel PAH Domains, Active-Site Landmarks & Three-Zone Structural Atlas (Crimson <=8A BH4/Fe IA, Orange 8-12A BH4/Fe IB, Navy ACT IIA, Teal Interface IIB, Slate IIC, Dark Amber Core/Hinge III)
type bigBed 9
itemRgb on
visibility pack
priority 1
html PAH_TrackHub_Doc

track PAH_COS7_Sepiapterin_Benchmark
bigDataUrl PAH_COS7_Sepiapterin_Benchmark_GRCh38.bb
shortLabel COS-7 Sepiapterin (57)
longLabel Published COS-7 Single-Variant Sepiapterin Benchmark (57 Unique Missense; Green Responder >= +2 pp, Crimson Proximal <=12A Non-Responder, Slate Distal Non-Responder)
type bigBed 9
itemRgb on
visibility pack
priority 2
html PAH_TrackHub_Doc

track PAH_Clinical_BH4_and_Sepiapterin
bigDataUrl PAH_Clinical_BH4_and_Sepiapterin_Alleles_GRCh38.bb
shortLabel Clinical BH4 & Sep
longLabel Clinical BH4 Response Rates (16 Alleles, 2,881 Carriers; Himmelreich & Blau 2026) and Published Sepiapterin Case-Series Missense Alleles (Lubout 2026; Pinto 2026)
type bigBed 9
itemRgb on
visibility pack
priority 3
html PAH_TrackHub_Doc

track PAH_Cofactor_Proximity_Score
bigDataUrl PAH_Cofactor_Proximity_Score_GRCh38.bw
shortLabel 3D BH4 Proximity
longLabel Structural Proximity to 17-Atom Bound BH4 (1 / (1 + d_Ligand / 12 A), 0.0-1.0) on PDB 6HYC BIOMOLECULE 1 Full-Length Tetramer (Thr22-Lys450)
type bigWig 0.0 1.0
color 188,60,41
visibility full
autoScale off
viewLimits 0.0:1.0
maxHeightPixels 100:48:16
priority 4
html PAH_TrackHub_Doc

track PAH_Cofactor_Distance_A
bigDataUrl PAH_Cofactor_Distance_A_GRCh38.bw
shortLabel BH4 Distance (A)
longLabel Four-Chain Mean Shortest Heavy-Atom Distance d_Ligand (Angstroms) to 17-Atom Bound BH4 across Human PAH Coding Exons (NM_000277.3)
type bigWig 0.0 55.0
color 0,70,139
visibility full
autoScale off
viewLimits 0.0:55.0
maxHeightPixels 100:48:16
priority 5
html PAH_TrackHub_Doc

track PAH_Packing_Density_8A
bigDataUrl PAH_Packing_Density_8A_GRCh38.bw
shortLabel Core Packing (8A)
longLabel Intra-Subunit Heavy-Atom Packing Density within 8 A (Buried Core Collapse Metric, PDB 6HYC BIOMOLECULE 1)
type bigWig 0.0 170.0
color 13,148,136
visibility full
autoScale on
maxHeightPixels 100:44:16
priority 6
html PAH_TrackHub_Doc
""",
        encoding="utf-8",
    )

    # ------------------------------------------------------------
    # 3. BUILD COMPACT STATIC JSON BUNDLES + PDB & CSV DOWNLOADS
    # ------------------------------------------------------------
    # Compact columnar/array format for all 8,588 variants (~900 KB raw, ~160 KB gzipped)
    # Schema fields:
    # 0:var, 1:hgvs3, 2:pos, 3:exon, 4:gstart, 5:gend, 6:dom, 7:prov, 8:zone,
    # 9:dLig, 10:dFe, 11:dGlu, 12:dDim, 13:dTet, 14:pack, 15:inter,
    # 16:gran, 17:dVol, 18:dChg, 19:dKD, 20:met1,
    # 21:c0, 22:c20, 23:cd20, 24:cResp, 25:apv, 26:pheno, 27:bh4Rate, 28:bh4N, 29:cases
    dom_short_map = {
        "N_Autoregulatory_Tail_1_33": "N-Autoregulatory Tail (1-33)",
        "ACT_Regulatory_Domain_34_110": "ACT Regulatory Domain (34-110)",
        "Regulatory_Catalytic_Linker_111_142": "Regulatory-Catalytic Linker (111-142)",
        "Catalytic_Domain_Core_143_400": "Catalytic Core (143-400)",
        "Tetramer_Hinge_Loop_401_410": "Tetramer Hinge Loop (401-410)",
        "Tetramerization_CoiledCoil_411_452": "Oligomerization Helix (411-452)",
    }
    prov_short_map = {
        "6HYC_Crystal_Resolved": "6HYC Crystal",
        "1J8U_Grafted_Loop_137_142": "1J8U Loop 137-142",
        "Sequence_Only_Unmodeled": "Sequence Only",
    }

    compact_rows = []
    for r in atlas_rows:
        v = r["Variant"]
        hgvs3 = r["HGVS_3Letter_NP_000268_1"]
        pos = int(r["Residue_Pos"])
        bases = codon_bases[pos]
        ex = codon_exon[pos]
        zs = zone_short(r["Structural_Zone"])
        c = cos7_by_var.get(v)
        ap = apv_by_var.get(v)
        hb = hb16_by_var.get(v)
        cids = clin_cases_by_hgvs3.get(hgvs3, [])
        compact_rows.append([
            v,
            hgvs3,
            pos,
            ex,
            bases[0],
            bases[-1],
            dom_short_map.get(r["Domain"], r["Domain"]),
            prov_short_map.get(r["Coordinate_Provenance"], r["Coordinate_Provenance"]),
            zs,
            fnum(r["d_Ligand_Mean_A"]),
            fnum(r["d_Fe_Mean_A"]),
            fnum(r["d_Glu286_Mean_A"]),
            fnum(r["d_DimerInterface_Mean_A"]),
            fnum(r["d_TetramerInterface_Mean_A"]),
            fnum(r["IntraSubunit_Packing_HeavyAtoms_8A"]),
            fnum(r["InterSubunit_Contacts_HeavyAtoms_8A"]),
            fnum(r["Grantham_Distance"]),
            fnum(r["Delta_Volume_A3"]),
            fnum(r["Delta_Charge_pH7"]),
            fnum(r["Delta_Hydropathy_KD"]),
            1 if r["Is_Met1_StartLoss"] == "True" else 0,
            fnum(c["Sep_0uM_AVG_pctWT"]) if c else None,
            fnum(c["Sep_20uM_AVG_pctWT"]) if c else None,
            fnum(c["Delta_20uM_pp"]) if c else None,
            (1 if c["Responder_Study_2pp_20uM"] == "True" else 0) if c else None,
            fnum(ap["BIOPKU_APV"]) if (ap and ap["BIOPKU_APV"]) else None,
            ap["BIOPKU_Phenotype"] if (ap and ap["BIOPKU_APV"]) else None,
            hb[3] if hb else None,
            hb[2] if hb else None,
            ",".join(cids) if cids else None,
        ])

    atlas_bundle = {
        "schema": [
            "var", "hgvs3", "pos", "exon", "gstart", "gend", "dom", "prov", "zone",
            "dLig", "dFe", "dGlu", "dDim", "dTet", "pack", "inter",
            "gran", "dVol", "dChg", "dKD", "met1",
            "c0", "c20", "cd20", "cResp", "apv", "pheno", "bh4Rate", "bh4N", "cases",
        ],
        "license": "CC BY-NC-SA 4.0 (Academic & Non-Commercial Research Only)",
        "reference": "NM_000277.3 / NP_000268.1 / UniProt P00439 / GRCh38 (chr12 minus strand)",
        "rows": compact_rows,
    }
    (WEB_DATA_DIR / "atlas_8588.json").write_text(
        json.dumps(atlas_bundle, separators=(",", ":")), encoding="utf-8"
    )

    # COS-7 57-variant benchmark JSON
    cos7_list = []
    for v, r in sorted(cos7_by_var.items(), key=lambda kv: int(float(kv[1]["Residue_Pos"]))):
        ap = apv_by_var.get(v)
        hb = hb16_by_var.get(v)
        cos7_list.append({
            "var": v,
            "hgvs3": r["HGVS_Protein_NP_000268_1"],
            "cdna": r["HGVS_cDNA_NM_000277_3"],
            "pos": int(float(r["Residue_Pos"])),
            "exon": codon_exon[int(float(r["Residue_Pos"]))],
            "dom": dom_short_map.get(r["Domain"], r["Domain"]),
            "zone": zone_short(r["Structural_Zone"]),
            "dLig": fnum(r["d_Ligand_Mean_A"]),
            "c0": fnum(r["Sep_0uM_AVG_pctWT"]),
            "c0_sd": fnum(r["Sep_0uM_STD_pctWT"]),
            "c5": fnum(r["Sep_5uM_AVG_pctWT"]),
            "c20": fnum(r["Sep_20uM_AVG_pctWT"]),
            "c20_sd": fnum(r["Sep_20uM_STD_pctWT"]),
            "d20": fnum(r["Delta_20uM_pp"]),
            "resp": r["Responder_Study_2pp_20uM"] == "True",
            "resp5": r["Responder_Stringent_5pp_20uM"] == "True",
            "apv": fnum(ap["BIOPKU_APV"]) if (ap and ap["BIOPKU_APV"]) else None,
            "pheno": ap["BIOPKU_Phenotype"] if (ap and ap["BIOPKU_APV"]) else None,
            "bh4Rate": hb[3] if hb else None,
            "bh4N": hb[2] if hb else None,
        })
    (WEB_DATA_DIR / "cos7_57.json").write_text(json.dumps(cos7_list, separators=(",", ":")), encoding="utf-8")

    # 15 Co-expressed genotypes JSON (excluding WT row)
    coexpr_list = []
    for r in s7_rows:
        if r["Genotype"] == "WT":
            continue
        coexpr_list.append({
            "genotype": r["Genotype"],
            "allele1": r["Allele_1"],
            "allele2": r["Allele_2"],
            "hasR408W": r["Contains_R408W"] == "True",
            "partnerZone": zone_short(r["Partner_Structural_Zone"]) if r["Partner_Structural_Zone"].startswith("Zone_") else r["Partner_Structural_Zone"],
            "obs0": fnum(r["Observed_0uM_pctWT"]),
            "obs20": fnum(r["Observed_20uM_pctWT"]),
            "obs20_sd": fnum(r["Observed_20uM_STD"]),
            "obsD20": fnum(r["Observed_Delta_20uM_pp"]),
            "add20": fnum(r["Additive_NoTransRescue_Pred_20uM"]),
            "excess": fnum(r["Excess_Over_Additive_20uM_pp"]),
            "resp": r["Responder_Study_2pp_20uM"] == "True",
        })
    (WEB_DATA_DIR / "coexpr_15.json").write_text(json.dumps(coexpr_list, separators=(",", ":")), encoding="utf-8")

    # 16 clinical BH4 alleles JSON
    hb_list = []
    for cdna, var, hgvs3, n_car, rate in HIMMELREICH_BLAU_2026_TOP16:
        c = cos7_by_var[var]
        ap = apv_by_var[var]
        hb_list.append({
            "var": var,
            "hgvs3": hgvs3,
            "cdna": cdna,
            "pos": int(float(c["Residue_Pos"])),
            "zone": zone_short(c["Structural_Zone"]),
            "dLig": fnum(c["d_Ligand_Mean_A"]),
            "apv": fnum(ap["BIOPKU_APV"]),
            "carriers": n_car,
            "bh4Rate": rate,
            "c0": fnum(c["Sep_0uM_AVG_pctWT"]),
            "d20": fnum(c["Delta_20uM_pp"]),
            "cos7Resp": c["Responder_Study_2pp_20uM"] == "True",
        })
    (WEB_DATA_DIR / "clinical_bh4_16.json").write_text(json.dumps(hb_list, separators=(",", ":")), encoding="utf-8")

    # 15 clinical sepiapterin cases JSON
    cases_list = []
    for r in s13_rows:
        cases_list.append({
            "id": r["Case_ID"],
            "series": r["Series"],
            "ref": r["Reference"],
            "a1": r["Allele_1_HGVS"],
            "a2": r["Allele_2_HGVS"],
            "z1": r["Allele_1_Zone_dLig_A"],
            "z2": r["Allele_2_Zone_dLig_A"],
            "gpv": r["BIOPKU_GPV_Reported"],
            "priorSap": r["Prior_Sapropterin_Status"],
            "cos7Co": r["COS7_CoExpr_Delta20_pp"],
            "endpoint": r["Clinical_Endpoint_Type"],
            "baseline": r["Baseline_or_Comparator_Value"],
            "onSep": r["On_Sepiapterin_Value"],
            "notes": r["Secondary_Clinical_Metrics_and_Notes"],
        })
    (WEB_DATA_DIR / "clinical_cases_15.json").write_text(json.dumps(cases_list, separators=(",", ":")), encoding="utf-8")

    # Copy Supplementary Dataset S1 CSV and lightweight PDB structures
    shutil.copy2(TABLES / "PAH_All8588_Theoretical_Missense_3Zone_Atlas.csv", WEB_DATA_DIR / "PAH_All8588_Theoretical_Missense_3Zone_Atlas.csv")
    shutil.copy2(TABLES / "PAH_452Residues_6HYC_BioMol1_Structural_Atlas.csv", WEB_DATA_DIR / "PAH_452Residues_6HYC_BioMol1_Structural_Atlas.csv")
    shutil.copy2(STRUCT_DIR / "WT_BioMol1_BH4_N3H_canonical.pdb", WEB_PDB_DIR / "WT_BioMol1_BH4_N3H_canonical.pdb")
    shutil.copy2(STRUCT_DIR / "WT_BioMol1_Sepiapterin_N3H_canonical.pdb", WEB_PDB_DIR / "WT_BioMol1_Sepiapterin_N3H_canonical.pdb")

    # Summary JSON for verification
    summary = {
        "n_missense": 8569,
        "n_met1": 19,
        "n_total_rows": len(compact_rows),
        "n_mapped": 8151,
        "n_sequence_only": 418,
        "n_cos7": len(cos7_list),
        "n_coexpr": len(coexpr_list),
        "n_clinical_bh4_alleles": len(hb_list),
        "n_clinical_bh4_carriers": sum(x["carriers"] for x in hb_list),
        "n_clinical_cases": len(cases_list),
        "auroc_dlig_vs_apv": [0.838, 0.588, 0.0046],
        "auroc_clinical_bh4_ge50": {"APV": 1.000, "dLig": 0.859, "COS7": 0.578},
        "tracks_written": {
            "domains_bb": n_t1,
            "cos7_bb": n_t2,
            "clinical_bb": n_t3,
            "prox_bw": n_w1,
            "dlig_bw": n_w2,
            "pack_bw": n_w3,
        },
        "biopku_bridge": biopku_summary["himmelreich_blau_2026_clinical_bh4_bridge"]["top16_cos7_matched"],
    }
    (WEB_DATA_DIR / "study_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("[OK] Built all PAH UCSC Track Hub binaries & webapp/data JSON bundles in", REPO)
    for fn in sorted(WEB_DATA_DIR.iterdir()):
        print(f"  data/{fn.name}: {fn.stat().st_size:,} B")


if __name__ == "__main__":
    main()
