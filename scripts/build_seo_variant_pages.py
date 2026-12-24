#!/usr/bin/env python3
"""Generate static SEO-crawlable HTML pages for PAH variants, all 13 coding exons,
a master variant directory, and an updated sitemap.xml.

Covers:
  - variants/<p.Xxx###Yyy>.html : Dedicated indexable pages for every experimentally or
    clinically benchmarked PAH missense variant (COS-7 panel, BIOPKU Top-16 clinical BH4
    alleles, 15 co-expressed genotypes, and 15 sepiapterin-treated patient cases).
  - exons/exon-1.html .. exons/exon-13.html : Complete static HTML tables covering all
    8,569 human PAH missense substitutions (+ 19 Met1 start-loss = 8,588 rows) so search
    engines can index every single amino-acid change without executing JavaScript.
  - variants/index.html : Master directory linking all featured variant pages & 13 exons.
  - sitemap.xml : Complete XML sitemap for Google Search Console & Bing Webmaster Tools.

License: Academic & Non-Commercial Research Use Only (CC BY-NC-SA 4.0).
Contact: sebahattin.cirak@uni-ulm.de
"""

from __future__ import annotations

import datetime
import html
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

REPO = Path(__file__).resolve().parents[1]
DATA_DIR = REPO / "webapp/data"
VARIANTS_DIR = REPO / "variants"
EXONS_DIR = REPO / "exons"

SITE_URL = "https://drscirak-cloud.github.io/pah-ucsc-trackhub-2026"
HUB_URL = f"{SITE_URL}/hub.txt"
LASTMOD = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d")

# Verified GRCh38 coding exon intervals (chr12 minus strand, NM_000277.3)
EXON_COORDS: Dict[int, Tuple[int, int, str]] = {
    1:  (102917071, 102917130, "c.1-c.60"),
    2:  (102912791, 102912898, "c.61-c.168"),
    3:  (102894735, 102894918, "c.169-c.352"),
    4:  (102877462, 102877550, "c.353-c.441"),
    5:  (102866596, 102866663, "c.442-c.509"),
    6:  (102855136, 102855332, "c.510-c.706"),
    7:  (102852815, 102852950, "c.707-c.842"),
    8:  (102851687, 102851756, "c.843-c.912"),
    9:  (102846895, 102846951, "c.913-c.969"),
    10: (102844336, 102844431, "c.970-c.1065"),
    11: (102843646, 102843779, "c.1066-c.1199"),
    12: (102840400, 102840515, "c.1200-c.1315"),
    13: (102839175, 102839218, "c.1316-c.1359"),
}

ZONE_META: Dict[str, Dict[str, str]] = {
    "Zone_IA": {
        "short": "Zone IA",
        "patient": "Inner Cofactor Pocket (<= 8 A, BH4/Fe)",
        "expert": "Zone IA (BH4 or Fe(II) <= 8.0 A)",
        "cls": "z-ia",
        "patient_explain": (
            "This change sits directly inside the tetrahydrobiopterin (BH4) cofactor and catalytic iron pocket (<= 8 A from BH4 or catalytic iron). "
            "In published COS-7 cell assays using a fixed 75 uM BH4 measurement buffer, none of the variants in this shell gained activity (0/9). "
            "Patients with variants close to the cofactor pocket can still benefit clinically from oral sepiapterin or BH4, so a negative cell assay does not exclude clinical response."
        ),
        "expert_explain": (
            "Inner catalytic pocket shell (d_Ligand <= 8.0 A from the 17-atom bound BH4 ring or d_Fe <= 8.0 A from catalytic Fe(II) in PDB 6HYC BIOMOLECULE 1). "
            "Zero of nine tested COS-7 variants met >= +2.0 percentage points at 20 uM sepiapterin, whereas fixed 75 uM exogenous BH4 lysates can mask intracellular cofactor-saturation gains."
        ),
    },
    "Zone_IB": {
        "short": "Zone IB",
        "patient": "Near Cofactor Pocket (8-12 A, BH4/Fe)",
        "expert": "Zone IB (outside Zone IA, BH4 or Fe(II) <= 12.0 A)",
        "cls": "z-ib",
        "patient_explain": (
            "This change sits in the immediate structural shell surrounding the BH4 cofactor and catalytic iron pocket (outside Zone IA, within 12 A of BH4 or iron). "
            "Fixed-cofactor COS-7 cell tests detected no responders in this region (0/10), yet clinical reports document blood phenylalanine reductions in patients carrying Zone IB variants such as p.Leu348Val."
        ),
        "expert_explain": (
            "Proximal cofactor shell (outside Zone IA, d_Ligand <= 12.0 A from 17-atom bound BH4 or d_Fe <= 12.0 A from catalytic Fe(II) in PDB 6HYC BIOMOLECULE 1). "
            "Zero of ten tested COS-7 variants responded (>= +2.0 pp at 20 uM sepiapterin), while clinical BH4 and sepiapterin responses occur (for example p.Leu348Val: 32.2% BIOPKU BH4 rate across 90 carriers, and clinical improvement in both reported sepiapterin-treated carriers)."
        ),
    },
    "Zone_IIA": {
        "short": "Zone IIA",
        "patient": "Outer Regulatory Domain (ACT)",
        "expert": "Zone IIA (Resolved ACT Domain, residues 34-110, > 12 A)",
        "cls": "z-iia",
        "patient_explain": (
            "This change sits in the outer ACT regulatory domain far from the active pocket (> 12 A). "
            "Variants in this region frequently respond in cellular chaperone tests because stabilizing the outer regulatory switch improves folding and steady-state enzyme levels."
        ),
        "expert_explain": (
            "Resolved ACT regulatory domain (residues 34-110, > 12.0 A from BH4/Fe): "
            "6/11 (54.5%) tested COS-7 variants responded (>= +2.0 pp at 20 uM sepiapterin), including p.Ile65Thr (+41.24 pp) and p.Leu48Ser (+20.02 pp)."
        ),
    },
    "Zone_IIB": {
        "short": "Zone IIB",
        "patient": "Subunit Interface or C-Terminal Region",
        "expert": "Zone IIB (Dimer/Tetramer Interface <= 6.0 A or residue >= 385, > 12 A)",
        "cls": "z-iib",
        "patient_explain": (
            "This change sits where the four PAH enzyme subunits meet or along the C-terminal oligomerization region (> 12 A from BH4). "
            "Variants in this zone showed the highest cellular response rate in published sepiapterin assays."
        ),
        "expert_explain": (
            "Dimer/tetramer interface (<= 6.0 A) or C-terminal residue >= 385 (> 12.0 A from BH4/Fe): "
            "highest COS-7 response rate (8/12 = 66.7% Mendeley; 9/13 = 69.2% FDA Table 56), including p.Glu390Gly, p.Val388Met, p.Arg261Gln, and p.Asp415Asn."
        ),
    },
    "Zone_IIC": {
        "short": "Zone IIC",
        "patient": "Outer Scaffold or Flexible Tail",
        "expert": "Zone IIC (Distal Scaffold > 12 A or Unmodeled N-Tail)",
        "cls": "z-iic",
        "patient_explain": (
            "This change sits on the outer surface scaffold or flexible N-terminal tail away from the active site. "
            "Cellular and clinical responses vary by substitution and should be interpreted together with the second PAH allele."
        ),
        "expert_explain": (
            "Distal non-pocket surface scaffold (> 12.0 A) or sequence-only terminal residues (2-21, 451-452): "
            "intermediate COS-7 response rate (2/7 = 28.6%)."
        ),
    },
    "Zone_III": {
        "short": "Zone III",
        "patient": "Deep Core or Arg408 Hinge",
        "expert": "Zone III (Buried Core / Proline / Arg408 Hinge)",
        "cls": "z-iii",
        "patient_explain": (
            "This change affects a tightly packed core position or the critical Arg408 structural hinge. "
            "Single-variant laboratory assays rarely show rescue here (0/8), so clinical response usually depends strongly on the second copy of the PAH gene."
        ),
        "expert_explain": (
            "Deterministic buried-core or hinge disruption rule (8 A packing >= 110 heavy atoms with Grantham >= 95 or |dVol| >= 50 A^3, Pro substitution, or Arg408 hinge): "
            "0/8 COS-7 responders."
        ),
    },
}

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}


def esc(val: object) -> str:
    return html.escape("" if val is None else str(val), quote=True)


def fmt(val: Optional[float], digits: int = 2, suffix: str = "") -> str:
    if val is None or val == "":
        return "-"
    return f"{float(val):.{digits}f}{suffix}"


def ucsc_link(gstart: int, gend: int, pad: int = 60) -> str:
    s = max(1, int(gstart) - pad)
    e = int(gend) + pad
    return f"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&hubUrl={HUB_URL}&position=chr12:{s}-{e}"


def extract_missense_from_case_text(text: str) -> List[str]:
    found: List[str] = []
    for m in re.finditer(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", text):
        a1, pos, a2 = m.group(1), m.group(2), m.group(3)
        if a1 in AA3_TO_1 and a2 in AA3_TO_1 and a1 != a2:
            found.append(f"{AA3_TO_1[a1]}{pos}{AA3_TO_1[a2]}")
    return found


def unpack_atlas_row(r: list) -> dict:
    return {
        "var": r[0], "hgvs3": r[1], "pos": int(r[2]), "exon": int(r[3]),
        "gstart": int(r[4]), "gend": int(r[5]), "dom": r[6], "prov": r[7], "zone": r[8],
        "dLig": r[9], "dFe": r[10], "dGlu": r[11], "dDim": r[12], "dTet": r[13],
        "pack": r[14], "inter": r[15], "gran": r[16], "dVol": r[17], "dChg": r[18], "dKD": r[19],
        "met1": r[20] == 1,
        "c0": r[21], "c20": r[22], "cd20": r[23], "cResp": r[24],
        "apv": r[25], "pheno": r[26], "bh4Rate": r[27], "bh4N": r[28], "cases": r[29],
    }


def render_page_shell(
    *,
    title: str,
    description: str,
    keywords: str,
    canonical: str,
    rel_root: str,
    json_ld: dict,
    body_html: str,
) -> str:
    ld_str = json.dumps(json_ld, indent=2, ensure_ascii=False)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <meta name="color-scheme" content="light dark">
  <title>{esc(title)}</title>
  <meta name="description" content="{esc(description)}">
  <meta name="keywords" content="{esc(keywords)}">
  <meta name="author" content="Prof. Dr. med. Sebahattin Cirak">
  <meta name="robots" content="index, follow">
  <link rel="canonical" href="{esc(canonical)}">
  <meta property="og:type" content="article">
  <meta property="og:title" content="{esc(title)}">
  <meta property="og:description" content="{esc(description)}">
  <meta property="og:url" content="{esc(canonical)}">
  <meta property="og:image" content="{SITE_URL}/webapp/preview.png">
  <meta name="twitter:card" content="summary_large_image">
  <meta name="twitter:title" content="{esc(title)}">
  <meta name="twitter:description" content="{esc(description)}">
  <link rel="icon" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E%3Crect width='32' height='32' rx='6' fill='%2300468B'/%3E%3Ctext x='16' y='21' text-anchor='middle' font-family='sans-serif' font-size='13' font-weight='700' fill='%23fff'%3EPAH%3C/text%3E%3C/svg%3E">
  <script type="application/ld+json">
{ld_str}
  </script>
  <link rel="stylesheet" href="{rel_root}webapp/styles.css">
  <style>
    .crumb {{ font-size: 0.84rem; color: var(--fg-muted); margin-bottom: 0.8rem; }}
    .crumb a {{ color: var(--navy); text-decoration: none; }}
    .crumb a:hover {{ text-decoration: underline; }}
    .seo-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap: 0.75rem; margin: 0.9rem 0; }}
    .seo-box {{ border: 1px solid var(--border); border-radius: 6px; padding: 0.75rem 0.9rem; background: var(--bg-soft); }}
    .seo-k {{ display: block; font-size: 0.75rem; color: var(--fg-muted); text-transform: uppercase; letter-spacing: 0.03em; }}
    .seo-v {{ display: block; font-size: 1.02rem; font-weight: 600; margin-top: 0.2rem; }}
    .link-pills {{ display: flex; flex-wrap: wrap; gap: 0.45rem; margin-top: 0.6rem; }}
    .compact-table th, .compact-table td {{ padding: 0.42rem 0.55rem; font-size: 0.84rem; }}
  </style>
</head>
<body>
  <header class="site-header">
    <div class="container header-inner">
      <div class="brand">
        <div>
          <span class="badge-pill">GRCh38 / hg38 &middot; NM_000277.3 &middot; NP_000268.1 &middot; UniProt P00439</span>
          <span class="badge-pill badge-nc">Academic &amp; Non-Commercial Only (CC BY-NC-SA 4.0)</span>
        </div>
        <h1 style="font-size:1.35rem;margin-top:0.35rem;"><em>PAH</em> 3D Cofactor Proximity &amp; Sepiapterin Variant Atlas</h1>
      </div>
      <div class="header-actions">
        <a class="btn btn-primary" href="{rel_root}">Interactive Portal &amp; 3D Viewer</a>
        <a class="btn" href="{rel_root}variants/index.html">Variant &amp; Exon Directory</a>
        <a class="btn" href="{rel_root}patient-clinician-guide.html">Patient &amp; Clinician Guide</a>
        <a class="btn" href="{rel_root}biochemist-geneticist-guide.html">Biochemist Guide</a>
      </div>
    </div>
  </header>

  <main class="container" style="padding-block:1.25rem 2.2rem;">
{body_html}
    <div class="license-banner" style="margin-top:1.5rem;" role="note">
      <strong>Academic &amp; Non-Commercial Research License (CC BY-NC-SA 4.0):</strong>
      Free for academic research, university metabolic clinics, teaching, and patient information with citation. Commercial use, diagnostic software embedding, proprietary database integration, or commercial AI training is prohibited without prior written license from Ulm University Medical Center (<a href="{rel_root}LICENSE">Full License</a> &middot; Contact: <code>sebahattin.cirak@uni-ulm.de</code>). Not an EU IVDR/MDR or US FDA certified medical device.
    </div>
  </main>

  <footer class="site-footer">
    <div class="container footer-grid">
      <div>
        <strong>PAH 3D Cofactor Proximity &amp; Sepiapterin Variant Atlas (GRCh38 / NM_000277.3)</strong><br>
        Prof. Dr. med. Sebahattin Cirak &middot; Ulm University Medical Center &middot; DZKJ partner site Ulm &middot; ORCID: <a href="https://orcid.org/0009-0001-1011-2618" target="_blank" rel="noopener">0009-0001-1011-2618</a>
      </div>
      <div>
        <strong>Academic &amp; Non-Commercial Use Only</strong> (<a href="{rel_root}LICENSE">CC BY-NC-SA 4.0</a>)<br>
        Contact: <code>sebahattin.cirak@uni-ulm.de</code> &middot; <a href="{rel_root}sitemap.xml">XML Sitemap</a>
      </div>
    </div>
  </footer>
</body>
</html>
"""


def main() -> None:
    atlas_raw = json.loads((DATA_DIR / "atlas_8588.json").read_text(encoding="utf-8"))
    cos7_list = json.loads((DATA_DIR / "cos7_57.json").read_text(encoding="utf-8"))
    bh4_list = json.loads((DATA_DIR / "clinical_bh4_16.json").read_text(encoding="utf-8"))
    cases_list = json.loads((DATA_DIR / "clinical_cases_15.json").read_text(encoding="utf-8"))
    coexpr_list = json.loads((DATA_DIR / "coexpr_15.json").read_text(encoding="utf-8"))
    lit_path = DATA_DIR / "literature_evidence.json"
    lit_json = json.loads(lit_path.read_text(encoding="utf-8")) if lit_path.exists() else {}
    lit_vars: Dict[str, dict] = lit_json.get("variants", {})
    lit_date = lit_json.get("generated_date", LASTMOD)

    atlas_rows = [unpack_atlas_row(r) for r in atlas_raw["rows"]]
    by_var: Dict[str, dict] = {d["var"]: d for d in atlas_rows}
    by_exon: Dict[int, List[dict]] = defaultdict(list)
    for d in atlas_rows:
        by_exon[d["exon"]].append(d)

    cos7_by_var = {x["var"]: x for x in cos7_list}
    bh4_by_var = {x["var"]: x for x in bh4_list}

    # Map clinical cases and co-expression records to individual missense variants
    cases_by_var: Dict[str, List[dict]] = defaultdict(list)
    for c in cases_list:
        seen_in_case = set()
        for v in extract_missense_from_case_text(c["a1"] + " " + c["a2"]):
            if v in by_var and v not in seen_in_case:
                cases_by_var[v].append(c)
                seen_in_case.add(v)

    coexpr_by_var: Dict[str, List[dict]] = defaultdict(list)
    for g in coexpr_list:
        for a in (g["allele1"], g["allele2"]):
            if a in by_var:
                if g not in coexpr_by_var[a]:
                    coexpr_by_var[a].append(g)

    # Featured variants = union of COS-7, BIOPKU Top-16 BH4, clinical cases, and co-expressed genotypes
    featured_vars_set = set(cos7_by_var) | set(bh4_by_var) | set(cases_by_var) | set(coexpr_by_var)
    featured_vars = sorted(
        [by_var[v] for v in featured_vars_set if v in by_var],
        key=lambda x: (x["pos"], x["var"]),
    )
    featured_lookup = {d["var"]: d["hgvs3"] for d in featured_vars}

    VARIANTS_DIR.mkdir(parents=True, exist_ok=True)
    EXONS_DIR.mkdir(parents=True, exist_ok=True)
    for old_f in VARIANTS_DIR.glob("*.html"):
        old_f.unlink()
    for old_f in EXONS_DIR.glob("*.html"):
        old_f.unlink()

    sitemap_urls: List[Tuple[str, str]] = [
        (f"{SITE_URL}/", "1.0"),
        (f"{SITE_URL}/patient-clinician-guide.html", "0.9"),
        (f"{SITE_URL}/biochemist-geneticist-guide.html", "0.9"),
        (f"{SITE_URL}/variants/index.html", "0.9"),
        (f"{SITE_URL}/description.html", "0.7"),
    ]

    # 1. Build individual static SEO pages for all featured benchmarked/clinical variants
    for d in featured_vars:
        v = d["var"]
        hgvs3 = d["hgvs3"]
        zm = ZONE_META.get(d["zone"], ZONE_META["Zone_IIC"])
        c7 = cos7_by_var.get(v)
        bh = bh4_by_var.get(v)
        v_cases = cases_by_var.get(v, [])
        v_coexpr = coexpr_by_var.get(v, [])
        lv = lit_vars.get(v, {})
        kuv = lv.get("kuvan_bh4")
        sep_ev = lv.get("sepiapterin")
        watch_list = lv.get("pubmed_watch", [])

        cdna_str = ""
        if bh and bh.get("cdna"):
            cdna_str = bh["cdna"]
        elif lv.get("biopku_cdna"):
            cdna_str = lv["biopku_cdna"]
        elif c7 and c7.get("cdna") and c7["cdna"].startswith("c."):
            cdna_str = c7["cdna"]

        cdna_title_part = f" ({cdna_str})" if cdna_str else ""
        page_title = f"PAH {hgvs3} ({v}){cdna_title_part} | {zm['short']} 3D Cofactor Distance & Sepiapterin Benchmark"
        d_lig_txt = f"{fmt(d['dLig'], 2)} A" if d["dLig"] is not None else "unmodeled terminal residue"
        desc_parts = [
            f"Human PAH variant {hgvs3} ({v}, NM_000277.3 exon {d['exon']}, chr12:{d['gstart']}-{d['gend']}): {zm['expert']}, BH4 cofactor distance {d_lig_txt}, {d['dom']}."
        ]
        if c7:
            sign = "+" if c7["d20"] >= 0 else ""
            desc_parts.append(
                f"COS-7 sepiapterin assay: {fmt(c7['c0'], 2)}% to {fmt(c7['c20'], 2)}% WT ({sign}{fmt(c7['d20'], 2)} pp)."
            )
        if bh:
            desc_parts.append(
                f"BIOPKU clinical BH4 response rate: {fmt(bh['bh4Rate'], 1)}% across {bh['carriers']} carriers."
            )
        elif d["apv"] is not None:
            desc_parts.append(f"BIOPKU APV {fmt(d['apv'], 1)} ({d['pheno']}).")
        description = " ".join(desc_parts)

        kw_items = [
            "PAH", hgvs3, v, f"PAH {hgvs3}", f"PAH {v}", "phenylketonuria", "PKU",
            "sepiapterin", "Sephience", "BH4", "sapropterin", "NM_000277.3", "NP_000268.1",
            "P00439", "GRCh38", f"Exon {d['exon']}", zm["short"], d["dom"],
        ]
        if cdna_str:
            kw_items.extend([cdna_str, f"NM_000277.3:{cdna_str}"])
        keywords = ", ".join(kw_items)
        canonical = f"{SITE_URL}/variants/{hgvs3}.html"

        # Build clinical / co-expression / COS-7 subsections
        cos7_block = ""
        if c7:
            sign = "+" if c7["d20"] >= 0 else ""
            cos7_block = f"""
      <div class="card">
        <h3>Published COS-7 Cellular Sepiapterin Assay</h3>
        <div class="seo-grid">
          <div class="seo-box"><span class="seo-k">0 uM Baseline Activity</span><span class="seo-v">{fmt(c7['c0'], 2)}% WT (&plusmn; {fmt(c7['c0_sd'], 2)})</span></div>
          <div class="seo-box"><span class="seo-k">5 uM Sepiapterin</span><span class="seo-v">{fmt(c7['c5'], 2)}% WT</span></div>
          <div class="seo-box"><span class="seo-k">20 uM Sepiapterin</span><span class="seo-v">{fmt(c7['c20'], 2)}% WT (&plusmn; {fmt(c7['c20_sd'], 2)})</span></div>
          <div class="seo-box"><span class="seo-k">Net Gain (&Delta;20 uM)</span><span class="seo-v">{sign}{fmt(c7['d20'], 2)} pp ({'Responder >= +2.0 pp' if c7['resp'] else 'Non-responder (< +2.0 pp)'})</span></div>
        </div>
        <p style="font-size:0.86rem;color:var(--fg-muted);margin:0;">Source: Published COS-7 transient-expression lysate dataset assayed at fixed 75 uM exogenous BH<sub>4</sub>. A negative single-point lysate result does not exclude clinical benefit in patients.</p>
      </div>"""

        bh4_block = ""
        if bh or d["apv"] is not None:
            bh4_cells = []
            if d["apv"] is not None:
                bh4_cells.append(f'<div class="seo-box"><span class="seo-k">BIOPKU APV &amp; Phenotype</span><span class="seo-v">{fmt(d["apv"], 1)} ({esc(d["pheno"] or "-")})</span></div>')
            if bh:
                bh4_cells.append(f'<div class="seo-box"><span class="seo-k">Clinical BH<sub>4</sub> Response Rate</span><span class="seo-v">{fmt(bh["bh4Rate"], 1)}% across {bh["carriers"]} carriers</span></div>')
                bh4_cells.append(f'<div class="seo-box"><span class="seo-k">Reference cDNA (NM_000277.3)</span><span class="seo-v"><code>{esc(bh["cdna"])}</code></span></div>')
            bh4_block = f"""
      <div class="card">
        <h3>BIOPKU Allelic Phenotype &amp; Clinical BH<sub>4</sub> Benchmark</h3>
        <div class="seo-grid">{''.join(bh4_cells)}</div>
        <p style="font-size:0.86rem;color:var(--fg-muted);margin:0;">Clinical BH<sub>4</sub> response rates reflect published BIOPKU milder-allele summaries (Himmelreich &amp; Blau, <em>J Inherit Metab Dis</em> 2026;49:e70220). Because sepiapterin can reduce blood phenylalanine even in prior sapropterin non-responders, clinical BH<sub>4</sub> rates and sepiapterin response are distinct endpoints.</p>
      </div>"""

        coexpr_block = ""
        if v_coexpr:
            rows_html = []
            for g in v_coexpr:
                sign_d = "+" if g["obsD20"] >= 0 else ""
                sign_e = "+" if g["excess"] >= 0 else ""
                rows_html.append(
                    f"<tr><td><code>{esc(g['genotype'])}</code></td>"
                    f"<td class='num'>{fmt(g['obs0'], 2)}%</td>"
                    f"<td class='num'>{fmt(g['obs20'], 2)}% (&plusmn;{fmt(g['obs20_sd'], 2)})</td>"
                    f"<td class='num'>{sign_d}{fmt(g['obsD20'], 2)} pp</td>"
                    f"<td class='num'>{fmt(g['add20'], 2)}%</td>"
                    f"<td class='num'>{sign_e}{fmt(g['excess'], 2)} pp</td>"
                    f"<td>{'Responder' if g['resp'] else 'Non-responder'}</td></tr>"
                )
            coexpr_block = f"""
      <div class="card">
        <h3>Co-Expressed Compound-Heterozygous COS-7 Genotypes Carrying {esc(hgvs3)}</h3>
        <div class="table-wrap">
          <table class="compact-table">
            <thead><tr><th>Genotype</th><th class="num">0 uM WT%</th><th class="num">20 uM WT%</th><th class="num">Gain</th><th class="num">Additive Pred.</th><th class="num">Excess vs. Add.</th><th>Status</th></tr></thead>
            <tbody>{''.join(rows_html)}</tbody>
          </table>
        </div>
      </div>"""

        cases_block = ""
        if v_cases:
            case_items = []
            for c in v_cases:
                case_items.append(
                    f"<li><strong>{esc(c['id'])}</strong> ({esc(c['series'])}, {esc(c['ref'])}): "
                    f"Genotype <code>{esc(c['a1'])}</code> / <code>{esc(c['a2'])}</code> "
                    f"(GPV {esc(c['gpv'])}). {esc(c['endpoint'])}: {esc(c['baseline'])} &rarr; <strong>{esc(c['onSep'])}</strong>. "
                    f"Notes: {esc(c['notes'])}.</li>"
                )
            cases_block = f"""
      <div class="card">
        <h3>Published Clinical Sepiapterin Patient Reports Carrying {esc(hgvs3)}</h3>
        <ul style="margin:0.4rem 0 0;padding-inline-start:1.25rem;line-height:1.55;">{''.join(case_items)}</ul>
      </div>"""

        lit_summary_block = ""
        if kuv or sep_ev or watch_list:
            kuv_txt = esc(kuv["cases_label"]) + " " + "".join(
                f'<a class="pmid-link" target="_blank" rel="noopener" href="https://pubmed.ncbi.nlm.nih.gov/{esc(p)}/">PMID {esc(p)}</a>'
                for p in (kuv.get("pmids") or [])
            ) if kuv else "No curated allele-level count in Top-16 BIOPKU / Gundorova tables"
            sep_txt = esc(sep_ev["cases_label"]) + " " + "".join(
                f'<a class="pmid-link" target="_blank" rel="noopener" href="https://pubmed.ncbi.nlm.nih.gov/{esc(p)}/">PMID {esc(p)}</a>'
                for p in (sep_ev.get("pmids") or [])
            ) if sep_ev else "No published genotyped clinical sepiapterin case series yet"
            watch_ul = ""
            if watch_list:
                w_items = "".join(
                    f'<li><strong>{esc(w["year"])}</strong> (<em>{esc(w["journal"])}</em>): {esc(w["title"])} '
                    f'<a class="pmid-link" target="_blank" rel="noopener" href="{esc(w["url"])}">PMID {esc(w["pmid"])}</a></li>'
                    for w in watch_list[:5]
                )
                watch_ul = f'<p style="font-size:0.84rem;margin:0.65rem 0 0.2rem;"><strong>Monthly Automated PubMed / Europe PMC Watch (updated {esc(lit_date)}):</strong></p><ul style="margin:0;padding-inline-start:1.25rem;font-size:0.84rem;">{w_items}</ul>'
            lit_summary_block = f"""
      <div class="card">
        <h3>Clinical Therapy Evidence: Kuvan / Sapropterin (BH<sub>4</sub>) &amp; Sepiapterin</h3>
        <div class="seo-grid">
          <div class="seo-box"><span class="seo-k">Kuvan / Sapropterin (BH<sub>4</sub>) Response</span><span class="seo-v" style="font-size:0.9rem;">{kuv_txt}</span></div>
          <div class="seo-box"><span class="seo-k">Sepiapterin (Sephience) Clinical Response</span><span class="seo-v" style="font-size:0.9rem;">{sep_txt}</span></div>
        </div>
        {watch_ul}
      </div>"""

        # Internal links to other featured variants in the same zone or exon
        peer_links = [
            f'<a class="chip" href="{esc(p["hgvs3"])}.html">{esc(p["hgvs3"])} ({esc(p["var"])})</a>'
            for p in featured_vars
            if p["var"] != v and (p["exon"] == d["exon"] or p["zone"] == d["zone"])
        ][:12]

        body_html = f"""
    <nav class="crumb" aria-label="Breadcrumb">
      <a href="../">PAH Variant Atlas Home</a> &rsaquo;
      <a href="index.html">Featured Variants</a> &rsaquo;
      <a href="../exons/exon-{d['exon']}.html">Exon {d['exon']}</a> &rsaquo;
      <span>{esc(hgvs3)} ({esc(v)})</span>
    </nav>

    <div class="card">
      <div class="detail-header">
        <div>
          <h2 style="margin:0 0 0.35rem;font-size:1.45rem;"><em>PAH</em> {esc(hgvs3)} (<code>{esc(v)}</code>){f' &middot; <code>{esc(cdna_str)}</code>' if cdna_str else ''}</h2>
          <span class="zone-pill {zm['cls']}">{esc(zm['expert'])}</span>
          <span style="margin-inline-start:0.5rem;font-size:0.88rem;color:var(--fg-muted);">Exon {d['exon']} &middot; <code>chr12:{d['gstart']:,}-{d['gend']:,}</code> (GRCh38, minus strand) &middot; {esc(d['dom'])}</span>
        </div>
        <div class="header-actions">
          <a class="btn btn-primary" href="../?variant={esc(v)}">Open Interactive Atlas &amp; Copy Arztbrief Snippet</a>
          {f'<a class="btn" href="../?variant={esc(v)}&amp;tab=structure">Inspect Residue {d["pos"]} in 3D</a>' if 22 <= d['pos'] <= 450 else ''}
          <a class="btn" target="_blank" rel="noopener" href="{esc(ucsc_link(d['gstart'], d['gend']))}">Open in UCSC Browser</a>
        </div>
      </div>

      <div class="plain-explain-box" style="margin-top:0.9rem;">
        <strong>Patients &amp; Clinicians Summary:</strong> {esc(zm['patient_explain'])}
        Always discuss genetic findings and sepiapterin or BH<sub>4</sub> treatment trials with a metabolic physician, because clinical response depends on both copies of the <em>PAH</em> gene.
      </div>
    </div>

    <div class="card">
      <h3>Biochemists &amp; Geneticists: Quantitative 3D Structural Profile (PDB 6HYC BIOMOLECULE 1)</h3>
      <p style="font-size:0.88rem;margin-top:0;">{esc(zm['expert_explain'])}</p>
      <div class="seo-grid">
        <div class="seo-box"><span class="seo-k">d_Ligand (17-atom BH<sub>4</sub>)</span><span class="seo-v">{fmt(d['dLig'], 2, ' A') if d['dLig'] is not None else 'Sequence-only'}</span></div>
        <div class="seo-box"><span class="seo-k">d_Fe(II) / d_Glu286</span><span class="seo-v">{fmt(d['dFe'], 2)} / {fmt(d['dGlu'], 2)} A</span></div>
        <div class="seo-box"><span class="seo-k">d_Dimer / d_Tetramer</span><span class="seo-v">{fmt(d['dDim'], 2)} / {fmt(d['dTet'], 2)} A</span></div>
        <div class="seo-box"><span class="seo-k">Packing (8 A) / InterSub</span><span class="seo-v">{fmt(d['pack'], 1)} / {fmt(d['inter'], 1)} atoms</span></div>
        <div class="seo-box"><span class="seo-k">Grantham / &Delta;Volume</span><span class="seo-v">{fmt(d['gran'], 1)} / {fmt(d['dVol'], 1, ' A^3')}</span></div>
        <div class="seo-box"><span class="seo-k">&Delta;Charge / &Delta;Kyte-Doolittle</span><span class="seo-v">{fmt(d['dChg'], 1)} / {fmt(d['dKD'], 1)}</span></div>
        <div class="seo-box"><span class="seo-k">Coordinate Provenance</span><span class="seo-v">{esc(d['prov'])}</span></div>
        <div class="seo-box"><span class="seo-k">Reference Transcript</span><span class="seo-v"><code>NM_000277.3</code> / <code>NP_000268.1</code></span></div>
      </div>
    </div>
{lit_summary_block}{cos7_block}{bh4_block}{coexpr_block}{cases_block}
    <div class="card">
      <h3>Related <em>PAH</em> Variants &amp; Exon {d['exon']} Catalog</h3>
      <p style="font-size:0.86rem;margin-top:0;">Browse all {len(by_exon[d['exon']])} theoretical substitutions in <a href="../exons/exon-{d['exon']}.html"><strong>PAH Exon {d['exon']} Complete Catalog</strong></a>, or jump to neighboring benchmarked variants:</p>
      <div class="link-pills">{''.join(peer_links)}</div>
    </div>
"""

        json_ld = {
            "@context": "https://schema.org",
            "@type": "WebPage",
            "name": page_title,
            "description": description,
            "url": canonical,
            "isPartOf": {
                "@type": "Dataset",
                "name": "Human PAH 8,569-Variant 3D Cofactor Proximity Atlas & UCSC Track Hub (GRCh38/hg38)",
                "url": f"{SITE_URL}/",
                "license": "https://creativecommons.org/licenses/by-nc-sa/4.0/",
            },
            "author": {
                "@type": "Person",
                "name": "Sebahattin Cirak",
                "sameAs": "https://orcid.org/0009-0001-1011-2618",
            },
            "dateModified": LASTMOD,
        }

        out_html = render_page_shell(
            title=page_title,
            description=description,
            keywords=keywords,
            canonical=canonical,
            rel_root="../",
            json_ld=json_ld,
            body_html=body_html,
        )
        (VARIANTS_DIR / f"{hgvs3}.html").write_text(out_html, encoding="utf-8")
        sitemap_urls.append((canonical, "0.8"))

    # 2. Build 13 static Exon Catalog pages covering ALL 8,588 rows (8,569 missense + 19 Met1)
    for ex_num in range(1, 14):
        rows = sorted(by_exon[ex_num], key=lambda x: (x["pos"], x["var"]))
        g_lo, g_hi, cdna_rng = EXON_COORDS[ex_num]
        pos_min, pos_max = rows[0]["pos"], rows[-1]["pos"]
        z_counts: Dict[str, int] = defaultdict(int)
        for r in rows:
            z_counts[r["zone"]] += 1

        page_title = f"PAH Exon {ex_num} Missense Variant Atlas (Residues {pos_min}-{pos_max}, {len(rows)} Variants) | GRCh38"
        description = (
            f"Complete static lookup table of all {len(rows)} human PAH exon {ex_num} substitutions "
            f"(NM_000277.3 {cdna_rng}, residues {pos_min}-{pos_max}, chr12:{g_lo:,}-{g_hi:,} GRCh38): "
            f"3D BH4 cofactor distances (PDB 6HYC), structural zones, COS-7 sepiapterin data, and UCSC Browser links."
        )
        sample_vars = ", ".join(r["hgvs3"] for r in rows if r["var"] in featured_lookup)[:220]
        keywords = f"PAH Exon {ex_num}, NM_000277.3 {cdna_rng}, GRCh38 chr12:{g_lo}-{g_hi}, PKU, phenylketonuria, sepiapterin, BH4, {sample_vars}"
        canonical = f"{SITE_URL}/exons/exon-{ex_num}.html"

        zone_summary = " &middot; ".join(
            f'<span class="zone-pill {ZONE_META[z]["cls"]}">{ZONE_META[z]["short"]}: {z_counts[z]}</span>'
            for z in ("Zone_IA", "Zone_IB", "Zone_IIA", "Zone_IIB", "Zone_IIC", "Zone_III")
            if z_counts[z] > 0
        )

        tr_list = []
        for r in rows:
            zm = ZONE_META.get(r["zone"], ZONE_META["Zone_IIC"])
            if r["var"] in featured_lookup:
                v_cell = f'<a href="../variants/{esc(r["hgvs3"])}.html"><strong>{esc(r["hgvs3"])}</strong></a>'
            else:
                v_cell = f'<a href="../?variant={esc(r["var"])}">{esc(r["hgvs3"])}</a>'
            ev_parts = []
            if r["cResp"] is not None:
                sign = "+" if r["cd20"] >= 0 else ""
                ev_parts.append(f"COS-7 {'Resp' if r['cResp'] else 'NR'} ({sign}{fmt(r['cd20'], 1)} pp)")
            if r["bh4Rate"] is not None:
                ev_parts.append(f"Clin BH4 {fmt(r['bh4Rate'], 1)}% (n={r['bh4N']})")
            elif r["apv"] is not None:
                ev_parts.append(f"APV {fmt(r['apv'], 1)}")
            if r["cases"]:
                ev_parts.append(f"Sepiapterin case: {r['cases']}")
            ev_txt = "; ".join(ev_parts) if ev_parts else "-"
            tr_list.append(
                f"<tr><td>{v_cell}</td>"
                f"<td><code>{esc(r['var'])}</code></td>"
                f"<td class='num'>{r['pos']}</td>"
                f"<td><code>chr12:{r['gstart']:,}</code></td>"
                f"<td><span class='zone-pill {zm['cls']}'>{zm['short']}</span></td>"
                f"<td class='num'>{fmt(r['dLig'], 2) if r['dLig'] is not None else 'Seq-only'}</td>"
                f"<td>{esc(ev_txt)}</td>"
                f"<td><a href='../?variant={esc(r['var'])}'>Atlas</a></td></tr>"
            )

        exon_nav_items = []
        for k in range(1, 14):
            style_attr = ' style="font-weight:700;border-color:var(--navy);"' if k == ex_num else ""
            exon_nav_items.append(f'<a class="chip" href="exon-{k}.html"{style_attr}>Exon {k}</a>')
        exon_nav = " ".join(exon_nav_items)

        body_html = f"""
    <nav class="crumb" aria-label="Breadcrumb">
      <a href="../">PAH Variant Atlas Home</a> &rsaquo;
      <a href="../variants/index.html">Variant &amp; Exon Directory</a> &rsaquo;
      <span>Exon {ex_num}</span>
    </nav>

    <div class="card">
      <div class="detail-header">
        <div>
          <h2 style="margin:0 0 0.35rem;font-size:1.4rem;"><em>PAH</em> Exon {ex_num} Complete Structural Variant Catalog</h2>
          <p style="margin:0;color:var(--fg-muted);font-size:0.9rem;">
            <code>NM_000277.3</code> ({cdna_rng}) &middot; Residues {pos_min}&ndash;{pos_max} &middot;
            <code>chr12:{g_lo:,}-{g_hi:,}</code> (GRCh38, minus strand) &middot; <strong>{len(rows)} substitutions</strong>
          </p>
        </div>
        <div class="header-actions">
          <a class="btn btn-primary" href="../">Open Interactive Search</a>
          <a class="btn" target="_blank" rel="noopener" href="{esc(ucsc_link(g_lo, g_hi, pad=120))}">Open Exon {ex_num} in UCSC Browser</a>
        </div>
      </div>
      <div style="margin-top:0.75rem;display:flex;flex-wrap:wrap;gap:0.4rem;">{zone_summary}</div>
      <div class="link-pills" style="margin-top:0.8rem;">{exon_nav}</div>
    </div>

    <div class="card">
      <h3>All {len(rows)} Substitutions in Exon {ex_num} (Three-Letter HGVS &amp; Single-Letter Codes)</h3>
      <p style="font-size:0.86rem;color:var(--fg-muted);margin-top:0;">Bold links open dedicated clinical/benchmark variant pages; all rows link directly into the interactive portal and 3D tetramer viewer.</p>
      <div class="table-wrap">
        <table class="compact-table">
          <thead>
            <tr>
              <th>Variant (NP_000268.1)</th>
              <th>Short</th>
              <th class="num">Residue</th>
              <th>GRCh38 Pos</th>
              <th>3D Zone</th>
              <th class="num">d_Ligand (A)</th>
              <th>Experimental / Clinical Evidence</th>
              <th>Portal</th>
            </tr>
          </thead>
          <tbody>
            {''.join(tr_list)}
          </tbody>
        </table>
      </div>
    </div>
"""

        json_ld = {
            "@context": "https://schema.org",
            "@type": "Dataset",
            "name": page_title,
            "description": description,
            "url": canonical,
            "license": "https://creativecommons.org/licenses/by-nc-sa/4.0/",
            "creator": {"@type": "Person", "name": "Sebahattin Cirak", "sameAs": "https://orcid.org/0009-0001-1011-2618"},
            "dateModified": LASTMOD,
        }

        out_html = render_page_shell(
            title=page_title,
            description=description,
            keywords=keywords,
            canonical=canonical,
            rel_root="../",
            json_ld=json_ld,
            body_html=body_html,
        )
        (EXONS_DIR / f"exon-{ex_num}.html").write_text(out_html, encoding="utf-8")
        sitemap_urls.append((canonical, "0.85"))

    # 3. Build master variants/index.html directory
    zone_sections = []
    for zkey in ("Zone_IA", "Zone_IB", "Zone_IIA", "Zone_IIB", "Zone_IIC", "Zone_III"):
        z_items = [d for d in featured_vars if d["zone"] == zkey]
        if not z_items:
            continue
        zm = ZONE_META[zkey]
        chips = "".join(
            f'<a class="chip" href="{esc(d["hgvs3"])}.html"><strong>{esc(d["hgvs3"])}</strong> ({esc(d["var"])})</a>'
            for d in z_items
        )
        zone_sections.append(
            f'<div style="margin-bottom:1rem;">'
            f'<h4 style="margin:0 0 0.4rem;"><span class="zone-pill {zm["cls"]}">{zm["short"]}</span> {esc(zm["expert"])} ({len(z_items)} variants)</h4>'
            f'<div class="link-pills">{chips}</div></div>'
        )

    exon_cards = []
    for ex_num in range(1, 14):
        rows = by_exon[ex_num]
        g_lo, g_hi, cdna_rng = EXON_COORDS[ex_num]
        pos_min = min(r["pos"] for r in rows)
        pos_max = max(r["pos"] for r in rows)
        exon_cards.append(
            f'<a class="seo-box" href="../exons/exon-{ex_num}.html" style="text-decoration:none;color:inherit;">'
            f'<span class="seo-k">NM_000277.3 {cdna_rng}</span>'
            f'<span class="seo-v" style="color:var(--navy);">Exon {ex_num} ({len(rows)} variants)</span>'
            f'<span style="font-size:0.8rem;color:var(--fg-muted);">Residues {pos_min}-{pos_max} &middot; chr12:{g_lo:,}-{g_hi:,}</span>'
            f'</a>'
        )

    dir_body = f"""
    <nav class="crumb" aria-label="Breadcrumb">
      <a href="../">PAH Variant Atlas Home</a> &rsaquo;
      <span>Variant &amp; Exon Directory</span>
    </nav>

    <div class="card">
      <h2 style="margin-top:0;"><em>PAH</em> Searchable Variant &amp; Exon Directory (All 8,569 Missense Variants)</h2>
      <p>This static directory provides direct crawlable pages for all <strong>{len(featured_vars)} experimentally or clinically benchmarked <em>PAH</em> missense variants</strong> (COS-7 sepiapterin panel, BIOPKU Top-16 clinical BH<sub>4</sub> alleles, co-expressed compound heterozygotes, and published sepiapterin-treated patients) as well as complete exon-by-exon tables covering all <strong>8,569 theoretical missense substitutions</strong> (+ 19 Met1 start-loss = 8,588 rows) on GRCh38 (<code>NM_000277.3</code> / <code>NP_000268.1</code>).</p>
    </div>

    <div class="card">
      <h3>Featured Clinical &amp; Benchmarked Variant Pages ({len(featured_vars)} Variants by 3D Zone)</h3>
      {''.join(zone_sections)}
    </div>

    <div class="card">
      <h3>Browse All 8,588 Substitutions by Coding Exon (Exons 1&ndash;13)</h3>
      <div class="seo-grid">{''.join(exon_cards)}</div>
    </div>
"""

    dir_title = f"PAH Variant & Exon Directory ({len(featured_vars)} Featured Variants & All 8,569 Missense Substitutions)"
    dir_desc = (
        f"Browse {len(featured_vars)} dedicated PAH variant pages and all 13 GRCh38 coding exon catalogs covering "
        f"all 8,569 human PAH missense substitutions with 3D BH4 cofactor distances, COS-7 sepiapterin data, and clinical BH4 benchmarks."
    )
    dir_ld = {
        "@context": "https://schema.org",
        "@type": "CollectionPage",
        "name": dir_title,
        "description": dir_desc,
        "url": f"{SITE_URL}/variants/index.html",
        "dateModified": LASTMOD,
    }
    (VARIANTS_DIR / "index.html").write_text(
        render_page_shell(
            title=dir_title,
            description=dir_desc,
            keywords="PAH variants, PKU mutation atlas, NM_000277.3 exons, sepiapterin, BH4, p.Arg408Trp, p.Arg261Gln, p.Leu348Val, p.Ile65Thr, p.Tyr414Cys",
            canonical=f"{SITE_URL}/variants/index.html",
            rel_root="../",
            json_ld=dir_ld,
            body_html=dir_body,
        ),
        encoding="utf-8",
    )

    # 4. Write sitemap.xml
    sm_lines = ['<?xml version="1.0" encoding="UTF-8"?>', '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">']
    for url, prio in sitemap_urls:
        sm_lines.append(f"  <url><loc>{esc(url)}</loc><lastmod>{LASTMOD}</lastmod><priority>{prio}</priority></url>")
    sm_lines.append("</urlset>\n")
    (REPO / "sitemap.xml").write_text("\n".join(sm_lines), encoding="utf-8")

    # Save featured list JSON so app.js can link directly to static variant pages
    (DATA_DIR / "featured_variants.json").write_text(
        json.dumps(sorted(featured_lookup.keys()), indent=2) + "\n", encoding="utf-8"
    )

    # Verify zero em-dashes and zero uniklinik-ulm.de in all generated HTML
    all_gen = list(VARIANTS_DIR.glob("*.html")) + list(EXONS_DIR.glob("*.html"))
    for p in all_gen:
        t = p.read_text(encoding="utf-8")
        assert "uniklinik-ulm.de" not in t, f"Legacy email found in {p}"
        assert "—" not in t and "&mdash;" not in t, f"Em-dash found in {p}"

    print(
        f"[OK] Generated {len(featured_vars)} variant pages + 13 exon catalogs (covering {len(atlas_rows)} rows) "
        f"+ variants/index.html + sitemap.xml ({len(sitemap_urls)} URLs)."
    )


if __name__ == "__main__":
    main()
