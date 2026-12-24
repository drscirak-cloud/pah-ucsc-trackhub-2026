#!/usr/bin/env python3
"""Monthly automated PubMed + Europe PMC literature updater & curated clinical
evidence builder for the PAH 3D Variant Atlas & UCSC Track Hub.

Designed to run standalone with Python 3 standard library only (zero pip installs)
both locally and via GitHub Actions (.github/workflows/monthly-literature-update.yml).

Outputs:
  - webapp/data/literature_evidence.json
      1) Curated clinical Kuvan/Sapropterin (BH4) and Sepiapterin (Sephience)
         variant-level response summaries (Yes/No/Variable, exact case/carrier counts,
         verified PMIDs/DOIs) + all 298 BIOPKU missense APV annotations.
      2) Verified landmark PAH/PKU bibliography (20 key references with PMIDs).
      3) Live monthly PubMed + Europe PMC literature feed mapped onto validated
         NP_000268.1 PAH missense variants (strictly separated from curated counts).

License: Academic & Non-Commercial Research Use Only (CC BY-NC-SA 4.0).
Contact: sebahattin.cirak@uni-ulm.de
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

REPO = Path(__file__).resolve().parents[1]
DATA_DIR = REPO / "webapp" / "data"
OUT_JSON = DATA_DIR / "literature_evidence.json"
BIOPKU_JSON = DATA_DIR / "biopku_apv_curated.json"
BH4_16_JSON = DATA_DIR / "clinical_bh4_16.json"
CASES_15_JSON = DATA_DIR / "clinical_cases_15.json"

USER_AGENT = "PAH-3D-Variant-Atlas-Monthly-Updater/1.0 (https://drscirak-cloud.github.io/pah-ucsc-trackhub-2026/; mailto:sebahattin.cirak@uni-ulm.de)"
NCBI_TOOL = "pah_ucsc_trackhub_2026"
NCBI_EMAIL = "sebahattin.cirak@uni-ulm.de"

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}
AA1_TO_3 = {v: k for k, v in AA3_TO_1.items()}

# ---------------------------------------------------------------------------
# 1. VERIFIED LANDMARK PAH / PKU / KUVAN / SEPIAPTERIN REFERENCES
#    Every PMID verified via NCBI PubMed E-utilities (Dec 2026).
# ---------------------------------------------------------------------------
LANDMARK_REFERENCES: List[dict] = [
    {
        "id": "blau2010",
        "pmid": "20971365",
        "doi": "10.1016/S0140-6736(10)60961-0",
        "citation": "Blau N, van Spronsen FJ, Levy HL. Phenylketonuria. Lancet. 2010;376(9750):1417-1427.",
        "topic": "Pathophysiology & Clinical Overview",
        "audience": "both",
    },
    {
        "id": "wegberg2025",
        "pmid": "40378670",
        "doi": "10.1016/j.ymgme.2025.109125",
        "citation": "van Wegberg AMJ, MacDonald A, Ahring K, et al. European guidelines on diagnosis and treatment of phenylketonuria: first revision. Mol Genet Metab. 2025;145(2):109125.",
        "topic": "Clinical Guidelines",
        "audience": "clinician",
    },
    {
        "id": "hillert2020",
        "pmid": "32668217",
        "doi": "10.1016/j.ajhg.2020.06.006",
        "citation": "Hillert A, Anikster Y, Belanger-Quintana A, et al. The genetic landscape and epidemiology of phenylketonuria (16,092 patients). Am J Hum Genet. 2020;107(2):234-250.",
        "topic": "Epidemiology & BIOPKU",
        "audience": "both",
    },
    {
        "id": "garbade2019",
        "pmid": "29997390",
        "doi": "10.1038/s41436-018-0081-x",
        "citation": "Garbade SF, Shen N, Himmelreich N, et al. Allelic phenotype values: a model for genotype-based phenotype prediction in phenylketonuria. Genet Med. 2019;21(3):580-590.",
        "topic": "BIOPKU APV / GPV",
        "audience": "both",
    },
    {
        "id": "himmelreich2026",
        "pmid": "42324069",
        "doi": "10.1002/jimd.70220",
        "citation": "Himmelreich N, Blau N. Integrating functional consequence annotation with PAH allelic phenotype values refines prediction of tetrahydrobiopterin responsiveness (4,640 patients). J Inherit Metab Dis. 2026;49:e70220.",
        "topic": "Kuvan / BH4 Clinical Bridge",
        "audience": "both",
    },
    {
        "id": "gundorova2025",
        "pmid": "40730740",
        "doi": "10.1002/jimd.70067",
        "citation": "Gundorova P, Yousefi B, Woidy M, et al. Personalized genotype-based approach for treatment of phenylketonuria (99 PAH genotypes, 7,756 BIOPKU patients). J Inherit Metab Dis. 2025;48(5):e70067.",
        "topic": "Activity Landscapes & Kuvan / BH4",
        "audience": "expert",
    },
    {
        "id": "muntau2024",
        "pmid": "39368841",
        "doi": "10.1016/S0140-6736(24)01556-3",
        "citation": "Muntau AC, Longo N, Ezgu F, et al. Effects of oral sepiapterin on blood Phe concentration in a broad range of patients with phenylketonuria (APHENITY): international phase 3 trial. Lancet. 2024;404(10460):1333-1345.",
        "topic": "Sepiapterin Phase 3 (APHENITY)",
        "audience": "clinician",
    },
    {
        "id": "gizewska2026",
        "pmid": "41616812",
        "doi": "10.1016/j.metabol.2026.156513",
        "citation": "Gizewska M, Inwood A, Tycova R, et al. Efficacy and safety of sepiapterin versus sapropterin in patients with phenylketonuria (AMPLIPHY phase 3 crossover trial). Metabolism. 2026;178:156513.",
        "topic": "Sepiapterin vs. Sapropterin (AMPLIPHY)",
        "audience": "clinician",
    },
    {
        "id": "bratkovic2022",
        "pmid": "34973284",
        "doi": "10.1016/j.metabol.2022.155116",
        "citation": "Bratkovic D, Margvelashvili L, Tchan MC, Nisbet J, Smith N. PTC923 (sepiapterin) lowers elevated blood phenylalanine in subjects with phenylketonuria: phase 2 active-controlled crossover study. Metabolism. 2022;128:155116.",
        "topic": "Sepiapterin Phase 2",
        "audience": "clinician",
    },
    {
        "id": "lubout2026",
        "pmid": "42775060",
        "doi": "10.1016/j.ymgmr.2026.101362",
        "citation": "Lubout CMA, et al. Lower blood phenylalanine concentrations may be of clinical benefit in adults with phenylketonuria (8 genotyped adults on sepiapterin). Mol Genet Metab Rep. 2026;49:101362.",
        "topic": "Sepiapterin Clinical Case Series",
        "audience": "clinician",
    },
    {
        "id": "pinto2026",
        "pmid": "42942947",
        "doi": "10.3390/nu18203376",
        "citation": "Pinto A, et al. Sepiapterin enables liberalisation of natural protein intake while improving metabolic control in adolescents with phenylketonuria (7 genotyped adolescents). Nutrients. 2026;18(20):3376.",
        "topic": "Sepiapterin Clinical Case Series",
        "audience": "clinician",
    },
    {
        "id": "vucko2026",
        "pmid": "42241871",
        "doi": "10.1016/j.ymgme.2026.110153",
        "citation": "Vucko ER, Arduini K, Becker K, et al. Real-world experience with sepiapterin in phenylketonuria: a single-center retrospective analysis. Mol Genet Metab. 2026;148(4):110153.",
        "topic": "Sepiapterin Real-World Evidence",
        "audience": "clinician",
    },
    {
        "id": "lah2026",
        "pmid": "42250073",
        "doi": "10.1007/s12325-026-03607-2",
        "citation": "Lah M, Kopesky J, Vucko E. Sepiapterin: a distinct, dual mechanism of action that leads to potential treatment benefits across the spectrum of phenylketonuria disease severities. Adv Ther. 2026.",
        "topic": "Sepiapterin Dual Mechanism",
        "audience": "both",
    },
    {
        "id": "flydal2019",
        "pmid": "31118288",
        "doi": "10.1073/pnas.1902639116",
        "citation": "Flydal MI, Alcorlo-Pages M, Johannessen FG, et al. Structure of full-length human phenylalanine hydroxylase in complex with tetrahydrobiopterin (PDB 6HYC). Proc Natl Acad Sci U S A. 2019;116(23):11229-11234.",
        "topic": "Full-Length 3D Tetramer Structure",
        "audience": "expert",
    },
    {
        "id": "dobrowolski2009",
        "pmid": "18937047",
        "doi": "10.1007/s10545-008-0942-6",
        "citation": "Dobrowolski SF, Pey AL, Koch R, et al. Biochemical characterization of mutant phenylalanine hydroxylase enzymes and correlation with clinical presentation (including p.Leu348Val). J Inherit Metab Dis. 2009;32(1):10-21.",
        "topic": "Biochemical Chaperone Rescue (p.Leu348Val)",
        "audience": "expert",
    },
    {
        "id": "erlandsen2004",
        "pmid": "15557004",
        "doi": "10.1073/pnas.0407256101",
        "citation": "Erlandsen H, Pey AL, Gamez A, et al. Correction of kinetic and stability defects by tetrahydrobiopterin in phenylketonuria patients with certain phenylalanine hydroxylase mutations. Proc Natl Acad Sci U S A. 2004;101(48):16903-16908.",
        "topic": "Km(BH4) & Stability Rescue",
        "audience": "expert",
    },
    {
        "id": "leandro2006",
        "pmid": "16545551",
        "doi": "10.1016/j.bbadis.2006.02.001",
        "citation": "Leandro J, Nascimento C, de Almeida IT, Leandro P. Co-expression of different subunits of human phenylalanine hydroxylase: evidence of negative interallelic complementation. Biochim Biophys Acta. 2006;1762(5):544-550.",
        "topic": "Compound Heterozygosity & Complementation",
        "audience": "expert",
    },
    {
        "id": "danecka2015",
        "pmid": "25596310",
        "doi": "10.1136/jmedgenet-2014-102621",
        "citation": "Danecka MK, Woidy M, Zschocke J, Feillet F, Muntau AC, Gersting SW. Mapping the functional landscape of frequent PAH genotypes promotes personalised medicine in PKU. J Med Genet. 2015;52(3):175-185.",
        "topic": "Functional Genotype Landscapes",
        "audience": "expert",
    },
    {
        "id": "anikster2017",
        "pmid": "28132689",
        "doi": "10.1016/j.ajhg.2016.12.012",
        "citation": "Anikster Y, Haack TB, Vilboux T, et al. Biallelic mutations in DNAJC12 cause hyperphenylalaninemia, dystonia, and intellectual disability. Am J Hum Genet. 2017;100(2):257-266.",
        "topic": "Differential Diagnosis (DNAJC12)",
        "audience": "both",
    },
    {
        "id": "sapropterin_meta2026",
        "pmid": "43099690",
        "doi": "",
        "citation": "Long-term efficacy of sapropterin in phenylketonuria: a systematic review and meta-analysis of blood phenylalanine and dietary tolerance. Orphanet J Rare Dis. 2026.",
        "topic": "Kuvan / Sapropterin Meta-Analysis",
        "audience": "clinician",
    },
]

# ---------------------------------------------------------------------------
# 2. CURATED CLINICAL KUVAN / SAPROPTERIN (BH4) SUPPLEMENTS BEYOND TOP-16
#    Strictly grounded in verified PMIDs (Gundorova 2025, Dobrowolski 2009,
#    Erlandsen 2004, Lubout 2026, Pinto 2026). No invented carrier counts!
# ---------------------------------------------------------------------------
GUNDOROVA_SUBPOP_NOTES: Dict[str, dict] = {
    "I306V": {
        "status": "Yes",
        "status_de": "Ja",
        "rate_pct": 100.0,
        "cases_n": None,
        "cases_label": "Subpop. 2 (100% BH4-resp. across 14 genotypes in BIOPKU)",
        "cases_label_de": "Subpop. 2 (100 % BH4-Ansprechen in 14 Genotypen, BIOPKU)",
        "subpop": "Subpopulation 2 (left-shifted narrow peak, 100% BH4 response)",
        "pmids": ["40730740"],
        "summary_en": "Exemplar of Gundorova Subpopulation 2 (left-shifted narrow peak at low [Phe]/[BH4], 100% BIOPKU clinical BH4 response across 14 genotypes) despite negative fixed-75-uM COS-7 lysate gain.",
        "summary_de": "Leitvariante der Gundorova-Subpopulation 2 (linksverschobener Aktivitätsgipfel, 100 % klinisches BH4-Ansprechen in BIOPKU über 14 Genotypen; PMID 40730740) trotz negativem Fix-75-µM-COS-7-Test.",
    },
    "R297H": {
        "status": "Yes",
        "status_de": "Ja",
        "rate_pct": 80.0,
        "cases_n": None,
        "cases_label": "Subpop. 3 (~80% BH4-resp. across 16 genotypes in BIOPKU)",
        "cases_label_de": "Subpop. 3 (~80 % BH4-Ansprechen in 16 Genotypen, BIOPKU)",
        "subpop": "Subpopulation 3 (right-shifted higher peak, ~80% BH4 response)",
        "pmids": ["40730740"],
        "summary_en": "Exemplar of Gundorova Subpopulation 3 (right-shifted higher activity peak, ~80% clinical BH4 responsiveness in BIOPKU).",
        "summary_de": "Leitvariante der Gundorova-Subpopulation 3 (rechtsverschobener höherer Aktivitätsgipfel, ca. 80 % klinisches BH4-Ansprechen in BIOPKU; PMID 40730740).",
    },
    "A104D": {
        "status": "Yes",
        "status_de": "Ja",
        "rate_pct": 80.0,
        "cases_n": None,
        "cases_label": "Subpop. 1 (80% BH4-resp. across 24 genotypes in BIOPKU)",
        "cases_label_de": "Subpop. 1 (80 % BH4-Ansprechen in 24 Genotypen, BIOPKU)",
        "subpop": "Subpopulation 1 (WT-like peak position, 80% BH4 response)",
        "pmids": ["40730740"],
        "summary_en": "Exemplar of Gundorova Subpopulation 1 (WT-like peak position, reduced amplitude; 80% clinical BH4 responders/slow-responders in BIOPKU).",
        "summary_de": "Leitvariante der Gundorova-Subpopulation 1 (80 % klinisches BH4-Ansprechen bzw. Slow-Responder in BIOPKU; PMID 40730740).",
    },
    "D415N": {
        "status": "Yes",
        "status_de": "Ja",
        "rate_pct": 100.0,
        "cases_n": None,
        "cases_label": "Subpop. 5 (high residual activity, 100% BH4-resp. in BIOPKU)",
        "cases_label_de": "Subpop. 5 (hohe Restaktivität, 100 % BH4-Ansprechen, BIOPKU)",
        "subpop": "Subpopulation 5 (high residual activity, 100% BH4 response)",
        "pmids": ["40730740"],
        "summary_en": "Representative of Gundorova Subpopulation 5 (highest residual activity peaks, mild phenotype, 100% clinical BH4 responsiveness in BIOPKU).",
        "summary_de": "Vertreter der Gundorova-Subpopulation 5 (hohe Restaktivität, milder Phänotyp, 100 % klinisches BH4-Ansprechen in BIOPKU; PMID 40730740).",
    },
    "R252W": {
        "status": "No",
        "status_de": "Nein",
        "rate_pct": 0.0,
        "cases_n": None,
        "cases_label": "Subpop. 0 (0% BH4-resp., 18 null-like genotypes in BIOPKU)",
        "cases_label_de": "Subpop. 0 (0 % BH4-Ansprechen, 18 Null-Genotypen, BIOPKU)",
        "subpop": "Subpopulation 0 (no measurable residual activity, 0% BH4 response)",
        "pmids": ["40730740"],
        "summary_en": "Gundorova Subpopulation 0 severe allele (no measurable residual activity, 100% classical PKU, 0% clinical BH4 responsiveness).",
        "summary_de": "Schwere Variante der Gundorova-Subpopulation 0 (keine messbare Restaktivität, 100 % cPKU, 0 % klinisches BH4-Ansprechen; PMID 40730740).",
    },
    "S349P": {
        "status": "No",
        "status_de": "Nein",
        "rate_pct": 0.0,
        "cases_n": None,
        "cases_label": "Subpop. 0 (0% BH4-resp., 18 null-like genotypes in BIOPKU)",
        "cases_label_de": "Subpop. 0 (0 % BH4-Ansprechen, 18 Null-Genotypen, BIOPKU)",
        "subpop": "Subpopulation 0 (no measurable residual activity, 0% BH4 response)",
        "pmids": ["40730740"],
        "summary_en": "Gundorova Subpopulation 0 severe allele (no measurable residual activity, 100% classical PKU, 0% clinical BH4 responsiveness).",
        "summary_de": "Schwere Variante der Gundorova-Subpopulation 0 (keine messbare Restaktivität, 100 % cPKU, 0 % klinisches BH4-Ansprechen; PMID 40730740).",
    },
    "A309V": {
        "status": "Yes",
        "status_de": "Ja",
        "rate_pct": None,
        "cases_n": 1,
        "cases_label": "1/1 published case (compound het with p.Glu368Gly)",
        "cases_label_de": "1/1 publizierter Fall (Compound-Het mit p.Glu368Gly)",
        "subpop": None,
        "pmids": ["42942947"],
        "summary_en": "Prior clinical sapropterin (Kuvan, 20 mg/kg/day) responder in Pinto_P2 (compound heterozygous with p.Glu368Gly; allele-specific contribution not separated).",
        "summary_de": "Vorbeschriebener Sapropterin-/Kuvan-Responder (20 mg/kg/Tag) in Pinto_P2 (compound-heterozygot mit p.Glu368Gly; PMID 42942947).",
    },
    "E368G": {
        "status": "Yes",
        "status_de": "Ja",
        "rate_pct": None,
        "cases_n": 1,
        "cases_label": "1/1 published case (compound het with p.Ala309Val)",
        "cases_label_de": "1/1 publizierter Fall (Compound-Het mit p.Ala309Val)",
        "subpop": None,
        "pmids": ["42942947"],
        "summary_en": "Prior clinical sapropterin (Kuvan, 20 mg/kg/day) responder in Pinto_P2 (compound heterozygous with p.Ala309Val; allele-specific contribution not separated).",
        "summary_de": "Vorbeschriebener Sapropterin-/Kuvan-Responder (20 mg/kg/Tag) in Pinto_P2 (compound-heterozygot mit p.Ala309Val; PMID 42942947).",
    },
    "R241C": {
        "status": "Variable",
        "status_de": "Variabel",
        "rate_pct": None,
        "cases_n": 1,
        "cases_label": "1 case: positive 48-h BH4 test (not maintained; comp-het p.Arg261Pro)",
        "cases_label_de": "1 Fall: positiver 48-h-BH4-Test (nicht fortgeführt; mit p.Arg261Pro)",
        "subpop": None,
        "pmids": ["42775060"],
        "summary_en": "Lubout_P7 (p.[Arg241Cys];[Arg261Pro]) had a positive 48-h BH4 loading test (not maintained on sapropterin) and responded strongly to sepiapterin.",
        "summary_de": "Lubout_P7 (p.[Arg241Cys];[Arg261Pro]) zeigte einen positiven 48-h-BH4-Test (ohne Dauertherapie) und sprach deutlich auf Sepiapterin an (PMID 42775060).",
    },
    "R261P": {
        "status": "Variable",
        "status_de": "Variabel",
        "rate_pct": None,
        "cases_n": 1,
        "cases_label": "1 case: positive 48-h BH4 test (comp-het with p.Arg241Cys)",
        "cases_label_de": "1 Fall: positiver 48-h-BH4-Test (mit p.Arg241Cys)",
        "subpop": None,
        "pmids": ["42775060"],
        "summary_en": "Carried in trans with p.Arg241Cys in Lubout_P7 (positive 48-h BH4 test; severe APV 0.0 allele).",
        "summary_de": "In trans mit p.Arg241Cys bei Lubout_P7 (positiver 48-h-BH4-Test; schweres Allel APV 0,0; PMID 42775060).",
    },
    "R408Q": {
        "status": "No",
        "status_de": "Nein",
        "rate_pct": 0.0,
        "cases_n": 2,
        "cases_label": "0/2 Kuvan/sapropterin responders (2 siblings with p.Arg408Trp)",
        "cases_label_de": "0/2 Kuvan-/Sapropterin-Responder (2 Geschwister mit p.Arg408Trp)",
        "subpop": None,
        "pmids": ["42942947"],
        "summary_en": "Both siblings carrying p.[Arg408Trp];[Arg408Gln] (Pinto_P4, Pinto_P6) were prior sapropterin (Kuvan) nonresponders yet achieved full protein-substitute withdrawal on sepiapterin.",
        "summary_de": "Beide Geschwister mit p.[Arg408Trp];[Arg408Gln] (Pinto_P4, Pinto_P6) waren Kuvan-/Sapropterin-Nonresponder, erreichten aber unter Sepiapterin das vollständige Absetzen der Aminosäurenmischung (PMID 42942947).",
    },
    "Y277D": {
        "status": "No",
        "status_de": "Nein",
        "rate_pct": 0.0,
        "cases_n": 1,
        "cases_label": "0/1 Kuvan/sapropterin responder (with c.1315+1G>A)",
        "cases_label_de": "0/1 Kuvan-/Sapropterin-Responder (mit c.1315+1G>A)",
        "subpop": None,
        "pmids": ["42775060"],
        "summary_en": "Prior sapropterin (Kuvan) nonresponder in Lubout_P4 (in trans with splice variant c.1315+1G>A; single compound-heterozygous case does not isolate allele effect).",
        "summary_de": "Vorbeschriebener Kuvan-/Sapropterin-Nonresponder in Lubout_P4 (in trans mit Spleißvariante c.1315+1G>A; Einzelverlauf erlaubt keine isolierte Aussage über p.Tyr277Asp; PMID 42775060).",
    },
}

# Verified Erlandsen et al. PNAS 2004 (PMID 15557004) 15 BH4-responsive kinetics panel
ERLANDSEN_2004_VARIANTS = [
    "F39L", "I65T", "R68S", "H170D", "E178G", "V190A", "R261Q", "A300S",
    "L308F", "A313T", "A373T", "V388M", "E390G", "P407S", "Y414C",
]

# Non-PAH BH4-deficiency genes whose variants must NOT be falsely mapped onto PAH
NON_PAH_TERMS = (
    "sepiapterin reductase", "spr gene", "spr mutation", "ptps", "pts gene",
    "gch1", "gtp cyclohydrolase", "qdpr", "dhpr", "pcbd1", "primary bh4 deficiency",
    "primary bh4 deficiencies", "dnajc12",
)


def http_get(url: str, timeout: int = 25, retries: int = 3) -> bytes:
    last_err: Optional[Exception] = None
    for attempt in range(retries):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"HTTP GET failed after {retries} attempts for {url}: {last_err}")


def pubmed_esearch(query: str, retmax: int = 45) -> List[str]:
    params = {
        "db": "pubmed",
        "term": query,
        "retmax": str(retmax),
        "sort": "pub+date",
        "retmode": "json",
        "tool": NCBI_TOOL,
        "email": NCBI_EMAIL,
    }
    api_key = os.environ.get("NCBI_API_KEY", "").strip()
    if api_key:
        params["api_key"] = api_key
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(params)
    data = json.loads(http_get(url).decode("utf-8"))
    time.sleep(0.45)
    return data.get("esearchresult", {}).get("idlist", [])


def pubmed_efetch_xml(pmids: List[str]) -> List[dict]:
    if not pmids:
        return []
    out: List[dict] = []
    # Batch in chunks of 40
    for i in range(0, len(pmids), 40):
        chunk = pmids[i:i + 40]
        params = {
            "db": "pubmed",
            "id": ",".join(chunk),
            "retmode": "xml",
            "tool": NCBI_TOOL,
            "email": NCBI_EMAIL,
        }
        api_key = os.environ.get("NCBI_API_KEY", "").strip()
        if api_key:
            params["api_key"] = api_key
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(params)
        raw = http_get(url, timeout=35)
        time.sleep(0.45)
        root = ET.fromstring(raw)
        for art in root.findall(".//PubmedArticle"):
            pmid = (art.findtext(".//MedlineCitation/PMID") or "").strip()
            if not pmid:
                continue
            title = "".join(art.find(".//ArticleTitle").itertext()).strip() if art.find(".//ArticleTitle") is not None else ""
            journal = (art.findtext(".//Journal/ISOAbbreviation") or art.findtext(".//Journal/Title") or "").strip()
            year = (
                art.findtext(".//JournalIssue/PubDate/Year")
                or art.findtext(".//JournalIssue/PubDate/MedlineDate")
                or ""
            ).strip()[:4]
            month = (art.findtext(".//JournalIssue/PubDate/Month") or "").strip()
            pubdate = f"{year} {month}".strip() if month else year
            authors = art.findall(".//AuthorList/Author")
            first_author = ""
            if authors:
                ln = (authors[0].findtext("LastName") or authors[0].findtext("CollectiveName") or "").strip()
                ini = (authors[0].findtext("Initials") or "").strip()
                first_author = f"{ln} {ini}".strip() + (" et al." if len(authors) > 1 else "")
            doi = ""
            for aid in art.findall(".//ArticleIdList/ArticleId"):
                if aid.attrib.get("IdType") == "doi" and aid.text:
                    doi = aid.text.strip()
                    break
            abs_parts = []
            for ab in art.findall(".//Abstract/AbstractText"):
                txt = "".join(ab.itertext()).strip()
                if txt:
                    abs_parts.append(txt)
            abstract = " ".join(abs_parts)
            out.append({
                "pmid": pmid,
                "doi": doi,
                "year": year,
                "pubdate": pubdate,
                "first_author": first_author,
                "journal": journal,
                "title": re.sub(r"\s+", " ", title),
                "abstract": re.sub(r"\s+", " ", abstract),
                "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                "source": "PubMed",
            })
    return out


def europepmc_search(query: str, page_size: int = 30) -> List[dict]:
    params = {
        "query": f"({query}) AND OPEN_ACCESS:y",
        "resultType": "core",
        "pageSize": str(page_size),
        "sort": "P_PDATE_D desc",
        "format": "json",
    }
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(params)
    data = json.loads(http_get(url, timeout=30).decode("utf-8"))
    time.sleep(0.6)
    out: List[dict] = []
    for r in data.get("resultList", {}).get("result", []):
        pmid = str(r.get("pmid") or "").strip()
        if not pmid:
            continue
        out.append({
            "pmid": pmid,
            "doi": (r.get("doi") or "").strip(),
            "year": str(r.get("pubYear") or "").strip(),
            "pubdate": str(r.get("firstPublicationDate") or r.get("pubYear") or "").strip(),
            "first_author": (r.get("authorString") or "").split(",")[0].strip(),
            "journal": (r.get("journalTitle") or "").strip(),
            "title": re.sub(r"\s+", " ", (r.get("title") or "").strip()),
            "abstract": re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", (r.get("abstractText") or "").strip())),
            "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
            "pmcid": (r.get("pmcid") or "").strip(),
            "source": "Europe PMC",
        })
    return out


def extract_validated_pah_variants(title: str, abstract: str, wt_seq: str) -> List[str]:
    """Extract PAH missense variants strictly validated against NP_000268.1 (452 aa)."""
    blob = f"{title} {abstract}"
    low = blob.lower()
    # Skip primary non-PAH BH4 biosynthesis/regeneration papers unless PAH is explicitly primary
    if any(t in low for t in NON_PAH_TERMS) and "phenylalanine hydroxylase" not in low and "pah gene" not in low and "pah variant" not in low and "pah mutation" not in low:
        return []
    found: Set[str] = set()
    # 3-letter HGVS e.g. p.Arg408Trp or Arg408Trp
    for m in re.finditer(r"(?:p\.)?([A-Z][a-z]{2})(\d{1,3})([A-Z][a-z]{2})\b", blob):
        a1, pos_s, a2 = m.group(1), m.group(2), m.group(3)
        pos = int(pos_s)
        if a1 in AA3_TO_1 and a2 in AA3_TO_1 and 2 <= pos <= len(wt_seq):
            r1, r2 = AA3_TO_1[a1], AA3_TO_1[a2]
            if r1 != r2 and wt_seq[pos - 1] == r1:
                found.add(f"{r1}{pos}{r2}")
    # 1-letter e.g. p.R408W or R408W (require >=2 digits or explicit p. prefix to avoid false hits like C1/T2)
    for m in re.finditer(r"\b(?:p\.)?([ACDEFGHIKLMNPQRSTVWY])(\d{2,3})([ACDEFGHIKLMNPQRSTVWY])\b", blob):
        r1, pos_s, r2 = m.group(1), m.group(2), m.group(3)
        pos = int(pos_s)
        if 2 <= pos <= len(wt_seq) and r1 != r2 and wt_seq[pos - 1] == r1:
            found.add(f"{r1}{pos}{r2}")
    return sorted(found, key=lambda v: (int(v[1:-1]), v))


def classify_kuvan_status(rate_pct: float) -> Tuple[str, str]:
    if rate_pct >= 50.0:
        return ("Yes", "Ja")
    if rate_pct >= 10.0:
        return ("Variable", "Variabel")
    return ("No", "Nein")


def build_curated_variant_evidence(wt_seq: str) -> Dict[str, dict]:
    biopku_data = json.loads(BIOPKU_JSON.read_text(encoding="utf-8"))
    bh4_16 = json.loads(BH4_16_JSON.read_text(encoding="utf-8"))
    cases_15 = json.loads(CASES_15_JSON.read_text(encoding="utf-8"))

    variants: Dict[str, dict] = {}

    def ensure(var: str) -> dict:
        if var not in variants:
            pos = int(var[1:-1])
            hgvs3 = f"p.{AA1_TO_3[var[0]]}{pos}{AA1_TO_3[var[-1]]}"
            variants[var] = {
                "var": var,
                "hgvs3": hgvs3,
                "biopku_apv": None,
                "biopku_pheno": None,
                "biopku_cdna": None,
                "kuvan_bh4": None,
                "sepiapterin": None,
                "pubmed_watch": [],
            }
        return variants[var]

    # 1. All 298 BIOPKU missense APV & Phenotype annotations
    for var, info in biopku_data.get("variants", {}).items():
        rec = ensure(var)
        rec["biopku_apv"] = info["apv"]
        rec["biopku_pheno"] = info["pheno"]
        rec["biopku_cdna"] = info["cdna"]

    # 2. Top-16 BIOPKU clinical Kuvan/BH4 alleles (Himmelreich & Blau JIMD 2026, PMID 42324069)
    for r in bh4_16:
        var = r["var"]
        rec = ensure(var)
        st_en, st_de = classify_kuvan_status(float(r["bh4Rate"]))
        n_car = int(r["carriers"])
        rate = float(r["bh4Rate"])
        pmids = ["42324069"]
        extra_en = ""
        extra_de = ""
        if var == "L348V":
            pmids.append("18937047")
            extra_en = " Dobrowolski et al. (JIMD 2009, PMID 18937047) also confirmed BH4-correctable instability and clinical BH4 response."
            extra_de = " Dobrowolski et al. (JIMD 2009, PMID 18937047) belegten zudem BH4-korrigierbare Instabilität und klinisches BH4-Ansprechen."
        elif var == "I65T":
            pmids.append("40730740")
            extra_en = " Note: BIOPKU annotation changed from slow-responder to nonresponder (excluded by Gundorova et al. 2025); 3/3 published sepiapterin carriers were previously treated with sapropterin."
            extra_de = " Hinweis: BIOPKU-Annotation zwischenzeitlich geändert (bei Gundorova et al. 2025 ausgeschlossen); 3/3 publizierte Sepiapterin-Träger waren zuvor unter Sapropterin."
        elif var == "R261Q":
            pmids.append("40730740")
            extra_en = " Gundorova Subpopulation 4 (right-shifted lower peak; higher BH4/Phe testing load often required)."
            extra_de = " Gundorova-Subpopulation 4 (rechtsverschobener niedriger Gipfel; falsch-negative Standard-BH4-Tests bekannt)."
        elif var in ("R408W", "P281L", "R158Q", "E280K"):
            pmids.append("40730740")
        rec["kuvan_bh4"] = {
            "status": st_en,
            "status_de": st_de,
            "rate_pct": rate,
            "cases_n": n_car,
            "cases_label": f"{st_en}: {rate:.1f}% across n = {n_car} carriers (BIOPKU)",
            "cases_label_de": f"{st_de}: {rate:.1f} % bei n = {n_car} Trägern (BIOPKU)",
            "subpop": None,
            "pmids": pmids,
            "summary_en": f"Himmelreich & Blau (JIMD 2026, PMID 42324069): {rate:.1f}% clinical BH4/Kuvan response across n = {n_car} BIOPKU carriers (APV {r['apv']}).{extra_en}",
            "summary_de": f"Himmelreich & Blau (JIMD 2026, PMID 42324069): {rate:.1f} % klinisches BH4-/Kuvan-Ansprechen bei n = {n_car} BIOPKU-Trägern (APV {r['apv']}).{extra_de}",
        }

    # 3. Additional curated Gundorova 2025 / Lubout 2026 / Pinto 2026 Kuvan/BH4 alleles
    for var, info in GUNDOROVA_SUBPOP_NOTES.items():
        rec = ensure(var)
        if rec["kuvan_bh4"] is None:
            rec["kuvan_bh4"] = dict(info)

    # 4. Erlandsen et al. 2004 (PMID 15557004) biochemical BH4-responsive panel (only if no clinical Kuvan entry)
    for var in ERLANDSEN_2004_VARIANTS:
        rec = ensure(var)
        if rec["kuvan_bh4"] is None:
            rec["kuvan_bh4"] = {
                "status": "Biochemical",
                "status_de": "Biochemisch (in vitro)",
                "rate_pct": None,
                "cases_n": None,
                "cases_label": "Biochemical BH4-responsive kinetics (Erlandsen 2004)",
                "cases_label_de": "Biochemisch BH4-responsiv (Kinetik, Erlandsen 2004)",
                "subpop": None,
                "pmids": ["15557004"],
                "summary_en": "Included in the 15-variant BH4-responsive kinetic/stability rescue panel of Erlandsen et al. (PNAS 2004, PMID 15557004); allele-specific BIOPKU carrier count not in Top-16 table.",
                "summary_de": "Teil der 15 biochemisch BH4-responsiven Varianten bei Erlandsen et al. (PNAS 2004, PMID 15557004); keine separate Top-16-Trägerzahl in BIOPKU hinterlegt.",
            }

    # 5. Curated clinical Sepiapterin (Sephience) response from 15 published genotyped patients
    #    (Lubout et al. 2026 PMID 42775060; Pinto et al. 2026 PMID 42942947)
    allele_cases: Dict[str, List[dict]] = {}
    for c in cases_15:
        alleles_in_case: Set[str] = set()
        for field in (c["a1"], c["a2"]):
            for m in re.finditer(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", field):
                a1, pos_s, a2 = m.group(1), m.group(2), m.group(3)
                if a1 in AA3_TO_1 and a2 in AA3_TO_1 and a1 != a2:
                    alleles_in_case.add(f"{AA3_TO_1[a1]}{pos_s}{AA3_TO_1[a2]}")
        for v in alleles_in_case:
            allele_cases.setdefault(v, []).append(c)

    for var, clist in allele_cases.items():
        rec = ensure(var)
        pmids = sorted({
            "42775060" if c["id"].startswith("Lubout") else "42942947"
            for c in clist
        })
        case_ids = [c["id"] for c in clist]
        n_total = len(clist)
        # Lubout_P4 (p.Tyr277Asp / c.1315+1G>A) met the APHENITY central-lab protocol threshold (>=15% Phe drop vs. screening)
        # while month-1 mean Phe (658 +/- 117 umol/L) was 9% below prior-year mean (720 +/- 93) and above the 360 umol/L target.
        responders = [c for c in clist if c["id"] != "Lubout_P4"]
        n_resp = len(responders)

        if var == "R408W":
            # Genetic rigor: severe APV 0.0 hinge allele; all 4 Pinto cases carried a responsive/residual partner allele
            rec["sepiapterin"] = {
                "status": "Trans-Partner Only",
                "status_de": "Nur mit mildem Partnerallel",
                "responders_n": 4,
                "total_n": 4,
                "cases_label": "Severe allele (APV 0.0); 4/4 comp-het cases improved via partner allele",
                "cases_label_de": "Schweres Allel (APV 0,0); 4/4 Compound-Het-Fälle besserten sich über Partnerallel",
                "case_ids": case_ids,
                "pmids": pmids,
                "summary_en": "p.Arg408Trp is a severe Zone III hinge allele (APV 0.0, COS-7 +0.33 pp). All 4 published sepiapterin-treated patients (Pinto_P4/P5/P6/P7) improved clinically in trans with a residual-activity partner allele (p.Arg408Gln, p.Arg261Gln, or p.Leu348Val).",
                "summary_de": "p.Arg408Trp ist ein schweres Zone-III-Allel (APV 0,0; COS-7 +0,33 pp). Alle 4 publizierten Patienten unter Sepiapterin (Pinto_P4/P5/P6/P7) zeigten ein klinisches Ansprechen in Kombination mit einem Partnerallel mit Restaktivität (p.Arg408Gln, p.Arg261Gln oder p.Leu348Val; PMID 42942947).",
            }
        elif var == "Y277D":
            rec["sepiapterin"] = {
                "status": "Protocol-Met / Target Missed",
                "status_de": "Protokoll erfüllt / Zielwert verfehlt",
                "responders_n": None,
                "total_n": n_total,
                "cases_label": "1 published case (protocol >=15% vs. screening; month-1 mean 658 > 360 umol/L)",
                "cases_label_de": "1 publizierter Fall (Protokoll >=15 % vs. Screening; Monatsmittel 658 > 360 µmol/L)",
                "case_ids": case_ids,
                "pmids": pmids,
                "summary_en": "Single published patient (Lubout_P4, in trans with splice variant c.1315+1G>A; PMID 42775060): central-laboratory blood Phe fell >=15% versus screening (meeting the APHENITY protocol responder criterion, Table 2 footnote e), whereas month-1 mean Phe (658 +/- 117 umol/L) was 9% below the prior-year mean (720 +/- 93 umol/L) and remained above the 360 umol/L clinical target. A single compound-heterozygous course does not establish an isolated allele effect for p.Tyr277Asp.",
                "summary_de": "Einzelner publizierter Fall (Lubout_P4, in trans mit Spleißvariante c.1315+1G>A; PMID 42775060): Im Zentrallabor sank das Blutphenylalanin gegenüber dem Screening um mindestens 15 % (Ansprechkriterium nach Studienprotokoll erfüllt, Tabelle 2 Fußnote e). Der Mittelwert im ersten Monat lag mit 658 ± 117 µmol/L rund 9 % unter dem Vorjahresmittel von 720 ± 93 µmol/L und über dem Zielwert von 360 µmol/L. Ein einzelner compound-heterozygoter Verlauf erlaubt keine isolierte Aussage über p.Tyr277Asp.",
            }
        elif n_resp == 0:
            rec["sepiapterin"] = {
                "status": "No",
                "status_de": "Nein",
                "responders_n": 0,
                "total_n": n_total,
                "cases_label": f"No (0/{n_total} published case)",
                "cases_label_de": f"Nein (0/{n_total} publizierter Fall)",
                "case_ids": case_ids,
                "pmids": pmids,
                "summary_en": f"0/{n_total} clinical sepiapterin responder ({', '.join(case_ids)}).",
                "summary_de": f"0/{n_total} klinischer Sepiapterin-Responder ({', '.join(case_ids)}).",
            }
        else:
            comp_note_en = ""
            comp_note_de = ""
            if var in ("R241C", "R261P"):
                comp_note_en = " (compound het p.[Arg241Cys];[Arg261Pro], allele effects not separated)"
                comp_note_de = " (compound-heterozygot p.[Arg241Cys];[Arg261Pro], Einzelallel-Effekt nicht getrennt)"
            elif var in ("A309V", "E368G"):
                comp_note_en = " (compound het p.[Ala309Val];[Glu368Gly], allele effects not separated)"
                comp_note_de = " (compound-heterozygot p.[Ala309Val];[Glu368Gly], Einzelallel-Effekt nicht getrennt)"
            elif var == "R408Q":
                comp_note_en = " (both siblings were prior sapropterin/Kuvan nonresponders, paired with p.Arg408Trp)"
                comp_note_de = " (beide Geschwister waren zuvor Kuvan-/Sapropterin-Nonresponder, gepaart mit p.Arg408Trp)"
            elif var == "L348V":
                comp_note_en = " (improved clinically despite negative fixed-75-uM COS-7 cell assay: -5.35 pp)"
                comp_note_de = " (klinisch klares Ansprechen trotz negativem Fix-75-µM-COS-7-Zellassay: -5,35 pp)"
            pmid_str = ", ".join(f"PMID {p}" for p in pmids)
            rec["sepiapterin"] = {
                "status": "Yes",
                "status_de": "Ja",
                "responders_n": n_resp,
                "total_n": n_total,
                "cases_label": f"Yes ({n_resp}/{n_total} published {'case' if n_total == 1 else 'cases'})",
                "cases_label_de": f"Ja ({n_resp}/{n_total} {'publizierter Fall' if n_total == 1 else 'publizierte Fälle'})",
                "case_ids": case_ids,
                "pmids": pmids,
                "summary_en": f"Clinical improvement under oral sepiapterin (60 mg/kg/day) documented in {n_resp}/{n_total} published patients ({', '.join(case_ids)}; {pmid_str}){comp_note_en}.",
                "summary_de": f"Klinisches Ansprechen unter oralem Sepiapterin (60 mg/kg/Tag) bei {n_resp}/{n_total} publizierten Patienten dokumentiert ({', '.join(case_ids)}; {pmid_str}){comp_note_de}.",
            }

    return variants


def run_live_literature_queries(wt_seq: str) -> Tuple[List[dict], Dict[str, List[dict]]]:
    q_sep_pm = '(PAH[tiab] OR "phenylalanine hydroxylase"[tiab] OR phenylketonuria[tiab] OR PKU[tiab]) AND (sepiapterin[tiab] OR PTC923[tiab] OR Sephience[tiab])'
    q_bh4_pm = '(PAH[tiab] OR "phenylalanine hydroxylase"[tiab] OR phenylketonuria[tiab]) AND (sapropterin[tiab] OR Kuvan[tiab] OR tetrahydrobiopterin[tiab] OR BH4[tiab]) AND (variant*[tiab] OR mutation*[tiab] OR genotype*[tiab]) AND (respons*[tiab] OR responder*[tiab])'

    q_sep_epmc = '(TITLE_ABS:(PAH OR "phenylalanine hydroxylase" OR phenylketonuria OR PKU)) AND (TITLE_ABS:(sepiapterin OR PTC923 OR Sephience))'
    q_bh4_epmc = '(TITLE_ABS:(PAH OR phenylketonuria)) AND (TITLE_ABS:(sapropterin OR Kuvan OR BH4 OR tetrahydrobiopterin)) AND (TITLE_ABS:(genotype OR variant OR mutation)) AND TITLE_ABS:responsiveness'

    sep_pmids = pubmed_esearch(q_sep_pm, retmax=40)
    bh4_pmids = pubmed_esearch(q_bh4_pm, retmax=40)
    all_pmids = list(dict.fromkeys(sep_pmids + bh4_pmids))
    pm_articles = pubmed_efetch_xml(all_pmids)

    sep_set = set(sep_pmids)
    bh4_set = set(bh4_pmids)

    by_pmid: Dict[str, dict] = {}
    for a in pm_articles:
        pmid = a["pmid"]
        tags = []
        low = (a["title"] + " " + a["abstract"]).lower()
        if pmid in sep_set or any(k in low for k in ("sepiapterin", "ptc923", "sephience")):
            tags.append("Sepiapterin")
        if pmid in bh4_set or any(k in low for k in ("sapropterin", "kuvan", "tetrahydrobiopterin", "bh4")):
            tags.append("Kuvan / Sapropterin (BH4)")
        a["drug_tags"] = tags or ["PKU / PAH"]
        a["mentioned_pah_variants"] = extract_validated_pah_variants(a["title"], a["abstract"], wt_seq)
        by_pmid[pmid] = a

    # Supplement with Europe PMC Open-Access metadata (catches OA PMCIDs & any newly indexed OA papers)
    for query, tag in ((q_sep_epmc, "Sepiapterin"), (q_bh4_epmc, "Kuvan / Sapropterin (BH4)")):
        try:
            epmc_rows = europepmc_search(query, page_size=25)
        except Exception as exc:
            print(f"[WARN] Europe PMC query failed ({tag}): {exc}", file=sys.stderr)
            continue
        for er in epmc_rows:
            pmid = er["pmid"]
            if pmid in by_pmid:
                if er.get("pmcid"):
                    by_pmid[pmid]["pmcid"] = er["pmcid"]
                if tag not in by_pmid[pmid]["drug_tags"]:
                    by_pmid[pmid]["drug_tags"].append(tag)
            else:
                er["drug_tags"] = [tag]
                er["mentioned_pah_variants"] = extract_validated_pah_variants(er["title"], er["abstract"], wt_seq)
                by_pmid[pmid] = er

    # Filter out pure non-PAH primary BH4 deficiency papers (SPR, PTS, QDPR) from the PAH feed
    cleaned: List[dict] = []
    for a in by_pmid.values():
        low = (a["title"] + " " + a["abstract"]).lower()
        if any(t in low for t in ("sepiapterin reductase deficiency", "spr gene", "primary bh4 deficienc")) and "phenylketonuria" not in low and "pah " not in low:
            continue
        # Keep slim abstract excerpt (<= 320 chars) for fast client loading
        abs_short = a["abstract"][:320].rsplit(" ", 1)[0] + ("..." if len(a["abstract"]) > 320 else "") if a["abstract"] else ""
        cleaned.append({
            "pmid": a["pmid"],
            "pmcid": a.get("pmcid", ""),
            "doi": a.get("doi", ""),
            "year": a.get("year", ""),
            "pubdate": a.get("pubdate", ""),
            "first_author": a.get("first_author", ""),
            "journal": a.get("journal", ""),
            "title": a["title"],
            "snippet": abs_short,
            "drug_tags": a["drug_tags"],
            "mentioned_pah_variants": a["mentioned_pah_variants"],
            "url": a["url"],
            "source": a["source"],
        })

    # Sort newest first (year desc, pmid desc)
    cleaned.sort(key=lambda x: (x["year"] or "0000", int(x["pmid"]) if x["pmid"].isdigit() else 0), reverse=True)

    # Map variant -> pubmed_watch list
    var_to_papers: Dict[str, List[dict]] = {}
    for a in cleaned:
        for v in a["mentioned_pah_variants"]:
            var_to_papers.setdefault(v, []).append({
                "pmid": a["pmid"],
                "year": a["year"],
                "journal": a["journal"],
                "title": a["title"],
                "drug_tags": a["drug_tags"],
                "url": a["url"],
            })

    return cleaned[:75], var_to_papers


def next_month_first_utc(now: dt.datetime) -> str:
    if now.month == 12:
        nxt = dt.datetime(now.year + 1, 1, 1, 6, 0, 0, tzinfo=dt.timezone.utc)
    else:
        nxt = dt.datetime(now.year, now.month + 1, 1, 6, 0, 0, tzinfo=dt.timezone.utc)
    return nxt.strftime("%Y-%m-%dT%H:%M:%SZ")


def main() -> int:
    ap = argparse.ArgumentParser(description="Monthly PAH Kuvan/BH4 & Sepiapterin literature updater")
    ap.add_argument("--summary-md", default="", help="Optional path to write Markdown changelog summary for GitHub Actions")
    ap.add_argument("--offline", action="store_true", help="Skip live PubMed/Europe PMC HTTP queries (preserve existing feed)")
    args = ap.parse_args()

    now = dt.datetime.now(dt.timezone.utc)
    biopku_data = json.loads(BIOPKU_JSON.read_text(encoding="utf-8"))
    wt_seq = biopku_data["wt_sequence_NP_000268_1"]
    assert len(wt_seq) == 452

    prev_pmids: Set[str] = set()
    prev_feed: List[dict] = []
    if OUT_JSON.exists():
        try:
            old = json.loads(OUT_JSON.read_text(encoding="utf-8"))
            prev_feed = old.get("monthly_feed", [])
            prev_pmids = {x["pmid"] for x in prev_feed if x.get("pmid")}
        except Exception:
            pass

    variants = build_curated_variant_evidence(wt_seq)

    if args.offline:
        feed = prev_feed
        var_to_papers: Dict[str, List[dict]] = {}
        for a in feed:
            for v in a.get("mentioned_pah_variants", []):
                var_to_papers.setdefault(v, []).append({
                    "pmid": a["pmid"], "year": a["year"], "journal": a["journal"],
                    "title": a["title"], "drug_tags": a["drug_tags"], "url": a["url"],
                })
    else:
        feed, var_to_papers = run_live_literature_queries(wt_seq)

    new_pmids: List[str] = []
    for a in feed:
        is_new = bool(prev_pmids) and (a["pmid"] not in prev_pmids)
        a["is_new"] = is_new
        if is_new:
            new_pmids.append(a["pmid"])

    # Attach automated PubMed watch hits onto variants (without altering curated clinical counts!)
    for v, plist in var_to_papers.items():
        if v not in variants:
            pos = int(v[1:-1])
            variants[v] = {
                "var": v,
                "hgvs3": f"p.{AA1_TO_3[v[0]]}{pos}{AA1_TO_3[v[-1]]}",
                "biopku_apv": None,
                "biopku_pheno": None,
                "biopku_cdna": None,
                "kuvan_bh4": None,
                "sepiapterin": None,
                "pubmed_watch": plist[:8],
            }
        else:
            variants[v]["pubmed_watch"] = plist[:8]

    n_kuvan_curated = sum(1 for v in variants.values() if v["kuvan_bh4"] is not None)
    n_sep_curated = sum(1 for v in variants.values() if v["sepiapterin"] is not None)
    n_biopku = sum(1 for v in variants.values() if v["biopku_apv"] is not None)
    n_watch_vars = sum(1 for v in variants.values() if v["pubmed_watch"])

    # Build complete PMID -> full bibliographic citation lookup for mutant-specific Arztbrief references
    pmid_citations: Dict[str, str] = {}
    for ref in LANDMARK_REFERENCES:
        doi_part = f" doi:{ref['doi']}." if ref.get("doi") else ""
        pmid_citations[ref["pmid"]] = f"{ref['citation']}{doi_part} PMID: {ref['pmid']} (https://pubmed.ncbi.nlm.nih.gov/{ref['pmid']}/)."
    for a in feed:
        p = a.get("pmid")
        if p and p not in pmid_citations:
            au = (a.get("first_author") or "").strip()
            au_part = ((au if au.endswith(".") else au + ".") + " ") if au else ""
            doi_part = f" doi:{a['doi']}." if a.get("doi") else ""
            pmid_citations[p] = f"{au_part}{a['title']} {a['journal']}. {a['year']}.{doi_part} PMID: {p} ({a['url']})."

    payload = {
        "schema_version": "1.1",
        "license": "CC BY-NC-SA 4.0 (Academic & Non-Commercial Research Use Only)",
        "generated_utc": now.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "generated_date": now.strftime("%Y-%m-%d"),
        "next_scheduled_utc": next_month_first_utc(now),
        "schedule_cron": "0 6 1 * * (Monthly, 1st of every month at 06:00 UTC via GitHub Actions)",
        "sources": [
            "NCBI PubMed E-utilities (https://pubmed.ncbi.nlm.nih.gov/)",
            "Europe PMC Open Access REST API (https://europepmc.org/)",
            "BIOPKU / PAHvdb APV (Garbade et al., Genet Med 2019, PMID 29997390; 298 curated missense variants)",
            "Himmelreich & Blau, J Inherit Metab Dis 2026 (PMID 42324069; 16 alleles / 2,881 BH4 carriers)",
            "Gundorova et al., J Inherit Metab Dis 2025 (PMID 40730740; 99 PAH genotypes / 7,756 BIOPKU patients)",
            "Lubout et al., Mol Genet Metab Rep 2026 (PMID 42775060; n = 8 adult sepiapterin cases)",
            "Pinto et al., Nutrients 2026 (PMID 42942947; n = 7 adolescent sepiapterin cases)",
        ],
        "stats": {
            "biopku_apv_variants": n_biopku,
            "curated_kuvan_bh4_variants": n_kuvan_curated,
            "curated_sepiapterin_variants": n_sep_curated,
            "curated_sepiapterin_patients": 15,
            "curated_bh4_carriers_top16": 2881,
            "automated_feed_papers": len(feed),
            "automated_feed_sep_papers": sum(1 for a in feed if "Sepiapterin" in a["drug_tags"]),
            "automated_feed_bh4_papers": sum(1 for a in feed if "Kuvan / Sapropterin (BH4)" in a["drug_tags"]),
            "variants_with_automated_pubmed_mentions": n_watch_vars,
            "new_pmids_this_run": len(new_pmids),
        },
        "pmid_citations": pmid_citations,
        "landmark_references": LANDMARK_REFERENCES,
        "variants": dict(sorted(variants.items(), key=lambda kv: (int(kv[0][1:-1]), kv[0]))),
        "monthly_feed": feed,
    }

    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(
        f"[OK] Wrote {OUT_JSON.name}: "
        f"BIOPKU={n_biopku} | Kuvan/BH4={n_kuvan_curated} | Sepiapterin={n_sep_curated} | "
        f"Feed={len(feed)} papers | Variant-linked watch={n_watch_vars} | New PMIDs={len(new_pmids)}"
    )

    if args.summary_md:
        lines = [
            f"## Monthly PAH Literature Update ({now.strftime('%Y-%m-%d')})",
            "",
            f"- **Automated PubMed / Europe PMC papers tracked:** {len(feed)} ({payload['stats']['automated_feed_sep_papers']} Sepiapterin, {payload['stats']['automated_feed_bh4_papers']} Kuvan/Sapropterin/BH4)",
            f"- **New PMIDs discovered since previous run:** {len(new_pmids)}",
            f"- **Curated clinical coverage:** {n_kuvan_curated} Kuvan/BH4 variants, {n_sep_curated} Sepiapterin clinical variants (15 patients), {n_biopku} BIOPKU APV missense variants",
            "",
        ]
        if new_pmids:
            lines.append("### Newly Discovered Publications (Pending Clinical Curation)")
            for a in feed:
                if a["is_new"]:
                    vstr = f" | Variants: {', '.join(a['mentioned_pah_variants'])}" if a["mentioned_pah_variants"] else ""
                    lines.append(f"- **PMID [{a['pmid']}]({a['url']})** ({a['pubdate']}, *{a['journal']}*): {a['title']} [{', '.join(a['drug_tags'])}]{vstr}")
        else:
            lines.append("No new PMIDs beyond the previous run. Next scheduled check: `" + payload["next_scheduled_utc"] + "`.")
        Path(args.summary_md).write_text("\n".join(lines) + "\n", encoding="utf-8")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
