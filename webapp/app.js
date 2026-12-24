/* Interactive dual-mode logic for PAH 3D Variant Atlas & UCSC Track Hub
 * Academic & Non-Commercial Research License (CC BY-NC-SA 4.0).
 * Commercial integration prohibited without prior written license from Ulm University Medical Center.
 */
(() => {
  "use strict";

  const HUB_URL = "https://drscirak-cloud.github.io/pah-ucsc-trackhub-2026/hub.txt";

  const ZONE_META = {
    Zone_IA: {
      short: "Zone IA",
      patientLabel: "Inner Cofactor Pocket (<= 8 A, BH4/Fe)",
      expertLabel: "Zone IA (BH4 or Fe <= 8 A)",
      cls: "z-ia",
      color: "#BC3C29",
      patientExplain:
        "This change sits directly inside the BH4 cofactor and catalytic iron pocket (<= 8 A from BH4 or iron). In published COS-7 cell tests using a fixed BH4 level, none of the variants here gained activity (0/9). However, patients with variants close to the pocket can still respond clinically to sepiapterin or BH4, so a negative lab result never rules out a clinical trial.",
      expertExplain:
        "Inner catalytic pocket shell (d_Ligand <= 8.0 A from 17-atom bound BH4 or d_Fe <= 8.0 A from catalytic Fe(II)). 0/9 tested COS-7 variants met >= +2.0 pp at 20 uM sepiapterin (e.g. p.Ile306Val is clinically BH4-responsive in BIOPKU activity profiles despite negative fixed-75-uM COS-7 lysate gain)."
    },
    Zone_IB: {
      short: "Zone IB",
      patientLabel: "Near Cofactor Pocket (8-12 A, BH4/Fe)",
      expertLabel: "Zone IB (outside IA, BH4/Fe <= 12 A)",
      cls: "z-ib",
      color: "#D95F02",
      patientExplain:
        "This change sits in the immediate structural shell around the BH4 cofactor and catalytic iron pocket (outside Zone IA, within 12 A of BH4 or iron). Published fixed-cofactor COS-7 cell assays detected no responders here (0/10), yet clinical experience shows clear benefit in patients carrying variants such as p.Leu348Val.",
      expertExplain:
        "Proximal pocket shell (outside Zone IA, d_Ligand <= 12.0 A from 17-atom bound BH4 or d_Fe <= 12.0 A from catalytic Fe(II)). 0/10 tested COS-7 variants reached >= +2.0 pp at 20 uM sepiapterin, while clinical BH4/sepiapterin responses occur (e.g. p.Leu348Val: 32.2% BIOPKU BH4 rate across 90 tested patients, both Lubout_P8 and Pinto_P7 improved clinically)."
    },
    Zone_IIA: {
      short: "Zone IIA",
      patientLabel: "Outer Regulatory Domain (ACT)",
      expertLabel: "Zone IIA (ACT Domain)",
      cls: "z-iia",
      color: "#00468B",
      patientExplain:
        "This change sits in the outer regulatory domain far from the active pocket (> 12 A). Variants in this region often respond well in cellular chaperone assays because stabilizing the outer switch improves enzyme levels and folding.",
      expertExplain:
        "Resolved ACT regulatory domain (residues 34-110, > 12 A from BH4/Fe): 6/11 (54.5%) tested COS-7 variants responded (>= +2.0 pp), including p.Ile65Thr (+41.24 pp), p.Leu48Ser (+20.02 pp), and p.Phe39Leu."
    },
    Zone_IIB: {
      short: "Zone IIB",
      patientLabel: "Subunit Interface / C-Terminal Region",
      expertLabel: "Zone IIB (Interface / >=385)",
      cls: "z-iib",
      color: "#0D7A72",
      patientExplain:
        "This change sits where the four PAH enzyme subunits meet or along the C-terminal connector (> 12 A from BH4). Variants in this zone showed the highest cellular response rate in published sepiapterin assays.",
      expertExplain:
        "Dimer/tetramer interface (<= 6.0 A) or residue >= 385 (> 12 A from BH4/Fe): highest COS-7 response rate (8/12 = 66.7% Mendeley; 9/13 = 69.2% FDA Table 56), including p.Glu390Gly, p.Val388Met, p.Arg261Gln, and p.Asp415Asn."
    },
    Zone_IIC: {
      short: "Zone IIC",
      patientLabel: "Outer Scaffold or Flexible Tail",
      expertLabel: "Zone IIC (Distal Scaffold/Tail)",
      cls: "z-iic",
      color: "#475569",
      patientExplain:
        "This change sits on the outer surface scaffold or flexible N-terminal tail away from the active site. Cellular and clinical behavior is intermediate and depends on the individual substitution.",
      expertExplain:
        "Distal non-pocket surface scaffold (> 12 A) or unmodeled N-terminal sequence (residues 2-21): intermediate COS-7 response rate (2/7 = 28.6%)."
    },
    Zone_III: {
      short: "Zone III",
      patientLabel: "Deep Core or Arg408 Hinge",
      expertLabel: "Zone III (Core / Hinge)",
      cls: "z-iii",
      color: "#92400E",
      patientExplain:
        "This change affects a tightly packed core residue or the critical Arg408 structural hinge. Single-variant laboratory tests rarely show rescue (0/8), so clinical treatment response usually depends strongly on the second copy of the PAH gene.",
      expertExplain:
        "Deterministic buried-core or hinge disruption rule (intra-subunit 8 A packing >= 110 heavy atoms with Grantham >= 95 or |dVol| >= 50 A^3, Pro substitution, or Arg408 hinge): 0/8 COS-7 responders. Note: p.Ala300Ser triggers the Grantham rule (99.1) despite 14.9% WT baseline and 100% BIOPKU BH4 response."
    }
  };

  let atlasRows = [];
  let cos7Rows = [];
  let bh4Rows = [];
  let caseRows = [];
  let coexprRows = [];
  let featuredSet = new Set();
  let litData = null;
  let filteredRows = [];
  let selectedVar = null;
  let letterLang = "de";
  let letterAllele2 = "";

  let molViewer = null;
  let viewerLoaded = false;
  let currentPdbPath = "webapp/pdb/WT_BioMol1_BH4_N3H_canonical.pdb";
  let currentPdbText = null;
  let focusedResidue = null;

  const $ = (id) => document.getElementById(id);

  function esc(s) {
    if (s === null || s === undefined) return "";
    return String(s).replace(/[&<>"']/g, (m) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[m]));
  }

  function fmt(v, digits = 2, suffix = "") {
    if (v === null || v === undefined || v === "") return "-";
    return Number(v).toFixed(digits) + suffix;
  }

  function ucscUrl(gstart, gend) {
    const pad = 60;
    const s = Math.max(1, gstart - pad);
    const e = gend + pad;
    return `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&hubUrl=${encodeURIComponent(HUB_URL)}&position=chr12:${s}-${e}`;
  }

  // Row array indices from atlas_8588.json:
  // 0:var, 1:hgvs3, 2:pos, 3:exon, 4:gstart, 5:gend, 6:dom, 7:prov, 8:zone,
  // 9:dLig, 10:dFe, 11:dGlu, 12:dDim, 13:dTet, 14:pack, 15:inter,
  // 16:gran, 17:dVol, 18:dChg, 19:dKD, 20:met1,
  // 21:c0, 22:c20, 23:cd20, 24:cResp, 25:apv, 26:pheno, 27:bh4Rate, 28:bh4N, 29:cases
  function unpackRow(r) {
    return {
      var: r[0], hgvs3: r[1], pos: r[2], exon: r[3], gstart: r[4], gend: r[5],
      dom: r[6], prov: r[7], zone: r[8],
      dLig: r[9], dFe: r[10], dGlu: r[11], dDim: r[12], dTet: r[13],
      pack: r[14], inter: r[15], gran: r[16], dVol: r[17], dChg: r[18], dKD: r[19],
      met1: r[20] === 1,
      c0: r[21], c20: r[22], cd20: r[23], cResp: r[24],
      apv: r[25], pheno: r[26], bh4Rate: r[27], bh4N: r[28], cases: r[29]
    };
  }

  function setMode(mode) {
    document.body.setAttribute("data-view-mode", mode);
    $("mode-patient").setAttribute("aria-pressed", mode === "patient" ? "true" : "false");
    $("mode-expert").setAttribute("aria-pressed", mode === "expert" ? "true" : "false");
    try { localStorage.setItem("pah_atlas_mode", mode); } catch (_) {}
    renderAtlasTable();
    if (selectedVar) renderDetailCard(selectedVar);
  }

  function initTheme() {
    const btn = $("theme-toggle");
    const states = ["auto", "light", "dark"];
    let cur = "auto";
    try { cur = localStorage.getItem("pah_atlas_theme") || "auto"; } catch (_) {}
    function apply(st) {
      if (st === "auto") document.documentElement.removeAttribute("data-theme");
      else document.documentElement.setAttribute("data-theme", st);
      btn.textContent = "Theme: " + st.charAt(0).toUpperCase() + st.slice(1);
    }
    apply(cur);
    btn.addEventListener("click", () => {
      cur = states[(states.indexOf(cur) + 1) % states.length];
      try { localStorage.setItem("pah_atlas_theme", cur); } catch (_) {}
      apply(cur);
    });
  }

  function switchTab(targetId) {
    document.querySelectorAll(".tab-btn").forEach((b) => {
      b.setAttribute("aria-selected", b.dataset.target === targetId ? "true" : "false");
    });
    document.querySelectorAll(".tab-panel").forEach((p) => {
      p.classList.toggle("active", p.id === targetId);
    });
    if (targetId === "panel-structure" && !viewerLoaded) {
      init3DViewer();
    } else if (targetId === "panel-structure" && molViewer) {
      setTimeout(() => { molViewer.resize(); molViewer.render(); }, 60);
    }
  }

  function applyFilters() {
    const q = $("atlas-search").value.trim().toLowerCase();
    const zf = $("atlas-zone").value;
    const sf = $("atlas-subset").value;
    const df = $("atlas-domain") ? $("atlas-domain").value : "ALL";

    filteredRows = atlasRows.filter((d) => {
      if (zf !== "ALL" && d.zone !== zf) return false;
      if (df !== "ALL" && d.dom !== df) return false;
      if (sf === "COS7" && d.cResp === null) return false;
      if (sf === "COS7_RESP" && d.cResp !== 1) return false;
      if (sf === "CLIN_BH4" && d.bh4Rate === null) return false;
      if (sf === "KUVAN_LIT" && !d.kuvan) return false;
      if (sf === "CLIN_SEP" && !d.sep && !d.cases) return false;
      if (sf === "BIOPKU_APV" && d.apv === null) return false;
      if (sf === "PUBMED_WATCH" && (!d.watch || !d.watch.length)) return false;
      if (sf === "APV" && d.apv === null) return false;
      if (q) {
        const qNorm = q.replace(/^p\./, "");
        const hit =
          d.var.toLowerCase().includes(qNorm) ||
          d.hgvs3.toLowerCase().includes(q) ||
          (d.biopkuCdna && d.biopkuCdna.toLowerCase().includes(q)) ||
          String(d.pos) === qNorm ||
          ("exon " + d.exon) === q ||
          d.dom.toLowerCase().includes(q) ||
          (d.cases && d.cases.toLowerCase().includes(q));
        if (!hit) return false;
      }
      return true;
    });

    // Prioritize variants with experimental/clinical evidence when unfiltered or broad query
    filteredRows.sort((a, b) => {
      const sa = (a.sep ? 8 : 0) + (a.kuvan ? 4 : 0) + (a.cResp !== null ? 2 : 0) + (a.apv !== null ? 1 : 0) + (a.watch && a.watch.length ? 0.5 : 0);
      const sb = (b.sep ? 8 : 0) + (b.kuvan ? 4 : 0) + (b.cResp !== null ? 2 : 0) + (b.apv !== null ? 1 : 0) + (b.watch && b.watch.length ? 0.5 : 0);
      if (sa !== sb) return sb - sa;
      return a.pos - b.pos || a.var.localeCompare(b.var);
    });

    renderAtlasTable();
    if (filteredRows.length === 1) {
      selectedVar = filteredRows[0];
      renderDetailCard(selectedVar);
    }
  }

  function pmidLinksHtml(pmids) {
    if (!pmids || !pmids.length) return "";
    return pmids
      .map((id) => `<a class="pmid-link" target="_blank" rel="noopener" href="https://pubmed.ncbi.nlm.nih.gov/${esc(id)}/">PMID ${esc(id)}</a>`)
      .join("");
  }

  function kuvanCellHtml(d) {
    if (!d.kuvan) return `<span style="color:var(--fg-muted)">No curated data</span>`;
    const k = d.kuvan;
    const cls = k.status === "Yes" ? "pill-yes" : (k.status === "No" ? "pill-no" : (k.status === "Biochemical" ? "pill-info" : "pill-var"));
    let txt = k.status;
    if (k.rate_pct !== null && k.cases_n !== null) {
      txt = `${k.status} (${k.rate_pct.toFixed(1)}%, n=${k.cases_n})`;
    } else if (k.cases_n !== null) {
      txt = `${k.status} (n=${k.cases_n})`;
    } else if (k.rate_pct !== null) {
      txt = `${k.status} (~${k.rate_pct.toFixed(0)}%, BIOPKU)`;
    }
    return `<span class="zone-pill ${cls}">${esc(txt)}</span>`;
  }

  function sepCellHtml(d) {
    if (!d.sep) return `<span style="color:var(--fg-muted)">No clinical series</span>`;
    const s = d.sep;
    const cls = s.status === "Yes" ? "pill-sep" : (s.status === "No" ? "pill-no" : "pill-var");
    let txt = s.status;
    if (s.status === "Trans-Partner Only") {
      txt = `Partner-dep. (${s.responders_n}/${s.total_n} comp-het)`;
    } else if (s.status === "Protocol-Met / Target Missed") {
      txt = `Protocol >=15% / >360 uM (n=${s.total_n})`;
    } else if (s.total_n !== null && s.responders_n !== null) {
      txt = `${s.status} (${s.responders_n}/${s.total_n} ${s.total_n === 1 ? "case" : "cases"})`;
    }
    return `<span class="zone-pill ${cls}">${esc(txt)}</span>`;
  }

  function evidenceSummary(d, isExpert) {
    const parts = [];
    if (d.cResp !== null) {
      const sign = d.cd20 >= 0 ? "+" : "";
      if (isExpert) {
        parts.push(`<span class="zone-pill ${d.cResp ? "z-ok" : "z-iic"}">COS-7 ${d.cResp ? "Resp" : "NR"} (${sign}${fmt(d.cd20, 1)} pp)</span>`);
      } else {
        parts.push(`<span class="zone-pill ${d.cResp ? "z-ok" : "z-iic"}">${d.cResp ? "Cell test: gain" : "Cell test: no gain"}</span>`);
      }
    }
    if (d.apv !== null) {
      parts.push(`<span class="zone-pill z-iic">APV ${fmt(d.apv, 1)}${d.pheno ? " (" + esc(d.pheno) + ")" : ""}</span>`);
    }
    if (d.watch && d.watch.length) {
      parts.push(`<span class="zone-pill pill-info">PubMed watch: ${d.watch.length}</span>`);
    }
    return parts.length ? parts.join(" ") : `<span style="color:var(--fg-muted)">3D structural only</span>`;
  }

  function buildLetterText(d, lang, allele2) {
    const zm = ZONE_META[d.zone] || ZONE_META.Zone_IIC;
    const a2 = (allele2 || "").trim();
    const cdnaStr = d.biopkuCdna ? `, ${d.biopkuCdna}` : "";
    const genoDe = a2 ? `Genotyp: ${d.hgvs3} (${d.var}${cdnaStr}) in trans mit ${a2}` : `Variante: ${d.hgvs3} (${d.var}${cdnaStr})`;
    const genoEn = a2 ? `Genotype: ${d.hgvs3} (${d.var}${cdnaStr}) in trans with ${a2}` : `Variant: ${d.hgvs3} (${d.var}${cdnaStr})`;
    const citMap = (litData && litData.pmid_citations) ? litData.pmid_citations : {};

    // Collect ordered, deduplicated mutant-specific full references
    const refKeys = [];
    const refTextMap = {};
    const addRef = (key, fullText) => {
      if (!refTextMap[key]) {
        refKeys.push(key);
        refTextMap[key] = fullText;
      }
      return refKeys.indexOf(key) + 1;
    };
    const addPmid = (pmid) => {
      const p = String(pmid);
      const txt = citMap[p] || `PubMed PMID: ${p} (https://pubmed.ncbi.nlm.nih.gov/${p}/).`;
      return addRef("PMID_" + p, txt);
    };
    const citePmids = (pmids) => {
      if (!pmids || !pmids.length) return "";
      const nums = pmids.map((p) => addPmid(p));
      return " [" + [...new Set(nums)].join(", ") + "]";
    };

    // 1. Structural mapping citation (PDB 6HYC, Flydal et al. 2019 + this atlas)
    const rStruct = d.dLig !== null ? addPmid("31118288") : null;
    const distDe = d.dLig !== null
      ? `d_Ligand = ${fmt(d.dLig, 2)} Å zu BH4 / d_Fe = ${fmt(d.dFe, 2)} Å zu Fe(II) (${zm.short}, ${d.dom}, Exon ${d.exon}) [${rStruct}]`
      : `sequenzbasierte Endregion ohne Kristallkoordinaten (${zm.short}, ${d.dom}, Exon ${d.exon})`;
    const distEn = d.dLig !== null
      ? `d_Ligand = ${fmt(d.dLig, 2)} A from BH4 / d_Fe = ${fmt(d.dFe, 2)} A from Fe(II) (${zm.short}, ${d.dom}, Exon ${d.exon}) [${rStruct}]`
      : `sequence-only terminal region (${zm.short}, ${d.dom}, Exon ${d.exon})`;

    // 2. BIOPKU APV citation (if variant has BIOPKU APV)
    let apvDe = "Kein BIOPKU-APV-Wert hinterlegt.";
    let apvEn = "No curated BIOPKU APV entry listed.";
    if (d.apv !== null) {
      const rApv = addPmid("29997390");
      apvDe = `BIOPKU Allelic Phenotype Value (APV): ${fmt(d.apv, 1)}${d.pheno ? " (" + d.pheno + ")" : ""} [${rApv}].`;
      apvEn = `BIOPKU Allelic Phenotype Value (APV): ${fmt(d.apv, 1)}${d.pheno ? " (" + d.pheno + ")" : ""} [${rApv}].`;
    }

    // 3. Kuvan / Sapropterin (BH4) mutant-specific literature + exact PMIDs
    let kuvDe = "Kuvan / Sapropterin (BH4)-Ansprechen (Literatur): Keine kuratierten allelspezifischen Fallzahlen in den Referenztabellen hinterlegt.";
    let kuvEn = "Kuvan / Sapropterin (BH4) clinical response: No curated allele-level clinical carrier counts listed in reference tables.";
    if (d.kuvan) {
      const tag = citePmids(d.kuvan.pmids);
      kuvDe = `Kuvan / Sapropterin (BH4)-Ansprechen (Literatur): ${d.kuvan.cases_label_de || d.kuvan.cases_label}. ${d.kuvan.summary_de}${tag}`;
      kuvEn = `Kuvan / Sapropterin (BH4) clinical response: ${d.kuvan.cases_label}. ${d.kuvan.summary_en}${tag}`;
    }

    // 4. Sepiapterin clinical series mutant-specific citations
    let sepDe = "Sepiapterin (Sephience)-Ansprechen (klinische Fallserien): Bislang keine genotypisierte klinische Einzelfallserie für diese Mutante publiziert.";
    let sepEn = "Sepiapterin (Sephience) clinical response: No genotyped clinical case series published for this variant to date.";
    if (d.sep) {
      const tag = citePmids(d.sep.pmids);
      sepDe = `Sepiapterin (Sephience)-Ansprechen (klinische Fallserien): ${d.sep.cases_label_de || d.sep.cases_label}. ${d.sep.summary_de}${tag}`;
      sepEn = `Sepiapterin (Sephience) clinical response: ${d.sep.cases_label}. ${d.sep.summary_en}${tag}`;
    }

    // 5. COS-7 cellular assay mutant-specific citation (if tested)
    let cosDe = "Zellulärer COS-7-Assay: Nicht im publizierten 57-Varianten-Panel getestet.";
    let cosEn = "Cellular COS-7 assay: Not tested in the published 57-variant screening panel.";
    if (d.cResp !== null) {
      const rCos = addRef(
        "COS7_MENDELEY",
        "Smith N, Gersting SW, Barroso MM. In vitro enzymology sepiapterin PAH variants. Mendeley Data, v1; 2026. doi:10.17632/w9256thtwb.1 (Gersting SW et al., Genet Med Open 2023;1(1 Suppl):100039)."
      );
      cosDe = `Zellulärer COS-7-Assay (20 µM Sepiapterin, fixes 75-µM-BH4-Lysat): ${fmt(d.c0, 2)} % auf ${fmt(d.c20, 2)} % WT (${d.cd20 >= 0 ? "+" : ""}${fmt(d.cd20, 2)} pp; ${d.cResp ? "Zell-Responder" : "kein Zell-Anstieg >= +2 pp"}) [${rCos}].`;
      cosEn = `Cellular COS-7 assay (20 µM sepiapterin, fixed 75 µM BH4 lysate): ${fmt(d.c0, 2)}% to ${fmt(d.c20, 2)}% WT (${d.cd20 >= 0 ? "+" : ""}${fmt(d.cd20, 2)} pp; ${d.cResp ? "cellular responder" : "no gain >= +2 pp"}) [${rCos}].`;
    }

    // 6. Variant-specific automated monthly PubMed watch hits (full citations included!)
    let watchDe = "";
    let watchEn = "";
    if (d.watch && d.watch.length) {
      const wNums = d.watch.slice(0, 5).map((w) => addPmid(w.pmid));
      const wList = [...new Set(wNums)].join(", ");
      watchDe = `\nWeitere variantenspezifische PubMed-Treffer (automatischer Monatsabgleich ${litData ? litData.generated_date : ""}): ${d.watch.length} Publikation(en) [${wList}].`;
      watchEn = `\nAdditional variant-specific PubMed matches (automated monthly watch ${litData ? litData.generated_date : ""}): ${d.watch.length} publication(s) [${wList}].`;
    }

    // 7. Core clinical trials & European PKU guideline citations
    const rAph = addPmid("39368841");
    const rAmp = addPmid("41616812");
    const rGui = addPmid("40378670");
    const rAtlas = addRef(
      "PAH_ATLAS_2026",
      `Cirak S. PAH 3D Cofactor Proximity & Sepiapterin Variant Atlas (GRCh38 / NM_000277.3; CC BY-NC-SA 4.0). Ulm University Medical Center / DZKJ Ulm, 2026. https://drscirak-cloud.github.io/pah-ucsc-trackhub-2026/?variant=${d.var}`
    );

    const refsBlock = refKeys.map((k, idx) => `[${idx + 1}] ${refTextMap[k]}`).join("\n");

    if (lang === "en") {
      return (
        `PAH Variant Assessment (NM_000277.3 / NP_000268.1; GRCh38) - ${genoEn}:\n` +
        `3D Structural Mapping (PDB 6HYC BIOMOLECULE 1): ${distEn}. ${apvEn}\n` +
        `${kuvEn}\n` +
        `${sepEn} ${cosEn}${watchEn}\n` +
        `Clinical Note: A negative fixed-cofactor cellular assay does not exclude clinical benefit from sepiapterin or sapropterin [${rAph}, ${rAmp}]. Therapeutic decisions depend on both PAH alleles, European PKU guidelines [${rGui}], and supervised clinical response testing (academic resource [${rAtlas}], not a certified medical device).\n\n` +
        `References (variant-specific):\n${refsBlock}`
      );
    }
    return (
      `Molekulargenetische und strukturbiologische Einordnung PAH (NM_000277.3 / NP_000268.1; GRCh38) - ${genoDe}:\n` +
      `3D-Strukturzuordnung (PDB 6HYC BIOMOLECULE 1): ${distDe}. ${apvDe}\n` +
      `${kuvDe}\n` +
      `${sepDe} ${cosDe}${watchDe}\n` +
      `Klinischer Hinweis: Ein negativer zellulärer In-vitro-Test unter fixer 75-µM-BH4-Konzentration schließt ein klinisches Ansprechen auf Sepiapterin oder Sapropterin nicht aus [${rAph}, ${rAmp}]. Die Therapieentscheidung richtet sich nach beiden PAH-Allelen, der europäischen PKU-Leitlinie [${rGui}] und einem ärztlich überwachten klinischen Ansprechtest (akademische Datenbank [${rAtlas}], kein Medizinprodukt).\n\n` +
      `Referenzen (variantenspezifisch):\n${refsBlock}`
    );
  }

  function renderAtlasTable() {
    const isExpert = document.body.getAttribute("data-view-mode") === "expert";
    const limit = parseInt($("atlas-limit").value, 10) || 50;
    const shown = filteredRows.slice(0, limit);
    $("atlas-count").textContent =
      `Showing ${shown.length.toLocaleString("en-US")} of ${filteredRows.length.toLocaleString("en-US")} matching entries (total atlas: 8,569 missense + 19 Met1 = 8,588 rows). Click any row for Kuvan/Sepiapterin details & Arztbrief snippet.`;

    const html = shown
      .map((d) => {
        const zm = ZONE_META[d.zone] || ZONE_META.Zone_IIC;
        const zoneLbl = isExpert ? zm.expertLabel : zm.patientLabel;
        const selCls = selectedVar && selectedVar.var === d.var ? "selected" : "";
        return `<tr data-var="${esc(d.var)}" class="${selCls}">
          <td><strong>${esc(d.hgvs3)}</strong>${d.biopkuCdna ? `<br><small style="color:var(--fg-muted)"><code>${esc(d.biopkuCdna)}</code></small>` : ""}${d.met1 ? ' <span class="zone-pill z-iii">Met1 start-loss</span>' : ""}</td>
          <td class="expert-only"><code>${esc(d.var)}</code></td>
          <td class="expert-only">Exon ${d.exon}<br><small>chr12:${d.gstart.toLocaleString("en-US")}</small></td>
          <td>${esc(d.dom)}</td>
          <td><span class="zone-pill ${zm.cls}">${esc(zoneLbl)}</span></td>
          <td class="num">${d.dLig !== null ? fmt(d.dLig, 2) : "Seq-only"}</td>
          <td class="num expert-only">${fmt(d.dFe, 2)}</td>
          <td class="num expert-only">${fmt(d.dGlu, 2)}</td>
          <td class="num expert-only">${fmt(d.pack, 0)}</td>
          <td class="num expert-only">${fmt(d.gran, 1)}</td>
          <td>${kuvanCellHtml(d)}</td>
          <td>${sepCellHtml(d)}</td>
          <td>${evidenceSummary(d, isExpert)}</td>
        </tr>`;
      })
      .join("");
    $("atlas-tbody").innerHTML = html || `<tr><td colspan="13" style="text-align:center;padding:1.2rem;color:var(--fg-muted)">No variants match your filter. Try searching e.g. p.Arg261Gln, p.Leu348Val, c.1042C&gt;G, or reset filters.</td></tr>`;
  }

  function renderDetailCard(d) {
    const card = $("variant-detail");
    const isExpert = document.body.getAttribute("data-view-mode") === "expert";
    const zm = ZONE_META[d.zone] || ZONE_META.Zone_IIC;

    const clinicalCaseDetails = d.cases
      ? caseRows
          .filter((c) => d.cases.split(",").includes(c.id))
          .map((c) => `<li><strong>${esc(c.id)}</strong> (${esc(c.series)}): ${esc(c.a1)} / ${esc(c.a2)}: ${esc(c.endpoint)}: ${esc(c.baseline)} &rarr; <strong>${esc(c.onSep)}</strong></li>`)
          .join("")
      : "";

    const watchHtml = d.watch && d.watch.length
      ? `<div class="plain-explain-box" style="border-inline-start-color:var(--accent);">
          <strong>Monthly Automated PubMed / Europe PMC Watch (${d.watch.length} matched publication${d.watch.length === 1 ? "" : "s"}, updated ${esc(litData ? litData.generated_date : "")}):</strong>
          <ul style="margin:0.35rem 0 0;padding-inline-start:1.2rem;font-size:0.84rem;">
            ${d.watch.map((w) => `<li><strong>${esc(w.year)}</strong> (${esc(w.journal)}): ${esc(w.title)} ${pmidLinksHtml([w.pmid])}</li>`).join("")}
          </ul>
        </div>`
      : "";

    const kuvanDetailVal = d.kuvan
      ? `${kuvanCellHtml(d)}<div style="font-size:0.78rem;color:var(--fg-muted);margin-top:0.25rem;">${esc(d.kuvan.summary_en)} ${pmidLinksHtml(d.kuvan.pmids)}</div>`
      : `<span style="color:var(--fg-muted)">No curated allele-level count in Top-16 BIOPKU / Gundorova tables</span>`;

    const sepDetailVal = d.sep
      ? `${sepCellHtml(d)}<div style="font-size:0.78rem;color:var(--fg-muted);margin-top:0.25rem;">${esc(d.sep.summary_en)} ${pmidLinksHtml(d.sep.pmids)}</div>`
      : `<span style="color:var(--fg-muted)">No published genotyped clinical sepiapterin case yet</span>`;

    const letterSnippetBox = `
      <div class="letter-box">
        <div class="letter-box-head">
          <div>
            <strong>Arztbrief / Clinical Letter Textbaustein (Copy &amp; Paste)</strong>
            <span style="font-size:0.8rem;color:var(--fg-muted);margin-inline-start:0.4rem;">Referenced summary with Kuvan/BH<sub>4</sub> &amp; Sepiapterin counts and PubMed PMIDs</span>
          </div>
          <div class="header-actions">
            <button type="button" class="btn btn-sm ${letterLang === "de" ? "btn-primary" : ""}" id="letter-lang-de">Deutsch (Arztbrief)</button>
            <button type="button" class="btn btn-sm ${letterLang === "en" ? "btn-primary" : ""}" id="letter-lang-en">English</button>
            <button type="button" class="btn btn-sm btn-primary" id="letter-copy-btn">Textbaustein kopieren</button>
            <span id="letter-copy-status" style="font-size:0.8rem;font-weight:600;color:var(--green);"></span>
          </div>
        </div>
        <div class="letter-box-controls">
          <label for="letter-allele2" style="font-size:0.8rem;font-weight:600;color:var(--fg-muted);">2. Patienten-Allel (optional):</label>
          <input type="text" id="letter-allele2" value="${esc(letterAllele2)}" placeholder="z. B. c.1315+1G>A oder p.Arg408Trp">
        </div>
        <textarea id="letter-textarea" class="letter-textarea" readonly>${esc(buildLetterText(d, letterLang, letterAllele2))}</textarea>
      </div>
    `;

    const patientCard = `
      <div class="detail-header">
        <div>
          <h3 class="detail-title">${esc(d.hgvs3)} (<code>${esc(d.var)}</code>)${d.biopkuCdna ? ` &middot; <code>${esc(d.biopkuCdna)}</code>` : ""} &middot; Exon ${d.exon}</h3>
          <span class="zone-pill ${zm.cls}">${esc(zm.patientLabel)}</span>
          <span style="margin-inline-start:0.5rem;font-size:0.86rem;color:var(--fg-muted);">${esc(d.dom)}</span>
        </div>
        <div class="header-actions">
          ${featuredSet.has(d.var) ? `<a class="btn btn-sm" href="variants/${esc(d.hgvs3)}.html">Variant Summary Page</a>` : `<a class="btn btn-sm" href="exons/exon-${d.exon}.html">Exon ${d.exon} Catalog</a>`}
          ${d.pos >= 22 && d.pos <= 450 ? `<button type="button" class="btn btn-primary btn-sm" id="detail-zoom-3d">Inspect Position ${d.pos} in 3D</button>` : ""}
          <a class="btn btn-sm" target="_blank" rel="noopener" href="${ucscUrl(d.gstart, d.gend)}">View in UCSC Browser</a>
          <button type="button" class="btn btn-sm btn-ghost" id="detail-close">Close</button>
        </div>
      </div>
      <div class="plain-explain-box">
        <strong>What this location means:</strong> ${d.met1 ? "Position 1 is the start signal (Met1) of the PAH protein and is excluded from missense folding statistics." : esc(zm.patientExplain)}
      </div>
      <div class="detail-grid">
        <div class="detail-metric">
          <span class="detail-metric-k">Kuvan / Sapropterin (BH<sub>4</sub>) Literature</span>
          <span class="detail-metric-v">${kuvanDetailVal}</span>
        </div>
        <div class="detail-metric">
          <span class="detail-metric-k">Sepiapterin (Sephience) Clinical Cases</span>
          <span class="detail-metric-v">${sepDetailVal}</span>
        </div>
        <div class="detail-metric">
          <span class="detail-metric-k">Distance to BH<sub>4</sub> &amp; BIOPKU APV</span>
          <span class="detail-metric-v">${d.dLig !== null ? fmt(d.dLig, 2, " A") : "Unmodeled tail"}${d.apv !== null ? ` &middot; APV ${fmt(d.apv, 1)} (${esc(d.pheno || "BIOPKU")})` : ""}</span>
        </div>
        <div class="detail-metric">
          <span class="detail-metric-k">Published COS-7 Cell Assay</span>
          <span class="detail-metric-v">${d.cResp !== null ? (d.cResp ? `Activity rose (+${fmt(d.cd20, 2)} pp at 20 uM)` : `No gain (${fmt(d.cd20, 2)} pp at 20 uM)`) : "Not tested in published COS-7 panel"}</span>
        </div>
      </div>
      ${clinicalCaseDetails ? `<div class="plain-explain-box" style="border-inline-start-color:var(--teal);"><strong>Published sepiapterin patient reports carrying this variant:</strong><ul style="margin:0.35rem 0 0;padding-inline-start:1.2rem;">${clinicalCaseDetails}</ul></div>` : ""}
      ${watchHtml}
      ${letterSnippetBox}
    `;

    const expertCard = `
      <div class="detail-header">
        <div>
          <h3 class="detail-title">${esc(d.hgvs3)} (<code>${esc(d.var)}</code>)${d.biopkuCdna ? ` &middot; <code>${esc(d.biopkuCdna)}</code>` : ""} &middot; <code>NP_000268.1</code> &middot; Exon ${d.exon} (<code>chr12:${d.gstart.toLocaleString("en-US")}-${d.gend.toLocaleString("en-US")}</code>, &minus;)</h3>
          <span class="zone-pill ${zm.cls}">${esc(zm.expertLabel)}</span>
          <span style="margin-inline-start:0.5rem;font-size:0.84rem;color:var(--fg-muted);">${esc(d.dom)} &middot; Provenance: ${esc(d.prov)}</span>
        </div>
        <div class="header-actions">
          ${featuredSet.has(d.var) ? `<a class="btn btn-sm" href="variants/${esc(d.hgvs3)}.html">Static Variant Page</a>` : `<a class="btn btn-sm" href="exons/exon-${d.exon}.html">Exon ${d.exon} Catalog</a>`}
          ${d.pos >= 22 && d.pos <= 450 ? `<button type="button" class="btn btn-primary btn-sm" id="detail-zoom-3d">Zoom Residue ${d.pos} in 3D</button>` : ""}
          <a class="btn btn-sm" target="_blank" rel="noopener" href="${ucscUrl(d.gstart, d.gend)}">Open Codon in UCSC</a>
          <button type="button" class="btn btn-sm btn-ghost" id="detail-close">Close</button>
        </div>
      </div>
      <div class="plain-explain-box">
        <strong>Structural Rationale:</strong> ${d.met1 ? "Canonical Met1 start-loss position (excluded from 8,569 missense totals)." : esc(zm.expertExplain)}
      </div>
      <div class="detail-grid">
        <div class="detail-metric"><span class="detail-metric-k">Kuvan / Sapropterin (BH<sub>4</sub>)</span><span class="detail-metric-v">${kuvanDetailVal}</span></div>
        <div class="detail-metric"><span class="detail-metric-k">Sepiapterin Clinical Series</span><span class="detail-metric-v">${sepDetailVal}</span></div>
        <div class="detail-metric"><span class="detail-metric-k">d_Ligand (17-atom BH<sub>4</sub>)</span><span class="detail-metric-v">${fmt(d.dLig, 2, " A")}</span></div>
        <div class="detail-metric"><span class="detail-metric-k">d_Fe(II) / d_Glu286</span><span class="detail-metric-v">${fmt(d.dFe, 2)} / ${fmt(d.dGlu, 2)} A</span></div>
        <div class="detail-metric"><span class="detail-metric-k">d_Dimer / d_Tetramer</span><span class="detail-metric-v">${fmt(d.dDim, 2)} / ${fmt(d.dTet, 2)} A</span></div>
        <div class="detail-metric"><span class="detail-metric-k">Packing 8A / InterSub</span><span class="detail-metric-v">${fmt(d.pack, 1)} / ${fmt(d.inter, 1)}</span></div>
        <div class="detail-metric"><span class="detail-metric-k">Grantham / &Delta;Vol</span><span class="detail-metric-v">${fmt(d.gran, 1)} / ${fmt(d.dVol, 1, " A3")}</span></div>
        <div class="detail-metric"><span class="detail-metric-k">&Delta;Charge / &Delta;KD</span><span class="detail-metric-v">${fmt(d.dChg, 1)} / ${fmt(d.dKD, 1)}</span></div>
        <div class="detail-metric"><span class="detail-metric-k">COS-7 (0 &rarr; 20 uM)</span><span class="detail-metric-v">${d.cResp !== null ? `${fmt(d.c0, 2)}% -> ${fmt(d.c20, 2)}% (${d.cd20 >= 0 ? "+" : ""}${fmt(d.cd20, 2)} pp)` : "Not assayed"}</span></div>
        <div class="detail-metric"><span class="detail-metric-k">BIOPKU APV / Phenotype</span><span class="detail-metric-v">${d.apv !== null ? `${fmt(d.apv, 1)} (${esc(d.pheno || "BIOPKU")})` : "-"}</span></div>
      </div>
      ${clinicalCaseDetails ? `<div class="plain-explain-box" style="border-inline-start-color:var(--teal);"><strong>Clinical sepiapterin series matches (Table S13):</strong><ul style="margin:0.35rem 0 0;padding-inline-start:1.2rem;">${clinicalCaseDetails}</ul></div>` : ""}
      ${watchHtml}
      ${letterSnippetBox}
    `;

    card.innerHTML = isExpert ? expertCard : patientCard;
    card.hidden = false;

    const closeBtn = $("detail-close");
    if (closeBtn) closeBtn.onclick = () => { card.hidden = true; selectedVar = null; renderAtlasTable(); };
    const zoomBtn = $("detail-zoom-3d");
    if (zoomBtn) {
      zoomBtn.onclick = () => {
        focusedResidue = d.pos;
        $("pdb-res-input").value = d.pos;
        switchTab("panel-structure");
        if (viewerLoaded) highlightResidue3D(d.pos);
      };
    }
    const ta = $("letter-textarea");
    const a2Input = $("letter-allele2");
    const btnDe = $("letter-lang-de");
    const btnEn = $("letter-lang-en");
    const copyBtn = $("letter-copy-btn");
    const copySt = $("letter-copy-status");
    const refreshLetter = () => {
      if (ta) ta.value = buildLetterText(d, letterLang, letterAllele2);
      if (btnDe) btnDe.classList.toggle("btn-primary", letterLang === "de");
      if (btnEn) btnEn.classList.toggle("btn-primary", letterLang === "en");
    };
    if (a2Input) {
      a2Input.addEventListener("input", () => {
        letterAllele2 = a2Input.value;
        refreshLetter();
      });
    }
    if (btnDe) btnDe.onclick = () => { letterLang = "de"; refreshLetter(); };
    if (btnEn) btnEn.onclick = () => { letterLang = "en"; refreshLetter(); };
    if (copyBtn && ta) {
      copyBtn.onclick = async () => {
        try {
          if (navigator.clipboard && navigator.clipboard.writeText) {
            await navigator.clipboard.writeText(ta.value);
          } else {
            ta.select();
            document.execCommand("copy");
          }
          if (copySt) {
            copySt.textContent = letterLang === "de" ? "Kopiert!" : "Copied!";
            setTimeout(() => { if (copySt) copySt.textContent = ""; }, 2500);
          }
        } catch (_) {
          ta.select();
          document.execCommand("copy");
          if (copySt) copySt.textContent = "Selected/Copied";
        }
      };
    }
  }

  function renderLiteratureTab() {
    if (!litData) return;
    const st = litData.stats || {};
    const statusEl = $("lit-last-updated");
    if (statusEl) {
      statusEl.innerHTML =
        `Last run: <strong>${esc(litData.generated_date)}</strong> (${esc(litData.generated_utc)}) &middot; ` +
        `Tracking <strong>${st.automated_feed_papers || 0}</strong> PubMed/Europe PMC articles ` +
        `(<strong>${st.curated_kuvan_bh4_variants || 0}</strong> curated Kuvan/BH<sub>4</sub> alleles, ` +
        `<strong>${st.curated_sepiapterin_variants || 0}</strong> sepiapterin clinical alleles across 15 patients, ` +
        `<strong>${st.biopku_apv_variants || 0}</strong> BIOPKU APVs) &middot; ` +
        `Next scheduled run: <code>${esc(litData.next_scheduled_utc)}</code>`;
    }

    // Landmark references
    const refOl = $("lit-landmark-list");
    if (refOl && Array.isArray(litData.landmark_references)) {
      refOl.innerHTML = litData.landmark_references
        .map((r) => `<li><strong>[${esc(r.topic)}]</strong> ${esc(r.citation)} ${pmidLinksHtml([r.pmid])}${r.doi ? ` <a class="pmid-link" target="_blank" rel="noopener" href="https://doi.org/${esc(r.doi)}">DOI</a>` : ""}</li>`)
        .join("");
    }

    renderLiteratureFeedRows();
  }

  function renderLiteratureFeedRows() {
    if (!litData) return;
    const q = ($("lit-search") ? $("lit-search").value : "").trim().toLowerCase();
    const df = $("lit-drug-filter") ? $("lit-drug-filter").value : "ALL";
    const feed = Array.isArray(litData.monthly_feed) ? litData.monthly_feed : [];
    const shown = feed.filter((a) => {
      if (df === "SEP" && !(a.drug_tags || []).includes("Sepiapterin")) return false;
      if (df === "BH4" && !(a.drug_tags || []).includes("Kuvan / Sapropterin (BH4)")) return false;
      if (df === "VAR" && !(a.mentioned_pah_variants || []).length) return false;
      if (q) {
        const blob = `${a.pmid} ${a.pubdate} ${a.first_author} ${a.journal} ${a.title} ${(a.mentioned_pah_variants || []).join(" ")}`.toLowerCase();
        if (!blob.includes(q)) return false;
      }
      return true;
    });
    const cnt = $("lit-feed-count");
    if (cnt) {
      cnt.textContent = `Showing ${shown.length} of ${feed.length} recent PubMed & Europe PMC publications (sorted newest first). Click any highlighted PAH variant chip to open its Atlas & Arztbrief card.`;
    }
    const tbody = $("lit-feed-tbody");
    if (!tbody) return;
    tbody.innerHTML = shown
      .map((a) => {
        const badges = (a.drug_tags || [])
          .map((t) => `<span class="zone-pill ${t === "Sepiapterin" ? "pill-sep" : "pill-info"}">${esc(t)}</span>`)
          .join(" ");
        const vChips = (a.mentioned_pah_variants || []).length
          ? a.mentioned_pah_variants
              .map((v) => `<button type="button" class="chip" style="padding:0.15rem 0.45rem;font-size:0.75rem;" data-lit-var="${esc(v)}">${esc(v)}</button>`)
              .join(" ")
          : `<span style="color:var(--fg-muted);font-size:0.8rem;">Cohort / general</span>`;
        return `<tr>
          <td style="white-space:nowrap;">${esc(a.pubdate || a.year)}${a.is_new ? '<br><span class="zone-pill pill-yes">NEW</span>' : ""}</td>
          <td>${badges}</td>
          <td><strong>${esc(a.title)}</strong><br><small style="color:var(--fg-muted)">${esc(a.first_author)} &middot; <em>${esc(a.journal)}</em>${a.snippet ? " &mdash; " + esc(a.snippet) : ""}</small></td>
          <td>${vChips}</td>
          <td style="white-space:nowrap;">${pmidLinksHtml([a.pmid])}${a.doi ? `<br><a class="pmid-link" target="_blank" rel="noopener" href="https://doi.org/${esc(a.doi)}">DOI</a>` : ""}</td>
        </tr>`.replace("&mdash;", ":");
      })
      .join("") || `<tr><td colspan="5" style="text-align:center;padding:1.1rem;color:var(--fg-muted)">No publications match the current filter.</td></tr>`;

    tbody.querySelectorAll("button[data-lit-var]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const match = atlasRows.find((x) => x.var === btn.dataset.litVar);
        if (match) {
          selectedVar = match;
          $("atlas-search").value = match.hgvs3;
          $("atlas-zone").value = "ALL";
          $("atlas-subset").value = "ALL";
          switchTab("panel-atlas");
          applyFilters();
          renderDetailCard(match);
          renderAtlasTable();
        }
      });
    });
  }

  function exportFilteredCSV() {
    const header = [
      "Variant", "HGVS_3Letter_NP_000268_1", "BIOPKU_cDNA", "Residue_Pos", "Exon", "GRCh38_Start", "GRCh38_End",
      "Domain", "Provenance", "Structural_Zone", "d_Ligand_A", "d_Fe_A", "d_Glu286_A",
      "d_Dimer_A", "d_Tetramer_A", "Packing_8A", "Grantham", "COS7_0uM", "COS7_20uM", "COS7_Delta20_pp",
      "BIOPKU_APV", "BIOPKU_Phenotype", "Kuvan_BH4_Status", "Kuvan_BH4_Cases", "Sepiapterin_Clinical_Status", "Sepiapterin_Clinical_Cases", "PubMed_Watch_PMIDs", "License"
    ];
    const lines = [header.join(",")];
    for (const d of filteredRows) {
      const vals = [
        d.var, d.hgvs3, d.biopkuCdna || "", d.pos, d.exon, d.gstart, d.gend,
        `"${d.dom}"`, `"${d.prov}"`, d.zone,
        d.dLig ?? "", d.dFe ?? "", d.dGlu ?? "", d.dDim ?? "", d.dTet ?? "",
        d.pack ?? "", d.gran ?? "", d.c0 ?? "", d.c20 ?? "", d.cd20 ?? "",
        d.apv ?? "", d.pheno || "",
        d.kuvan ? `"${d.kuvan.status}"` : "",
        d.kuvan ? `"${d.kuvan.cases_label}"` : "",
        d.sep ? `"${d.sep.status}"` : "",
        d.sep ? `"${d.sep.cases_label}"` : "",
        d.watch && d.watch.length ? `"${d.watch.map((w) => w.pmid).join(";")}"` : "",
        '"CC BY-NC-SA 4.0 Academic Non-Commercial Only"'
      ];
      lines.push(vals.join(","));
    }
    const blob = new Blob([lines.join("\n")], { type: "text/csv;charset=utf-8;" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `PAH_Atlas_Filtered_${filteredRows.length}_Variants_NC_Academic.csv`;
    a.click();
    URL.revokeObjectURL(a.href);
  }

  // Render Benchmarks Tab (COS-7 scatter + 4 tables)
  function renderBenchmarks() {
    // 1. SVG Scatter Plot (d_Ligand vs clamped Delta 20 uM, showing E390G note)
    const pts = cos7Rows.filter((r) => r.dLig !== null);
    const W = 780, H = 310, ml = 58, mr = 24, mt = 20, mb = 44;
    const pw = W - ml - mr, ph = H - mt - mb;
    const xMin = 0, xMax = 45;
    const yMin = -35, yMax = 50; // E390G (+185.3 pp) plotted at top edge with label
    const sx = (x) => ml + ((x - xMin) / (xMax - xMin)) * pw;
    const sy = (y) => mt + ph - ((Math.max(yMin, Math.min(yMax, y)) - yMin) / (yMax - yMin)) * ph;

    const x12 = sx(12.0);
    const y0 = sy(0);
    const y2 = sy(2.0);

    let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" style="max-width:860px;display:block;font-family:system-ui,sans-serif;">`;
    // Shaded proximal <= 12 A region
    svg += `<rect x="${ml}" y="${mt}" width="${x12 - ml}" height="${ph}" fill="#FBECE9" opacity="0.7"/>`;
    // Axes
    svg += `<line x1="${ml}" y1="${mt + ph}" x2="${W - mr}" y2="${mt + ph}" stroke="#1a1a1a" stroke-width="1.2"/>`;
    svg += `<line x1="${ml}" y1="${mt}" x2="${ml}" y2="${mt + ph}" stroke="#1a1a1a" stroke-width="1.2"/>`;
    // Zero & +2 pp horizontal guides
    svg += `<line x1="${ml}" y1="${y0}" x2="${W - mr}" y2="${y0}" stroke="#94a3b8" stroke-width="0.9"/>`;
    svg += `<line x1="${ml}" y1="${y2}" x2="${W - mr}" y2="${y2}" stroke="#15803D" stroke-dasharray="4,3" stroke-width="1"/>`;
    // 12 A cutoff line
    svg += `<line x1="${x12}" y1="${mt}" x2="${x12}" y2="${mt + ph}" stroke="#BC3C29" stroke-dasharray="5,4" stroke-width="1.4"/>`;
    svg += `<text x="${x12 + 5}" y="${mt + 14}" font-size="11" font-weight="700" fill="#BC3C29">12.0 A cutoff (0/18 vs. 16/38, adj. P = 0.0077)</text>`;

    // X ticks
    for (let x = 0; x <= 45; x += 5) {
      const px = sx(x);
      svg += `<line x1="${px}" y1="${mt + ph}" x2="${px}" y2="${mt + ph + 4}" stroke="#1a1a1a"/>`;
      svg += `<text x="${px}" y="${mt + ph + 17}" text-anchor="middle" font-size="10.5" fill="#525b66">${x}</text>`;
    }
    // Y ticks
    for (let y = -30; y <= 50; y += 10) {
      const py = sy(y);
      svg += `<line x1="${ml - 4}" y1="${py}" x2="${ml}" y2="${py}" stroke="#1a1a1a"/>`;
      svg += `<text x="${ml - 8}" y="${py + 3.5}" text-anchor="end" font-size="10.5" fill="#525b66">${y === 50 ? "50+" : y}</text>`;
    }
    svg += `<text x="${ml + pw / 2}" y="${H - 8}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#1a1a1a">Four-Chain Mean Distance to Bound BH4, d_Ligand (Angstroms)</text>`;
    svg += `<text x="15" y="${mt + ph / 2}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#1a1a1a" transform="rotate(-90 15 ${mt + ph / 2})">COS-7 20 uM Gain (pp)</text>`;

    // Data points
    for (const r of pts) {
      const cx = sx(r.dLig);
      const cy = sy(r.d20);
      const fill = r.resp ? "#15803D" : (r.dLig <= 12.0 ? "#BC3C29" : "#64748B");
      svg += `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="4.8" fill="${fill}" fill-opacity="0.86" stroke="#ffffff" stroke-width="0.9" style="cursor:pointer" data-dot="${esc(r.var)}"><title>${esc(r.hgvs3)} (${esc(r.var)}): d_Lig=${r.dLig} A, Delta20=${r.d20 > 0 ? "+" : ""}${r.d20} pp (${esc(r.zone)})</title></circle>`;
      if (["I65T", "E390G", "L48S", "R261Q", "L348V", "R408W", "R297H"].includes(r.var)) {
        const lbl = r.var === "E390G" ? "E390G (+185.3)" : r.var;
        svg += `<text x="${(cx + 6).toFixed(1)}" y="${(cy + 3).toFixed(1)}" font-size="9.5" font-weight="600" fill="#1a1a1a">${lbl}</text>`;
      }
    }
    svg += `</svg>`;
    $("cos7-scatter").innerHTML = svg;
    $("cos7-scatter").querySelectorAll("circle[data-dot]").forEach((c) => {
      c.addEventListener("click", () => {
        const match = atlasRows.find((x) => x.var === c.dataset.dot);
        if (match) {
          selectedVar = match;
          switchTab("panel-atlas");
          renderDetailCard(match);
          renderAtlasTable();
        }
      });
    });

    // 2. COS-7 57 table
    $("cos7-tbody").innerHTML = cos7Rows
      .map((r) => {
        const zm = ZONE_META[r.zone] || ZONE_META.Zone_IIC;
        return `<tr data-jump="${esc(r.var)}">
          <td><strong>${esc(r.hgvs3)}</strong> (<code>${esc(r.var)}</code>)</td>
          <td class="expert-only"><code>${esc(r.cdna)}</code></td>
          <td><span class="zone-pill ${zm.cls}">${esc(zm.short)}</span></td>
          <td class="num">${fmt(r.dLig, 2)}</td>
          <td class="num">${fmt(r.c0, 2)}</td>
          <td class="num">${fmt(r.c20, 2)}</td>
          <td class="num">${r.d20 >= 0 ? "+" : ""}${fmt(r.d20, 2)}</td>
          <td><span class="zone-pill ${r.resp ? "z-ok" : "z-iic"}">${r.resp ? "Responder" : "Non-responder"}</span></td>
          <td class="num">${fmt(r.apv, 1)}</td>
          <td class="num">${r.bh4Rate !== null ? fmt(r.bh4Rate, 1) + "%" : "-"}</td>
        </tr>`;
      })
      .join("");

    // 3. Clinical BH4 16 table
    $("bh4-tbody").innerHTML = bh4Rows
      .map((r) => {
        const zm = ZONE_META[r.zone] || ZONE_META.Zone_IIC;
        return `<tr data-jump="${esc(r.var)}">
          <td><strong>${esc(r.hgvs3)}</strong> (<code>${esc(r.var)}</code>)</td>
          <td class="expert-only"><code>${esc(r.cdna)}</code></td>
          <td><span class="zone-pill ${zm.cls}">${esc(zm.short)}</span></td>
          <td class="num">${fmt(r.dLig, 2)}</td>
          <td class="num">${fmt(r.apv, 1)}</td>
          <td class="num">${r.carriers.toLocaleString("en-US")}</td>
          <td class="num"><strong>${fmt(r.bh4Rate, 1)}%</strong></td>
          <td class="num">${r.d20 >= 0 ? "+" : ""}${fmt(r.d20, 2)}</td>
          <td><span class="zone-pill ${r.cos7Resp ? "z-ok" : "z-iic"}">${r.cos7Resp ? "Responder" : "Non-responder"}</span></td>
        </tr>`;
      })
      .join("");

    // 4. 15 clinical sepiapterin cases
    $("cases-tbody").innerHTML = caseRows
      .map((c) => `<tr>
        <td><strong>${esc(c.id)}</strong></td>
        <td>${esc(c.series)}</td>
        <td>${esc(c.a1)}<br><small style="color:var(--fg-muted)">${esc(c.z1)}</small></td>
        <td>${esc(c.a2)}<br><small style="color:var(--fg-muted)">${esc(c.z2)}</small></td>
        <td class="num">${esc(c.gpv)}</td>
        <td>${esc(c.endpoint)}</td>
        <td>${esc(c.baseline)}</td>
        <td><strong>${esc(c.onSep)}</strong></td>
        <td class="expert-only"><small>${esc(c.notes)}</small></td>
      </tr>`)
      .join("");

    // 5. 15 co-expressed genotypes
    $("coexpr-tbody").innerHTML = coexprRows
      .map((r) => `<tr>
        <td><strong>${esc(r.genotype)}</strong></td>
        <td>${esc(r.partnerZone)}</td>
        <td class="num">${fmt(r.obs0, 2)}</td>
        <td class="num">${fmt(r.obs20, 2)}</td>
        <td class="num">${r.obsD20 >= 0 ? "+" : ""}${fmt(r.obsD20, 2)}</td>
        <td class="num">${fmt(r.add20, 2)}</td>
        <td class="num">${r.excess >= 0 ? "+" : ""}${fmt(r.excess, 2)}</td>
        <td><span class="zone-pill ${r.resp ? "z-ok" : "z-iic"}">${r.resp ? "Responder" : "Non-responder"}</span></td>
      </tr>`)
      .join("");

    // Click row to jump to variant lookup
    document.querySelectorAll("tr[data-jump]").forEach((tr) => {
      tr.addEventListener("click", () => {
        const m = atlasRows.find((x) => x.var === tr.dataset.jump);
        if (m) {
          selectedVar = m;
          switchTab("panel-atlas");
          renderDetailCard(m);
          renderAtlasTable();
        }
      });
    });
  }

  // 3Dmol.js Interactive Full-Length Tetramer Viewer
  async function init3DViewer() {
    const el = $("mol-viewer");
    if (typeof window.$3Dmol === "undefined") {
      el.innerHTML = `<div style="padding:1.5rem;color:var(--crimson);">3Dmol.js could not be loaded (offline or blocked CDN). You can still download the verified PDB structures directly in the UCSC Hub &amp; Downloads tab.</div>`;
      return;
    }
    el.innerHTML = "";
    // Wait for browser layout after tab panel switches from display:none to display:block
    await new Promise((r) => requestAnimationFrame(() => requestAnimationFrame(r)));
    molViewer = window.$3Dmol.createViewer(el, { backgroundColor: "white" });
    molViewer.resize();
    viewerLoaded = true;
    window.addEventListener("resize", () => { if (molViewer) { molViewer.resize(); molViewer.render(); } });
    await loadPdb(currentPdbPath);
    if (focusedResidue) highlightResidue3D(focusedResidue);
  }

  async function loadPdb(path) {
    currentPdbPath = path;
    $("pdb-status").textContent = `Loading ${path}...`;
    const res = await fetch(path);
    currentPdbText = await res.text();
    molViewer.clear();
    molViewer.addModel(currentPdbText, "pdb");
    molViewer.resize();
    styleTetramer($("pdb-color").value);
    molViewer.zoomTo();
    molViewer.render();
    $("pdb-status").textContent =
      `Loaded ${path.includes("Sepiapterin") ? "WT Tetramer + (S)-Sepiapterin" : "WT Tetramer + (6R)-BH4"} (PDB 6HYC BIOMOLECULE 1, Thr22-Lys450, 4 chains). Drag to rotate, scroll to zoom.`;
  }

  function styleTetramer(scheme) {
    if (!molViewer) return;
    molViewer.removeAllLabels();
    molViewer.setStyle({}, { cartoon: { color: "#cbd5e1", opacity: 0.9 } });

    if (scheme === "chains") {
      const cMap = { A: "#00468B", B: "#0D7A72", C: "#4F7CAC", D: "#B8680F" };
      for (const [ch, col] of Object.entries(cMap)) {
        molViewer.setStyle({ chain: ch }, { cartoon: { color: col } });
      }
    } else if (scheme === "domains") {
      molViewer.setStyle({ resi: "22-33" }, { cartoon: { color: "#64748B" } });
      molViewer.setStyle({ resi: "34-110" }, { cartoon: { color: "#00468B" } });
      molViewer.setStyle({ resi: "111-410" }, { cartoon: { color: "#94A3B8" } });
      molViewer.setStyle({ resi: "411-450" }, { cartoon: { color: "#0D7A72" } });
    } else {
      // By 3-Zone proximity (color per residue using atlas residue map)
      const byZone = { Zone_IA: [], Zone_IB: [], Zone_IIA: [], Zone_IIB: [], Zone_IIC: [], Zone_III: [] };
      const seen = new Set();
      for (const d of atlasRows) {
        if (d.pos < 22 || d.pos > 450 || seen.has(d.pos)) continue;
        seen.add(d.pos);
        if (byZone[d.zone]) byZone[d.zone].push(d.pos);
      }
      for (const [z, list] of Object.entries(byZone)) {
        if (list.length) {
          molViewer.setStyle({ resi: list }, { cartoon: { color: ZONE_META[z].color } });
        }
      }
    }

    // Always render Fe(II) spheres and bound cofactor sticks cleanly
    molViewer.setStyle({ resn: ["FE2", "FE"] }, { sphere: { color: "#C026D3", radius: 1.05 } });
    molViewer.setStyle({ resn: ["H4B", "SEP", "BH4"] }, { stick: { colorscheme: "greenCarbon", radius: 0.25 } });
    molViewer.resize();
    molViewer.render();
  }

  function highlightResidue3D(resNum) {
    if (!molViewer || !resNum || resNum < 22 || resNum > 450) return;
    molViewer.resize();
    styleTetramer($("pdb-color").value);
    molViewer.addStyle({ chain: "D", resi: resNum }, { stick: { color: "#DC2626", radius: 0.34 }, sphere: { color: "#DC2626", radius: 0.5, opacity: 0.45 } });
    molViewer.addStyle({ resi: [285, 286, 290, 330, 254, 249], chain: "D" }, { stick: { colorscheme: "default", radius: 0.16 } });
    molViewer.addLabel(`Chain D Res ${resNum}`, { backgroundColor: "#1a1a1a", fontColor: "white", fontSize: 12 }, { chain: "D", resi: resNum, atom: "CA" });
    molViewer.zoomTo({ chain: "D", resi: resNum }, 400);
    molViewer.render();
    $("pdb-status").textContent = `Focused on Chain D residue ${resNum} (red sticks) alongside catalytic triad (His285, His290, Glu330), Glu286, Phe254, Leu249, Fe(II), and bound cofactor.`;
  }

  async function boot() {
    initTheme();

    // Restore display mode (default: patient = simple view for patients & clinicians)
    let savedMode = "patient";
    try { savedMode = localStorage.getItem("pah_atlas_mode") || "patient"; } catch (_) {}
    $("mode-patient").addEventListener("click", () => setMode("patient"));
    $("mode-expert").addEventListener("click", () => setMode("expert"));

    // Main tabs
    document.querySelectorAll(".tab-btn").forEach((b) => {
      b.addEventListener("click", () => switchTab(b.dataset.target));
    });
    $("jump-license").addEventListener("click", (e) => {
      e.preventDefault();
      switchTab("panel-ucsc");
      $("license-section").scrollIntoView({ behavior: "smooth" });
    });

    // Subtabs inside benchmarks
    document.querySelectorAll(".subtab-btn").forEach((b) => {
      b.addEventListener("click", () => {
        document.querySelectorAll(".subtab-btn").forEach((x) => x.classList.toggle("active", x === b));
        document.querySelectorAll(".subpanel").forEach((p) => p.classList.toggle("active", p.id === b.dataset.sub));
      });
    });

    // Load all verified JSON bundles in parallel
    const [atlasJson, c57, bh16, cs15, co15, featList, litJson] = await Promise.all([
      fetch("webapp/data/atlas_8588.json").then((r) => r.json()),
      fetch("webapp/data/cos7_57.json").then((r) => r.json()),
      fetch("webapp/data/clinical_bh4_16.json").then((r) => r.json()),
      fetch("webapp/data/clinical_cases_15.json").then((r) => r.json()),
      fetch("webapp/data/coexpr_15.json").then((r) => r.json()),
      fetch("webapp/data/featured_variants.json").then((r) => (r.ok ? r.json() : [])).catch(() => []),
      fetch("webapp/data/literature_evidence.json").then((r) => (r.ok ? r.json() : null)).catch(() => null),
    ]);

    litData = litJson;
    const litVars = (litData && litData.variants) ? litData.variants : {};
    atlasRows = atlasJson.rows.map((r) => {
      const d = unpackRow(r);
      const lv = litVars[d.var] || null;
      if (lv) {
        if (d.apv === null && lv.biopku_apv !== null) d.apv = lv.biopku_apv;
        if (!d.pheno && lv.biopku_pheno) d.pheno = lv.biopku_pheno;
        d.biopkuCdna = lv.biopku_cdna || null;
        d.kuvan = lv.kuvan_bh4 || null;
        d.sep = lv.sepiapterin || null;
        d.watch = lv.pubmed_watch || [];
      } else {
        d.biopkuCdna = null;
        d.kuvan = null;
        d.sep = null;
        d.watch = [];
      }
      return d;
    });
    cos7Rows = c57;
    bh4Rows = bh16;
    caseRows = cs15;
    coexprRows = co15;
    featuredSet = new Set(Array.isArray(featList) ? featList : []);

    // Bind atlas & literature search/filters
    ["atlas-search", "atlas-zone", "atlas-subset", "atlas-domain", "atlas-limit"].forEach((id) => {
      const el = $(id);
      if (el) el.addEventListener(id === "atlas-search" ? "input" : "change", applyFilters);
    });
    if ($("lit-search")) $("lit-search").addEventListener("input", renderLiteratureFeedRows);
    if ($("lit-drug-filter")) $("lit-drug-filter").addEventListener("change", renderLiteratureFeedRows);
    $("btn-export-csv").addEventListener("click", exportFilteredCSV);

    document.querySelectorAll("button[data-preset]").forEach((btn) => {
      btn.addEventListener("click", () => {
        $("atlas-search").value = btn.dataset.preset;
        $("atlas-zone").value = "ALL";
        $("atlas-subset").value = "ALL";
        if ($("atlas-domain")) $("atlas-domain").value = "ALL";
        applyFilters();
      });
    });

    $("atlas-tbody").addEventListener("click", (ev) => {
      const tr = ev.target.closest("tr[data-var]");
      if (!tr) return;
      const d = atlasRows.find((x) => x.var === tr.dataset.var);
      if (d) {
        selectedVar = d;
        renderDetailCard(d);
        renderAtlasTable();
        try {
          const u = new URL(window.location.href);
          u.searchParams.set("variant", d.var);
          window.history.replaceState({}, "", u.toString());
        } catch (_) {}
      }
    });

    // 3D viewer controls
    $("pdb-select").addEventListener("change", (e) => { if (viewerLoaded) loadPdb(e.target.value); });
    $("pdb-color").addEventListener("change", (e) => { if (viewerLoaded) styleTetramer(e.target.value); });
    $("btn-pdb-focus").addEventListener("click", () => {
      const n = parseInt($("pdb-res-input").value, 10);
      if (n >= 22 && n <= 450) highlightResidue3D(n);
    });
    $("btn-pdb-pocket").addEventListener("click", () => {
      if (!molViewer) return;
      styleTetramer($("pdb-color").value);
      molViewer.addStyle({ chain: "D", resi: [249, 254, 285, 286, 290, 330, 348] }, { stick: { colorscheme: "default", radius: 0.2 } });
      molViewer.zoomTo({ chain: "D", resn: ["H4B", "SEP", "FE2"] }, 600);
      molViewer.render();
    });
    $("btn-pdb-reset").addEventListener("click", () => {
      if (!molViewer) return;
      styleTetramer($("pdb-color").value);
      molViewer.zoomTo({}, 500);
      molViewer.render();
    });
    document.querySelectorAll("button[data-res]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const n = parseInt(btn.dataset.res, 10);
        $("pdb-res-input").value = n;
        if (viewerLoaded) highlightResidue3D(n);
      });
    });

    const params = new URLSearchParams(window.location.search);
    const pMode = (params.get("mode") || "").toLowerCase();
    if (pMode === "patient" || pMode === "expert") savedMode = pMode;

    setMode(savedMode);
    renderBenchmarks();
    renderLiteratureTab();

    // Deep-link handling: ?variant=L348V or ?variant=p.Leu348Val, ?tab=structure, ?res=348
    const pVar = (params.get("variant") || "").trim();
    const pTab = (params.get("tab") || "").toLowerCase();
    const pRes = parseInt(params.get("res") || "", 10);

    if (pVar) {
      const qLow = pVar.toLowerCase();
      const qNoP = qLow.replace(/^p\./, "");
      const exact = atlasRows.find((x) => x.var.toLowerCase() === qNoP || x.hgvs3.toLowerCase() === qLow);
      $("atlas-search").value = exact ? exact.hgvs3 : pVar;
      applyFilters();
      if (exact) {
        selectedVar = exact;
        renderDetailCard(exact);
        renderAtlasTable();
        if (exact.pos >= 22 && exact.pos <= 450) {
          focusedResidue = exact.pos;
          $("pdb-res-input").value = exact.pos;
        }
      }
    } else {
      applyFilters();
    }

    if (pRes >= 22 && pRes <= 450) {
      focusedResidue = pRes;
      $("pdb-res-input").value = pRes;
    }

    const tabMap = { atlas: "panel-atlas", literature: "panel-literature", benchmarks: "panel-benchmarks", structure: "panel-structure", ucsc: "panel-ucsc" };
    if (tabMap[pTab]) {
      switchTab(tabMap[pTab]);
    }
  }

  document.addEventListener("DOMContentLoaded", boot);
})();
