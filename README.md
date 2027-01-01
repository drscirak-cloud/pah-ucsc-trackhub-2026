# PAH 3D Cofactor Proximity Atlas & UCSC Track Hub (GRCh38/hg38)

**Preprint (Research Square):** https://doi.org/10.21203/rs.3.rs-12240552/v1 ([Europe PMC PPR1404373](https://europepmc.org/article/PPR/PPR1404373))  
**Live Interactive Web Portal:** https://drscirak-cloud.github.io/pah-ucsc-trackhub-2026/  
**UCSC Genome Browser Track Hub:** `https://drscirak-cloud.github.io/pah-ucsc-trackhub-2026/hub.txt`  
**Reference Transcript:** Human *PAH* MANE Select `NM_000277.3` / `ENST00000553106.6` / `NP_000268.1` / `UniProt P00439` (`chr12:102,836,889-102,958,410`, minus strand, 13 exons, 452 residues)

## Overview

This open academic portal accompanies the study:

> **Cirak S.** *Cofactor-Pocket Geometry in the Phenylalanine Hydroxylase Holo-Tetramer Governs Sepiapterin Engagement and Variant Responsiveness in Phenylketonuria* (2026). Division of Neuropediatrics, Metabolic Medicine, and Social Pediatric Center (SPZ), Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center, Ulm, Germany; German Center for Child and Adolescent Health (DZKJ), partner site Ulm.

### Dual-Audience Design
- **Patients & Clinicians View (Plain Language):** Simplified variant search across all 8,569 possible *PAH* missense variants (`8,588` entries including 19 Met1 start-loss substitutions), plain-English explanation of 3D location relative to the BH4 cofactor pocket, summary of published cellular and clinical data, and clear clinical guidance explaining why negative single-point cellular assays do not exclude clinical benefit.
- **Biochemists & Geneticists View (Full Technical Mode):** Full 24-column structural and biophysical parameters (`d_Ligand`, `d_Fe`, `d_Glu286`, `d_Dimer`, `d_Tetramer`, 8 Å packing density, Grantham distance, volume/charge/hydropathy shifts, coordinate provenance), COS-7 single-variant (`n = 57` Mendeley / `n = 58` FDA) and 15 co-expressed genotype benchmarks, 16 clinical BH4 alleles (`2,881` carriers; Himmelreich & Blau, *JIMD* 2026), 15 sepiapterin-treated patients (Lubout et al. 2026; Pinto et al. 2026), interactive 3D full-length tetramer viewer (`PDB 6HYC BIOMOLECULE 1`, Thr22-Lys450), filtered CSV export, and GRCh38 UCSC Track Hub.

## UCSC Genome Browser Tracks (`GRCh38/hg38`)
1. `PAH_Domains_and_3Zone_Architecture_GRCh38.bb` (bigBed 9, itemRgb): Domains, active-site landmarks, and residue-level 3-Zone structural classification.
2. `PAH_COS7_Sepiapterin_Benchmark_GRCh38.bb` (bigBed 9, itemRgb): 57 unique COS-7 single-variant sepiapterin assays.
3. `PAH_Clinical_BH4_and_Sepiapterin_Alleles_GRCh38.bb` (bigBed 9, itemRgb): 16 clinical BH4-response alleles (2,881 carriers) and missense alleles from 15 clinical sepiapterin cases.
4. `PAH_Cofactor_Proximity_Score_GRCh38.bw` (bigWig): Continuous 3D proximity to 17-atom bound BH4 (`1 / (1 + d_Ligand / 12 A)`).
5. `PAH_Cofactor_Distance_A_GRCh38.bw` (bigWig): Four-chain mean shortest heavy-atom distance `d_Ligand` (Å).
6. `PAH_Packing_Density_8A_GRCh38.bw` (bigWig): Intra-subunit 8 Å heavy-atom packing density.

## License & Commercial Restriction (CC BY-NC-SA 4.0)

**Academic and Non-Commercial Research Use Only.** Free for academic research, university clinics, non-commercial teaching, and patient information under [CC BY-NC-SA 4.0](LICENSE) with proper citation. **Commercial use is strictly prohibited without prior written authorization**, including embedding this atlas, structural classifications, UCSC tracks, or software in commercial apps, diagnostic pipelines, proprietary databases, or commercial AI training. Contact `sebahattin.cirak@uni-ulm.de` for licensing inquiries.

**Not a Medical Device:** This portal is an academic research and educational resource and does not replace medical evaluation, genetic counseling, or specialist metabolic care.
