# GATA2 Variant Ranking & Enhancer Architecture: GRCh38 UCSC Track Hub & Interactive Web Atlas

Companion UCSC Genome Browser Track Hub (`hg38`/`GRCh38`) and static interactive web application for:

> **Resolving phenotypic variation in GATA2 dysfunction through progenitor remodeling, structural mapping, and cis-regulatory architecture**  
> Sebahattin Cirak ([ORCID 0009-0001-1011-2618](https://orcid.org/0009-0001-1011-2618))  
> Division of Pediatric Neurology, Metabolics and Social Pediatrics, Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center & German Center for Child and Adolescent Health (DZKJ), partner site Ulm

## Live Resources

- **Preprint (Research Square, posted December 8, 2026):** [DOI 10.21203/rs.3.rs-12007760/v1](https://doi.org/10.21203/rs.3.rs-12007760/v1) ([researchsquare.com/article/rs-12007760/v1](https://www.researchsquare.com/article/rs-12007760/v1))
- **Interactive Web Atlas & 3D Structure Viewer:** [https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/](https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/)
- **Clinician & Geneticist Guide + Glossary (Plain Language):** [https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/clinical-guide.html](https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/clinical-guide.html)
- **Scientific Theory, Biophysics & Methods Guide:** [https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/science-guide.html](https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/science-guide.html)
- **Disclaimer:** Research Resource Only (not a certified medical device; supports academic research, variant prioritization, and ACMG/AMP PS3 functional assay planning).
- **UCSC Track Hub URL (`hg38`):** `https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/hub.txt`
- **Direct UCSC Genome Browser Views:**
  - *GATA2* coding exons & Intron 4 (`+9.5 kb`) enhancer: [Open in UCSC (`chr3:128,480,500-128,488,000`)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&hubUrl=https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/hub.txt&position=chr3:128480500-128488000)
  - Distal `-110 kb` G2DHE myeloid enhancer: [Open in UCSC (`chr3:128,603,400-128,604,500`)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&hubUrl=https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/hub.txt&position=chr3:128603400-128604500)
  - 3' Neuronal HCFP1 silencer cluster (`cRE1–cRE3` & 7 clinical `cRE2` SNVs): [Open in UCSC (`chr3:128,456,500-128,469,500`)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&hubUrl=https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/hub.txt&position=chr3:128456500-128469500)
  - *PROX1* `-11 kb` lymphatic valve enhancer: [Open in UCSC (`chr1:213,977,000-213,978,500`)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&hubUrl=https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/hub.txt&position=chr1:213977000-213978500)
- **Complete Reproducibility Archive (Scripts, Structures, Tables, Figures):** [Zenodo DOI 10.5281/zenodo.24715172](https://doi.org/10.5281/zenodo.24715172)

## Repository Contents

| Path | Description |
| :--- | :--- |
| `hub.txt`, `genomes.txt`, `description.html` | UCSC Genome Browser Track Hub manifest (`hg38`) |
| `GRCh38/trackDb.txt`, `GRCh38/GATA2_TrackHub_Doc.html` | Track configuration and documentation |
| `GRCh38/GATA2_Domains_and_Enhancers_GRCh38.bb` | Exon-clipped GATA2 domains (`NM_032638.5`), Cys4 Zn ligands (incl. verified Cys316), `-110 kb`, `+9.5 kb`, Promoter, 3' `cRE1–cRE3` HCFP1 elements, and *PROX1* `-11 kb` (`bigBed 9`) |
| `GRCh38/GATA2_HCFP1_cRE2_Silencer_SNVs_GRCh38.bb` | Seven clinical 3' `cRE2` NR2F1 silencer variants causing HCFP1 (Cluster A full vs. Cluster B reduced penetrance; Tenney et al., 2023, `bigBed 9`) |
| `GRCh38/GATA2_Clinical_and_gnomAD_Variants_GRCh38.bb` | Sequence-verified 68-variant clinical and gnomAD registry (`bigBed 9`) |
| `GRCh38/GATA2_WithinDomain_Benchmark_GRCh38.bb` | Disjoint Kotmayer 2025 within-domain validation (15 red P/LP & 4 amber VUS vs. 40 rare gnomAD controls [39 modeled excl. N402S]; NIH Hsu 2026 18 vs. 38 in Table S9B, `bigBed 9`) |
| `GRCh38/GATA2_AlphaGenome_1452_AVI_Phred.bw` | Nucleotide-level maximum AlphaGenome AVI Phred across 1,452 SNVs (`bigWig`) |
| `GRCh38/GATA2_AlphaMissense_Mean_Score.bw` | Residue-level mean AlphaMissense score across 480 codons (`bigWig`) |
| `GRCh38/GATA2_3D_Structural_Proximity.bw` | Residue-level 3D proximity to DNA or Cys4 zinc pocket (`bigWig`) |
| `index.html`, `clinical-guide.html`, `science-guide.html`, `webapp/` | Static client-side web atlas (9,120 missense lookup, Clinician/Biophysics views, interactive glossary tooltips, PS3 assay router, 1,452 AlphaGenome SNVs, explicit-Zn 3Dmol.js viewer, standalone clinical & scientific guides) |
| `scripts/build_trackhub_and_webapp_data.py` | Deterministic builder regenerating all binary tracks and JSON bundles from primary supplementary tables |

## Rebuilding Binary Tracks and Web Data

All seven `GRCh38` binary tracks (`.bb`, `.bw`) and all static `webapp/data/*.json` bundles are committed in ready-to-use form. Rebuilding them from scratch via `scripts/build_trackhub_and_webapp_data.py` requires the tables, results, and structures from the companion Zenodo v3.0.0 archive (`Zenodo_v3.0.0_AJH_Reproducibility_Archive.zip`, concept DOI `10.5281/zenodo.24715172`) plus the four pre-extracted reference snapshot files:

- `Table_S1_Variant_Registry_N68.json`
- `Table_S2A_GATA2_9120_Computational_Substitution_Atlas.csv`
- `Table_S2D_AlphaGenome_1452_Window_Scan_Full.csv`
- `Table_S4B_Kotmayer2025_Matched_Within_Domain_Validation.json`

## Reference Standards & License

- **Reference sequence:** MANE Select `NM_032638.5` / `ENST00000341105.7`, UniProt `P23769`, GRCh38 (`chr3:128,479,427-128,493,185`, minus strand).
- **License:** Creative Commons Attribution 4.0 International (CC BY 4.0).
