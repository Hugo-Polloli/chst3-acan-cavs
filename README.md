# CHST3-Mediated Chondroitin 6-O-Sulfation and Aggrecan Matrix Retention in Calcific Aortic Valve Stenosis

![Figure 1](figures/figure1_chst3_acan_cavs.png)

## Summary

Calcific aortic valve stenosis (CAVS) has no approved disease-modifying pharmacotherapy. Integrative analysis of non-lipid human genetics, proteome-wide cis/trans-pQTLs (Olink and SomaScan), and human aortic valve single-cell and bulk transcriptomics nominates **CHST3** (chondroitin 6-O-sulfotransferase 1 / C6ST-1) as a candidate upstream regulator of **aggrecan (ACAN)** matrix retention versus shedding in CAVS.

Although Yin et al. (*Arterioscler Thromb Vasc Biol*, 2026; PMID:42460473) recently established hyalectan remodeling (versican-to-aggrecan shift and ADAMTS5 cleavage) in human CAVS, full-text inspection confirms zero mentions of *CHST3* in that study or in the 2024-2026 CAVS GWAS landmarks (Small et al. 2026, Kany et al. 2026, Trenkwalder et al. 2025, Theriault et al. 2024; 0 PubMed title/abstract hits for `CHST3` and CAVS).

## 1. Mirror-Image Genetic Proof of Sulfation-Dependent Shedding vs. Production

Cohort statistics are reported separately for the multi-ancestry meta-analysis (`GCST90837544`, 86,864 AS cases / 2,850,602 total, which includes FinnGen) and **FinnGen R12 `I9_CAVS_OPERATED`** (12,418 operated CAVS cases / 487,930 controls) without pooling overlapping participants.

At `10q22.1` (*CHST3*), two independent alleles show mirror-image concordance across *CHST3* mRNA, circulating ACAN, and CAVS risk, moving **opposite** to *cis-ACAN* production at `15q26.1`:

| Locus / Instrument (ALT, FG12 AF) | Tissue `CHST3` cis-eQTL (ALT) | Plasma `ACAN` pQTL (UKB-PPP Olink) | CAVS Association (Separate Cohorts) | Wald Ratio (`CAVS / ACAN`) |
|---|---|---|---|---:|
| **`CHST3` Signal 1** `rs5786059` (`10_72017943_TA_T`, 0.549) / `10_72024267_C_G` | Lower `CHST3`: `-0.728` GTEx fibroblasts (`H4=0.844`), `-0.382` GENCORD, `-0.274` GTEx testis (`H4=0.983`) | Higher `ACAN`: `+0.1232` (`p=1e-158`, `H4=0.947-0.982`); `NCAN` `+0.0575` (`1e-27`) | Higher CAVS: `GCST90837544` `p=1e-18` (`+0.0677`); FG12 `+0.0573` (`p=1.69e-5`) | `+0.465` |
| **`CHST3` Signal 2** `rs61852248` (`10_72051760_G_A`, 0.060) | Higher `CHST3`: `+0.343` to `+0.359` GTEx skin (`p=1e-8`) | Lower `ACAN`: `-0.0678` (`p=1e-92`) | Lower CAVS: FG12 `-0.0453` (`p=0.111`, concordant protective sign) | `+0.667` |
| **`cis-ACAN` (`15q26.1`)** 4 UKB-PPP IVs (lead `rs56018342`, 0.115) | `cis-ACAN` production locus (`GCST90837544` `p=1e-17`) | Lower `ACAN`: `-0.0300` (`p=1e-20`) | Higher CAVS: FG12 `+0.0616` (`p=2.44e-3`); 4-SNP IVW `beta=-0.938` (`SE=0.483, P=0.053`) | `-2.053` (lead) / `-0.938` (IVW) |

This opposite-sign structure resolves a key mechanistic paradox. Genetically reduced total aggrecan production (`cis-ACAN`) lowers circulating ACAN and increases CAVS risk, whereas genetically reduced `CHST3` 6-O-sulfation **raises** circulating ACAN while also increasing CAVS risk. The parsimonious explanation is that undersulfated aggrecan fails to retain in the hyaluronan-rich valve spongiosa and is prematurely shed/cleaved into plasma, depleting functional matrix aggrecan. Companion non-lipid CAVS loci converge on the same hyalectan pathway: `VCAN` (`5_83446606_G_A`, AF 1.34%, `GCST90837544` `1e-11`, FG12 `p=1.96e-3, b=+0.170`), `HAS1` (`19_51724760_A_G`, `1e-11`, C13R), and `ADAMTS5` (`21_26939253_T_C`, `1e-10`, FG12 `p=2.07e-3`, R614H, cis-pQTL `H4=0.994`).

## 2. CSPG Proteome Specificity, Lumbar Disc Twin, and Human Valve Single-Cell Anchor

- **100% CSPG proteome specificity:** Across 2,953 UKB-PPP Olink and 802 Sun 2018 SomaScan plasma proteins, the `CHST3` LD block (`chr10:72.01-72.08 Mb`) hits **only 3 proteins**, all chondroitin sulfate proteoglycans: `ACAN` (`1e-158`, `1e-92`), `NCAN` (`1e-27`, `PIP=0.995`), and `SPOCK2` (SomaScan `1e-22`).
- **Zero cardiometabolic pleiotropy and a single biological twin:** At `10_72024267_C_G`, colocalisation is absent (`H4 < 0.5`) for CAD, lipids, blood pressure, mitral valve disease, height, osteoarthritis, and BMD. The sole colocalising twin disease is **lumbar intervertebral disc degeneration (`ICD10 M51`, `H4=0.985, p=1e-39`; `PheCode 722.1`, `H4=0.983`, `b=+0.0673` vs. CAVS `+0.0677`)**, where Song et al. (*J Clin Invest*, 2013; PMID:24051375) showed that lower `CHST3` impairs disc aggrecan retention. Moreover, autosomal recessive human *CHST3* loss-of-function (Omani-type spondyloepiphyseal dysplasia, MIM #143095) causes congenital **aortic, mitral, and tricuspid valve dysplasia/regurgitation** (Tuysuz et al., *Clin Genet*, 2009; PMID:19320654).
- **Human valve single-cell and bulk expression:** Across 100,185 QC single cells (`GSE306288`, `GSE220774`) and `GSE153555` bulk RNA-seq (calcific AS vs. non-calcific aortic insufficiency control, `AS vs AI`), `CHST3` (`36.2 vs. 20.7 CPM`, `log2FC=+0.860, padj=0.0015`; `AS vs NC +0.604, padj=0.0014`) and `HAS1` (`51.1 vs. 9.9 CPM`, `+2.537, padj=0.0001`) selectively peak in `osteoVIC` and co-express cell-autonomously after donor and sequencing-depth residualization (`g306_allVIC p=6.1e-12`, `g220_allVIC p=1.1e-14`), while `ACAN` surges specifically in calcific vs. regurgitant valves (`AS vs AI +1.750, padj<1e-4`).

## 3. Honest Caveats

1. `CHST3` Signal 2 (`rs61852248`, AF 0.060) is underpowered in FinnGen R12 alone (`p=0.111`), though its direction and Wald ratio (`+0.667`) closely match Signal 1 (`+0.465`).
2. `cis-ACAN` 4-SNP IVW MR in FinnGen R12 is borderline (`P=0.053`, lead `p=2.44e-3`), and direct human aortic valve `CHST3` eQTL colocalisation has not yet been tested in explanted valve RNA-seq cohorts.
3. Whether `CHST3` hypomorphism accelerates calcification primarily via `ADAMTS5`-mediated aggrecan loss or via altered pericellular Ca2+/hydration physics requires direct perturbation.

## 4. Proposed 1-2 Week Wet-Lab Test

Silencing `CHST3` (siRNA vs. non-targeting control) in primary human aortic valvular interstitial cells (VICs) cultured in osteogenic medium, with and without a selective **ADAMTS5 inhibitor** (e.g., `GLPG1972` / `M6495` nanobody), directly tests the candidate mechanism. Primary readouts: (1) supernatant shed aggrecan (`ACAN` ELISA / neo-epitope ARGS blot) vs. pericellular matrix-retained aggrecan (Day 3), (2) C6S/C4S disaccharide ratio by HPLC/LC-MS, and (3) Alizarin Red S / Arsenazo III calcification (Day 7-14). Rescue of `CHST3`-KD aggrecan shedding and calcification by `ADAMTS5` blockade would nominate `CHST3` genotype as a patient-stratification biomarker for clinical-stage `ADAMTS5` inhibitors.

## 5. Reproducibility

```bash
uv run python scripts/reproduce_all.py
uv run python scripts/make_figure1.py
```

All derived CSV tables in `data/` are extracted directly from Open Targets Genetics (26.09), FinnGen R12 `I9_CAVS_OPERATED`, UKB-PPP Olink, Sun 2018 SomaScan, and public human aortic valve transcriptomics (`GSE306288`, `GSE220774`, `GSE153555`).
