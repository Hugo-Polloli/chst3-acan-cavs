# CHST3-Mediated Chondroitin 6-O-Sulfation and Aggrecan Matrix Retention in Calcific Aortic Valve Stenosis

![Figure 1](figures/figure1_chst3_acan_cavs.png)

## Summary

Calcific aortic valve stenosis (CAVS) has no approved disease-modifying pharmacotherapy. Integrative analysis of non-lipid human genetics, proteome-wide cis/trans-pQTLs (Olink and SomaScan), and human aortic valve single-cell and bulk transcriptomics nominates **CHST3** (chondroitin 6-O-sulfotransferase 1 / C6ST-1) as a candidate upstream regulator of **aggrecan (ACAN)** matrix retention versus shedding in CAVS.

Although Yin et al. (*Arterioscler Thromb Vasc Biol*, 2026; PMID:42460473) recently established hyalectan remodeling (versican-to-aggrecan shift and ADAMTS5 cleavage) in human CAVS, full-text inspection confirms zero mentions of *CHST3* in that study or in the 2024-2026 CAVS GWAS landmarks (Small et al. 2026, Kany et al. 2026, Trenkwalder et al. 2025, Theriault et al. 2024; 0 PubMed title/abstract hits for `CHST3` and CAVS).

## 1. Genetic Signal, Proteome Hub, and Opposite-Sign Shedding Hypothesis

Cohort statistics are reported separately for the multi-ancestry meta-analysis (`GCST90837544`, 86,864 AS cases / 2,850,602 total, which includes FinnGen) and **FinnGen R12 `I9_CAVS_OPERATED`** (12,418 operated CAVS cases / 487,930 controls) without pooling overlapping participants.

At `10q22.1` (*CHST3*), the primary risk allele lowers *CHST3* expression while raising plasma ACAN and CAVS risk, alongside an underpowered directionally concordant secondary `ACAN` trans-pQTL (`rs61852248`, `p=0.111`) and an opposite-sign lead *cis-ACAN* variant at `15q26.1`:

| Locus / Instrument (ALT, FG12 AF) | Tissue `CHST3` cis-eQTL (ALT) | Plasma `ACAN` pQTL (UKB-PPP Olink) | CAVS Association (Separate Cohorts) | Descriptive Ratio (`CAVS / ACAN`) |
|---|---|---|---|---:|
| **`CHST3` Signal 1** `rs5786059` (`10_72017943_TA_T`, 0.549) / `10_72024267_C_G` | Lower `CHST3`: `-0.728` GTEx fibroblasts (`H4=0.844`), `-0.382` GENCORD, `-0.274` GTEx testis (`H4=0.983`) | Higher `ACAN`: `+0.1232` (`p=1e-158`, `H4=0.947-0.982`); `NCAN` `+0.0575` (`1e-27`) | Higher CAVS: `GCST90837544` `p=1e-18` (`+0.0677`); FG12 `+0.0573` (`p=1.69e-5`) | `+0.465` |
| **`CHST3` Secondary `ACAN` pQTL** `rs61852248` (`10_72051760_G_A`, 0.060) | Higher `CHST3`: `+0.343` to `+0.359` GTEx skin (`p=1e-8`) | Lower `ACAN`: `-0.0678` (`p=1e-92`) | Lower CAVS: FG12 `-0.0453` (`p=0.111`, underpowered sign match, `H4=0.0`) | `+0.667` |
| **`cis-ACAN` (`15q26.1`)** 4 UKB-PPP IVs (lead `rs56018342`, 0.115) | `cis-ACAN` production locus (`GCST90837544` `p=1e-17`) | Lower `ACAN`: `-0.0300` (`p=1e-20`) | Higher CAVS: FG12 `+0.0616` (`p=2.44e-3`); 4-SNP IVW `beta=-0.938` (`P=0.053`, heterogeneous `Q p=0.020, I^2=70%`) | `-2.053` (lead) / `-0.938` (heterogeneous IVW) |

This opposite-sign structure at the lead variants suggests a testable hypothesis: genetically reduced total aggrecan production (`cis-ACAN` lead) lowers circulating ACAN and increases CAVS risk, whereas genetically reduced `CHST3` 6-O-sulfation **raises** circulating ACAN while also increasing CAVS risk, consistent with undersulfated aggrecan failing to retain in matrix and shedding into plasma (note Caveat 3 below regarding cartilage/disc origin of circulating ACAN). Companion non-lipid CAVS loci converge on the same hyalectan pathway: `VCAN` (`5_83446606_G_A`, AF 1.34%, `GCST90837544` `1e-11`, FG12 `p=1.96e-3, b=+0.170`), `HAS1` (`19_51724760_A_G`, `1e-11`, C13R), and `ADAMTS5` (`21_26939253_T_C`, `1e-10`, FG12 `p=2.07e-3`, R614H, cis-pQTL `H4=0.994`).

## 2. CSPG Proteome Specificity, Lumbar Disc Twin, and Human Valve Expression

- **CSPG proteome specificity:** Across UKB-PPP Olink and Sun 2018 SomaScan plasma proteins in Open Targets 26.09, the `CHST3` LD block (`chr10:72.01-72.08 Mb`) hits **only 2 trans proteins** (both chondroitin sulfate proteoglycans: `ACAN` `1e-158`/`1e-92` and `NCAN` `1e-27`, `PIP=0.995`) plus **1 cis-regional CSPG** (`SPOCK2`, SomaScan `1e-22`, located ~66 kb from the `CHST3` variant; see Caveat 4).
- **Zero cardiometabolic pleiotropy and a single biological twin:** At `10_72024267_C_G`, colocalisation is absent (`H4 < 0.5`) for CAD, lipids, blood pressure, mitral valve disease, height, osteoarthritis, and BMD. The sole colocalising twin disease is **lumbar intervertebral disc degeneration (`ICD10 M51`, `H4=0.985, p=1e-39`; `PheCode 722.1`, `H4=0.983`, `b=+0.0673` vs. CAVS `+0.0677`)**, where Song et al. (*J Clin Invest*, 2013; PMID:24051375) showed that lower `CHST3` impairs disc aggrecan retention. Moreover, autosomal recessive human *CHST3* loss-of-function (Omani-type spondyloepiphyseal dysplasia, MIM #143095) causes congenital **aortic, mitral, and tricuspid valve dysplasia/regurgitation** (Tuysuz et al., *Clin Genet*, 2009; PMID:19320654).
- **Human valve single-cell and bulk expression (all 5 comparisons):** Across 100,185 QC single cells (`GSE306288`, `GSE220774`) and bulk RNA-seq (`GSE153555`, `GSE148219`), `CHST3` is upregulated in `GSE306288 osteoVIC` (`36.2 vs. 20.7 CPM`, `log2FC=+0.860, padj=0.0015`) and bulk `AS vs NC` (`+0.604, padj=0.0014`), but is non-significant in `AS vs AI` (`+0.47, padj=0.10`), `GSE220774 calcVIC` (`+0.055`), and `GSE148219` (`-0.19`, ns). `HAS1` peaks in `osteoVIC` (`+2.537, padj=0.0001`) but flips sign in `GSE148219` (`-0.95, padj=0.006`). `ACAN` rises specifically in calcific vs. regurgitant bulk valves (`AS vs AI +1.750, padj<1e-4`). Single-cell residualized co-expression correlations are small (`r=0.036-0.050` for `CHST3-HAS1`; `r=0.017, p=0.16` for `CHST3-ACAN` in `GSE306288`).

## 3. Honest Caveats

1. **Single primary CAVS signal at `10q22.1`:** Secondary `ACAN` trans-pQTL `rs61852248` (AF 0.060) is underpowered in FinnGen R12 alone (`p=0.111`, `H4=0.0`) and is a directionally concordant sign check rather than an independent CAVS GWAS replication.
2. **Heterogeneous `cis-ACAN` MR:** The 4 `cis-ACAN` instruments disagree in direction (`-2.05`, `-1.33`, `+4.44`, `+1.17`; Cochran `Q p=0.020`, `I^2=70%`), so the 4-SNP IVW (`-0.938, P=0.053`) should not be read as a clean causal estimate; the opposite-sign observation rests primarily on the lead `cis-ACAN` variant (`rs56018342`, `p=2.44e-3`).
3. **Tissue origin of plasma `ACAN`:** Because the same `CHST3` haplotype strongly drives lumbar disc degeneration (`H4=0.985`), circulating plasma `ACAN` largely reflects cartilage and intervertebral disc turnover rather than valve tissue. The `CAVS / ACAN` ratio (`+0.465`) is therefore descriptive rather than a formal valve-mediated MR estimate.
4. **Regional gene attribution (`SPOCK2`):** `SPOCK2` sits ~66 kb from the `CHST3` variant (`cis_regional` SomaScan pQTL `1e-22`) and remains an unexcluded regional candidate alongside `CHST3`, though recessive human `CHST3` LoF valve dysplasia (`PMID:19320654`) strongly favors `CHST3`.
5. Direct perturbation is needed to test whether `CHST3` hypomorphism accelerates valve calcification via `ADAMTS5`-mediated aggrecan loss or altered C6S/C4S hydration/Ca2+ physics.

## 4. Proposed 1-2 Week Wet-Lab Test

Silencing `CHST3` (siRNA vs. non-targeting control) in primary human aortic valvular interstitial cells (VICs) cultured in osteogenic medium, with and without a selective **ADAMTS5 inhibitor** (e.g., `GLPG1972` / `M6495` nanobody), directly tests the candidate mechanism. Primary readouts: (1) supernatant shed aggrecan (`ACAN` ELISA / neo-epitope ARGS blot) vs. pericellular matrix-retained aggrecan (Day 3), (2) C6S/C4S disaccharide ratio by HPLC/LC-MS, and (3) Alizarin Red S / Arsenazo III calcification (Day 7-14). Rescue of `CHST3`-KD aggrecan shedding and calcification by `ADAMTS5` blockade would nominate `CHST3` genotype as a patient-stratification biomarker for clinical-stage `ADAMTS5` inhibitors.

## 5. Reproducibility

```bash
uv run python scripts/reproduce_all.py
uv run python scripts/make_figure1.py
```

All derived CSV tables in `data/` are extracted directly from Open Targets Genetics (26.09), FinnGen R12 `I9_CAVS_OPERATED`, UKB-PPP Olink, Sun 2018 SomaScan, and public human aortic valve transcriptomics (`GSE306288`, `GSE220774`, `GSE153555`).
