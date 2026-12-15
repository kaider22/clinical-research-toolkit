# PRISMA 2020 Systematic Review & Meta-Analysis Protocol Template

> **Generate Publication-Ready SVG PRISMA 2020 Flowcharts, `robvis` Traffic-Light Plots & Forest Plots Online (Free, Zero Watermark)**:  
> - PRISMA 2020 Flow Diagram: [https://med.kaixinstudy.cn/tools/prisma-2020](https://med.kaixinstudy.cn/tools/prisma-2020)  
> - RoB 2 / NOS / QUADAS-2 `robvis` Plots: [https://med.kaixinstudy.cn/tools/robvis](https://med.kaixinstudy.cn/tools/robvis)  
> - Random/Fixed-Effect SVG Forest Plot: [https://med.kaixinstudy.cn/tools/forest-plot](https://med.kaixinstudy.cn/tools/forest-plot)  
> - Video Walkthrough: [4 PRISMA 2020 Desk-Rejection Traps (YouTube)](https://youtu.be/8HtXVvwfacA)

---

## 1. PICOS Eligibility Matrix & PROSPERO Registration

| Dimension | Inclusion Criteria | Exclusion Criteria |
| :--- | :--- | :--- |
| **P**opulation | Adult/pediatric patients diagnosed with `[Condition]` via `[Gold Standard Criteria]` | Animal studies, in-vitro studies, case series `< 10` patients |
| **I**ntervention / Exposure | `[Intervention / Biomarker / Surgical Technique]` | Non-standard co-interventions without separable arm data |
| **C**omparator | `[Standard of Care / Placebo]` | Single-arm studies *(unless single-proportion meta-analysis)* |
| **O**utcomes | Primary: `[Endpoint + Timeframe]`; Secondary: `[Safety / Adverse Events]` | Conference abstracts lacking extractable `2x2` or `HR/95% CI` data |
| **S**tudy Design | RCTs / Prospective or Retrospective Cohorts | Narrative reviews, editorials, duplicate overlapping cohorts |

> **Trap #1**: Register on **PROSPERO** (or OSF for scoping reviews) *before* formal data extraction begins. Retroactive registration after completion triggers immediate desk rejection at Q1/Q2 clinical journals.

## 2. Reproducible Multi-Database Search String Skeleton (PRISMA Item 7)

Report the **exact full search syntax** (not just keywords!) for at least 3 databases (`PubMed`, `Embase`, `Cochrane CENTRAL`):

```text
# PubMed Search Syntax (Executed on YYYY-MM-DD)
(("Disease MeSH"[Mesh] OR "synonym 1"[tiab] OR "synonym 2"[tiab])
 AND
 ("Intervention MeSH"[Mesh] OR "drug/procedure synonym"[tiab])
 AND
 ("randomized controlled trial"[pt] OR "cohort studies"[Mesh] OR trial[tiab] OR cohort[tiab]))
```

## 3. Statistical Heterogeneity & Sensitivity Plan (PRISMA Items 13d–13f)
- Pool effect sizes using **DerSimonian-Laird** (or REML/HKSJ) random-effects models when clinical heterogeneity is anticipated.
- Quantify heterogeneity with Cochran's `Q` and `I²` (`<25%` low, `25%–50%` moderate, `>50%` substantial) alongside `τ²` and **95% Prediction Intervals**.
- Pre-specify subgroup analyses, leave-one-out sensitivity analysis, and Egger's funnel asymmetry check (only when `k >= 10` studies!).

---

### Facing Complex Meta-Analysis Extraction, Network Meta-Analysis, or Reviewer #2 Re-Analysis?
- **Systematic Review & Meta-Analysis Methodological Support**: [https://med.kaixinstudy.cn/rescue/systematic-review-meta-analysis-prisma](https://med.kaixinstudy.cn/rescue/systematic-review-meta-analysis-prisma)
- **Telegram Free Meta-Analysis Starter Kit**: [@MedPaperLab_Bot](https://t.me/MedPaperLab_Bot?start=gh_prisma)
