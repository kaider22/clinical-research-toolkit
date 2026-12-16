# Clinical Research & Biostatistics Toolkit (`clinres`)

[![CI](https://github.com/kaider22/clinical-research-toolkit/actions/workflows/ci.yml/badge.svg)](https://github.com/kaider22/clinical-research-toolkit/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-0ea5e9.svg)](LICENSE)
[![Free Web Suite](https://img.shields.io/badge/10--in--1%20Web%20Tools-Free%20%26%20No%20Watermark-10b981.svg)](https://med.kaixinstudy.cn/tools)
[![Interactive Calculators](https://img.shields.io/badge/GitHub%20Pages-Interactive%20Calculators-0f766e.svg)](https://kaider22.github.io/clinical-research-toolkit/)
[![YouTube](https://img.shields.io/badge/YouTube-%40TongXueMedResearch-ef4444.svg?logo=youtube&logoColor=white)](https://www.youtube.com/@TongXueMedResearch)
[![Follow on X](https://img.shields.io/badge/X-%40TongXueMed-111827.svg?logo=x&logoColor=white)](https://x.com/TongXueMed)
[![Telegram Blueprints](https://img.shields.io/badge/Telegram-Free%20PDF%20Blueprints-2563eb.svg?logo=telegram&logoColor=white)](https://t.me/MedPaperLab_Bot?start=gh_toolkit)

**Open-source EQUATOR manuscript templates, REDCap-compatible specialty disease data dictionaries, zero-dependency clinical biostatistics calculators, and AI agent skills for physicians, residents, IMGs, and clinical researchers.**

> **No Code Required? Launch the Browser-Based 10-in-1 Clinical Research Suite → [https://med.kaixinstudy.cn/tools](https://med.kaixinstudy.cn/tools)**  
> Generate publication-grade **PRISMA 2020 SVG flowcharts**, **RoB 2 / NOS / QUADAS-2 `robvis` traffic-light plots**, **DerSimonian-Laird Forest Plots**, **STARD `2×2` Wilson CI tables**, **ClinicalTrials.gov overlap checks**, and **formatted Word (`.doc`) *Methods* paragraphs** directly in your browser (8 languages, zero watermark).


> **NEW · Local-First AI Clinical Biostatistics Studio (Ollama `127.0.0.1` + WorkBuddy / Doubao Zero-PII Synergy + Single-File Offline HTML)**
> - **中国大陆免梯高速直连（医院内网/手机秒开）**: [https://med.kaixinstudy.cn/studio/research](https://med.kaixinstudy.cn/studio/research)
> - **GitHub Pages Live Studio**: [https://kaider22.github.io/clinical-research-toolkit/studio.html](https://kaider22.github.io/clinical-research-toolkit/studio.html)
> - **断网单文件离线版 (双击即用, ~218 KB)**: [`studio/clinical-research-studio.html`](studio/clinical-research-studio.html) · **WorkBuddy Skill**: [`skills/clinical-research-studio/SKILL.md`](skills/clinical-research-studio/SKILL.md)
> - Drag-and-drop CSV/Excel in browser memory (0 bytes uploaded) -> **NEJM/Lancet 3-line `Table 1` (1-click paste to Word)**, **300-DPI Vector `ROC` & `Kaplan-Meier` SVGs**, **Local `127.0.0.1` Ollama streaming**, or **1-click Zero-PII math-locked prompt bundle for WorkBuddy & Doubao (豆包)**.

---

## 1. Ready-to-Use Clinical Manuscript & Cohort Templates (Zero Code)

Click any template below to view, copy, or download directly in your browser:

| Stage | Template / Checklist | Built For | Companion Free Web Tool / Video |
| :--- | :--- | :--- | :--- |
| **Case Reports** | [**01 · CARE Case Report Blueprint**](templates/01_CARE_Case_Report_Blueprint.md) | Residents, medical students & IMGs targeting their first PubMed-indexed clinical paper | [YouTube Guide](https://www.youtube.com/watch?v=2BRu3QlaNRw) · [Case Report Support](https://med.kaixinstudy.cn/rescue/case-report-and-resident-research) |
| **Systematic Reviews** | [**02 · PRISMA 2020 & Meta-Analysis Protocol**](templates/02_PRISMA_2020_Systematic_Review_Protocol.md) | PICOS matrix, PROSPERO pre-registration & 3-database PubMed search syntax | [PRISMA SVG Builder](https://med.kaixinstudy.cn/tools/prisma-2020) · [Forest Plot](https://med.kaixinstudy.cn/tools/forest-plot) · [YouTube](https://youtu.be/8HtXVvwfacA) |
| **Observational Cohorts** | [**03 · STROBE Cohort & PSM Audit**](templates/03_STROBE_Cohort_and_PSM_Checklist.md) | Defending retrospective EHR cohorts & Propensity Score Matching (`\|SMD\| < 0.10`) | [Interactive Checklists](https://med.kaixinstudy.cn/tools/checklists) · [PSM Video](https://youtu.be/ZrKlKbHkoN0) |
| **Peer-Review Rebuttal** | [**04 · Major Revision & Reviewer #2 Matrix**](templates/04_Major_Revision_Reviewer2_Response_Matrix.md) | Structured 4-block point-by-point rebuttal phrasing for tight revision deadlines | [Revision Biostatistics Rescue](https://med.kaixinstudy.cn/rescue/major-revision-biostatistics) · [YouTube](https://youtu.be/YwOZeF6EfTM) |
| **Disease Registries** | [**05 · Specialty Cohort Data Dictionary (CSV)**](templates/05_Specialty_Disease_Cohort_Data_Dictionary.csv) | REDCap / OMOP-aligned variable schema for department longitudinal cohorts | [De-Identified AI Sandbox](https://med.kaixinstudy.cn/ai-sandbox) · [Hospital PI Solutions](https://med.kaixinstudy.cn/hospital-solution) |

---

## 2. Reproducible Python Biostatistics CLI & Package (`clinres`)

For researchers and AI coding agents (`Claude Code`, `Codex`, `OpenClaw`, `Antigravity`) requiring deterministic, zero-hallucination statistical verification without heavy R/SciPy dependencies:

```bash
git clone https://github.com/kaider22/clinical-research-toolkit.git
cd clinical-research-toolkit
pip install -e .
```

### Quick CLI Verification

```bash
# 1. STARD Diagnostic 2x2 Accuracy (Exact Wilson 95% CIs + ready-to-paste English Results sentence)
clinres diag2x2 --tp 84 --fp 12 --fn 6 --tn 148

# 2. DerSimonian-Laird Random-Effects Meta-Analysis (Pooled effect, 95% CI, Cochran's Q, I², τ², Z, p)
clinres meta   --study "chen_2024:-0.45:0.18"   --study "patel_2025:-0.32:0.14"   --study "muller_2026:-0.51:0.21"

# 3. Propensity Score Matching (PSM) Covariate Balance Audit (|SMD| < 0.10 rule)
clinres psm-smd --m1 64.2 --sd1 11.5 --m2 63.8 --sd2 11.9

# 4. Two-Arm Clinical Trial Sample Size with Attrition Adjustment
clinres sample-size --p1 0.35 --p2 0.20 --power 0.80 --dropout 0.10
```

### Real-World Evidence (RWE) Advanced Modeling Suite (`v1.1.0`)

Install optional RWE modeling dependencies (`numpy`, `pandas`, `scikit-learn`, `lifelines`) to run the complete observational cohort biostatistics pipeline—covering **20% missing-data MICE imputation**, **1:1 caliper Propensity Score Matching (`|SMD| < 0.10`)**, **Kaplan-Meier / Log-Rank & multivariable Cox Proportional Hazards (`HR` & 95% CI)**, and **70/30 temporal external validation with Brier calibration & Decision Curve Analysis (`DCA`) net benefit**:

```bash
pip install -e ".[rwe]"

# Run the reproducible 500-patient CKD SGLT2i RWE validation benchmark
clinres rwe-suite
```

> **Evaluating Hospital-Scale EHR Structuring & Specialty Disease Platforms?**  
> See our companion open-source B2B benchmark repository **[`clinical-ehr-bench`](https://github.com/kaider22/clinical-ehr-bench)** (10-Dimension Hospital Clinical Data & Specialty Registry Evaluation Standard, 67 adversarial cases, 6 synthetic stamped/tilted hospital scan fixtures, and 800-patient cohort generator) or request a private triage via [@MedPaperLab_Bot](https://t.me/MedPaperLab_Bot?start=gh_rwe_stats).

### Install as an AI Agent Skill (`SKILL.md`)

Copy [`skills/clinical-biostatistics-audit/SKILL.md`](skills/clinical-biostatistics-audit/SKILL.md) into your `~/.claude/skills/` or `~/.agents/skills/` directory to equip your coding agent with EQUATOR reporting compliance and deterministic clinical statistics checks.

---

## 3. 中文临床科研方法学权威指南与免费在线工具导航（Chinese Methodology Guides）

面向中国临床医生、科室主任（Lead PI）、规培住院医与医学生的中文实战专题指南与零登录浏览器科研工具直达入口（全部免费阅读，严格遵循 ICMJE / COPE 学术规范）：

| 主题方向 | 权威中文指南（含对照表 & FAQ） | 配套免费在线工具 |
| :--- | :--- | :--- |
| **临床回顾性研究** | [临床回顾性研究常见统计学偏倚与审稿人高频质疑自查表](https://med.kaixinstudy.cn/guides/retrospective-study-statistical-bias) | [EQUATOR / STROBE 核查表](https://med.kaixinstudy.cn/tools/checklists) |
| **SCI 大修返修** | [SCI 医学论文大修（Major Revision）逐条回复信规范写法与时间规划](https://med.kaixinstudy.cn/guides/sci-major-revision-rebuttal) | [DOI 引用 & CRediT 投稿信](https://med.kaixinstudy.cn/tools/citation) |
| **临床预测模型** | [临床预测模型投稿前 TRIPOD+AI 报告规范全项核查清单](https://med.kaixinstudy.cn/guides/tripod-ai-prediction-model-checklist) | [诊断 2×2 Wilson CI 计算器](https://med.kaixinstudy.cn/tools/diagnostic-2x2) |
| **医学影像组学** | [医学影像组学多中心研究：ICC 特征筛选与 ComBat 批次校正要点](https://med.kaixinstudy.cn/guides/radiomics-multicenter-icc-combat) | [结构化科研沙箱](https://med.kaixinstudy.cn/ai-sandbox) |
| **孟德尔随机化 & 公共库** | [2026 孟德尔随机化（MR）与公共数据库（NHANES/TCGA）STROBE-MR 避坑指南](https://med.kaixinstudy.cn/guides/mendelian-randomization-strobe-mr-2026) | [PubMed PICO + MeSH 检索式](https://med.kaixinstudy.cn/tools/pubmed-mesh) |
| **医院科室专病数据库** | [医院临床科室建设合规专病数据库的 5 个核心评估维度](https://med.kaixinstudy.cn/guides/hospital-specialty-disease-database-guide) | [医院专病库解决方案](https://med.kaixinstudy.cn/hospital-solution) |
| **Meta 分析实操** | [医学生与住院医 Meta 分析实操：PRISMA 2020 流程图与偏倚风险评估](https://med.kaixinstudy.cn/guides/meta-analysis-prisma-2020-rob-guide) | [PRISMA 2020](https://med.kaixinstudy.cn/tools/prisma-2020) · [robvis](https://med.kaixinstudy.cn/tools/robvis) · [森林图](https://med.kaixinstudy.cn/tools/forest-plot) |
| **单细胞联合临床队列** | [单细胞转录组与临床队列联合验证的常见审稿问题与回应思路](https://med.kaixinstudy.cn/guides/scrna-seq-clinical-cohort-validation) | [OpenAlex 期刊筛选器](https://med.kaixinstudy.cn/tools/journal-finder) |
| **样本量估算** | [临床试验样本量估算（PASS / R）常见误区与参数设定规范](https://med.kaixinstudy.cn/guides/clinical-trial-sample-size-pass-r-guide) | [样本量计算器](https://med.kaixinstudy.cn/tools/sample-size) · [ClinicalTrials 雷达](https://med.kaixinstudy.cn/tools/clinicaltrials) |
| **10 合 1 免费工具台** | [仝学科研（TongXue MedResearch）10 大免费临床科研在线工具使用指南](https://med.kaixinstudy.cn/guides/tongxue-free-clinical-research-tools) | [全部 10 大免费在线工具](https://med.kaixinstudy.cn/tools?lang=zh) · [中文指南目录](https://med.kaixinstudy.cn/guides) |

---

## 4. When Self-Serve Templates Aren't Enough (Clinical Research & Cohort Support)

Most clinical studies stall at three bottlenecks: **messy multi-year hospital EHR spreadsheets**, **urgent 14-day `Major Revision` biostatistical re-analyses**, or **department-scale specialty disease registry construction**.

| Need / Audience | Scope of Support | Direct Intake |
| :--- | :--- | :--- |
| **Free Self-Serve Suite** *(All Researchers)* | 10 browser-based interactive calculators/plotters + 3 downloadable PDF research blueprints | [Web Suite (`/tools`)](https://med.kaixinstudy.cn/tools) · [Telegram Bot](https://t.me/MedPaperLab_Bot?start=gh_matrix_free) |
| **Residents, Clinicians & IMGs** *(1-on-1 Mentorship)* | Study topic scoping (`PICO`), retrospective EHR cleaning, `PSM` / `IPTW` / survival modeling, `PRISMA 2020` meta-analysis, wet-lab & grant design, and `Major Revision` response strategy | [Major Revision Triage](https://med.kaixinstudy.cn/rescue/major-revision-biostatistics) · [EHR Cohort Cleaning](https://med.kaixinstudy.cn/rescue/retrospective-ehr-cohort-cleaning) · [Telegram Desk](https://t.me/MedPaperLab_Bot?start=gh_matrix_mentorship) |
| **Department Chairs & Lead PIs** *(Hospital B2B)* | Turnkey specialty disease database architecture, longitudinal multi-modal clinical data structuring, and institution-governed clinical research workflows | [Hospital & PI Solutions](https://med.kaixinstudy.cn/hospital-solution) · [AI De-Identified Sandbox](https://med.kaixinstudy.cn/ai-sandbox) |

> **Academic Integrity Commitment (ICMJE & COPE Aligned)**:  
> TongXue MedResearch provides clinical research methodology mentorship, biostatistical engineering, cohort data structuring, and manuscript structural/language editing. **We strictly do NOT ghostwrite papers, sell authorship, or fabricate/manipulate clinical data.**

---

## Citation & License

Released under the [MIT License](LICENSE). Click **"Cite this repository"** in the GitHub sidebar (via [`CITATION.cff`](CITATION.cff)) to cite this toolkit in your manuscript's *Statistical Analysis* section.
