# STROBE Retrospective Cohort & Propensity Score Matching (PSM) Audit Checklist

> **5-Minute Video Guide**: [Propensity Score Matching in Clinical Research: 4 Reviewer #2 Traps (YouTube)](https://youtu.be/ZrKlKbHkoN0)  
> **Interactive STROBE / TRIPOD+AI Checklist (.doc Export)**: [https://med.kaixinstudy.cn/tools/checklists](https://med.kaixinstudy.cn/tools/checklists)

---

## The 4 Reviewer #2 Traps That Sink Retrospective PSM Manuscripts

1. **Using *p*-values Instead of `|SMD| < 0.10` in Post-Match Table 1**  
   *Why it gets rejected*: Post-matching sample size shrinks, artificially inflating *p*-values above `0.05` even when severe covariate imbalance persists. Always report **Standardized Mean Differences (`|SMD| < 0.10`)** and include a **Love Plot** (`clinres psm-smd --m1 ...`).
2. **Conditioning on Post-Baseline / Mediator Variables**  
   *Why it gets rejected*: Including post-treatment ICU length of stay, post-op lab values, or downstream complications inside the propensity score logistic model introduces collider/over-adjustment bias. Include **strictly pre-treatment baseline confounders**.
3. **Ignoring Caliper Width & Unmatched Sample Attrition**  
   *Standard rule*: Use `1:1` or `1:2` nearest-neighbor matching without replacement on the **logit of the propensity score** with a caliper of `0.2 × SD(logit(PS))`. Explicitly report how many treated patients went unmatched and complement PSM with **IPTW (Inverse Probability of Treatment Weighting)** as a sensitivity analysis.
4. **Complete-Case Deletion on Missing EHR Labs (>5%–10% Missingness)**  
   *Standard rule*: Document missing-data percentages per variable in Table 1, apply Multiple Imputation by Chained Equations (`MICE`, `m >= 20`) prior to propensity estimation, and pool Rubin's rules estimates.

---

### Need Help Cleaning Raw Hospital Excel/EHR Exports or Running IPTW / Competing-Risk Survival Models?
- **Retrospective EHR Cohort Cleaning & Biostatistics Support**: [https://med.kaixinstudy.cn/rescue/retrospective-ehr-cohort-cleaning](https://med.kaixinstudy.cn/rescue/retrospective-ehr-cohort-cleaning)
- **Clinical Prediction Model & Nomogram (`TRIPOD+AI`) Support**: [https://med.kaixinstudy.cn/rescue/clinical-prediction-model-nomogram](https://med.kaixinstudy.cn/rescue/clinical-prediction-model-nomogram)
- **Direct Methodological Triage on Telegram**: [@MedPaperLab_Bot](https://t.me/MedPaperLab_Bot?start=gh_psm)
