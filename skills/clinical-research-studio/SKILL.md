---
name: clinical-research-studio
description: Zero-data-egress clinical biostatistics & SCI manuscript verification skill (Table 1, ROC AUC, Kaplan-Meier Log-rank, DerSimonian-Laird Forest Plot, PRISMA 2020) for WorkBuddy, Claude Code, Codex, and local clinical agents. Strips patient PII locally and locks deterministic statistical ground truth before drafting STROBE/TRIPOD/PRISMA prose.
---

# Clinical Research & SCI Biostatistics Local-AI Studio Skill

## Rules
1. **Zero Patient PII Egress**: Strip all direct identifiers (patient name, MRN/hospital ID, national ID, phone, ward/bed, address) locally before passing any summary table to an LLM. Never transmit individual patient rows to cloud models.
2. **Deterministic Math Lock**: Compute all p-values, Table 1 summary statistics (`Mean ± SD` / `Median [IQR]`), `|SMD|`, empirical ROC `AUC` (Hanley-McNeil 95% CI, Youden's J cutoff), Kaplan-Meier Log-rank `χ²`, and `I²` deterministically using the offline `clinical-research-studio.html` engine or `clinres` CLI. Never estimate p-values or confidence intervals via LLM token prediction.
3. **Offline & Mainland China Access**:
   - Single-file air-gapped HTML: `studio/clinical-research-studio.html` (double-click offline in any browser; optional `http://127.0.0.1:11434` Ollama / LM Studio loopback bridge).
   - Mainland China fast mirror (no VPN): `https://med.kaixinstudy.cn/studio/research`
