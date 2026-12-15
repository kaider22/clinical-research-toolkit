"""CLI for reproducible clinical biostatistics verification (`clinres`)."""

from __future__ import annotations

import argparse
import json
from typing import Sequence

from .biostats import (
    StudyEffect,
    diagnostic_2x2,
    meta_analyze,
    sample_size_two_proportions,
    smd_continuous,
)

FOOTER_HINT = (
    "\n[Tip] Export publication-grade SVG Forest Plots, PRISMA 2020 diagrams, RoB 2 robvis charts,\n"
    "      and Word (.doc) Methods sections online (free, zero watermark): https://med.kaixinstudy.cn/tools"
)


def _cmd_diag(args: argparse.Namespace) -> int:
    res = diagnostic_2x2(args.tp, args.fp, args.fn, args.tn)
    if args.json:
        print(json.dumps(res.to_dict(), indent=2))
        return 0
    print(f"Sensitivity:  {res.sensitivity[0]*100:.2f}% (95% CI: {res.sensitivity[1]*100:.2f}% - {res.sensitivity[2]*100:.2f}%)")
    print(f"Specificity:  {res.specificity[0]*100:.2f}% (95% CI: {res.specificity[1]*100:.2f}% - {res.specificity[2]*100:.2f}%)")
    print(f"PPV:          {res.ppv[0]*100:.2f}% (95% CI: {res.ppv[1]*100:.2f}% - {res.ppv[2]*100:.2f}%)")
    print(f"NPV:          {res.npv[0]*100:.2f}% (95% CI: {res.npv[1]*100:.2f}% - {res.npv[2]*100:.2f}%)")
    print(f"LR+ / LR-:    {res.lr_positive:.2f} / {res.lr_negative:.3f} | Youden's J: {res.youden_j:.3f}")
    print(f"\nSTARD Manuscript Sentence:\n  {res.stard_sentence}")
    print(FOOTER_HINT)
    return 0


def _cmd_sample_size(args: argparse.Namespace) -> int:
    res = sample_size_two_proportions(
        args.p1, args.p2, alpha=args.alpha, power=args.power, dropout_rate=args.dropout
    )
    if args.json:
        print(json.dumps(res, indent=2))
        return 0
    print(f"Evaluatable per arm:      {res['n_per_group_evaluatable']}")
    print(f"Enrollment per arm:       {res['n_per_group_with_dropout']} (accounting for {res['dropout_rate']*100:.0f}% attrition)")
    print(f"Total target enrollment:  {res['total_enrollment_target']} patients (2-sided alpha={res['alpha']}, power={res['power']*100:.0f}%)")
    print(FOOTER_HINT)
    return 0


def _cmd_meta(args: argparse.Namespace) -> int:
    studies = []
    for item in args.study:
        parts = item.split(":")
        if len(parts) != 3:
            raise SystemExit(f"Invalid --study '{item}'. Expected STUDY_ID:EFFECT:SE (e.g. TrialA:-0.42:0.15).")
        studies.append(StudyEffect(study_id=parts[0], effect=float(parts[1]), se=float(parts[2])))
    res = meta_analyze(studies, model=args.model)
    if args.json:
        print(json.dumps(res.to_dict(), indent=2))
        return 0
    print(f"Model:          {res.model.upper()} (k = {res.k} studies)")
    print(f"Pooled Effect:  {res.pooled_effect:.4f} (95% CI: {res.ci_lower:.4f} to {res.ci_upper:.4f})")
    print(f"Test Overall:   Z = {res.z_value:.3f}, p = {res.p_value:.4g}")
    print(f"Heterogeneity:  Q = {res.cochran_q:.2f} (df = {res.df}), I^2 = {res.i2_percent:.1f}%, tau^2 = {res.tau2:.4f}")
    print(FOOTER_HINT)
    return 0


def _cmd_smd(args: argparse.Namespace) -> int:
    val = smd_continuous(args.m1, args.sd1, args.m2, args.sd2)
    balanced = abs(val) < 0.10
    status = "BALANCED (|SMD| < 0.10)" if balanced else "IMBALANCED (|SMD| >= 0.10 — Reviewer #2 warning!)"
    print(f"SMD = {val:+.4f} -> {status}")
    print(FOOTER_HINT)
    return 0




def _cmd_rwe(args: argparse.Namespace) -> int:
    try:
        from .rwe_modeling import run_advanced_biostatistics_suite
        from .synthetic_cohort import generate_synthetic_cohort
    except ImportError as exc:
        print(
            f"Missing optional RWE dependencies ({exc}).\n"
            'Install with: pip install -e ".[rwe]"',
            file=__import__("sys").stderr,
        )
        return 2

    cohort = generate_synthetic_cohort(n_ckd=args.n_ckd, n_lung=300, n_cross=80, seed=args.seed)
    res = run_advanced_biostatistics_suite(cohort)
    if args.json:
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return 0

    m = res["mice"]
    p = res["psm"]
    s = res["survival_cox"]
    e = res["external_validation_dca"]
    print("=== Real-World Evidence (RWE) Biostatistics Suite (v1.1.0) ===")
    print(f"1. MICE Imputation ({m['injected_missing_pct']}% missing): eGFR mean {m['egfr_true_mean']} -> {m['egfr_imputed_mean']} (drift {m['mean_drift_pct']}%)")
    print(f"2. 1:1 Caliper PSM ({p['matched_pairs']} pairs): max SMD {p['max_pre_smd']:.3f} -> {p['max_post_smd']:.3f} (<0.10: {p['strict_smd_lt_010']})")
    print(f"3. Multivariate Cox PH: HR = {s['cox_sglt2_hr']} (95% CI {s['cox_sglt2_ci95'][0]}-{s['cox_sglt2_ci95'][1]}, p = {s['cox_sglt2_p']}, C-index = {s['cox_c_index']})")
    print(f"4. Temporal External Val (70/30): AUC = {e['external_auc']}, Brier = {e['brier_score']}, DCA Net Benefit @0.25 = {e['dca_net_benefit_model']:+.3f}")
    print(
        "\n[RWE Cohort Support] Need custom EHR cohort cleaning, MICE+PSM+Cox modeling, or Major Revision rescue?\n"
        "  -> Interactive Tools: https://med.kaixinstudy.cn/tools\n"
        "  -> RWE & Telegram Triage: https://t.me/MedPaperLab_Bot?start=gh_rwe_stats"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="clinres",
        description="Clinical Research & Biostatistics CLI (Meta-Analysis, STARD 2x2, PSM SMD, Sample Size).",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_d = sub.add_parser("diag2x2", help="Compute STARD diagnostic 2x2 metrics with Wilson 95% CIs.")
    p_d.add_argument("--tp", type=int, required=True)
    p_d.add_argument("--fp", type=int, required=True)
    p_d.add_argument("--fn", type=int, required=True)
    p_d.add_argument("--tn", type=int, required=True)
    p_d.add_argument("--json", action="store_true")
    p_d.set_defaults(func=_cmd_diag)

    p_s = sub.add_parser("sample-size", help="Two-arm binary endpoint sample size with dropout adjustment.")
    p_s.add_argument("--p1", type=float, required=True, help="Expected event rate in group 1 (0..1).")
    p_s.add_argument("--p2", type=float, required=True, help="Expected event rate in group 2 (0..1).")
    p_s.add_argument("--alpha", type=float, default=0.05)
    p_s.add_argument("--power", type=float, default=0.80)
    p_s.add_argument("--dropout", type=float, default=0.10)
    p_s.add_argument("--json", action="store_true")
    p_s.set_defaults(func=_cmd_sample_size)

    p_m = sub.add_parser("meta", help="DerSimonian-Laird random-effects or fixed-effect meta-analysis.")
    p_m.add_argument("--study", action="append", required=True, help="Repeatable STUDY_ID:EFFECT:SE")
    p_m.add_argument("--model", choices=["random", "fixed"], default="random")
    p_m.add_argument("--json", action="store_true")
    p_m.set_defaults(func=_cmd_meta)

    p_p = sub.add_parser("psm-smd", help="Check Propensity Score Matching covariate balance (|SMD| < 0.10).")
    p_p.add_argument("--m1", type=float, required=True)
    p_p.add_argument("--sd1", type=float, required=True)
    p_p.add_argument("--m2", type=float, required=True)
    p_p.add_argument("--sd2", type=float, required=True)
    p_p.set_defaults(func=_cmd_smd)

    p_rwe = sub.add_parser("rwe-suite", help="Run end-to-end RWE pipeline (MICE + 1:1 PSM + KM/Cox PH + Temporal External Validation & DCA).")
    p_rwe.add_argument("--n-ckd", type=int, default=420, help="Synthetic CKD cohort size (default: 420).")
    p_rwe.add_argument("--seed", type=int, default=202612)
    p_rwe.add_argument("--json", action="store_true")
    p_rwe.set_defaults(func=_cmd_rwe)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
