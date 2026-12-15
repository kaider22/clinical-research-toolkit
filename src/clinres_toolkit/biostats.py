"""Deterministic, zero-dependency clinical biostatistics calculators.

Implements standard peer-reviewed formulas:
- DerSimonian-Laird (1986) random-effects & inverse-variance fixed-effect meta-analysis
- Wilson (1927) score 95% confidence intervals for STARD diagnostic 2x2 tables
- Austin (2009) Standardized Mean Difference (SMD) for Propensity Score Matching (PSM) balance
- Two-sided normal-approximation sample size estimation with attrition adjustment
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Sequence


def _norm_cdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def _two_sided_p(z: float) -> float:
    return max(0.0, min(1.0, 2.0 * (1.0 - _norm_cdf(abs(z)))))


def _z_quantile(prob: float) -> float:
    """Acklam's rational approximation for standard normal inverse CDF (error < 1.15e-9)."""
    if not (0.0 < prob < 1.0):
        raise ValueError("Probability must lie strictly between 0 and 1.")
    a = (-3.969683028665376e01, 2.209460984245205e02, -2.759285104469687e02,
         1.383577518672690e02, -3.066479806614716e01, 2.506628277459239e00)
    b = (-5.447609879822406e01, 1.615858368580409e02, -1.556989798598866e02,
         6.680131188771972e01, -1.328068155288572e01)
    c = (-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e00,
         -2.549732539343734e00, 4.374664141464968e00, 2.938163982698783e00)
    d = (7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e00,
         3.754408661907416e00)
    p_low = 0.02425
    p_high = 1.0 - p_low
    if prob < p_low:
        q = math.sqrt(-2.0 * math.log(prob))
        return (((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /                ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0)
    if prob <= p_high:
        q = prob - 0.5
        r = q * q
        return (((((a[0]*r + a[1])*r + a[2])*r + a[3])*r + a[4])*r + a[5]) * q /                (((((b[0]*r + b[1])*r + b[2])*r + b[3])*r + b[4])*r + 1.0)
    q = math.sqrt(-2.0 * math.log(1.0 - prob))
    return -(((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /             ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0)


@dataclass(frozen=True)
class StudyEffect:
    """Single study effect estimate (e.g., log-OR, log-RR, log-HR, or mean difference) and standard error."""

    study_id: str
    effect: float
    se: float


@dataclass(frozen=True)
class MetaAnalysisResult:
    model: str
    k: int
    pooled_effect: float
    se: float
    ci_lower: float
    ci_upper: float
    z_value: float
    p_value: float
    cochran_q: float
    df: int
    i2_percent: float
    tau2: float

    def to_dict(self) -> dict:
        return asdict(self)


def meta_analyze(
    studies: Sequence[StudyEffect],
    *,
    model: str = "random",
    conf_level: float = 0.95,
) -> MetaAnalysisResult:
    """Pool study effects via Inverse-Variance Fixed-Effect or DerSimonian-Laird Random-Effects."""
    if len(studies) < 2:
        raise ValueError("At least 2 studies are required for meta-analysis.")
    if model not in ("random", "fixed"):
        raise ValueError("model must be 'random' or 'fixed'.")
    for s in studies:
        if s.se <= 0:
            raise ValueError(f"Standard error must be positive for study '{s.study_id}'.")

    k = len(studies)
    df = k - 1
    w_fixed = [1.0 / (s.se * s.se) for s in studies]
    sum_w = sum(w_fixed)
    fixed_theta = sum(w * s.effect for w, s in zip(w_fixed, studies)) / sum_w

    cochran_q = sum(w * ((s.effect - fixed_theta) ** 2) for w, s in zip(w_fixed, studies))
    c_denom = sum_w - (sum(w * w for w in w_fixed) / sum_w)
    tau2 = max(0.0, (cochran_q - df) / c_denom) if c_denom > 0 else 0.0
    i2_percent = max(0.0, ((cochran_q - df) / cochran_q) * 100.0) if cochran_q > 0 else 0.0

    if model == "fixed":
        weights = w_fixed
        used_tau2 = 0.0
    else:
        weights = [1.0 / (s.se * s.se + tau2) for s in studies]
        used_tau2 = tau2

    w_tot = sum(weights)
    pooled = sum(w * s.effect for w, s in zip(weights, studies)) / w_tot
    se_pooled = math.sqrt(1.0 / w_tot)
    z_crit = _z_quantile(0.5 + conf_level / 2.0)
    ci_low = pooled - z_crit * se_pooled
    ci_high = pooled + z_crit * se_pooled
    z_val = pooled / se_pooled
    p_val = _two_sided_p(z_val)

    return MetaAnalysisResult(
        model=model,
        k=k,
        pooled_effect=pooled,
        se=se_pooled,
        ci_lower=ci_low,
        ci_upper=ci_high,
        z_value=z_val,
        p_value=p_val,
        cochran_q=cochran_q,
        df=df,
        i2_percent=i2_percent,
        tau2=used_tau2,
    )


def wilson_ci(successes: int, total: int, conf_level: float = 0.95) -> tuple[float, float, float]:
    """Return (proportion, ci_lower, ci_upper) using exact Wilson (1927) score interval."""
    if total <= 0 or successes < 0 or successes > total:
        raise ValueError(f"Invalid counts: successes={successes}, total={total}.")
    z = _z_quantile(0.5 + conf_level / 2.0)
    p = successes / total
    z2 = z * z
    denom = 1.0 + z2 / total
    center = (p + z2 / (2.0 * total)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) / total) + (z2 / (4.0 * total * total)))
    return p, max(0.0, center - half), min(1.0, center + half)


@dataclass(frozen=True)
class Diagnostic2x2Result:
    tp: int
    fp: int
    fn: int
    tn: int
    sensitivity: tuple[float, float, float]
    specificity: tuple[float, float, float]
    ppv: tuple[float, float, float]
    npv: tuple[float, float, float]
    accuracy: tuple[float, float, float]
    lr_positive: float
    lr_negative: float
    youden_j: float
    stard_sentence: str

    def to_dict(self) -> dict:
        return asdict(self)


def diagnostic_2x2(tp: int, fp: int, fn: int, tn: int) -> Diagnostic2x2Result:
    """Compute STARD-compliant diagnostic accuracy metrics with Wilson 95% CIs."""
    if any(v < 0 for v in (tp, fp, fn, tn)):
        raise ValueError("2x2 cell counts must be non-negative.")
    if (tp + fn) == 0 or (tn + fp) == 0:
        raise ValueError("Both diseased (TP+FN) and non-diseased (TN+FP) totals must be > 0.")
    if (tp + fp) == 0 or (tn + fn) == 0:
        raise ValueError("Both test-positive (TP+FP) and test-negative (TN+FN) totals must be > 0.")

    n = tp + fp + fn + tn
    sens = wilson_ci(tp, tp + fn)
    spec = wilson_ci(tn, tn + fp)
    ppv = wilson_ci(tp, tp + fp)
    npv = wilson_ci(tn, tn + fn)
    acc = wilson_ci(tp + tn, n)

    one_minus_spec = 1.0 - spec[0]
    lr_pos = (sens[0] / one_minus_spec) if one_minus_spec > 0 else float("inf")
    lr_neg = ((1.0 - sens[0]) / spec[0]) if spec[0] > 0 else float("inf")
    youden = sens[0] + spec[0] - 1.0

    stard = (
        f"Across {n} evaluated cases, diagnostic sensitivity was {sens[0]*100:.1f}% "
        f"(95% CI, {sens[1]*100:.1f}%–{sens[2]*100:.1f}% [{tp}/{tp+fn}]) and specificity was "
        f"{spec[0]*100:.1f}% (95% CI, {spec[1]*100:.1f}%–{spec[2]*100:.1f}% [{tn}/{tn+fp}]), "
        f"with a positive predictive value of {ppv[0]*100:.1f}% (95% CI, {ppv[1]*100:.1f}%–{ppv[2]*100:.1f}%) "
        f"and negative predictive value of {npv[0]*100:.1f}% (95% CI, {npv[1]*100:.1f}%–{npv[2]*100:.1f}%)."
    )

    return Diagnostic2x2Result(
        tp=tp,
        fp=fp,
        fn=fn,
        tn=tn,
        sensitivity=sens,
        specificity=spec,
        ppv=ppv,
        npv=npv,
        accuracy=acc,
        lr_positive=lr_pos,
        lr_negative=lr_neg,
        youden_j=youden,
        stard_sentence=stard,
    )


def smd_continuous(mean_treated: float, sd_treated: float, mean_control: float, sd_control: float) -> float:
    """Austin (2009) Standardized Mean Difference for a continuous baseline covariate."""
    if sd_treated <= 0 or sd_control <= 0:
        raise ValueError("Standard deviations must be positive.")
    pooled_sd = math.sqrt((sd_treated ** 2 + sd_control ** 2) / 2.0)
    return (mean_treated - mean_control) / pooled_sd


def smd_binary(p_treated: float, p_control: float) -> float:
    """Austin (2009) Standardized Mean Difference for a dichotomous baseline covariate (0 < p < 1)."""
    if not (0.0 < p_treated < 1.0 and 0.0 < p_control < 1.0):
        raise ValueError("Proportions must lie strictly between 0 and 1.")
    denom = math.sqrt((p_treated * (1.0 - p_treated) + p_control * (1.0 - p_control)) / 2.0)
    return (p_treated - p_control) / denom


def sample_size_two_proportions(
    p1: float,
    p2: float,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.10,
) -> dict:
    """Equal-allocation two-arm trial sample size for binary endpoints."""
    if not (0.0 < p1 < 1.0 and 0.0 < p2 < 1.0) or p1 == p2:
        raise ValueError("p1 and p2 must be distinct proportions in (0, 1).")
    if not (0.0 <= dropout_rate < 0.9):
        raise ValueError("dropout_rate must be in [0, 0.9).")
    z_a = _z_quantile(1.0 - alpha / 2.0)
    z_b = _z_quantile(power)
    p_bar = 0.5 * (p1 + p2)
    num = (z_a * math.sqrt(2.0 * p_bar * (1.0 - p_bar)) + z_b * math.sqrt(p1 * (1.0 - p1) + p2 * (1.0 - p2))) ** 2
    n_per_group = math.ceil(num / ((p1 - p2) ** 2))
    n_adj = math.ceil(n_per_group / (1.0 - dropout_rate))
    return {
        "n_per_group_evaluatable": n_per_group,
        "n_per_group_with_dropout": n_adj,
        "total_enrollment_target": n_adj * 2,
        "alpha": alpha,
        "power": power,
        "dropout_rate": dropout_rate,
    }


def sample_size_two_means(
    delta: float,
    sd: float,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.10,
) -> dict:
    """Equal-allocation two-arm sample size for continuous endpoints."""
    if delta == 0 or sd <= 0:
        raise ValueError("delta must be non-zero and sd must be positive.")
    z_a = _z_quantile(1.0 - alpha / 2.0)
    z_b = _z_quantile(power)
    n_per_group = math.ceil(2.0 * ((z_a + z_b) ** 2) * (sd ** 2) / (delta ** 2))
    n_adj = math.ceil(n_per_group / (1.0 - dropout_rate))
    return {
        "n_per_group_evaluatable": n_per_group,
        "n_per_group_with_dropout": n_adj,
        "total_enrollment_target": n_adj * 2,
        "alpha": alpha,
        "power": power,
        "dropout_rate": dropout_rate,
    }
