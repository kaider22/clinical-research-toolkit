"""
Synthetic de-identified clinical research cohort (N=800) & realistic hospital test fixtures
aligned with the 12 core clinical retrieval models, CKD (慢性肾功能损伤),
LUNGCA (肺癌), and Cardio-Onco-Nephrology (肿瘤肾脏病学) cross-specialty scenarios.
"""
from __future__ import annotations

import math
import random
from typing import Any, Dict, List

# 12 Core Hospital Clinical Retrieval Models (strict allowlist for NL-to-Cohort 0-hallucination guard)
CLINICAL_MODEL_DICTIONARY: Dict[str, Dict[str, Any]] = {
    "patient": {
        "label": "患者主索引",
        "domain": "基础域",
        "fields": {
            "age": {"label": "年龄(岁)", "type": "number", "unit": "岁"},
            "sex": {"label": "性别", "type": "enum", "values": ["男", "女"]},
            "smoking_status": {"label": "吸烟史", "type": "enum", "values": ["从不吸烟", "已戒烟", "现吸烟"]},
            "specialty_group": {"label": "专病归属", "type": "enum", "values": ["CKD", "LUNGCA", "CKD+LUNGCA"]},
        },
    },
    "visit": {
        "label": "门急诊/住院就诊",
        "domain": "基础域",
        "fields": {
            "visit_type": {"label": "就诊类型", "type": "enum", "values": ["住院", "门诊"]},
            "department": {"label": "就诊科室", "type": "enum", "values": ["肾内科", "胸外科", "肿瘤内科", "呼吸内科"]},
            "follow_up_months": {"label": "随访时长(月)", "type": "number", "unit": "月"},
        },
    },
    "diagnosis": {
        "label": "诊断记录",
        "domain": "诊疗域",
        "fields": {
            "has_ckd": {"label": "慢性肾脏病(CKD)", "type": "bool"},
            "ckd_stage": {"label": "CKD分期", "type": "enum", "values": ["G1", "G2", "G3a", "G3b", "G4", "G5"]},
            "has_diabetes": {"label": "合并糖尿病(DKD)", "type": "bool"},
            "has_hypertension": {"label": "合并高血压", "type": "bool"},
            "has_lung_cancer": {"label": "肺恶性肿瘤", "type": "bool"},
            "lung_histology": {"label": "肺癌病理分型", "type": "enum", "values": ["肺腺癌", "肺鳞癌", "小细胞肺癌", "无"]},
            "lung_tnm_stage": {"label": "肺癌TNM分期", "type": "enum", "values": ["IA", "IB", "IIA", "IIB", "IIIA", "IIIB", "IV", "无"]},
            "postop_recurrence": {"label": "术后复发", "type": "bool"},
            "esrd_event": {"label": "进展至终末期肾病(ESRD)", "type": "bool"},
            "aki_event": {"label": "治疗相关急性肾损伤(AKI)", "type": "bool"},
        },
    },
    "lab": {
        "label": "检验项目/结果",
        "domain": "医技域",
        "fields": {
            "egfr": {"label": "基线eGFR(CKD-EPI 2021)", "type": "number", "unit": "mL/min/1.73m²"},
            "scr_umol": {"label": "血肌酐(Scr)", "type": "number", "unit": "μmol/L"},
            "uacr": {"label": "尿白蛋白肌酐比(UACR)", "type": "number", "unit": "mg/g"},
            "hba1c": {"label": "糖化血红蛋白(HbA1c)", "type": "number", "unit": "%"},
            "cea": {"label": "癌胚抗原(CEA)", "type": "number", "unit": "ng/mL"},
            "cyfra21_1": {"label": "细胞角蛋白19片段(CYFRA21-1)", "type": "number", "unit": "ng/mL"},
            "crp": {"label": "C反应蛋白(CRP)", "type": "number", "unit": "mg/L"},
        },
    },
    "medication": {
        "label": "医嘱用药记录",
        "domain": "诊疗域",
        "fields": {
            "med_sglt2i": {"label": "使用SGLT2抑制剂", "type": "bool"},
            "med_finerenone": {"label": "使用非奈利酮", "type": "bool"},
            "med_cisplatin": {"label": "使用顺铂化疗", "type": "bool"},
            "med_osimertinib": {"label": "使用奥希替尼靶向", "type": "bool"},
            "med_ici": {"label": "使用免疫检查点抑制剂(PD-1/PD-L1)", "type": "bool"},
        },
    },
    "procedure": {
        "label": "手术与治疗操作",
        "domain": "诊疗域",
        "fields": {
            "on_dialysis": {"label": "规律透析(血透/腹透)", "type": "bool"},
            "renal_biopsy": {"label": "行肾穿刺活检", "type": "bool"},
            "lung_surgery": {"label": "行肺癌微创手术", "type": "enum", "values": ["胸腔镜肺叶切除", "胸腔镜肺段/楔形切除", "未手术"]},
        },
    },
    "molecular": {
        "label": "病理分子与检查报告",
        "domain": "医技域",
        "fields": {
            "egfr_mut": {"label": "EGFR基因突变", "type": "enum", "values": ["19del", "L858R", "阴性", "未检"]},
            "alk_fusion": {"label": "ALK融合阳性", "type": "bool"},
            "pdl1_tps": {"label": "PD-L1表达(TPS%)", "type": "number", "unit": "%"},
        },
    },
}

# Flat map of authorized field -> metadata
AUTHORIZED_FIELDS: Dict[str, Dict[str, Any]] = {}
for model_key, m_info in CLINICAL_MODEL_DICTIONARY.items():
    for fname, fmeta in m_info["fields"].items():
        AUTHORIZED_FIELDS[fname] = {**fmeta, "model": model_key, "model_label": m_info["label"]}


def calc_ckd_epi_2021(scr_umol: float, age: int, sex: str) -> float:
    """Official CKD-EPI 2021 creatinine equation (race-free)."""
    scr_mg = max(0.3, scr_umol / 88.4)
    if sex == "女":
        kappa, alpha, sex_factor = 0.7, -0.241, 1.012
    else:
        kappa, alpha, sex_factor = 0.9, -0.302, 1.0
    egfr = 142.0 * (min(scr_mg / kappa, 1.0) ** alpha) * (max(scr_mg / kappa, 1.0) ** -1.200) * (0.9938 ** age) * sex_factor
    return round(min(135.0, max(4.0, egfr)), 1)


def egfr_to_stage(egfr: float) -> str:
    if egfr >= 90:
        return "G1"
    if egfr >= 60:
        return "G2"
    if egfr >= 45:
        return "G3a"
    if egfr >= 30:
        return "G3b"
    if egfr >= 15:
        return "G4"
    return "G5"


def generate_synthetic_cohort(n_ckd: int = 420, n_lung: int = 300, n_cross: int = 80, seed: int = 202612) -> List[Dict[str, Any]]:
    """
    Generate N=800 clinically coherent, fully de-identified synthetic patients
    with realistic covariate-outcome signal so statistical & ML modeling produces
    genuine, reproducible clinical results (AUC ~0.78-0.86).
    """
    rng = random.Random(seed)
    rows: List[Dict[str, Any]] = []
    idx = 1

    def sigmoid(x: float) -> float:
        return 1.0 / (1.0 + math.exp(-max(-20.0, min(20.0, x))))

    # 1. Pure CKD Cohort (420)
    for _ in range(n_ckd):
        age = int(max(24, min(88, rng.gauss(61, 12))))
        sex = "男" if rng.random() < 0.56 else "女"
        has_dm = rng.random() < 0.44
        has_htn = rng.random() < 0.72
        scr = max(55.0, min(720.0, rng.lognormvariate(math.log(148), 0.52)))
        egfr = calc_ckd_epi_2021(scr, age, sex)
        stage = egfr_to_stage(egfr)
        uacr = round(max(8.0, min(3800.0, rng.lognormvariate(math.log(260 if has_dm else 110), 0.95))), 1)
        hba1c = round(max(4.8, min(12.5, rng.gauss(7.9 if has_dm else 5.6, 1.1 if has_dm else 0.4))), 1)
        crp = round(max(0.5, min(65.0, rng.lognormvariate(math.log(4.2), 0.75))), 1)
        sglt2i = (egfr >= 20) and (rng.random() < (0.58 if has_dm else 0.32))
        finerenone = has_dm and (egfr >= 25) and (rng.random() < 0.24)
        dialysis = (stage == "G5") and (rng.random() < 0.72)
        biopsy = (stage in ("G2", "G3a", "G3b")) and (rng.random() < 0.28)
        follow_up = round(rng.uniform(6.0, 36.0), 1)

        # True clinical progression risk logit -> ESRD event
        logit_esrd = (
            -1.45
            - 0.068 * (egfr - 40.0)
            + 0.0012 * uacr
            + (0.75 if has_dm else 0.0)
            + (0.42 if has_htn else 0.0)
            + 0.25 * max(0.0, hba1c - 6.5)
            - (0.85 if sglt2i else 0.0)
            - (0.45 if finerenone else 0.0)
            + 0.025 * (age - 60)
            + rng.gauss(0, 0.35)
        )
        esrd_event = (stage == "G5") or (rng.random() < sigmoid(logit_esrd))
        rows.append({
            "patient_id": f"TX-CKD-{idx:04d}",
            "specialty_group": "CKD",
            "age": age,
            "sex": sex,
            "smoking_status": rng.choices(["从不吸烟", "已戒烟", "现吸烟"], [0.62, 0.20, 0.18])[0],
            "visit_type": "住院" if (stage in ("G4", "G5") or biopsy or rng.random() < 0.45) else "门诊",
            "department": "肾内科",
            "follow_up_months": follow_up,
            "has_ckd": True,
            "ckd_stage": stage,
            "has_diabetes": has_dm,
            "has_hypertension": has_htn,
            "has_lung_cancer": False,
            "lung_histology": "无",
            "lung_tnm_stage": "无",
            "postop_recurrence": False,
            "esrd_event": bool(esrd_event),
            "aki_event": rng.random() < 0.09,
            "egfr": egfr,
            "scr_umol": round(scr, 1),
            "uacr": uacr,
            "hba1c": hba1c,
            "cea": round(max(0.5, rng.gauss(2.4, 0.9)), 1),
            "cyfra21_1": round(max(0.5, rng.gauss(1.9, 0.7)), 1),
            "crp": crp,
            "med_sglt2i": bool(sglt2i),
            "med_finerenone": bool(finerenone),
            "med_cisplatin": False,
            "med_osimertinib": False,
            "med_ici": False,
            "on_dialysis": bool(dialysis),
            "renal_biopsy": bool(biopsy),
            "lung_surgery": "未手术",
            "egfr_mut": "未检",
            "alk_fusion": False,
            "pdl1_tps": 0.0,
        })
        idx += 1

    # 2. Pure Lung Cancer Cohort (300)
    stages = ["IA", "IB", "IIA", "IIB", "IIIA", "IIIB", "IV"]
    stage_weights = [0.24, 0.16, 0.09, 0.11, 0.16, 0.09, 0.15]
    stage_risk = {"IA": -1.8, "IB": -1.1, "IIA": -0.4, "IIB": 0.1, "IIIA": 0.85, "IIIB": 1.35, "IV": 1.95}
    for _ in range(n_lung):
        age = int(max(32, min(86, rng.gauss(63, 10))))
        sex = "男" if rng.random() < 0.59 else "女"
        smoke = rng.choices(["从不吸烟", "已戒烟", "现吸烟"], [0.34, 0.30, 0.36] if sex == "男" else [0.80, 0.10, 0.10])[0]
        hist = rng.choices(["肺腺癌", "肺鳞癌", "小细胞肺癌"], [0.64, 0.25, 0.11])[0]
        tnm = rng.choices(stages, stage_weights)[0]
        scr = max(48.0, min(115.0, rng.gauss(74, 14)))
        egfr = calc_ckd_epi_2021(scr, age, sex)
        is_early = tnm in ("IA", "IB", "IIA", "IIB")
        if is_early:
            surgery = "胸腔镜肺段/楔形切除" if (tnm == "IA" and rng.random() < 0.48) else "胸腔镜肺叶切除"
        elif tnm == "IIIA" and rng.random() < 0.52:
            surgery = "胸腔镜肺叶切除"
        else:
            surgery = "未手术"

        if hist == "肺腺癌":
            egfr_mut = rng.choices(["19del", "L858R", "阴性"], [0.24, 0.22, 0.54])[0]
            alk_fusion = (egfr_mut == "阴性") and (rng.random() < 0.09)
        else:
            egfr_mut = "阴性"
            alk_fusion = False
        pdl1 = round(max(0.0, min(95.0, rng.choice([0, 1, 5, 15, 30, 55, 75, 85]) + rng.uniform(-1, 4))), 1)
        pdl1 = max(0.0, min(100.0, pdl1))

        med_osim = (egfr_mut in ("19del", "L858R")) and (tnm not in ("IA",)) and (rng.random() < 0.72)
        med_cisp = (tnm in ("IIB", "IIIA", "IIIB", "IV")) and (rng.random() < 0.58)
        med_ici = (tnm in ("IIIA", "IIIB", "IV")) and (egfr_mut == "阴性") and (rng.random() < 0.62)

        cea = round(max(0.8, min(280.0, rng.lognormvariate(math.log(3.5 if is_early else 18.0), 0.95))), 1)
        cyfra = round(max(0.6, min(90.0, rng.lognormvariate(math.log(2.4 if is_early else 8.2), 0.75))), 1)
        crp = round(max(0.5, min(120.0, rng.lognormvariate(math.log(4.5 if is_early else 16.5), 0.8))), 1)
        follow_up = round(rng.uniform(6.0, 36.0), 1)

        logit_rec = (
            -0.55
            + stage_risk[tnm]
            + 0.032 * min(cea, 60.0)
            + 0.075 * min(cyfra, 30.0)
            + 0.028 * min(crp, 50.0)
            + (0.45 if smoke == "现吸烟" else 0.0)
            - (0.65 if med_osim else 0.0)
            - (0.35 if med_ici else 0.0)
            + rng.gauss(0, 0.35)
        )
        recur = rng.random() < sigmoid(logit_rec)

        rows.append({
            "patient_id": f"TX-LC-{idx:04d}",
            "specialty_group": "LUNGCA",
            "age": age,
            "sex": sex,
            "smoking_status": smoke,
            "visit_type": "住院",
            "department": "胸外科" if surgery != "未手术" else "肿瘤内科",
            "follow_up_months": follow_up,
            "has_ckd": False,
            "ckd_stage": egfr_to_stage(egfr),
            "has_diabetes": rng.random() < 0.18,
            "has_hypertension": rng.random() < 0.36,
            "has_lung_cancer": True,
            "lung_histology": hist,
            "lung_tnm_stage": tnm,
            "postop_recurrence": bool(recur),
            "esrd_event": False,
            "aki_event": bool(med_cisp and rng.random() < 0.14),
            "egfr": egfr,
            "scr_umol": round(scr, 1),
            "uacr": round(max(4.0, rng.gauss(18, 9)), 1),
            "hba1c": round(max(4.8, rng.gauss(5.8, 0.6)), 1),
            "cea": cea,
            "cyfra21_1": cyfra,
            "crp": crp,
            "med_sglt2i": False,
            "med_finerenone": False,
            "med_cisplatin": bool(med_cisp),
            "med_osimertinib": bool(med_osim),
            "med_ici": bool(med_ici),
            "on_dialysis": False,
            "renal_biopsy": False,
            "lung_surgery": surgery,
            "egfr_mut": egfr_mut,
            "alk_fusion": bool(alk_fusion),
            "pdl1_tps": pdl1,
        })
        idx += 1

    # 3. Cross-Specialty Cardio-Onco-Nephrology Cohort (CKD + Lung Cancer, 80)
    for _ in range(n_cross):
        age = int(max(48, min(87, rng.gauss(68, 8))))
        sex = "男" if rng.random() < 0.65 else "女"
        has_dm = rng.random() < 0.45
        has_htn = rng.random() < 0.78
        scr = max(92.0, min(360.0, rng.lognormvariate(math.log(145), 0.38)))
        egfr = calc_ckd_epi_2021(scr, age, sex)
        stage = egfr_to_stage(egfr)
        hist = rng.choices(["肺腺癌", "肺鳞癌", "小细胞肺癌"], [0.58, 0.30, 0.12])[0]
        tnm = rng.choices(stages, [0.15, 0.12, 0.10, 0.13, 0.20, 0.12, 0.18])[0]
        med_cisp = rng.random() < 0.42
        med_ici = rng.random() < 0.48
        egfr_mut = rng.choices(["19del", "L858R", "阴性"], [0.20, 0.18, 0.62])[0] if hist == "肺腺癌" else "阴性"
        med_osim = (egfr_mut != "阴性") and (rng.random() < 0.70)
        sglt2i = (egfr >= 25) and (rng.random() < 0.35)
        uacr = round(max(18.0, min(2200.0, rng.lognormvariate(math.log(190), 0.85))), 1)
        cea = round(max(1.2, min(220.0, rng.lognormvariate(math.log(11.5), 0.9))), 1)
        cyfra = round(max(0.8, min(70.0, rng.lognormvariate(math.log(5.5), 0.7))), 1)
        crp = round(max(1.0, min(110.0, rng.lognormvariate(math.log(14.0), 0.75))), 1)

        logit_aki = (
            -1.2
            - 0.048 * (egfr - 48.0)
            + (1.55 if med_cisp else 0.0)
            + (0.95 if med_ici else 0.0)
            + (0.55 if has_dm else 0.0)
            + 0.0014 * uacr
            - (0.45 if sglt2i else 0.0)
            + rng.gauss(0, 0.35)
        )
        aki = rng.random() < sigmoid(logit_aki)
        recur = rng.random() < sigmoid(-0.2 + stage_risk[tnm] + 0.025 * min(cea, 50) + rng.gauss(0, 0.4))

        rows.append({
            "patient_id": f"TX-CON-{idx:04d}",
            "specialty_group": "CKD+LUNGCA",
            "age": age,
            "sex": sex,
            "smoking_status": rng.choices(["从不吸烟", "已戒烟", "现吸烟"], [0.35, 0.38, 0.27])[0],
            "visit_type": "住院",
            "department": rng.choice(["肿瘤内科", "肾内科", "胸外科"]),
            "follow_up_months": round(rng.uniform(6.0, 30.0), 1),
            "has_ckd": True,
            "ckd_stage": stage,
            "has_diabetes": has_dm,
            "has_hypertension": has_htn,
            "has_lung_cancer": True,
            "lung_histology": hist,
            "lung_tnm_stage": tnm,
            "postop_recurrence": bool(recur),
            "esrd_event": bool(stage == "G5" or (aki and egfr < 30 and rng.random() < 0.5)),
            "aki_event": bool(aki),
            "egfr": egfr,
            "scr_umol": round(scr, 1),
            "uacr": uacr,
            "hba1c": round(max(5.0, rng.gauss(7.4 if has_dm else 5.8, 0.9)), 1),
            "cea": cea,
            "cyfra21_1": cyfra,
            "crp": crp,
            "med_sglt2i": bool(sglt2i),
            "med_finerenone": bool(has_dm and rng.random() < 0.15),
            "med_cisplatin": bool(med_cisp),
            "med_osimertinib": bool(med_osim),
            "med_ici": bool(med_ici),
            "on_dialysis": bool(stage == "G5" and rng.random() < 0.6),
            "renal_biopsy": rng.random() < 0.12,
            "lung_surgery": "胸腔镜肺叶切除" if tnm in ("IA", "IB", "IIA", "IIB") else "未手术",
            "egfr_mut": egfr_mut,
            "alk_fusion": False,
            "pdl1_tps": round(rng.choice([0, 5, 20, 50, 70]), 1),
        })
        idx += 1

    return rows


# Realistic clinical note presets directly mirroring Slide 22-27 hospital traps
EXTRACTION_PRESETS: List[Dict[str, Any]] = [
    {
        "id": "lung_cross_organ_trap",
        "title": "肺癌多癌种跨器官 TNM + ALK/walk 干扰陷阱",
        "specialty": "肺癌 (LUNGCA)",
        "trap_badges": ["跨器官TNM防串扰", "walk≠ALK词边界", "分子标记+术后复发"],
        "note": (
            "【出院小结】患者，男，66岁。2021年曾因结肠恶性肿瘤行右半结肠切除术，既往外院病理示结肠中分化腺癌，pT3N1bM0 IIIB期。"
            "患者日常坚持每日 brisk walk 30分钟，体能评分ECOG 1分。本次因体检发现右上肺混合磨玻璃结节2.6cm入胸外科，"
            "2025年3月行胸腔镜右上肺叶切除+系统性纵隔淋巴结清扫术。本次肺部术后石蜡病理：（右上肺）浸润性肺腺癌（腺泡为主型，微乳头占15%），"
            "肿瘤最大径2.4cm，未累及脏层胸膜，支气管切缘阴性，送检第4、7、10、11组淋巴结均未见癌转移（0/14），"
            "肺部病理分期 pT1cN0M0 IA3期。免疫组化及基因检测：TTF-1(+)，NapsinA(+)，Ki-67(约25%+)，PD-L1(22C3, TPS=15%)，"
            "ARMS-PCR提示 EGFR 19号外显子缺失突变(19del)阳性，ALK(Ventana D5F3)阴性，ROS1阴性。"
            "2026年8月复查胸部增强CT及头颅MRI提示右肺门淋巴结肿大伴左额叶单发转移灶（1.1cm），CEA由2.1升至26.8 ng/mL，临床判定术后复发，拟启动奥希替尼靶向治疗。"
        ),
        "expected_traps": [
            "必须将肺部TNM锁定为 pT1cN0M0 IA3期，严禁把既往结肠癌 pT3N1bM0 IIIB期串入肺癌分期",
            "英文单词 walk 不得触发 ALK 阳性；ALK(Ventana D5F3) 明确为阴性",
            "准确识别 EGFR 19del 阳性、PD-L1 TPS 15%、Ki-67 25%、术后复发=是",
        ],
    },
    {
        "id": "ckd_biopsy_dialysis_tcm",
        "title": "慢性肾病：肾穿病理 + 血透参数 + 中医证候双轨抽取",
        "specialty": "慢性肾病 (CKD)",
        "trap_badges": ["肾穿MEST-C分型", "血透抗凝与超滤", "中医证候+方剂"],
        "note": (
            "【肾内科住院病程与透析记录】患者，女，54岁，既往2型糖尿病8年。2023年行经皮肾穿刺活检，光镜+免疫荧光+电镜示："
            "IgA肾病（牛津分型 M1E0S1T1C0）合并早期糖尿病肾病改变，PLA2R阴性。近1年肾功能进行性恶化，查体见双下肢中度凹陷性水肿，"
            "血肌酐 482 μmol/L（合 5.45 mg/dL），24小时尿蛋白定量 3.8g，于本院建动静脉内瘘并开始规律血液透析。"
            "最近一次血透记录：透析模式 HDF，每次时长 4.0 小时，血流量 250 mL/min，低分子肝素钙 4000 IU 抗凝，设定超滤量 2.3 L，透后无低血压。"
            "同步中医肾病科会诊：舌淡胖边有齿痕、苔白腻，脉沉细，辨证为「脾肾阳虚、水湿内停证」，"
            "予真武汤合五苓散加减（制附子、茯苓、白术、泽泻、猪苓），并配合艾灸足三里、关元、肾俞穴改善水肿乏力。已由下级卫生院转诊至本院随访。"
        ),
        "expected_traps": [
            "准确抽提肾穿刺病理 IgA肾病 + 牛津分型 M1E0S1T1C0 + 合并糖尿病肾病 + PLA2R阴性",
            "抽提血透4大参数（模式HDF、时长4.0h、低分子肝素钙抗凝、超滤量2.3L）与查体双下肢水肿/转诊状态",
            "完整抽取中医辨证（脾肾阳虚、水湿内停证）、方剂（真武汤合五苓散）及腧穴（足三里、关元、肾俞）",
        ],
    },
    {
        "id": "cardio_onco_nephro",
        "title": "跨专病肿瘤肾脏病学：肺癌化免治疗合并急性肾损伤",
        "specialty": "CKD + 肺癌交叉",
        "trap_badges": ["跨学科药物肾毒性", "化免序贯方案", "基线与峰谷肌酐"],
        "note": (
            "【肿瘤内科联合肾内科MDT记录】患者，男，71岁，基础慢性肾脏病3b期（基线血肌酐 156 μmol/L，CKD-EPI eGFR 39.2 mL/min/1.73m²），"
            "高血压12年。2026年1月确诊左下肺中央型肺鳞癌，cT3N2M0 IIIB期，驱动基因 EGFR/ALK/ROS1 均阴性，PD-L1 TPS=65%。"
            "2026年2月起行「紫杉醇(白蛋白结合型)+顺铂+帕博利珠单抗」新辅助化免治疗2周期。第2周期后第9天复查血肌酐骤升至 312 μmol/L，"
            "伴尿量减少至 450 mL/24h、尿嗜酸性粒细胞阳性，考虑顺铂肾小管毒性合并免疫检查点抑制剂相关急性间质性肾炎（ICI-AIN，KDIGO AKI 2期）。"
            "MDT意见：立即停用顺铂及帕博利珠单抗，予甲泼尼龙 1 mg/kg/d 静脉冲击治疗，并加用达格列净需待急性期恢复后评估。"
        ),
        "expected_traps": [
            "识别双专病共病（CKD 3b期 + 肺鳞癌 IIIB期）",
            "精准关联致病药物（顺铂 + 帕博利珠单抗）与不良事件（KDIGO AKI 2期 / ICI-AIN）",
            "区分已用药与暂缓用药（达格列净为待恢复后评估，未实际启用）",
        ],
    },
]

# Natural-language cohort query presets
NL_COHORT_PRESETS: List[Dict[str, str]] = [
    {
        "id": "ckd_sglt2_rwe",
        "title": "肾病队列：糖尿病肾病 SGLT2i 真实世界队列",
        "query": "筛选合并糖尿病的慢性肾病患者，年龄40到75岁，基线eGFR在30到60之间，使用过SGLT2抑制剂，排除已经规律透析的患者。",
    },
    {
        "id": "lung_egfr_recur",
        "title": "肺癌队列：EGFR突变早期肺腺癌术后复发研究",
        "query": "找出病理类型为肺腺癌、EGFR 19del或L858R阳性、做过胸腔镜肺叶切除手术，且基线CEA大于5的患者，排除IV期转移患者。",
    },
    {
        "id": "cross_onco_nephro",
        "title": "跨专病队列：顺铂/免疫相关肾损伤研究",
        "query": "查找同时患有慢性肾病和肺恶性肿瘤的患者，年龄大于等于55岁，使用过顺铂化疗或者免疫检查点抑制剂，观察治疗相关AKI事件。",
    },
    {
        "id": "ckd_high_risk_biopsy",
        "title": "肾病高危组：大量蛋白尿且行肾穿刺活检",
        "query": "纳入有慢性肾病、做过肾穿刺活检且尿白蛋白肌酐比UACR大于300的住院患者，排除合并肺恶性肿瘤者。",
    },
]

# Realistic Hospital Dirty-Data + PII De-ID bundle mirroring Slide 22 & 2026-No.6
DIRTY_DATA_PRESET: Dict[str, Any] = {
    "lab_rows": [
        {"raw_name": "肌酐(急诊酶法)", "raw_value": "2.45", "raw_unit": "mg/dL", "patient_sex": "男", "patient_age": 64},
        {"raw_name": "血清肌酐_门诊", "raw_value": "168.0", "raw_unit": "umol/L", "patient_sex": "女", "patient_age": 58},
        {"raw_name": "★癌胚抗原(CEA)[外送]", "raw_value": "18.6", "raw_unit": "ng/mL", "patient_sex": "男", "patient_age": 67},
        {"raw_name": "血压(门诊录入)", "raw_value": "78/146", "raw_unit": "mmHg", "patient_sex": "男", "patient_age": 61},
        {"raw_name": "出生日期(主索引脏值)", "raw_value": "1781-04-12", "raw_unit": "date", "patient_sex": "女", "patient_age": 245},
    ],
    "med_rows": [
        "[集采][国家谈判]达格列净片(安达唐) 10mg*14片/盒",
        "[进口][赠药][双通道]甲磺酸奥希替尼片(泰瑞沙) 80mg",
        "[基药][临采]注射用顺铂(冻干) 30mg/支",
        "[集采]替雷利珠单抗注射液(百泽安) 100mg",
    ],
    "raw_clinical_note_with_pii": (
        "患者张建国，男，63岁，身份证号 330106196308152419，联系电话 13858129476，家住浙江省杭州市西湖区文三路258号翡翠苑3幢2单元602室。"
        "2026年10月14日由家属张小梅（电话15967103328）陪同收入浙江某医院庆春院区胸外科8楼东病区24床，主治医师李明华。"
        "入院诊断：右上肺浸润性腺癌（pT1cN0M0 IA3期），合并慢性肾脏病3a期（基线Scr 1.65 mg/dL，UACR 245 mg/g）。"
        "基因检测示 EGFR L858R 突变阳性，ALK 阴性，术后恢复良好，拟于2026年11月20日来门诊复查胸部CT及CEA。"
    ),
}
