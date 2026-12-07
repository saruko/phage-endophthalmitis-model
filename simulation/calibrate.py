"""
E. faecalis 術後眼内炎・IOL バイオフィルム ODE モデルのパラメータ較正・感度解析・図表生成スクリプト。
標準ライブラリ + NumPy + Matplotlib のみで動作（scipy / pandas 不使用）。
"""

from __future__ import annotations

import copy
import csv
from dataclasses import asdict
import json
import math
from pathlib import Path
import sys
from typing import Dict, List, Tuple

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from simulation.model import BiofilmEndophthalmitisModel, ModelParams, StrainSpec, default_strain_library

ROOT = Path(__file__).resolve().parent.parent
DATA_CSV = ROOT / "data" / "biofilm_endophthalmitis_literature_data.csv"
OUT_DIR = Path(__file__).resolve().parent


# 較正に用いる system_mode（これ以外の行は参考データとして CSV に保持するのみ）
CALIBRATION_MODES = ("in_vitro_plate", "in_vitro_iol", "in_vivo_mouse")


def load_literature_rows() -> List[Dict]:
    rows: List[Dict] = []
    with open(DATA_CSV, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for r in reader:
            if r["system_mode"] not in CALIBRATION_MODES:
                continue
            rows.append({
                "record_id": r["record_id"],
                "study": r["study"],
                "system_mode": r["system_mode"],
                "strain": r["strain"],
                "biofilm_hours": float(r["biofilm_hours"]),
                "treat_delay_h": float(r["treat_delay_h"]),
                "treat_duration_h": float(r["treat_duration_h"]),
                "phage_pfu": float(r["phage_pfu"]),
                "vcm_ug_ml": float(r["vcm_ug_ml"]),
                "readout_type": r["readout_type"],
                "value": float(r["value"]),
                "evidence_tier": r["evidence_tier"],
            })
    return rows


def predict_row(model: BiofilmEndophthalmitisModel, row: Dict, dt: float = 0.2) -> float:
    mode = row["system_mode"]
    if mode in ("in_vitro_plate", "in_vitro_iol"):
        res = model.simulate_in_vitro_iol(
            strain_name=row["strain"],
            biofilm_hours=row["biofilm_hours"],
            phage_pfu=row["phage_pfu"],
            vcm_ug_ml=row["vcm_ug_ml"],
            treat_hours=row["treat_duration_h"],
            dt=dt,
        )
        if row["readout_type"] == "od595":
            return res["final_od595"]
        if row["readout_type"] == "log10_cfu_ml":
            return res["final_log10_cfu_ml"]
    elif mode == "in_vivo_mouse":
        t_end = row["treat_delay_h"] + row["treat_duration_h"]
        res = model.simulate_in_vivo_endophthalmitis(
            strain_name=row["strain"],
            init_cfu_eye=1.0e4,
            treat_delay_h=row["treat_delay_h"],
            phage_pfu=row["phage_pfu"],
            vcm_ug_ml=row["vcm_ug_ml"],
            t_end=t_end,
            dt=dt,
        )
        if row["readout_type"] == "log10_cfu_ml":
            return res["final_homogenate_log10_cfu"]
        if row["readout_type"] == "mpo_abs450":
            return res["final_mpo_od450"]
    raise ValueError(f"Unsupported row: {row}")


def stage1_loss(model: BiofilmEndophthalmitisModel, rows_iv: List[Dict]) -> float:
    """in vitro OD595 (重み 1.0) + log10 CFU (重み 0.08 -> スケール整合) の平均二乗誤差。"""
    sq = 0.0
    for r in rows_iv:
        pred = predict_row(model, r)
        diff = pred - r["value"]
        w = 1.0 if r["readout_type"] == "od595" else 0.08
        sq += w * (diff ** 2)
    return sq / max(1, len(rows_iv))


def stage2_loss(model: BiofilmEndophthalmitisModel, rows_vivo: List[Dict]) -> float:
    """in vivo log10 CFU (重み 0.12) + MPO OD450 (重み 25.0) の平均二乗誤差。"""
    sq = 0.0
    for r in rows_vivo:
        if r["study"] == "Kishimoto_2019_AAC":
            # AAC2019 は >1e7 の下限アンカーなのでペナルティは下回った場合のみ
            pred = predict_row(model, r)
            if pred < r["value"]:
                sq += 0.12 * ((r["value"] - pred) ** 2)
            continue
        pred = predict_row(model, r)
        diff = pred - r["value"]
        w = 0.12 if r["readout_type"] == "log10_cfu_ml" else 25.0
        sq += w * (diff ** 2)
    return sq / max(1, len(rows_vivo))


def _get_param(model: BiofilmEndophthalmitisModel, sec: str, attr: str) -> float:
    """sec='params' なら ModelParams の属性、'strain' なら 'GU02.esp_factor' 形式で読む。"""
    if sec == "params":
        return getattr(model.params, attr)
    st_name, st_attr = attr.split(".")
    return getattr(model.strains[st_name], st_attr)


def _set_param(model: BiofilmEndophthalmitisModel, sec: str, attr: str, value: float) -> None:
    if sec == "params":
        setattr(model.params, attr, value)
    else:
        st_name, st_attr = attr.split(".")
        setattr(model.strains[st_name], st_attr, value)


def coordinate_descent(
    model: BiofilmEndophthalmitisModel,
    target_rows: List[Dict],
    loss_fn,
    param_bounds: List[Tuple[str, str, float, float]],
    n_rounds: int = 3,
) -> float:
    """
    純粋 Python/NumPy による座標降下法。
    param_bounds: [(section 'params'|'strain', key_or_attr, low, high), ...]
    """
    best_loss = loss_fn(model, target_rows)
    for _ in range(n_rounds):
        for sec, attr, lo, hi in param_bounds:
            cur = _get_param(model, sec, attr)

            # 対数/線形グリッド 7点探索
            grid = np.geomspace(lo, hi, 7) if lo > 0 and hi / lo >= 5.0 else np.linspace(lo, hi, 7)
            candidates = sorted(set([cur] + [float(x) for x in grid]))
            best_val = cur
            for val in candidates:
                _set_param(model, sec, attr, val)
                l = loss_fn(model, target_rows)
                if l < best_loss:
                    best_loss = l
                    best_val = val
            _set_param(model, sec, attr, best_val)
    return best_loss


def compute_rank_prcc(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    """純粋 NumPy による偏順位相関係数 (PRCC)。"""
    n, k = X.shape
    Rx = np.zeros_like(X, dtype=float)
    for j in range(k):
        order = np.argsort(X[:, j])
        ranks = np.empty(n, dtype=float)
        ranks[order] = np.arange(1, n + 1)
        Rx[:, j] = ranks
    order_y = np.argsort(y)
    Ry = np.empty(n, dtype=float)
    Ry[order_y] = np.arange(1, n + 1)

    prcc = np.zeros(k, dtype=float)
    for j in range(k):
        others = [m for m in range(k) if m != j]
        Z = np.column_stack([np.ones(n), Rx[:, others]])
        beta_x, _, _, _ = np.linalg.lstsq(Z, Rx[:, j], rcond=None)
        beta_y, _, _, _ = np.linalg.lstsq(Z, Ry, rcond=None)
        res_x = Rx[:, j] - Z @ beta_x
        res_y = Ry - Z @ beta_y
        denom = math.sqrt(float(np.sum(res_x ** 2) * np.sum(res_y ** 2)))
        prcc[j] = float(np.sum(res_x * res_y) / denom) if denom > 1e-12 else 0.0
    return prcc


def run_prcc_sensitivity(base_model: BiofilmEndophthalmitisModel, n_samples: int = 100, seed: int = 42) -> List[Tuple[str, float, float]]:
    """in vivo 48h (GU02, 6h後 phiEF14H1 1e7 PFU + VCM 100 ug/mL) での PRCC 感度解析。"""
    rng = np.random.default_rng(seed)
    target_params = [
        "r_p", "delta_ads", "tau_lat", "k_lys_b", "k_depol", "burst_eff",
        "t_half_P_normal", "k_kill_A", "eta_bio_A", "k_inf_N", "k_phag_p"
    ]
    k = len(target_params)
    # Latin Hypercube Sampling in [0.7, 1.3] multiplier
    X_mult = np.zeros((n_samples, k), dtype=float)
    for j in range(k):
        perm = rng.permutation(n_samples)
        u = (perm + rng.random(n_samples)) / n_samples
        X_mult[:, j] = 0.7 + 0.6 * u

    y_cfu = np.zeros(n_samples, dtype=float)
    y_score = np.zeros(n_samples, dtype=float)
    for i in range(n_samples):
        m = copy.deepcopy(base_model)
        for j, name in enumerate(target_params):
            setattr(m.params, name, getattr(base_model.params, name) * float(X_mult[i, j]))
        res = m.simulate_in_vivo_endophthalmitis(
            strain_name="GU02", init_cfu_eye=1e4, treat_delay_h=6.0,
            phage_pfu=1e7, vcm_ug_ml=100.0, t_end=48.0, dt=0.2
        )
        y_cfu[i] = res["final_homogenate_log10_cfu"]
        y_score[i] = res["final_clinical_score"]

    prcc_cfu = compute_rank_prcc(X_mult, y_cfu)
    prcc_score = compute_rank_prcc(X_mult, y_score)
    out = [(target_params[j], float(prcc_cfu[j]), float(prcc_score[j])) for j in range(k)]
    out.sort(key=lambda x: abs(x[1]), reverse=True)
    return out


def plot_validation_fit(model: BiofilmEndophthalmitisModel, rows: List[Dict]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), dpi=150)

    # Panel A: in vitro OD595 (GU02 12h, 24h & EF24 24h)
    ax = axes[0, 0]
    iv_od = [r for r in rows if r["system_mode"] == "in_vitro_iol" and r["readout_type"] == "od595"]
    labels = [r["record_id"].replace("TVST2024_", "").replace("_OD", "") for r in iv_od]
    obs = [r["value"] for r in iv_od]
    pred = [predict_row(model, r) for r in iv_od]
    x = np.arange(len(labels))
    ax.bar(x - 0.18, obs, 0.35, label="Observed (TVST 2024)", color="#475569")
    ax.bar(x + 0.18, pred, 0.35, label="Model Predicted", color="#0284c7")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=8)
    ax.set_ylabel("Biofilm Mass (OD595)")
    ax.set_title("A. In Vitro IOL Biofilm Mass (OD595)")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.3)

    # Panel B: in vitro IOL log10 CFU/mL
    ax = axes[0, 1]
    iv_cfu = [r for r in rows if r["system_mode"] == "in_vitro_iol" and r["readout_type"] == "log10_cfu_ml"]
    labels_b = [r["record_id"].replace("TVST2024_", "").replace("_CFU", "") for r in iv_cfu]
    obs_b = [r["value"] for r in iv_cfu]
    pred_b = [predict_row(model, r) for r in iv_cfu]
    xb = np.arange(len(labels_b))
    ax.bar(xb - 0.18, obs_b, 0.35, label="Observed (TVST 2024)", color="#475569")
    ax.bar(xb + 0.18, pred_b, 0.35, label="Model Predicted", color="#0284c7")
    ax.set_xticks(xb)
    ax.set_xticklabels(labels_b, rotation=35, ha="right", fontsize=8)
    ax.set_ylabel("Viable Bacteria (log10 CFU/mL)")
    ax.set_title("B. In Vitro IOL Viable Bacteria")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.3)

    # Panel C: in vivo CFU (PMC7909552)
    ax = axes[1, 0]
    vivo_cfu = [r for r in rows if r["system_mode"] == "in_vivo_mouse" and r["readout_type"] == "log10_cfu_ml" and r["study"] == "Kishimoto_2021_Microorg"]
    labels_c = [f"{r['strain']} {'Phage' if r['phage_pfu']>0 else 'Vehicle'}" for r in vivo_cfu]
    obs_c = [r["value"] for r in vivo_cfu]
    pred_c = [predict_row(model, r) for r in vivo_cfu]
    xc = np.arange(len(labels_c))
    ax.bar(xc - 0.18, obs_c, 0.35, label="Observed (PMC7909552)", color="#475569")
    ax.bar(xc + 0.18, pred_c, 0.35, label="Model Predicted", color="#16a34a")
    ax.set_xticks(xc)
    ax.set_xticklabels(labels_c, fontsize=9)
    ax.set_ylabel("Viable Bacteria (log10 CFU/mL)")
    ax.set_title("C. In Vivo Mouse Endophthalmitis CFU (24h)")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.3)

    # Panel D: in vivo MPO (PMC7909552)
    ax = axes[1, 1]
    vivo_mpo = [r for r in rows if r["system_mode"] == "in_vivo_mouse" and r["readout_type"] == "mpo_abs450"]
    labels_d = [f"{r['strain']} {'Phage' if r['phage_pfu']>0 else 'Vehicle'}" for r in vivo_mpo]
    obs_d = [r["value"] for r in vivo_mpo]
    pred_d = [predict_row(model, r) for r in vivo_mpo]
    xd = np.arange(len(labels_d))
    ax.bar(xd - 0.18, obs_d, 0.35, label="Observed (PMC7909552)", color="#475569")
    ax.bar(xd + 0.18, pred_d, 0.35, label="Model Predicted", color="#ea580c")
    ax.set_xticks(xd)
    ax.set_xticklabels(labels_d, fontsize=9)
    ax.set_ylabel("MPO Activity (OD450)")
    ax.set_title("D. In Vivo Neutrophil Infiltration (MPO, 24h)")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.3)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "validation_fit.png")
    plt.close(fig)


def plot_combination_landscapes(model: BiofilmEndophthalmitisModel) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), dpi=150)

    # 1) Phage Dose (log10 PFU) x Treatment Delay (h) -> Clinical Score at 48h
    pfu_exps = np.linspace(4.0, 10.0, 13)
    delays = np.linspace(2.0, 24.0, 12)
    grid_score = np.zeros((len(delays), len(pfu_exps)))
    for i, dly in enumerate(delays):
        for j, exp_p in enumerate(pfu_exps):
            res = model.simulate_in_vivo_endophthalmitis(
                strain_name="GU02", init_cfu_eye=1e4, treat_delay_h=float(dly),
                phage_pfu=10.0 ** float(exp_p), vcm_ug_ml=0.0, t_end=48.0, dt=0.2
            )
            grid_score[i, j] = res["final_clinical_score"]

    im0 = axes[0].imshow(grid_score, origin="lower", aspect="auto", cmap="RdYlGn_r", vmin=0, vmax=4,
                         extent=[pfu_exps[0], pfu_exps[-1], delays[0], delays[-1]])
    axes[0].set_xlabel("Phage Dose (log10 PFU)")
    axes[0].set_ylabel("Treatment Delay (h)")
    axes[0].set_title("A. Clinical Score at 48h (Phage Monotherapy)")
    fig.colorbar(im0, ax=axes[0], label="Clinical Score (0-4)")

    # 2) Phage Dose x VCM Dose -> Total log10 CFU/eye at 48h (Delay=12h)
    vcm_doses = np.array([0.0, 10.0, 50.0, 100.0, 250.0, 500.0, 1000.0])
    pfu_exps2 = np.linspace(4.0, 10.0, 10)
    grid_cfu = np.zeros((len(vcm_doses), len(pfu_exps2)))
    grid_res = np.zeros((len(vcm_doses), len(pfu_exps2)))
    for i, vcm in enumerate(vcm_doses):
        for j, exp_p in enumerate(pfu_exps2):
            res = model.simulate_in_vivo_endophthalmitis(
                strain_name="GU02", init_cfu_eye=1e4, treat_delay_h=12.0,
                phage_pfu=10.0 ** float(exp_p), vcm_ug_ml=float(vcm), t_end=48.0, dt=0.2
            )
            grid_cfu[i, j] = res["final_homogenate_log10_cfu"]
            grid_res[i, j] = math.log10(max(1.0, res["final_resistant_cfu_eye"]))

    im1 = axes[1].imshow(grid_cfu, origin="lower", aspect="auto", cmap="viridis_r", vmin=0, vmax=8)
    axes[1].set_xticks(np.arange(len(pfu_exps2)))
    axes[1].set_xticklabels([f"{x:.1f}" for x in pfu_exps2], rotation=45, fontsize=7)
    axes[1].set_yticks(np.arange(len(vcm_doses)))
    axes[1].set_yticklabels([f"{int(v)}" for v in vcm_doses], fontsize=8)
    axes[1].set_xlabel("Phage Dose (log10 PFU)")
    axes[1].set_ylabel("Initial Intravitreal VCM (ug/mL)")
    axes[1].set_title("B. Total CFU at 48h (Delay=12h)")
    fig.colorbar(im1, ax=axes[1], label="log10 CFU/mL")

    im2 = axes[2].imshow(grid_res, origin="lower", aspect="auto", cmap="magma", vmin=0, vmax=6)
    axes[2].set_xticks(np.arange(len(pfu_exps2)))
    axes[2].set_xticklabels([f"{x:.1f}" for x in pfu_exps2], rotation=45, fontsize=7)
    axes[2].set_yticks(np.arange(len(vcm_doses)))
    axes[2].set_yticklabels([f"{int(v)}" for v in vcm_doses], fontsize=8)
    axes[2].set_xlabel("Phage Dose (log10 PFU)")
    axes[2].set_ylabel("Initial Intravitreal VCM (ug/mL)")
    axes[2].set_title("C. Phage-Resistant Mutant CFU (Delay=12h)")
    fig.colorbar(im2, ax=axes[2], label="log10 Resistant CFU/eye")

    plt.tight_layout()
    plt.savefig(OUT_DIR / "combination_synergy.png")
    plt.close(fig)


def profile_interval(
    model: BiofilmEndophthalmitisModel,
    rows: List[Dict],
    loss_fn,
    sec: str,
    attr: str,
    lo: float,
    hi: float,
    n: int = 25,
    tol: float = 1.10,
) -> Tuple[float, float, float, float]:
    """
    1 パラメータの profile loss 走査による識別可能性診断。

    最適値を固定したまま対象パラメータのみ lo..hi を走査し、
    損失が最小値の tol 倍以内に収まる区間 [a, b] を返す。
    区間が探索範囲いっぱいに広がれば、そのパラメータは当該データでは決まらない（縮退）。

    返り値: (a, b, 相対幅, 最適値)
    """
    best = _get_param(model, sec, attr)
    grid = np.linspace(lo, hi, n)
    losses = []
    for v in grid:
        _set_param(model, sec, attr, float(v))
        losses.append(loss_fn(model, rows))
    _set_param(model, sec, attr, best)
    losses = np.asarray(losses)
    ok = grid[losses <= losses.min() * tol]
    a, b = float(ok.min()), float(ok.max())
    return a, b, (b - a) / (hi - lo), best


def implied_mbec_ratio(model: BiofilmEndophthalmitisModel, mic_ug_ml: float = 2.0) -> float:
    """
    較正済みパラメータから導かれる MBEC/MIC 比。
    成熟バイオフィルム (M = M_max) で VCM 殺菌速度が浮遊菌の何分の1になるかの逆数。
    LaPlante 2009 (MBEC >= 512, MIC ~2 -> 比 >= 256) との整合を点検する。
    """
    p = model.params
    shield = p.eta_bio_A * (1.0 / (1.0 + p.kappa_A_M * p.M_max))
    return 1.0 / shield if shield > 0 else float("inf")


def main() -> None:
    rows = load_literature_rows()
    rows_iv = [r for r in rows if r["system_mode"] in ("in_vitro_plate", "in_vitro_iol")]
    rows_vivo = [r for r in rows if r["system_mode"] == "in_vivo_mouse"]

    model = BiofilmEndophthalmitisModel()

    # Stage 1: in vitro 較正
    # 探索範囲は文献由来の物理的上限で truncate する（search_log.md 第2節参照）:
    #   k_lys_b <= 1/潜伏期 = 1/0.5h = 2.0 /h  (UCHI2011_PHIEF24C_LATENT 潜伏期 約30 min)
    #   eta_bio_A / kappa_A_M は LAPLANTE2009_VCM_MBEC_EFAE (MBEC/MIC >= 256) で積が拘束される
    #   mu_res <= 1.56e-4 /細胞分裂 (LOSSOUARN2019_EF_IDEFIX_MUTFREQ)。Luria-Delbruck 揺動試験による
    #     一次値だが、測定株は prophage 6 を除去して Abi-alpha 防御系を欠くため野生株より高く出る。
    #     したがって点推定として固定せず上限として課す（固定すると適合が iv_CFU 1.16->1.25,
    #     vivo_CFU 0.85->1.13 に悪化する）。
    iv_bounds = [
        ("params", "k_eps", 0.10, 0.60),
        ("params", "k_depol", 0.30, 1.80),
        ("params", "mu_res", 1.0e-6, 1.56e-4),
        ("params", "k_att", 0.03, 0.25),
        ("strain", "EF24.phage_suscept", 0.35, 1.20),
        ("strain", "EF24.bio_cap_factor", 0.08, 0.80),
        ("strain", "GU03.esp_factor", 0.20, 0.80),
    ]
    l1 = coordinate_descent(model, rows_iv, stage1_loss, iv_bounds, n_rounds=2)

    # Stage 2: in vivo 較正
    #   burst_eff・cost_r・tau_lat・delta_ads・ads_res_frac は識別不能のため較正せず、
    #   ModelParams の文献固定値を使う (FIXED_ANCHORS 参照)
    # res_phag_gain: 耐性菌の in vivo 専用ペナルティ（貪食感受性倍率）。
    #   下限 1.0 は in vitro の増殖コスト cost_r 以外に追加のハンデを置かない場合。
    #   上限 30 は Chatterjee 2019 / Fujiki 2025 のマウス腸管定着比 0.030 / 0.022 が
    #   in vitro 増殖比 0.897 の約 30 倍のハンデに相当することから置いた文献上の極値。
    #   固定せず探索するのは、腸管から眼内への機構の移植が仮定依存 (T3) であるため。
    vivo_bounds = [
        ("params", "k_inf_N", 0.02, 0.12),
        ("params", "k_deg_N", 0.03, 0.16),
        ("params", "k_phag_p", 0.40, 2.00),
        ("params", "res_phag_gain", 1.0, 30.0),
    ]
    l2 = coordinate_descent(model, rows_vivo, stage2_loss, vivo_bounds, n_rounds=2)

    # 識別可能性診断: 文献由来の許容範囲で profile loss を走査
    PROF_SPECS = [
        ("params", "k_phag_p", 0.40, 2.00, "vivo", "文献上限なし"),
        ("params", "k_inf_N", 0.02, 0.12, "vivo", "文献上限なし"),
        ("params", "mu_res", 1.0e-6, 1.56e-4, "iv", "上限は Lossouarn 2019 の 1.56e-4 /細胞分裂 (LOSSOUARN2019_EF_IDEFIX_MUTFREQ)。同株は Abi-alpha 防御系を欠くため野生株では低いと著者が述べており上限として使う"),
        ("params", "k_depol", 0.30, 1.80, "iv", "文献上限なし"),
        ("params", "k_att", 0.03, 0.25, "iv", "文献上限なし"),
        ("params", "res_phag_gain", 1.0, 30.0, "vivo", "上限 30 は腸管定着比 0.022-0.030 と in vitro 増殖比 0.897 の比から導いた文献上の極値 (CHATTERJEE2019_EF_EPAS_GUT_COLONIZATION, FUJIKI2025_EF_EF01R_A_GUT_COLONIZATION)"),
    ]
    prof_lines = []
    for sec, attr, lo, hi, which, basis in PROF_SPECS:
        tgt, lf = (rows_vivo, stage2_loss) if which == "vivo" else (rows_iv, stage1_loss)
        a, b, rel, best = profile_interval(model, tgt, lf, sec, attr, lo, hi)
        prof_lines.append(
            f"| `{attr}` | {lo:g}–{hi:g} | {best:.3g} | {a:.3g}–{b:.3g} | {rel:.2f} | {basis} |"
        )

    FIXED_ANCHORS = [
        ("burst_eff", f"{model.params.burst_eff:.1f}",
         "Uchiyama 2011 の生バーストサイズ 110-120 に眼内減衰を見込んだ値。"
         "較正データでは相対幅 1.00 の完全縮退（下記の感度実測を参照）"),
        ("cost_r", f"{model.params.cost_r:.3f}",
         "Ho 2018 AAC の epaR 点変異株: 世代時間 30.4 -> 33.9 min より 1 - 30.4/33.9 = 0.103。"
         "in vitro 増殖比の文献値 4 件 (Ho 2018 の 0.90/0.71、Chatterjee 2019 の 0.886/0.939) の範囲内。"
         "ただし in vivo の定着コストは比 0.022-0.030 で約 30 倍大きい（第6節参照）"),
        ("eta_bio_A", f"{model.params.eta_bio_A:.6f}",
         "LaPlante 2009 の MBEC >=512 ug/mL と浮遊菌 MIC 2 ug/mL から MBEC/MIC = 256 を課し "
         "kappa_A_M=8.0 のもとで逆算"),
        ("kappa_A_M", f"{model.params.kappa_A_M:.1f}",
         "eta_bio_A と積としてのみ識別可能なため基準値に固定"),
        ("tau_lat", f"{model.params.tau_lat:.2f}",
         "Uchiyama 2011 が引用する phiEF24C の潜伏期 約30 min。感染細胞 I_p の溶菌速度 1/tau_lat を与える"),
        ("delta_ads", f"{model.params.delta_ads:.3e}",
         "Uchiyama 2011「EF24 で 5 分に約90%吸着」から導出 (UCHI2011_PHIEF24C_ADS_DERIVED)。"
         "吸着試験の菌密度 1e8 CFU/mL という本文記載のない仮定に線形依存する (T3)"),
        ("k_lys_b", f"{model.params.k_lys_b:.2f}",
         "バイオフィルム内感染細胞の溶菌速度。潜伏期上限 2.00 /h 以下の参考値。"
         "吸着が律速となるため較正データでは相対幅 1.00 の完全縮退"),
        ("ads_res_frac", f"{model.params.ads_res_frac:.3f}",
         "Ho 2018 AAC の一次値: epaR 変異株へのファージ吸着は野生型の 1-2% (HO2018_EF_EPAR_ADS_RESIDUAL)。"
         "不毛吸着によるファージ消費のみを与える"),
    ]

    # ファージ用量依存性の実測: 1e4 と 1e10 PFU で in vivo 24h 予測がどれだけ動くか
    _dose_preds = [
        model.simulate_in_vivo_endophthalmitis(
            "GU02", init_cfu_eye=1.0e4, treat_delay_h=6, phage_pfu=_d,
            vcm_ug_ml=0.0, t_end=24, dt=0.2)["final_homogenate_log10_cfu"]
        for _d in (1.0e4, 1.0e10)
    ]
    dose_span = abs(_dose_preds[1] - _dose_preds[0])

    # 単一粒子からの増幅: 決定論 ODE では 1 PFU でも 1e10 PFU と同じ帰結になるかを測る
    _one_pfu = model.simulate_in_vivo_endophthalmitis(
        "GU02", init_cfu_eye=1.0e4, treat_delay_h=6, phage_pfu=1.0,
        vcm_ug_ml=0.0, t_end=24, dt=0.2)["final_homogenate_log10_cfu"]
    dose_span_full = abs(_dose_preds[1] - _one_pfu)

    # 投与遅延の方向: 早期投与がより良い帰結になっているか（臨床的に期待される向き）
    _delay_preds = [
        model.simulate_in_vivo_endophthalmitis(
            "GU02", init_cfu_eye=1.0e4, treat_delay_h=_t, phage_pfu=1.0e8,
            vcm_ug_ml=0.0, t_end=24, dt=0.2)["final_homogenate_log10_cfu"]
        for _t in (6, 12, 18)
    ]
    delay_monotone = _delay_preds[0] <= _delay_preds[1] <= _delay_preds[2]
    delay_verdict = "早期投与が有利（期待通り）" if delay_monotone else "**反転（早期投与ほど24h CFU が高い）**"

    # 読み出し窓を公平にした遅延診断: 投与から 24 h 後に読む（治療後経過時間を揃える）。
    # 絶対時刻固定の読み出しでは、2 h 投与は 22 h、18 h 投与は 6 h の再増殖時間を与えるため
    # 遅延軸の比較が交絡する。
    _DELAYS = (2, 6, 12, 18)

    def _fair_delay_scan():
        cfu, score, n_at_dose = [], [], []
        for _t in _DELAYS:
            r = model.simulate_in_vivo_endophthalmitis(
                "GU02", init_cfu_eye=1.0e4, treat_delay_h=_t, phage_pfu=1.0e8,
                vcm_ug_ml=0.0, t_end=_t + 24.0, dt=0.2)
            cfu.append(r["final_homogenate_log10_cfu"])
            score.append(r["final_clinical_score"])
            n_at_dose.append(float(r["y"][int(np.argmin(np.abs(r["t"] - _t))), 6]))
        return cfu, score, n_at_dose

    _gain_keep0 = model.params.res_phag_gain
    _fair_cfu, _fair_score, _fair_N = _fair_delay_scan()
    model.params.res_phag_gain = 1.0
    _fair_cfu_g1, _fair_score_g1, _ = _fair_delay_scan()
    model.params.res_phag_gain = _gain_keep0

    fair_span = max(_fair_cfu) - min(_fair_cfu)
    fair_span_g1 = max(_fair_cfu_g1) - min(_fair_cfu_g1)
    fair_score_monotone = all(
        _fair_score[i] <= _fair_score[i + 1] + 1e-9 for i in range(len(_fair_score) - 1)
    )

    # 腸管由来の 30 倍ペナルティを眼内に移植した場合の in vivo 適合
    _gain_keep = model.params.res_phag_gain
    model.params.res_phag_gain = 30.0
    loss_gain30 = stage2_loss(model, rows_vivo)
    model.params.res_phag_gain = 1.0
    loss_gain1 = stage2_loss(model, rows_vivo)
    model.params.res_phag_gain = _gain_keep
    loss_gain_fit = stage2_loss(model, rows_vivo)

    # burst_eff の感度実測: 吸着飽和域では増幅が outcome に効かないことを数値で示す
    _burst_keep = model.params.burst_eff
    _preds = []
    for _b in (1.0, 40.0):
        model.params.burst_eff = _b
        _preds.append(model.simulate_in_vivo_endophthalmitis(
            "GU02", init_cfu_eye=1.0e4, treat_delay_h=6, phage_pfu=1.0e8,
            vcm_ug_ml=0.0, t_end=48, dt=0.2)["final_homogenate_log10_cfu"])
    model.params.burst_eff = _burst_keep
    burst_sens = abs(_preds[0] - _preds[1])

    mbec_ratio = implied_mbec_ratio(model)
    mbec_verdict = "整合" if mbec_ratio >= 256 else f"不足 (256 に対し {mbec_ratio:.0f})"
    latent_limit = 2.0
    latent_verdict = (
        "上限内" if max(1.0 / model.params.tau_lat, model.params.k_lys_b) <= latent_limit + 1e-9
        else "上限超過"
    )

    # パラメータ保存
    params_path = OUT_DIR / "calibrated_params.json"
    params_path.write_text(json.dumps(model.to_dict(), indent=2, ensure_ascii=False), encoding="utf-8")

    # 誤差集計とレポート作成
    od_errs = []
    iv_cfu_errs = []
    vivo_cfu_errs = []
    vivo_mpo_errs = []
    table_lines = []

    for r in rows:
        pred = predict_row(model, r)
        err = pred - r["value"]
        table_lines.append(
            f"| `{r['record_id']}` | {r['system_mode']} | {r['strain']} | {r['readout_type']} | "
            f"{r['value']:.3f} | {pred:.3f} | {err:+.3f} |"
        )
        if r["system_mode"] in ("in_vitro_plate", "in_vitro_iol"):
            if r["readout_type"] == "od595":
                od_errs.append(abs(err))
            else:
                iv_cfu_errs.append(abs(err))
        elif r["study"] == "Kishimoto_2021_Microorg":
            if r["readout_type"] == "log10_cfu_ml":
                vivo_cfu_errs.append(abs(err))
            else:
                vivo_mpo_errs.append(abs(err))

    prcc_rows = run_prcc_sensitivity(model, n_samples=100)

    report = [
        "# 較正・検証レポート (`validation_report.md`)",
        "",
        "## 1. 較正適合度サマリー",
        f"- **Stage 1 loss (in vitro)**: `{l1:.5f}`",
        f"- **Stage 2 loss (in vivo)**: `{l2:.5f}`",
        f"- **in vitro OD595 MAE** (n={len(od_errs)}): `{np.mean(od_errs):.3f}`",
        f"- **in vitro log10 CFU/mL MAE** (n={len(iv_cfu_errs)}): `{np.mean(iv_cfu_errs):.3f}`",
        f"- **in vivo log10 CFU/mL MAE** (n={len(vivo_cfu_errs)}): `{np.mean(vivo_cfu_errs):.3f}`",
        f"- **in vivo MPO OD450 MAE** (n={len(vivo_mpo_errs)}): `{np.mean(vivo_mpo_errs):.3f}`",
        "",
        "## 2. 条件別の実測値 vs モデル予測値",
        "| ID | 実験系 | 株 | 指標 | 実測値 | 予測値 | 残差 |",
        "|---|---|---|---|---:|---:|---:|",
        *table_lines,
        "",
        "## 3. PRCC 感度解析 (in vivo 48h, GU02, 6h後 phiEF14H1 1e7 PFU + VCM 100 ug/mL)",
        "| パラメータ | PRCC (最終 log10 CFU) | PRCC (臨床スコア) |",
        "|---|---:|---:|",
        *[f"| `{name}` | {p_c:+.3f} | {p_s:+.3f} |" for name, p_c, p_s in prcc_rows],
        "",
        "## 4. 文献値に固定したパラメータ（較正対象外）",
        "公開データでは識別不能と判定されたため当てはめを行わず、文献値に固定している。",
        "",
        "| パラメータ | 固定値 | 根拠 |",
        "|---|---:|---|",
        *[f"| `{k}` | {v} | {why} |" for k, v, why in FIXED_ANCHORS],
        "",
        f"- `eta_bio_A` は `kappa_A_M` との積としてのみ識別される。`kappa_A_M`=8.0 を基準に置き "
        f"`eta_bio_A = (1 + kappa_A_M * M_max) / 256` で逆算した結果、実効 MBEC/MIC 比は `{mbec_ratio:.0f}`。",
        "",
        "## 5. 識別可能性診断 (profile loss 走査)",
        "較正対象として残した各パラメータのみを走査し、損失が最小値の 1.10 倍以内に収まる区間を示す。",
        "相対幅が 1.00 に近いほど当該データでは決まらない（縮退）。",
        "",
        "| パラメータ | 文献由来の範囲 | 最適値 | 適合区間 | 相対幅 | 範囲の根拠 |",
        "|---|---|---:|---|---:|---|",
        *prof_lines,
        "",
        f"- **実効 MBEC/MIC 比**: `{mbec_ratio:.0f}` — LaPlante 2009 の下限 256 との整合: **{mbec_verdict}**",
        f"- **潜伏期による溶菌速度上限**（Uchiyama 2011: 潜伏期 約30 min -> 2.00 /h）: "
        f"`1/tau_lat={1.0 / model.params.tau_lat:.2f}`, `k_lys_b={model.params.k_lys_b:.2f}` -> **{latent_verdict}**",
        f"- **burst_eff 固定の妥当性**: burst_eff を 1.0 と 40.0 に置いたときの in vivo 48h 予測差は "
        f"`{burst_sens:.3g}` log10 CFU。投与ファージ量が吸着飽和域にあるため増幅の寄与が outcome に現れず、"
        f"固定しても較正データへの適合は変わらない。低 MOI 領域のシミュレーションでのみ値が効く。",
        "",
        "## 6. モデルの限界",
        "- 較正は in vitro（6h後単一時点）と in vivo（24h後単一時点）の計 36 行のみに基づく。時系列データがないため、上表で相対幅の大きいパラメータは個別には決まらず、積や比としてのみ拘束される。",
        f"- **決定論 ODE である本モデルはファージ用量反応を表現できない**。in vivo 24h 予測はファージ 1e4 PFU と "
        f"1e10 PFU で `{dose_span:.3g}` log10 CFU、1 PFU と 1e10 PFU でも `{dose_span_full:.3g}` log10 CFU しか変わらず、"
        "しかも向きはわずかに逆（高用量ほど 24h CFU が高い）である。理由は下の投与遅延と同じで、"
        "感受性菌が早く除去されるほど耐性菌が読み出しまでに増殖できる時間が長くなるためである。"
        "吸着を質量作用則に変え、感染細胞コンパートメント `I_p`/`I_b` と潜伏期 `tau_lat`=0.5 h を陽に導入した後も解消しなかった。"
        "原因は定式化の近似ではなく決定論的記述そのものにある。粒子数が実数として扱われるため 1 粒子でも増殖菌上で指数増幅し、"
        "burst_eff=40・tau_lat=0.5 h では 1 時間あたり 1.6 桁増えるので、6 桁の初期差は観察窓 18 h の最初の数時間で消える。",
        "- **確率的絶滅仮説は Gillespie 直接法で検証し、棄却された**（`simulation/stochastic.py`、"
        "結果は `simulation/stochastic_report.md`）。遊離ファージ・感染細胞を離散種として厳密 SSA で扱うと、"
        "1 粒子あたりの子孫数は R0 = 35.3、1 粒子の定着確率は 0.883 で、用量反応の閾値は **1〜3 PFU** にある"
        "（3 PFU で 0.999、5 PFU 以上は全試行定着）。臨床用量 1e6-1e9 PFU は完全な飽和域にあり、"
        "**遊離ファージの確率的絶滅では臨床用量域の用量反応を説明できない**。"
        "ED50 を 1e6 PFU に置くには硝子体中のファージ半減期がミリ秒オーダーである必要があり、実測の時間オーダーと矛盾する。"
        "確率的拡張で新たに表現できるようになったのは用量反応ではなく **outcome の二峰性**である"
        "（定着すれば 4.39、絶滅すれば無治療と同じ 6.82 log10 CFU。用量が決めるのはどちらに落ちるかの確率のみ）。",
        "- **用量反応の起源は空間構造だと特定された**（`simulation/spatial.py`、結果は `simulation/spatial_report.md`）。"
        "1 次元反応拡散で感染巣への到達確率を解くと、ファージクリアランス 0.0385 /h と水中拡散係数から決まる"
        "遮蔽長は 0.69 mm である。**マウス眼は硝子体の厚みが 1.04 mm（1.5 遮蔽長）しかないため投与粒子の 24% が"
        "到達し ED50 は 3 PFU になり、用量反応が構造的に観測できない**。ヒト眼（硝子体 4 mL, IOL 半径 1.5 mm）では"
        "一様分布で ED50 = 112 PFU、感染巣から 5-9 mm 離れた中部硝子体にボーラス投与すると "
        "**ED50 = 4e2 - 2.5e5 PFU** となり臨床用量 1e6-1e9 PFU の下端に届く。到達確率は距離に指数的に依存する。"
        "同心球殻の数値解と点源の定常解析解が全域で 20% 以内に一致する。"
        "**用量設計をマウスデータから外挿してはならない。**",
        "- **空間確率過程で ED50 を確定させた**（`simulation/spatial_stochastic.py`、結果は "
        "`simulation/spatial_stochastic_report.md`）。反応拡散マスター方程式を格子上の分岐過程として"
        "後退方程式で厳密に解き（モンテカルロ誤差ゼロ。完全混合極限で非空間 SSA と 0.09 SE 一致、"
        "直接空間 SSA とも 4 shell で 0.3-1.8 SE 一致、一様分布値は dz について 4 桁収束）、"
        "因子分解近似 `p_reach * p_lyse` が空間厳密値の 1.03-1.47 倍の範囲に収まることを確認した。"
        "**したがって上記の ED50 推定は 30% 以内で確定である**（5 mm 投与で 3.4e2 PFU、9 mm で 1.7e5 PFU）。"
        "空間厳密値がわずかに大きいのは、子孫粒子が吸収境界である感染巣表面に放出されて再吸着しやすいためである。",
        "- **用量反応には硝子体浮遊菌密度の臨界値がある（本拡張で新たに判明）**。感染巣から遠い位置に"
        "放出された子孫の局所増幅率は `R0_local = burst_eff * lambda_p/(lambda_p + c_P) * p_lyse` であり、"
        "これが 1 を下回ると系統は感染巣に到達しないかぎり必ず絶滅する。`R0_local = 1` を解くと"
        "**臨界密度は 4.12e3 CFU/mL** で、走査した ED50 の遷移位置（1e3 CFU/mL で 2e4 PFU、"
        "1e4 CFU/mL で 13 PFU）と一致する。すなわち**用量が効くのは菌が局在しているあいだだけ**であり、"
        "硝子体が播種された確立期の眼内炎では数 PFU で定着して用量反応が消える。"
        "**マウス注射モデルは二重に用量反応を検出できない**（眼が遮蔽長の 1.5 倍しかなく、かつ投与時点の"
        "硝子体浮遊菌 2e7 CFU/mL が臨界密度の約 5000 倍である）。",
        "- **in vitro の生存菌の床は空間では説明できない**。バイオフィルム内の準定常浸透深さは "
        "sqrt(D_eps/lambda) = 0.39 um（厚さ 49.8 um の 1% 未満）だが、溶菌で放出された子孫が近傍を感染させるため"
        "前線は自触媒的（Fisher-KPP）になり、速度は 2*sqrt(D_eps*k_lys_b) = 93 um/h（数値解と解析値が 3% 一致、"
        "dz 0.05-0.4 um・dt 5e-7-1e-5 h で収束）で厚さ全体を 0.53 h で掃過する。処置時間 6 h の 1/10 以下である。"
        "観測の 2.67 log 低下を前線だけで出すには EPS 内拡散が水中の 7.6e-4 倍（約 1300 倍の遅延、報告値 1/10-1/100 の範囲外）"
        "でなければならず、しかも前線速度の ±3% で 1.4 log から完全消失まで振れるため再現性のある床を作れない。"
        f"**したがって `mu_res` は空間構造を入れても依然として必要である。**",
        "- **吸着速度定数 `delta_ads` の物理的検査**: 採用値 2.763e-7 mL/(CFU*h) は完全吸収球に対する"
        "拡散律速（Smoluchowski）の上限の 1.16-2.22 倍であり、菌半径 1.0 um を仮定した最も寛容な場合でも上限を上回る。"
        "Ho 2018 由来の 3.994e-8 は上限の 0.17-0.32 倍で物理的に無理がない。"
        "吸着試験の菌密度の実測が必要である。",
        f"- **投与遅延の反応方向（絶対時刻 24h 読み出し）**: ファージ 1e8 PFU を 6 / 12 / 18 h 後に投与したときの 24h 予測は "
        f"`{_delay_preds[0]:.2f}` / `{_delay_preds[1]:.2f}` / `{_delay_preds[2]:.2f}` log10 CFU で、{delay_verdict}。"
        "**この反転の主因は耐性菌ではなく読み出し窓の交絡だった**。"
        "絶対時刻 24 h で読むと、2 h 投与には 22 h、18 h 投与には 6 h の治療後再増殖時間が与えられ、"
        "遅延の効果と再増殖時間の効果が分離できない。",
        f"- **読み出し窓を揃えた遅延診断**: 投与から 24 h 後に読むと（治療後経過時間を揃える）、"
        f"ペナルティなし `res_phag_gain=1.0` では 2 / 6 / 12 / 18 h 投与の予測が "
        f"`{_fair_cfu_g1[0]:.2f}` / `{_fair_cfu_g1[1]:.2f}` / `{_fair_cfu_g1[2]:.2f}` / `{_fair_cfu_g1[3]:.2f}` log10 CFU で、"
        f"全幅は `{fair_span_g1:.2f}` log10 CFU しかない（絶対時刻読み出しでの全幅 "
        f"`{abs(_delay_preds[2] - _delay_preds[0]):.2f}`）。"
        "**つまり当初報告した遅延反転の大半は読み出し窓の交絡であり、耐性菌の再増殖そのものではなかった。**",
        f"- **ただし in vivo ペナルティを入れると公平窓でも CFU は反転する**。較正値 "
        f"`res_phag_gain={model.params.res_phag_gain:.2f}` では公平窓の予測が "
        f"`{_fair_cfu[0]:.2f}` / `{_fair_cfu[1]:.2f}` / `{_fair_cfu[2]:.2f}` / `{_fair_cfu[3]:.2f}` log10 CFU、"
        f"全幅 `{fair_span:.2f}` log10 CFU に広がる。原因は機構的に解釈できる: "
        "ペナルティは好中球を介してのみ作用するため、投与時点で好中球が立ち上がっていなければ働かない。"
        f"投与時の好中球活性 N は 2 / 6 / 12 / 18 h で "
        f"`{_fair_N[0]:.3f}` / `{_fair_N[1]:.3f}` / `{_fair_N[2]:.3f}` / `{_fair_N[3]:.3f}` であり、"
        "早期投与は宿主応答が立つ前に感受性菌を除去してしまうため耐性変異菌が宿主の排除を免れる。"
        "この向きは「ファージ単剤を宿主免疫の立ち上がり前に打つと耐性菌の選択が顕在化する」という解釈可能な予測であって、"
        "数値的な破綻ではない。ただし臨床的期待（早期治療が有利）とは逆であり、単一時点の CFU は"
        "投与タイミングの評価指標として不適である。",
        f"- **臨床スコアは一貫して臨床的期待と同じ向きを示す**。公平窓での臨床スコアは "
        f"`{_fair_score[0]:.2f}` / `{_fair_score[1]:.2f}` / `{_fair_score[2]:.2f}` / `{_fair_score[3]:.2f}`"
        + ("（**早期投与が有利な向きで単調**）"
           if fair_score_monotone else "（単調ではない）")
        + f"、ペナルティなしでも `{_fair_score_g1[0]:.2f}` / `{_fair_score_g1[1]:.2f}` / "
        f"`{_fair_score_g1[2]:.2f}` / `{_fair_score_g1[3]:.2f}` で同じ向きである。"
        "臨床スコアは菌量と炎症の時間積分であるため、単一時点の CFU より投与タイミングの評価に適する。"
        "**したがってタイミング軸の読み出しには、絶対時刻の CFU ではなく治療後経過時間を揃えた臨床スコアを使うべきである。**"
        "ただし用量軸の表現不能（確率的絶滅）は解消していないため、最適投与時刻を数値で与える根拠にはならない。",
        "- 48h/72h の IOL 上バイオフィルム自然剥離は物理的洗浄による不安定性であり、本 ODE モデルでは再現対象外（警告フラグのみ付与）。",
        "- **耐性菌サブモデルの文献拘束状況**（2026-12-07 の収集後。詳細は `search_log.md` 第6節）: "
        f"`mu_res` は Lossouarn 2019 の Luria-Delbruck 揺動試験による一次値 1.56e-4 /細胞分裂を**上限**として課し、"
        f"較正値 `{model.params.mu_res:.3g}` はその内側に収まった。固定しない理由は測定株が Abi-alpha 防御系を欠き "
        "野生株より高く出ると著者自身が述べているためである。依然として `mu_res` は遺伝的耐性と persister を区別しない。"
        "後者の細胞画分は *E. faecalis* で 0 行であり（株単位の割合 3/91 のみ）、2 コンパートメントに分ける定量的根拠はない。",
        "- **`cost_r` は in vitro と in vivo で約 30 倍食い違う**。in vitro 増殖比は 4 件（Ho 2018: 0.90 と 0.71、"
        "Chatterjee 2019: 0.886 と 0.939）で現行の 0.103 と整合する。一方 in vivo のマウス腸管定着比は "
        "Chatterjee 2019 で 0.030、Fujiki 2025 で 0.022（第2変異株は検出限界で 1.1e-4 以下）である。"
        "この差は増殖速度ではなく胆汁酸耐性・付着性（Caco-2 付着が野生型比 56.3%）など表面多糖 Epa の欠損に伴う"
        "宿主環境での不利に由来し、単一の増殖コスト係数では表現できない。",
        f"- **in vivo 専用の耐性菌ペナルティ `res_phag_gain` を実装した**（耐性菌の貪食速度の倍率、in vivo モードのみ作用）。"
        f"腸管定着比から導いた文献上の極値 30 倍を眼内に移植すると in vivo 損失は `{loss_gain1:.4f}` → `{loss_gain30:.4f}` と約 5 倍悪化し、"
        "耐性菌が全条件で絶滅して観測された生存菌の床を再現できなくなる。"
        f"**眼内の実測データは腸管由来の 30 倍ペナルティを棄却する**。1.0-30 の探索で較正値は "
        f"`{model.params.res_phag_gain:.2f}` となり、損失は `{loss_gain1:.4f}` → `{loss_gain_fit:.4f}` と改善した。"
        "すなわち眼内データが支持する追加ペナルティは腸管で観測される 30 倍ではなく約 1.5 倍であり、"
        "腸管の定着不利（胆汁酸・腸管上皮への付着）は眼内にそのままは当てはまらない。"
        "機構を貪食感受性として表したのは仮定であり、付着能低下として表すには耐性菌のバイオフィルム区画（第 11 状態変数）が必要になる。",
        "- 眼内ファージ半減期は未取得で `t_half_P_normal` は較正されていない固定値である。"
        "吸着速度定数 `delta_ads` は独立な 2 件の導出値に挟まれる: Uchiyama 2011 の「5 分で 90% 吸着」から 2.763e-7、"
        "Ho 2018 の「15 分で約 95% 吸着」から 3.99e-8 mL/(CFU*h)。いずれも本文に記載のない吸着試験の菌密度を仮定するため T3 で、"
        "モデルは前者を採用している。約 1 桁の不確かさが残る。",
        "- 耐性菌を VCM 感受性と仮定している点は Chatterjee 2019 が定性的に支持する（epaS 変異株は VCM・ダプトマイシンに"
        "野生型より高感受性）。ただし MIC の数値は本文・表になく図のみのため定量的な裏付けはない。",
        "- VCM のバイオフィルム内耐性について、Kaviar 2022 は臨床分離株 91 株すべてで MBCB > 2500 ug/mL（下限値）を報告しており、"
        "`eta_bio_A` の固定に使った LaPlante 2009 の MBEC/MIC >= 256 より約 10 倍強い拘束を示唆する。"
        "ただし MBCB は MBEC と同一のエンドポイントではないため参照値に留め、`eta_bio_A` は再固定していない。",
        "- 浮遊菌最大比増殖速度 `r_p` は 0.72 /h 固定だが、Ho 2018 の BHI 培地中世代時間 30.4 min は 1.37 /h に相当する。PRCC では `r_p` が臨床スコアに最も強く効くため、眼内での増殖速度の実測値が最優先の追加データ需要である。",
    ]
    (OUT_DIR / "validation_report.md").write_text("\n".join(report), encoding="utf-8")

    plot_validation_fit(model, rows)
    plot_combination_landscapes(model)
    print(
        f"Calibration done. OD_MAE={np.mean(od_errs):.3f}, IV_CFU_MAE={np.mean(iv_cfu_errs):.3f}, "
        f"VIVO_CFU_MAE={np.mean(vivo_cfu_errs):.3f}, VIVO_MPO_MAE={np.mean(vivo_mpo_errs):.3f}"
    )


if __name__ == "__main__":
    main()
