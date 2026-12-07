"""
Phase 2: Tier 0 実測値（delta_ads, t_half, D_eff）から
Tier A（用量ラダー・ED50）および Tier B1（臨界密度・介入時間窓）を
自動再算出する Go/No-Go 再計算ゲートスクリプト。

使用例:
  python simulation/tier0_gate.py
  python simulation/tier0_gate.py --delta-ads 4.0e-8 --t-half 12.0 --deff-mult 1.5 --species rabbit
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

PARAMS_JSON = Path(__file__).resolve().parent / "calibrated_params.json"
D_WATER_CM2_H = 1.82e-4  # ファージ水中拡散係数 (cm^2/h)
P_LYSE = 0.883           # 1 粒子吸着後の初回溶菌確率

SPECIES_GEOM = {
    "mouse":  {"vol_ml": 0.01,  "a_mm": 0.3, "d_mm": 0.99},
    "rabbit": {"vol_ml": 1.5,   "a_mm": 1.5, "d_mm": 4.59},
    "human":  {"vol_ml": 4.0,   "a_mm": 1.5, "d_mm": 6.10},
}


def compute_gate(
    delta_ads: float,
    t_half_h: float,
    deff_mult: float,
    burst_eff: float,
    species: str = "rabbit",
    d_mm_override: float | None = None,
) -> dict:
    geom = SPECIES_GEOM[species]
    a_mm = geom["a_mm"]
    d_mm = d_mm_override if d_mm_override is not None else geom["d_mm"]

    k_clear = math.log(2.0) / t_half_h  # 1/h
    d_eff = D_WATER_CM2_H * deff_mult
    ell_mm = math.sqrt(d_eff / k_clear) * 10.0  # 遮蔽長 (mm)

    # 臨界浮遊菌密度 B_crit (局所 R0 = 1)
    b_crit = k_clear / (delta_ads * (burst_eff * P_LYSE - 1.0))

    # 局在期 (Bp < B_crit) の 1 粒子定着確率と ED50
    d_eff_mm = max(a_mm, d_mm)
    p_reach = (a_mm / d_eff_mm) * math.exp(-(d_eff_mm - a_mm) / ell_mm)
    p1 = max(1e-15, min(1.0, p_reach * P_LYSE))
    ed50 = math.log(2.0) / p1
    ed10 = -math.log(0.9) / p1
    ed90 = -math.log(0.1) / p1

    # Tier A Stage 1 ラダー (ED50 中心 ±2 log, 1 log 刻み)
    center_exp = round(math.log10(max(1.0, ed50)), 1)
    tier_a_ladder = [10.0 ** (center_exp + step) for step in (-2, -1, 0, 1, 2)]

    # Tier B1 接種密度ラダー (0.1x, 1x, 10x B_crit)
    tier_b1_densities = [0.1 * b_crit, b_crit, 10.0 * b_crit]

    # Go/No-Go 判定: ED50 が実用測定域 (10 - 1e10 PFU) に収まるか
    measurable = 10.0 <= ed50 <= 1.0e10

    return {
        "inputs": {
            "species": species,
            "delta_ads_ml_per_cfu_h": delta_ads,
            "t_half_h": t_half_h,
            "deff_mult_vs_water": deff_mult,
            "d_mm": d_mm,
        },
        "derived": {
            "screening_length_mm": round(ell_mm, 3),
            "B_crit_cfu_ml": b_crit,
            "p_reach": p_reach,
            "p1_establish": p1,
            "ED10_pfu": ed10,
            "ED50_pfu": ed50,
            "ED90_pfu": ed90,
        },
        "design": {
            "tier_a_stage1_ladder_pfu": tier_a_ladder,
            "tier_b1_densities_cfu_ml": tier_b1_densities,
            "tier_b1_dose_ed10_pfu": ed10,
            "tier_b2_dose_ed50_pfu": ed50,
        },
        "go_no_go": {
            "dose_response_measurable": measurable,
            "note": (
                "GO: ED50 は測定可能域内。上記ラダーで Tier A/B へ移行可能。"
                if measurable
                else "NO-GO: ED50 が測定可能域外（<10 PFU なら距離拡大・種変更、>1e10 PFU なら近位投与が必要）。"
            ),
        },
    }


def main() -> None:
    cfg = json.loads(PARAMS_JSON.read_text(encoding="utf-8"))
    p = cfg["params"]

    parser = argparse.ArgumentParser(description="Tier 0 再計算ゲート")
    parser.add_argument("--delta-ads", type=float, default=p["delta_ads"])
    parser.add_argument("--t-half", type=float, default=p["t_half_P_normal"])
    parser.add_argument("--deff-mult", type=float, default=1.0)
    parser.add_argument("--species", choices=list(SPECIES_GEOM), default="rabbit")
    parser.add_argument("--d-mm", type=float, default=None)
    args = parser.parse_args()

    res = compute_gate(
        delta_ads=args.delta_ads,
        t_half_h=args.t_half,
        deff_mult=args.deff_mult,
        burst_eff=p["burst_eff"],
        species=args.species,
        d_mm_override=args.d_mm,
    )
    print(json.dumps(res, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
