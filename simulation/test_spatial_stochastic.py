"""空間確率過程拡張（RDME の分岐過程解）の自動検証テスト。"""

from __future__ import annotations

import math
from pathlib import Path
import sys
import unittest

import numpy as np

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from simulation.model import BiofilmEndophthalmitisModel
from simulation.spatial import EyeGeometry, Grid, reach_probability
from simulation.spatial_stochastic import (
    LatticeRates,
    build_lattice,
    critical_planktonic_density,
    ed50_from_p1,
    extinction_probabilities,
    p_est_at_radius,
    p_est_uniform,
    spatial_ssa_p_est,
)
from simulation.stochastic import PhageSSA, background_at

PARAMS_JSON = Path(__file__).resolve().parent / "calibrated_params.json"


def _model() -> BiofilmEndophthalmitisModel:
    return BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)


def _well_mixed_rates(model: BiofilmEndophthalmitisModel, ssa: PhageSSA) -> LatticeRates:
    """単一 shell・ホップ無しの格子（完全混合極限）。"""
    g = Grid(faces=np.array([0.0, 1.0]), geometry="slab", area=1.0)
    return LatticeRates(
        grid=g, hop_in=np.zeros(1), hop_out=np.zeros(1),
        a_focus=np.zeros(1), a_plank=np.array([ssa.lam_p]),
        k_clear=ssa.c_P, k_lys_b=model.params.k_lys_b, d_Ib=0.0,
        lys_p=ssa.lys_p, d_Ip=ssa.d_Ip, beta=model.params.burst_eff,
    )


class TestBackwardEquation(unittest.TestCase):

    def test_01_well_mixed_limit_matches_the_nonspatial_ssa(self) -> None:
        """完全混合極限で `simulation/stochastic.py` の直接 SSA と一致すること。

        空間ソルバの反応速度と後退方程式の両方を、独立に書かれた非空間 SSA で検証する。
        """
        model = _model()
        bg = background_at(model, "GU02", treat_delay_h=6.0)
        ssa = PhageSSA(model, model.strains["GU02"], bg)
        ssa.lam_b = 0.0
        ssa.lam_r = 0.0
        p_ssa, se, _ = ssa.establishment_prob(1, reps=8000, seed=21)
        res = extinction_probabilities(_well_mixed_rates(model, ssa))
        self.assertLess(abs(res["p_est"][0] - p_ssa), 4.0 * se)

    def test_02_probabilities_stay_in_the_unit_interval(self) -> None:
        """絶滅確率が [0, 1] に収まり収束すること。"""
        model = _model()
        r = build_lattice(model, model.strains["GU02"],
                          EyeGeometry("human", 4.0, 0.15), dz_min_cm=1.0e-2)
        res = extinction_probabilities(r)
        self.assertTrue(res["converged"])
        self.assertTrue(np.all(res["u"] >= 0.0) and np.all(res["u"] <= 1.0))

    def test_03_establishment_prob_decays_with_distance(self) -> None:
        """定着確率が感染巣からの距離について単調減少すること。"""
        model = _model()
        r = build_lattice(model, model.strains["GU02"],
                          EyeGeometry("human", 4.0, 0.15), dz_min_cm=5.0e-3)
        res = extinction_probabilities(r)
        pe = res["p_est"]
        self.assertTrue(np.all(np.diff(pe) < 0.0), "p_est が単調減少でない")

    def test_04_direct_spatial_ssa_matches_the_backward_equation(self) -> None:
        """同一格子で直接空間 SSA と後退方程式が一致すること。"""
        model = _model()
        r = build_lattice(model, model.strains["GU02"],
                          EyeGeometry("human", 4.0, 0.15), dz_min_cm=2.0e-2)
        res = extinction_probabilities(r)
        for shell, seed in ((0, 31), (2, 33)):
            ph, se = spatial_ssa_p_est(r, shell, reps=1500, seed=seed, est_threshold=2000)
            self.assertLess(abs(res["p_est"][shell] - ph), 4.0 * se,
                            f"shell {shell}: 後退 {res['p_est'][shell]:.4f} vs SSA {ph:.4f}")

    def test_05_grid_converged_for_the_volume_averaged_probability(self) -> None:
        """一様分布の定着確率が格子幅について収束していること。"""
        model = _model()
        vals = []
        for dz in (1.0e-2, 5.0e-3, 2.5e-3):
            r = build_lattice(model, model.strains["GU02"],
                              EyeGeometry("human", 4.0, 0.15), dz_min_cm=dz)
            vals.append(p_est_uniform(r, extinction_probabilities(r)))
        self.assertLess(abs(vals[-1] - vals[-2]) / vals[-1], 0.02)


class TestFactorisationAndCriticality(unittest.TestCase):

    def test_06_factorisation_is_accurate_within_a_factor_of_two(self) -> None:
        """因子分解近似 p_reach * p_lyse が空間厳密値と 2 倍以内で一致すること。

        これが成り立つかぎり `simulation/spatial_report.md` の ED50 推定は有効である。
        """
        model = _model()
        human = EyeGeometry("human", 4.0, 0.15)
        cl = math.log(2.0) / model.params.t_half_P_normal
        p_lyse = critical_planktonic_density(model)["p_lyse"]
        r = build_lattice(model, model.strains["GU02"], human, dz_min_cm=5.0e-3)
        res = extinction_probabilities(r)
        for d in (0.3, 0.5, 0.8):
            pe = p_est_at_radius(r, res, d)
            pr = reach_probability(human, cl, t_end=600.0, dt=0.02,
                                   source="shell", source_radius_cm=d)["p_reach"]
            ratio = pe / (pr * p_lyse)
            self.assertGreater(ratio, 0.5)
            self.assertLess(ratio, 2.0)

    def test_07_spatial_correction_raises_the_establishment_probability(self) -> None:
        """空間厳密値が因子分解を下回らないこと。

        子孫粒子は吸収境界である感染巣の表面に放出されるため再吸着しやすく、
        因子分解（1 回目の溶菌で定着が決まると仮定）は下側の見積りになる。
        """
        model = _model()
        human = EyeGeometry("human", 4.0, 0.15)
        cl = math.log(2.0) / model.params.t_half_P_normal
        p_lyse = critical_planktonic_density(model)["p_lyse"]
        r = build_lattice(model, model.strains["GU02"], human, dz_min_cm=5.0e-3)
        res = extinction_probabilities(r)
        pe = p_est_at_radius(r, res, 0.5)
        pr = reach_probability(human, cl, t_end=600.0, dt=0.02,
                               source="shell", source_radius_cm=0.5)["p_reach"]
        self.assertGreaterEqual(pe, pr * p_lyse * 0.95)

    def test_08_critical_density_matches_the_numerical_transition(self) -> None:
        """解析的な臨界浮遊菌密度の前後で ED50 が崩れること。"""
        model = _model()
        human = EyeGeometry("human", 4.0, 0.15)
        crit = critical_planktonic_density(model)["B_p_critical_cfu_ml"]
        self.assertGreater(crit, 1.0e2)
        self.assertLess(crit, 1.0e6)
        eds = []
        for bp in (crit / 10.0, crit * 10.0):
            r = build_lattice(model, model.strains["GU02"], human,
                              planktonic_cfu_ml=bp, dz_min_cm=1.0e-2)
            res = extinction_probabilities(r)
            eds.append(ed50_from_p1(p_est_at_radius(r, res, 0.8)))
        self.assertGreater(eds[0] / eds[1], 100.0,
                           f"臨界密度前後で ED50 が崩れない: {eds[0]:.3g} -> {eds[1]:.3g}")

    def test_09_above_critical_density_dose_response_vanishes(self) -> None:
        """硝子体が播種された状態では ED50 が数 PFU に落ちること。"""
        model = _model()
        r = build_lattice(model, model.strains["GU02"], EyeGeometry("human", 4.0, 0.15),
                          planktonic_cfu_ml=1.0e6, dz_min_cm=1.0e-2)
        res = extinction_probabilities(r)
        self.assertLess(ed50_from_p1(p_est_at_radius(r, res, 0.8)), 10.0)

    def test_10_localised_human_eye_keeps_clinical_scale_ed50(self) -> None:
        """菌が局在するヒト眼では ED50 が臨床用量域に残ること（主結論）。"""
        model = _model()
        r = build_lattice(model, model.strains["GU02"], EyeGeometry("human", 4.0, 0.15),
                          planktonic_cfu_ml=0.0, dz_min_cm=5.0e-3)
        res = extinction_probabilities(r)
        ed50 = ed50_from_p1(p_est_at_radius(r, res, 0.8))
        self.assertGreater(ed50, 1.0e3)
        self.assertLess(ed50, 1.0e7)


if __name__ == "__main__":
    unittest.main()
