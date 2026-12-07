"""空間反応拡散拡張の自動検証テスト。"""

from __future__ import annotations

import math
from pathlib import Path
import sys
import unittest

import numpy as np

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from simulation.model import BiofilmEndophthalmitisModel
from simulation.spatial import (
    BIOFILM_LOCAL_DENSITY_DEFAULT,
    D_EPS_FRACTION_DEFAULT,
    D_PHAGE_WATER_CM2_H,
    BiofilmGeometry,
    DiffusionOperator,
    EyeGeometry,
    Grid,
    ed50_from_p_reach,
    fisher_front_velocity_cm_h,
    geometric_grid,
    point_source_reach_probability,
    reach_probability,
    simulate_biofilm_penetration,
)

PARAMS_JSON = Path(__file__).resolve().parent / "calibrated_params.json"


class TestDiffusionSolver(unittest.TestCase):

    def test_01_slab_conserves_particles_with_reflecting_boundaries(self) -> None:
        """平板・反射境界・無反応では粒子数が保存すること。"""
        g = Grid(faces=geometric_grid(0.0, 0.63, 5.0e-4, 1.05), geometry="slab", area=0.32)
        op = DiffusionOperator(g, np.full(g.n, D_PHAGE_WATER_CM2_H), inner_absorbing=False)
        P = np.zeros(g.n); P[-1] = 1.0e9
        m0 = float(np.sum(P * g.vol))
        for _ in range(500):
            P, _ = op.step(P, 1.0e-3)
        self.assertLess(abs(float(np.sum(P * g.vol)) - m0) / m0, 1.0e-10)

    def test_02_sphere_conserves_particles_with_reflecting_boundaries(self) -> None:
        """球対称でも粒子数が保存すること（体積・面積の重みが正しいこと）。"""
        g = Grid(faces=geometric_grid(0.15, 0.99, 2.0e-3, 1.05), geometry="sphere")
        op = DiffusionOperator(g, np.full(g.n, D_PHAGE_WATER_CM2_H), inner_absorbing=False)
        P = np.ones(g.n)
        m0 = float(np.sum(P * g.vol))
        for _ in range(200):
            P, _ = op.step(P, 0.01)
        self.assertLess(abs(float(np.sum(P * g.vol)) - m0) / m0, 1.0e-10)

    def test_03_diffusion_relaxes_towards_a_uniform_profile(self) -> None:
        """十分長時間後に濃度が一様化すること（拡散の向きが正しいこと）。"""
        g = Grid(faces=geometric_grid(0.0, 0.05, 1.0e-3, 1.02), geometry="slab", area=1.0)
        op = DiffusionOperator(g, np.full(g.n, D_PHAGE_WATER_CM2_H), inner_absorbing=False)
        P = np.zeros(g.n); P[0] = 1.0e6
        for _ in range(20000):
            P, _ = op.step(P, 0.01)
        self.assertGreater(P.min() / P.max(), 0.99)

    def test_04_everything_reaches_the_target_without_clearance(self) -> None:
        """クリアランスが無ければ到達割合が 1 になること。"""
        r = reach_probability(EyeGeometry("t", 0.01, 0.03), clearance_per_h=0.0,
                              t_end=2000.0, dt=0.05)
        self.assertGreater(r["p_reach"], 0.999)
        self.assertLess(r["p_cleared"], 1.0e-9)

    def test_05_reach_and_clear_probabilities_sum_to_one(self) -> None:
        """到達・失活・残存の割合の和が 1 になること（収支が閉じていること）。"""
        r = reach_probability(EyeGeometry("t", 0.01, 0.03), clearance_per_h=math.log(2.0) / 18.0,
                              t_end=600.0, dt=0.02)
        total = r["p_reach"] + r["p_cleared"] + r["p_remaining"]
        self.assertAlmostEqual(total, 1.0, places=6)


class TestReachProbability(unittest.TestCase):

    def test_06_reach_probability_is_dose_independent(self) -> None:
        """到達割合が投与量に依らないこと（輸送方程式が線形であることの帰結）。

        用量反応は到達割合が用量で変わることからは生じない。生じるのは
        到達した founder の絶対数を通じてである。
        """
        g = Grid(faces=geometric_grid(0.15, 0.99, 2.0e-3, 1.05), geometry="sphere")
        op = DiffusionOperator(g, np.full(g.n, D_PHAGE_WATER_CM2_H), inner_absorbing=True)
        cl = math.log(2.0) / 18.0
        fracs = []
        for dose in (1.0, 1.0e6, 1.0e12):
            P = np.full(g.n, dose)
            total0 = float(np.sum(P * g.vol))
            reached = 0.0
            for _ in range(2000):
                P *= math.exp(-cl * 0.02)
                P, a = op.step(P, 0.02)
                reached += a
            fracs.append(reached / total0)
        for f in fracs[1:]:
            self.assertAlmostEqual(f, fracs[0], places=10)

    def test_07_shell_numerics_agree_with_point_source_analytics(self) -> None:
        """同心球殻の数値解と点源の解析解が桁で一致すること（相互検証）。"""
        human = EyeGeometry("human", 4.0, 0.15)
        cl = math.log(2.0) / 18.0
        for d in (0.4, 0.6, 0.8):
            num = reach_probability(human, cl, t_end=600.0, dt=0.02,
                                    source="shell", source_radius_cm=d)["p_reach"]
            ana = point_source_reach_probability(human.focus_radius_cm, d, cl)
            self.assertLess(abs(math.log10(num / ana)), 0.15,
                            f"d={d} cm: 数値 {num:.3g} と解析 {ana:.3g} が乖離")

    def test_08_reach_probability_decays_with_distance(self) -> None:
        """到達確率が感染巣からの距離について単調減少すること。"""
        human = EyeGeometry("human", 4.0, 0.15)
        cl = math.log(2.0) / 18.0
        prev = 1.0
        for d in (0.3, 0.5, 0.7, 0.9):
            pr = reach_probability(human, cl, t_end=600.0, dt=0.02,
                                   source="shell", source_radius_cm=d)["p_reach"]
            self.assertLess(pr, prev)
            prev = pr

    def test_09_mouse_eye_cannot_show_dose_response(self) -> None:
        """マウス眼では ED50 が数 PFU に留まること（本拡張の主結論のひとつ）。

        眼が遮蔽長の 1.5 倍しかないため、どの用量でもほぼ確実に到達する。
        """
        cl = math.log(2.0) / 18.0
        r = reach_probability(EyeGeometry("mouse", 0.01, 0.03), cl, t_end=600.0, dt=0.02)
        self.assertLess(ed50_from_p_reach(r["p_reach"], 0.87), 10.0)

    def test_10_human_eye_bolus_reaches_clinical_dose_range(self) -> None:
        """ヒト眼で中部硝子体に投与すると ED50 が臨床用量域に入ること。"""
        human = EyeGeometry("human", 4.0, 0.15)
        cl = math.log(2.0) / 18.0
        pr = reach_probability(human, cl, t_end=600.0, dt=0.02,
                               source="shell", source_radius_cm=0.8)["p_reach"]
        ed50 = ed50_from_p_reach(pr, 0.87)
        self.assertGreater(ed50, 1.0e3)
        self.assertLess(ed50, 1.0e7)


class TestBiofilmFront(unittest.TestCase):

    def test_11_front_velocity_matches_fisher_kpp(self) -> None:
        """数値解の溶菌前線速度が 2*sqrt(D_eps*k_lys_b) と一致すること。

        前線は自触媒的（溶菌で放出された子孫が近傍を感染させる）であり、
        準定常の浸透深さ sqrt(D/lambda) ではなくこの速度で進む。
        """
        model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        geom = BiofilmGeometry(biofilm_total_cfu=1.0e11 * 0.32 * 5.0e-4,
                               local_density_cfu_ml=1.0e11, dz_min_cm=1.0e-5)
        r = simulate_biofilm_penetration(model, model.strains["GU02"], geom,
                                         phage_pfu=1.0e9, treat_hours=0.08,
                                         dt=1.65e-6, mu_res=0.0, record_every=1200)
        base = r["history"][0]["log10_cfu_ml"]
        t1log = next(h["t_h"] for h in r["history"] if h["log10_cfu_ml"] < base - 1.0)
        v_num = (geom.biofilm_thickness_cm * 1.0e4) / t1log
        v_ana = fisher_front_velocity_cm_h(
            D_EPS_FRACTION_DEFAULT * D_PHAGE_WATER_CM2_H, model.params.k_lys_b) * 1.0e4
        self.assertLess(abs(v_num - v_ana) / v_ana, 0.10,
                        f"数値 {v_num:.1f} um/h と Fisher-KPP {v_ana:.1f} um/h が乖離")

    def test_12_front_velocity_far_exceeds_penetration_depth_estimate(self) -> None:
        """前線速度が浸透深さ x 溶菌速度の見積りを大きく上回ること。

        当初この積で見積って 200 倍の過小評価をした。回帰として残す。
        """
        model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        p = model.params
        geom = BiofilmGeometry(local_density_cfu_ml=BIOFILM_LOCAL_DENSITY_DEFAULT)
        ell = geom.penetration_depth_cm(p.delta_ads, p.kappa_P_M, p.M_max)
        v_naive = ell * p.k_lys_b
        v_real = fisher_front_velocity_cm_h(
            D_EPS_FRACTION_DEFAULT * D_PHAGE_WATER_CM2_H, p.k_lys_b)
        self.assertGreater(v_real / v_naive, 50.0)

    def test_13_biofilm_is_swept_well_within_the_assay_window(self) -> None:
        """厚さ 50 um のバイオフィルムが処置時間 6 h より十分早く掃過されること。

        これが成り立つかぎり、in vitro の生存菌の床を空間的な到達不能では
        説明できず、不応性画分 `mu_res` が必要である。
        """
        model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        geom = BiofilmGeometry(local_density_cfu_ml=BIOFILM_LOCAL_DENSITY_DEFAULT)
        v = fisher_front_velocity_cm_h(
            D_EPS_FRACTION_DEFAULT * D_PHAGE_WATER_CM2_H, model.params.k_lys_b) * 1.0e4
        sweep_h = (geom.biofilm_thickness_cm * 1.0e4) / v
        self.assertLess(sweep_h, 6.0 / 5.0)

    def test_14_front_simulation_does_not_create_phage_from_nothing(self) -> None:
        """ファージを投与しなければ遊離ファージが発生しないこと。"""
        model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        geom = BiofilmGeometry(biofilm_total_cfu=1.0e11 * 0.32 * 2.0e-4,
                               local_density_cfu_ml=1.0e11, dz_min_cm=2.0e-5)
        r = simulate_biofilm_penetration(model, model.strains["GU02"], geom,
                                         phage_pfu=0.0, treat_hours=0.05,
                                         dt=1.0e-5, mu_res=0.0, record_every=2000)
        self.assertEqual(r["history"][-1]["free_phage"], 0.0)
        self.assertLessEqual(r["log10_reduction"], 0.0)


if __name__ == "__main__":
    unittest.main()
