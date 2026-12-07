"""確率的拡張（Gillespie 直接法）の自動検証テスト。"""

from __future__ import annotations

from pathlib import Path
import sys
import unittest

import numpy as np

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from simulation.model import BiofilmEndophthalmitisModel
from simulation.stochastic import (
    PhageSSA,
    background_at,
    required_single_particle_prob,
    smoluchowski_limit_ml_per_cell_h,
)

PARAMS_JSON = Path(__file__).resolve().parent / "calibrated_params.json"


def _ssa(delay: float = 6.0) -> PhageSSA:
    model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
    bg = background_at(model, "GU02", treat_delay_h=delay)
    return PhageSSA(model, model.strains["GU02"], bg)


class TestPhageSSA(unittest.TestCase):

    def test_01_establishment_prob_within_analytic_upper_bound(self) -> None:
        """定着確率が解析的上界（1 回目の溶菌に到達する確率）を超えないこと。

        1 粒子の系統は最初の溶菌に失敗した時点で必ず絶滅するので、この確率は
        厳密な上界である。モンテカルロ誤差 3 標準誤差分の余裕を見る。
        """
        ssa = _ssa()
        p, se, _ = ssa.establishment_prob(1, reps=1500, seed=3)
        ub = ssa.single_particle_success_upper_bound()
        self.assertLessEqual(p, ub + 3.0 * se)

    def test_02_branching_relation_matches_direct_ssa(self) -> None:
        """P_est(n) = 1 - (1 - P_est(1))^n が直接 SSA と一致すること。

        背景を凍結しているあいだ粒子は独立なので厳密に成立すべき関係であり、
        反応の実装（特にファージ消費と感染細胞の生成の対応）の検証になる。
        """
        ssa = _ssa()
        p1, _, _ = ssa.establishment_prob(1, reps=3000, seed=5)
        q1 = 1.0 - p1
        for n in (2, 3):
            pn, se_n, _ = ssa.establishment_prob(n, reps=3000, seed=100 + n)
            pred = 1.0 - q1 ** n
            self.assertLess(
                abs(pn - pred), max(4.0 * se_n, 0.01),
                f"n={n}: SSA {pn:.4f} と分岐過程予測 {pred:.4f} が乖離",
            )

    def test_03_establishment_prob_is_monotone_in_dose(self) -> None:
        """定着確率が用量について単調非減少であること。"""
        ssa = _ssa()
        probs = [ssa.establishment_prob(n, reps=800, seed=200 + n)[0] for n in (1, 2, 5)]
        for a, b in zip(probs, probs[1:]):
            self.assertLessEqual(a, b + 1e-9)

    def test_04_zero_burst_always_goes_extinct(self) -> None:
        """バーストサイズ 0 では増幅がないため必ず絶滅すること。"""
        ssa = _ssa()
        ssa.burst = 0.0
        p, _, _ = ssa.establishment_prob(100, reps=200, seed=9)
        self.assertEqual(p, 0.0)

    def test_05_no_bacteria_means_certain_extinction(self) -> None:
        """宿主菌がいなければ吸着できずクリアランスで必ず絶滅すること。"""
        ssa = _ssa()
        ssa.lam_p = 0.0
        ssa.lam_b = 0.0
        p, _, _ = ssa.establishment_prob(50, reps=200, seed=13)
        self.assertEqual(p, 0.0)

    def test_06_threshold_is_far_below_clinical_doses(self) -> None:
        """用量反応の閾値が臨床用量域より何桁も下にあること（本拡張の主結論）。

        これが成り立つかぎり、遊離ファージの確率的絶滅では 1e6-1e9 PFU の
        用量反応を説明できない。
        """
        ssa = _ssa()
        p5, _, _ = ssa.establishment_prob(5, reps=1000, seed=17)
        self.assertGreater(p5, 0.99)
        # ED50 を 1e6 PFU に置くのに必要な 1 粒子確率は現実の値より桁違いに小さい
        need = required_single_particle_prob(1.0e6)
        p1, _, _ = ssa.establishment_prob(1, reps=1000, seed=19)
        self.assertGreater(p1 / need, 1.0e5)

    def test_07_offspring_mean_exceeds_one(self) -> None:
        """R0 > 1 であること（R0 <= 1 なら確率 1 で絶滅し用量反応も出ない）。"""
        self.assertGreater(_ssa().offspring_mean(), 1.0)

    def test_08_adsorption_constant_versus_diffusion_limit(self) -> None:
        """採用している吸着速度定数が拡散律速の上限と同程度であることを明示する。

        これは失敗させるためのテストではなく、物理上限の計算が壊れたときに
        気づくための回帰テストである（Smoluchowski 上限は 1e-7 mL/(cell*h) オーダー）。
        """
        lim = smoluchowski_limit_ml_per_cell_h(cell_radius_um=1.0)["k_ml_per_cell_h"]
        self.assertGreater(lim, 1.0e-8)
        self.assertLess(lim, 1.0e-6)
        model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        # 採用値は上限の 10 倍を超えてはならない（超えていれば導出の仮定が破綻している）
        self.assertLess(model.params.delta_ads / lim, 10.0)

    def test_09_run_is_reproducible_for_a_given_seed(self) -> None:
        """同じ seed で結果が再現すること。"""
        ssa = _ssa()
        a = ssa.run(1, np.random.default_rng(42))
        b = ssa.run(1, np.random.default_rng(42))
        self.assertEqual(a, b)


if __name__ == "__main__":
    unittest.main()
