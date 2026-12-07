"""
E. faecalis 術後眼内炎・IOL バイオフィルム ODE モデルの自動検証テスト。
"""

from __future__ import annotations

import json
from pathlib import Path
import re
import unittest
import numpy as np

from simulation.model import BiofilmEndophthalmitisModel

SIM_DIR = Path(__file__).resolve().parent
PARAMS_JSON = SIM_DIR / "calibrated_params.json"
APP_HTML = SIM_DIR / "app.html"


class TestBiofilmEndophthalmitisModel(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)

    def test_01_numerical_stability(self) -> None:
        res_iv = self.model.simulate_in_vitro_iol("GU02", 24.0, 3.5e11, 2000.0, 6.0)
        res_vivo = self.model.simulate_in_vivo_endophthalmitis("GU02", 1e4, 6.0, 1e8, 200.0, 48.0)
        for res in (res_iv, res_vivo):
            self.assertTrue(np.all(np.isfinite(res["y"])))
            self.assertTrue(np.all(res["y"] >= 0.0))

    def test_02_esp_positive_forms_more_biofilm(self) -> None:
        r_gu02 = self.model.simulate_in_vitro_iol("GU02", 48.0, 0.0, 0.0, 0.0)
        r_ef24 = self.model.simulate_in_vitro_iol("EF24", 48.0, 0.0, 0.0, 0.0)
        r_gu03 = self.model.simulate_in_vitro_iol("GU03", 48.0, 0.0, 0.0, 0.0)
        self.assertGreater(r_gu02["final_od595"], r_gu03["final_od595"])
        self.assertGreater(r_ef24["final_od595"], r_gu03["final_od595"])

    def test_03_tvst2024_iol_phage_vs_vcm(self) -> None:
        for h in (12.0, 24.0):
            r_none = self.model.simulate_in_vitro_iol("GU02", h, 0.0, 0.0, 6.0)
            r_phage = self.model.simulate_in_vitro_iol("GU02", h, 3.5e11, 0.0, 6.0)
            r_vcm = self.model.simulate_in_vitro_iol("GU02", h, 0.0, 2000.0, 6.0)
            # ファージは OD595 と CFU を大幅低下させる
            self.assertLess(r_phage["final_od595"], r_none["final_od595"] * 0.3)
            self.assertLess(r_phage["final_log10_cfu_ml"], r_none["final_log10_cfu_ml"] - 2.0)
            # VCM 単独はバイオフィルム OD595 をほぼ減らせない
            self.assertGreater(r_vcm["final_od595"], r_none["final_od595"] * 0.85)

    def test_04_detached_warning_at_48h(self) -> None:
        r_24 = self.model.simulate_in_vitro_iol("GU02", 24.0, 0.0, 0.0, 6.0)
        r_48 = self.model.simulate_in_vitro_iol("GU02", 48.0, 0.0, 0.0, 6.0)
        self.assertFalse(r_24["detached_warning"])
        self.assertTrue(r_48["detached_warning"])

    def test_05_in_vivo_phage_reduces_cfu_mpo_score(self) -> None:
        v_none = self.model.simulate_in_vivo_endophthalmitis("GU02", 1e4, 6.0, 0.0, 0.0, 24.0)
        v_phage = self.model.simulate_in_vivo_endophthalmitis("GU02", 1e4, 6.0, 1e8, 0.0, 24.0)
        # 実測 (Kishimoto 2021 GU02) は 7.60 -> 4.93 で 2.67 log の低下。モデルは約 1.7 log に留まる。
        # ファージ処理群の予測は実測とほぼ一致しており (残差 -0.15)、差が縮む原因は無治療群の
        # 増殖の過小評価（r_p=0.72 /h 固定、残差 -1.14）。詳細は validation_report.md 第6節。
        self.assertLess(v_phage["final_homogenate_log10_cfu"], v_none["final_homogenate_log10_cfu"] - 1.5)
        self.assertLess(v_phage["final_mpo_od450"], v_none["final_mpo_od450"] * 0.5)
        self.assertLess(v_phage["final_clinical_score"], v_none["final_clinical_score"])

    def test_06_vcm_suppresses_phage_resistant_mutant(self) -> None:
        v_mono = self.model.simulate_in_vivo_endophthalmitis("GU02", 1e4, 12.0, 1e8, 0.0, 48.0)
        v_combo = self.model.simulate_in_vivo_endophthalmitis("GU02", 1e4, 12.0, 1e8, 200.0, 48.0)
        self.assertLess(v_combo["final_resistant_cfu_eye"], v_mono["final_resistant_cfu_eye"] * 0.01)

    def test_07_vitrectomized_faster_vcm_clearance(self) -> None:
        v_norm = self.model.simulate_in_vivo_endophthalmitis("GU02", 1e4, 6.0, 0.0, 200.0, 48.0, vitrectomized=False)
        v_vit = self.model.simulate_in_vivo_endophthalmitis("GU02", 1e4, 6.0, 0.0, 200.0, 48.0, vitrectomized=True)
        self.assertLess(v_vit["final_vcm_ug_ml"], v_norm["final_vcm_ug_ml"] * 0.5)

    def test_08_html_embedded_params_match_json(self) -> None:
        json_obj = json.loads(PARAMS_JSON.read_text(encoding="utf-8"))
        html_text = APP_HTML.read_text(encoding="utf-8")
        m = re.search(r"const MODEL_CONFIG = (\{.*?\});", html_text, re.DOTALL)
        self.assertIsNotNone(m, "MODEL_CONFIG not found in app.html")
        embedded_obj = json.loads(m.group(1))
        self.assertEqual(json_obj, embedded_obj)

    def test_09_phage_is_consumed_by_infection(self) -> None:
        """
        感染1件につきファージ1粒子が消費される質量収支の回帰テスト。

        burst_eff=1.0（放出 1 粒子 = 消費 1 粒子）かつ in vitro（眼内クリアランスなし）では、
        遊離ファージは増加してはならない。耐性菌への不毛吸着があるぶん単調減少する。
        消費項が欠落すると増幅してこのテストは落ちる。
        """
        model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        model.params.burst_eff = 1.0
        dose_pfu, well_vol_ml = 1.0e9, 0.2
        res = model.simulate_in_vitro_iol("GU02", 24.0, dose_pfu, 0.0, 12.0)
        phage = res["y"][:, 4]
        # 返り値は投与時点の直後から始まるため、基準は投与力価そのものを使う。
        dosed = dose_pfu / well_vol_ml
        start = int(np.argmax(phage > 0.0))
        after = phage[start:]
        self.assertGreater(after.size, 2, "投与後の時点が足りない")
        self.assertLessEqual(
            float(after.max()), dosed * (1.0 + 1e-9),
            "burst_eff=1.0 でも遊離ファージが投与量を超えて増えている: 吸着による消費項が欠落している",
        )

    def test_10_phage_mass_balance_is_exact_at_high_titer(self) -> None:
        """
        吸着の分離解法が粒子数収支と非負性を厳密に保つことの回帰テスト。

        実力価では 1 細胞あたり感染速度が 1e5 /h に達し、素朴な質量作用則を陽的 RK4 に
        入れると遊離ファージが発散する（以前 1e197 まで増えた）。burst_eff=1.0 では
        遊離ファージが投与力価を超えてはならない。
        """
        model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        model.params.burst_eff = 1.0
        dose_pfu, well_vol_ml = 3.5e11, 0.2
        y = model.simulate_in_vitro_iol("GU02", 24.0, dose_pfu, 0.0, 12.0)["y"]
        self.assertFalse(bool(np.isnan(y).any()), "軌跡に NaN が出ている: 積分が発散している")
        self.assertLessEqual(
            float(y[:, 4].max()), (dose_pfu / well_vol_ml) * (1.0 + 1e-9),
            "burst_eff=1.0 で遊離ファージが投与力価を超えた: 吸着の分離解法が収支を壊している",
        )

    def test_11_phage_dose_response_is_not_inverted_beyond_tolerance(self) -> None:
        """
        ファージ用量を 6 桁上げても 24h 予測が悪化しないこと。

        決定論 ODE では低用量でも指数増幅するため用量反応はほぼ平坦（0.15 log 以内）になる。
        これは既知の限界（validation_report.md 第6節）。ここで防ぐのは、耐性変異フラックスに
        吸着比例項を入れた旧実装のように高用量ほど明確に悪化する誤った挙動である。
        """
        model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        preds = [
            model.simulate_in_vivo_endophthalmitis("GU02", 1e4, 6.0, d, 0.0, 24.0)["final_homogenate_log10_cfu"]
            for d in (1.0e4, 1.0e10)
        ]
        self.assertLess(
            preds[1] - preds[0], 0.5,
            "高用量ほど 24h CFU が明確に高い: 耐性変異フラックスが吸着に比例している疑い",
        )

    def test_12_resistant_cells_adsorb_phage_without_amplifying(self) -> None:
        """耐性菌への不毛吸着がファージのシンクとして働くこと。"""
        model = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        p = model.params
        self.assertGreater(p.ads_res_frac, 0.0)
        self.assertGreater(p.delta_ads, 0.0)
        # 耐性菌が多いほど同条件でのファージ残存量は少ない
        tails = []
        for frac in (0.0, p.ads_res_frac):
            m2 = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
            m2.params.ads_res_frac = frac
            m2.params.burst_eff = 1.0
            tails.append(float(m2.simulate_in_vitro_iol("GU02", 24.0, 1.0e9, 0.0, 12.0)["y"][-1, 4]))
        self.assertLessEqual(tails[1], tails[0])

    def test_13_res_phag_gain_acts_only_in_vivo(self) -> None:
        """耐性菌の in vivo 専用ペナルティが in vitro を変えず in vivo でのみ効くこと。

        res_phag_gain は好中球貪食速度の倍率として実装されており、貪食項が 0 の
        in vitro では結果を一切変えてはならない。in vivo では耐性菌を減らす向きに効く。
        """
        base = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
        self.assertGreaterEqual(base.params.res_phag_gain, 1.0)

        iv_vals, vivo_vals = [], []
        for gain in (1.0, 10.0):
            m2 = BiofilmEndophthalmitisModel.from_json(PARAMS_JSON)
            m2.params.res_phag_gain = gain
            iv_vals.append(
                m2.simulate_in_vitro_iol("GU02", 24.0, 1.0e9, 0.0, 6.0)["final_resistant_cfu_ml"]
            )
            vivo_vals.append(
                m2.simulate_in_vivo_endophthalmitis(
                    "GU02", 1e4, 6.0, 1.0e8, 0.0, 48.0)["final_resistant_cfu_eye"]
            )
        self.assertAlmostEqual(iv_vals[0], iv_vals[1], delta=max(1e-9, iv_vals[0] * 1e-12))
        self.assertLess(vivo_vals[1], vivo_vals[0])


if __name__ == "__main__":
    unittest.main()
