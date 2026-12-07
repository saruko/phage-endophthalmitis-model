"""
Enterococcus faecalis 術後眼内炎・IOL バイオフィルムに対する
バクテリオファージ（phiEF14H1）およびバンコマイシン（VCM）治療の機構的 10 状態変数 ODE モデル。

状態変数 (10):
    0: B_p - 浮遊感受性菌 (CFU/mL)
    1: B_b - バイオフィルム内感受性菌 (CFU/mL)
    2: B_r - ファージ耐性変異菌 (CFU/mL; 適応度コストあり, VCM感受性)
    3: M   - バイオフィルム EPS マトリクス量 (OD595 相当)
    4: P   - 遊離ファージ (PFU/mL)
    5: A   - バンコマイシン濃度 (ug/mL)
    6: N   - 眼内好中球・炎症活性 (MPO OD450 相当)
    7: D   - 臨床スコア / 眼組織障害度 (0 - 4 スケール)
    8: I_p - 感染浮遊菌 (CFU/mL; 潜伏期中, コロニー形成能なし)
    9: I_b - 感染バイオフィルム菌 (CFU/mL; 同上)

感染細胞 I_p / I_b を陽に持つことで潜伏期 tau_lat を表現する。
吸着 (質量作用則) と溶菌 (1/tau_lat) を分離した結果、1 増幅サイクルに tau_lat の時間を要し、
初期ファージ用量に依存した立ち上がり時間の差が outcome に現れる。
インデックス 0-7 は旧 8 状態変数版と同一で、I_p / I_b を末尾に追加している。

時間単位: hour (h)
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import numpy as np

STATE_NAMES = ["B_p", "B_b", "B_r", "M", "P", "A", "N", "D", "I_p", "I_b"]
N_STATES = len(STATE_NAMES)

# 内部細分割の設定: 1 サブステップで最速過程が SUBSTEP_CFL 以上進まないようにする。
SUBSTEP_CFL = 0.10
MAX_SUBSTEPS = 64


@dataclass
class StrainSpec:
    """菌株固有パラメータ。"""
    name: str
    esp_positive: bool
    esp_factor: float       # EPS 産生・付着促進係数 (esp+ = 1.0 前後, esp- < 1.0)
    bio_cap_factor: float   # バイオフィルム最大収容力係数
    vcm_mic_ug_ml: float    # 浮遊菌に対する VCM MIC (ug/mL)
    phage_suscept: float    # phiEF14H1 に対する相対感受性
    notes: str = ""


def _exp_frac(rate: float, h: float) -> float:
    """速度 rate の一次過程が刻み h の間に進む割合 1 - exp(-rate * h)。"""
    if rate <= 0.0 or h <= 0.0:
        return 0.0
    return float(-math.expm1(-rate * h))


def default_strain_library() -> Dict[str, StrainSpec]:
    """既報 E. faecalis 臨床分離株・標準株のパラメータ定義。"""
    return {
        "GU02": StrainSpec(
            name="GU02",
            esp_positive=True,
            esp_factor=1.00,
            bio_cap_factor=1.00,
            vcm_mic_ug_ml=2.0,
            phage_suscept=1.00,
            notes="眼内炎患者由来 esp陽性 VCM感受性株 (TVST 2024 / Microorganisms 2021 主対象株)",
        ),
        "EF24": StrainSpec(
            name="EF24",
            esp_positive=True,
            esp_factor=1.18,
            bio_cap_factor=0.35,
            vcm_mic_ug_ml=2.0,
            phage_suscept=0.72,
            notes="esp陽性 VCM感受性株 (TVST 2024: ODは高値だがIOL上CFUはGU02よりやや低め、ファージ溶菌はやや緩徐)",
        ),
        "GU03": StrainSpec(
            name="GU03",
            esp_positive=False,
            esp_factor=0.52,
            bio_cap_factor=0.30,
            vcm_mic_ug_ml=2.0,
            phage_suscept=1.10,
            notes="眼内炎患者由来 esp陰性 VCM感受性株 (低バイオフィルム形成能)",
        ),
        "VRE2": StrainSpec(
            name="VRE2",
            esp_positive=True,
            esp_factor=0.92,
            bio_cap_factor=0.60,
            vcm_mic_ug_ml=256.0,
            phage_suscept=0.88,
            notes="バンコマイシン耐性 E. faecalis 株 (Microorganisms 2021 / AAC 2019 参照株)",
        ),
    }


@dataclass
class ModelParams:
    """10 状態変数 ODE モデルの動力学・薬力学パラメータ。"""
    # 細菌増殖・付着・離脱
    r_p: float = 0.72           # 浮遊菌最大比増殖速度 (1/h; 倍加時間 ~58分)
    r_b: float = 0.08           # バイオフィルム内菌の低速増殖率 (1/h)
    cost_r: float = 0.103       # 耐性菌の適応度コスト (文献固定; Ho 2018 AAC epaR 点変異株 世代時間 30.4->33.9 min より 1-30.4/33.9)
    K_cap_p: float = 1.5e9      # 浮遊菌環境収容力 (CFU/mL)
    K_cap_b: float = 1.2e9      # バイオフィルム内収容力 (CFU/mL)
    k_att: float = 0.09         # 浮遊菌 -> バイオフィルム付着速度 (1/h)
    k_det: float = 0.015        # バイオフィルム -> 浮遊菌離脱速度 (1/h)
    mu_res: float = 5.0e-8      # ファージ耐性変異出現率 (溶菌・増殖あたり)

    # EPS マトリクス動態 (OD595 単位)
    k_eps: float = 0.22         # EPS 産生速度 (OD595/h)
    K_B_eps: float = 1.5e7      # EPS 産生半飽和菌量 (CFU/mL)
    M_max: float = 1.48         # 最大 EPS 量 (OD595; バックグラウンド除く)
    k_deg_M: float = 0.005      # EPS 自然脱落・分解率 (1/h)
    k_depol: float = 0.78       # ファージ由来 depolymerase による EPS 分解速度 (1/h)
    K_P_depol: float = 2.0e8    # depolymerase 半飽和ファージ濃度 (PFU/mL)

    # ファージ感染・増殖・クリアランス (phiEF24C/phiEF14H1 参照: 潜伏期~0.5h, burst~115)
    # 潜伏期を感染細胞コンパートメント I_p / I_b で陽に表現する。
    # 浮遊感染細胞の溶菌速度は 1/tau_lat で固定し、バイオフィルム内は代謝休止により遅い (k_lys_b <= 1/tau_lat)。
    tau_lat: float = 0.5        # 潜伏期 (h; 文献固定 Uchiyama 2011: phiEF24C 約30分)
    k_lys_b: float = 1.25       # バイオフィルム内感染細胞の溶菌速度 (1/h)
    # 吸着は質量作用則 delta_ads * P * B。溶菌は上記 I コンパートメントから起こる。
    # delta_ads は Smoluchowski 拡散律速上限を満たす Ho 2018 準拠値 (3.994e-8 mL/(CFU*h); 上限の 0.17-0.32 倍) を採用。
    # (旧値 Uchiyama 2011 仮定値 2.763e-7 は拡散律速上限の 1.16-2.22 倍を超過していたため是正)
    delta_ads: float = 3.994e-8  # ファージ吸着速度定数 (mL/(CFU*h))
    ads_res_frac: float = 0.02   # 耐性菌への不毛吸着割合 (Ho 2018: epaR 変異株の吸着は野生型の 1-2%)
    kappa_P_M: float = 0.85     # EPS によるファージ浸透阻害係数
    burst_eff: float = 40.0     # 実効バーストサイズ (文献固定; Uchiyama 2011 の生バースト 110-120 に眼内減衰を見込んだ値。較正データでは識別不能)
    t_half_P_normal: float = 18.0  # 非硝子体切除眼でのファージ半減期 (h)

    # バンコマイシン (VCM) PK/PD
    hill_A: float = 1.5         # VCM Hill 係数
    k_kill_A: float = 0.65      # 浮遊菌に対する VCM 最大殺菌速度 (1/h)
    # eta_bio_A と kappa_A_M は積（実効 MBEC/MIC 比）としてのみ識別可能。
    # kappa_A_M を 8.0 に置き、LaPlante 2009 の MBEC>=512 / MIC 2 -> 比 256 から eta_bio_A を逆算して固定:
    #   eta_bio_A = (1 + kappa_A_M * M_max) / 256 = (1 + 8.0*1.48) / 256
    eta_bio_A: float = 0.050156  # バイオフィルム内菌の代謝休止による VCM 感受性低下係数 (文献固定)
    kappa_A_M: float = 8.0       # EPS による VCM 浸透遮蔽係数 (文献固定; eta_bio_A と縮退するため基準値に固定)
    t_half_A_normal: float = 25.0   # 非硝子体切除眼 VCM 半減期 (h)
    t_half_A_vitrect: float = 10.0  # 硝子体切除/高度炎症眼 VCM 半減期 (h)

    # 宿主免疫 (好中球 MPO) および 臨床障害スコア (in vivo モードのみ)
    k_inf_N: float = 0.055      # 菌体・PAMPs による好中球動員係数 (1/h)
    K_B_N: float = 5.0e6        # 好中球動員半飽和菌量 (CFU/mL)
    k_pamp_lys: float = 0.12    # 溶菌時 PAMPs 放出による一時的炎症寄与係数
    k_deg_N: float = 0.08       # 好中球炎症消退率 (1/h)
    N_max: float = 0.55         # MPO 最大飽和値 (OD450)
    k_phag_p: float = 1.10      # 好中球による浮遊菌貪食クリアランス (1/h per N)
    # 耐性菌の in vivo 専用ペナルティ。表面多糖 Epa を失った耐性菌は宿主環境での生存が悪く、
    # in vitro の増殖コスト (cost_r) だけでは説明できない。Chatterjee 2019 / Fujiki 2025 の
    # マウス腸管定着比 0.030 / 0.022 は in vitro 増殖比 0.897 の約 30 倍のハンデに相当する。
    # 機構は胆汁酸耐性低下と付着能低下 (Caco-2 付着が野生型比 0.563) だが、眼内では
    # オプソニン化・貪食に対する感受性として現れると仮定し、貪食速度の倍率で表す。
    # in vivo モードのみ作用する (in vitro では phag_p = 0)。
    res_phag_gain: float = 1.0  # 耐性菌の貪食感受性倍率 (1.0 = 感受性菌と同等)
    k_phag_b: float = 0.12      # 好中球によるバイオフィルム菌排除 (1/h per N; EPS 抵抗性)
    k_dmg_B: float = 0.028      # 菌毒素による眼組織障害進行係数
    k_dmg_N: float = 0.032      # 好中球過剰炎症による組織障害進行係数
    k_heal_D: float = 0.045     # 組織修復係数 (1/h)


class BiofilmEndophthalmitisModel:
    """E. faecalis 術後眼内炎・IOL バイオフィルム ODE シミュレータ。"""

    def __init__(
        self,
        params: Optional[ModelParams] = None,
        strains: Optional[Dict[str, StrainSpec]] = None,
    ):
        self.params = params if params is not None else ModelParams()
        self.strains = strains if strains is not None else default_strain_library()

    def _rhs(
        self,
        y: np.ndarray,
        strain: StrainSpec,
        in_vivo: bool,
        vitrectomized: bool,
    ) -> np.ndarray:
        p = self.params
        Bp, Bb, Br, M, P, A, N, D, Ip, Ib = np.maximum(y, 0.0)

        B_tot_all = Bp + Bb + Br
        # 浮遊空間・バイオフィルム空間のロジスティック抑制
        f_cap_p = max(0.0, 1.0 - (Bp + Br) / p.K_cap_p)
        cap_b = p.K_cap_b * strain.bio_cap_factor
        f_cap_b = max(0.0, 1.0 - Bb / cap_b)

        # VCM 殺菌項
        f_A = (A ** p.hill_A) / ((strain.vcm_mic_ug_ml ** p.hill_A) + (A ** p.hill_A)) if A > 0 else 0.0
        kill_A_p = p.k_kill_A * f_A
        kill_A_b = p.k_kill_A * p.eta_bio_A * (1.0 / (1.0 + p.kappa_A_M * M)) * f_A

        # ファージ吸着は本 RHS では扱わない。眼内・培養の実力価では 1 細胞あたりの感染速度が
        # 1e5 /h に達して陽的 RK4 が発散するため、_adsorb_step で指数厳密に分離解法で処理する。
        # ここでは離脱速度の修飾に使う 1 細胞あたり吸着速度のみを計算する。
        lam_b_percap = (
            p.delta_ads * P * strain.phage_suscept * (1.0 / (1.0 + p.kappa_P_M * M))
        )

        # 潜伏期を経た溶菌 (感染細胞 -> 遊離ファージ)
        lyse_p = Ip / p.tau_lat
        lyse_b = Ib * p.k_lys_b

        # 好中球貪食 (in vivo のみ)
        phag_p = p.k_phag_p * N if in_vivo else 0.0
        phag_b = p.k_phag_b * N * (1.0 / (1.0 + 0.5 * M)) if in_vivo else 0.0
        # 耐性菌は Epa 欠損により宿主環境で不利 (res_phag_gain >= 1)
        phag_r = phag_p * p.res_phag_gain

        # 耐性菌発生フラックス (増殖およびファージ選択圧下で発生)
        growth_p = p.r_p * f_cap_p * Bp
        # 耐性変異は複製時の誤りとして生じ (Luria-Delbruck)、ファージはそれを選択するだけで
        # 変異を生成しない。旧実装は吸着速度に比例する項を持っていたが、吸着が飽和上限を失うと
        # 高用量ほど耐性菌を増やす誤った挙動になるため、増殖に比例する項のみとする。
        flux_mut = p.mu_res * growth_p

        # 付着・離脱 (EPS量が増えるほど付着が安定)
        att_rate = p.k_att * strain.esp_factor * (0.4 + 0.6 * min(1.0, M / 0.5))
        det_rate = p.k_det * (1.0 + 0.5 * lam_b_percap)

        dBp = (
            growth_p
            - flux_mut
            - att_rate * Bp * f_cap_b
            + det_rate * Bb
            - kill_A_p * Bp
            - phag_p * Bp
        )

        dBb = (
            p.r_b * f_cap_b * Bb
            + att_rate * Bp * f_cap_b
            - det_rate * Bb
            - kill_A_b * Bb
            - phag_b * Bb
        )

        # 感染細胞 (潜伏期中)。コロニー形成能はないが VCM・貪食の標的にはなる。
        dIp = -lyse_p - kill_A_p * Ip - phag_p * Ip
        dIb = -lyse_b - kill_A_b * Ib - phag_b * Ib

        dBr = (
            p.r_p * (1.0 - p.cost_r) * f_cap_p * Br
            + flux_mut
            - kill_A_p * Br
            - phag_r * Br
        )

        # EPS マトリクス動態
        f_depol = P / (p.K_P_depol + P) if P > 0 else 0.0
        dM = (
            p.k_eps * strain.esp_factor * (Bb / (p.K_B_eps + Bb)) * max(0.0, 1.0 - M / p.M_max)
            - p.k_depol * f_depol * M
            - p.k_deg_M * M
        )

        # ファージ動態
        cl_P = 0.0
        if in_vivo:
            t_half_p = p.t_half_P_normal * (0.5 if vitrectomized else 1.0)
            cl_P = math.log(2.0) / t_half_p
        # 潜伏期後の溶菌で burst_eff 粒子が放出される。吸着による消費は _adsorb_step が担う。
        # 吸着と放出が時間的に分離されたため、1 増幅サイクルに tau_lat を要する。
        dP = p.burst_eff * (lyse_p + lyse_b) - cl_P * P

        # バンコマイシン PK
        cl_A = 0.0
        if in_vivo:
            t_half_a = p.t_half_A_vitrect if vitrectomized else p.t_half_A_normal
            cl_A = math.log(2.0) / t_half_a
        dA = -cl_A * A

        # 好中球炎症 N と臨床スコア D (in vivo のみ)
        if in_vivo:
            lysed_rate = lyse_p + lyse_b
            stim_B = B_tot_all / (p.K_B_N + B_tot_all)
            stim_PAMP = p.k_pamp_lys * (lysed_rate / (p.K_B_N + lysed_rate))
            dN = p.k_inf_N * (stim_B + stim_PAMP) * max(0.0, 1.0 - N / p.N_max) - p.k_deg_N * N

            dmg_drive = p.k_dmg_B * (B_tot_all / (1.0e7 + B_tot_all)) + p.k_dmg_N * (N / p.N_max)
            dD = dmg_drive * max(0.0, 4.0 - D) - p.k_heal_D * (1.0 - stim_B) * D
        else:
            dN = 0.0
            dD = 0.0

        return np.array([dBp, dBb, dBr, dM, dP, dA, dN, dD, dIp, dIb], dtype=float)

    def _integrate(
        self,
        y0: np.ndarray,
        t_span: float,
        dt: float,
        strain: StrainSpec,
        in_vivo: bool,
        vitrectomized: bool,
    ) -> Tuple[np.ndarray, np.ndarray]:
        n_steps = max(1, int(round(t_span / dt)))
        actual_dt = t_span / n_steps if t_span > 0 else dt
        ts = np.linspace(0.0, t_span, n_steps + 1)
        ys = np.zeros((n_steps + 1, N_STATES), dtype=float)
        ys[0] = np.maximum(y0, 0.0)
        if t_span <= 0:
            return ts[:1], ys[:1]

        y = ys[0].copy()
        for i in range(n_steps):
            # 吸着を質量作用則にした結果、1 細胞あたりの感染速度 delta_ads * P は高力価で
            # 数百 /h に達し、dt=0.2 h の固定刻み RK4 は不安定になる（ファージが増殖する偽の解を出す）。
            # 出力刻みは保ったまま、内部で最速時定数に応じた細分割を行う。
            n_sub = self._substeps(y, strain, actual_dt)
            h = actual_dt / n_sub
            for _ in range(n_sub):
                y = self._adsorb_step(y, strain, h)
                k1 = self._rhs(y, strain, in_vivo, vitrectomized)
                k2 = self._rhs(np.maximum(y + 0.5 * h * k1, 0.0), strain, in_vivo, vitrectomized)
                k3 = self._rhs(np.maximum(y + 0.5 * h * k2, 0.0), strain, in_vivo, vitrectomized)
                k4 = self._rhs(np.maximum(y + h * k3, 0.0), strain, in_vivo, vitrectomized)
                y = np.maximum(y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), 0.0)
            ys[i + 1] = y
        return ts, ys

    def _adsorb_step(self, y: np.ndarray, strain: StrainSpec, h: float) -> np.ndarray:
        """ファージ吸着を分離解法で厳密に進める（刻み h、他の項は凍結）。

        1 細胞あたりの感染速度 delta_ads * P は実力価で 1e5 /h に達するため、陽的 RK4 に
        含めると発散する。ここでは一次過程として指数的に解き、消費するファージ粒子数が
        現存量を超えないよう比例配分する。これにより粒子数の収支と非負性が厳密に保たれる。
        """
        p = self.params
        Bp, Bb, Br, M, P = (float(y[0]), float(y[1]), float(y[2]), float(y[3]), float(y[4]))
        if P <= 0.0:
            return y

        lam_p = p.delta_ads * P * strain.phage_suscept
        lam_b = lam_p * (1.0 / (1.0 + p.kappa_P_M * M))
        # 受容体 Epa を欠く耐性菌への吸着は増殖を伴わない不毛な消費 (ファージのシンク)
        lam_r = p.delta_ads * Br * p.ads_res_frac

        inf_p = Bp * _exp_frac(lam_p, h)
        inf_b = Bb * _exp_frac(lam_b, h)
        dead = P * _exp_frac(lam_r, h)

        consumed = inf_p + inf_b + dead
        if consumed > P and consumed > 0.0:
            scale = P / consumed
            inf_p *= scale
            inf_b *= scale
            dead *= scale
            consumed = P

        out = y.copy()
        out[0] = Bp - inf_p
        out[1] = Bb - inf_b
        out[4] = P - consumed
        out[8] = float(y[8]) + inf_p
        out[9] = float(y[9]) + inf_b
        return np.maximum(out, 0.0)

    def _substeps(self, y: np.ndarray, strain: StrainSpec, dt: float) -> int:
        """安定性のための内部細分割数。最速速度 x 刻み幅が SUBSTEP_CFL 以下になるよう選ぶ。"""
        p = self.params
        # 吸着は指数厳密フラックスで安定化しているので、残る最速過程は潜伏期と増殖。
        rate = max(1.0 / p.tau_lat, p.k_lys_b, p.r_p)
        n = int(math.ceil(rate * dt / SUBSTEP_CFL))
        return max(1, min(n, MAX_SUBSTEPS))

    def simulate_in_vitro_iol(
        self,
        strain_name: str = "GU02",
        biofilm_hours: float = 24.0,
        phage_pfu: float = 0.0,
        vcm_ug_ml: float = 0.0,
        treat_hours: float = 6.0,
        well_vol_ml: float = 0.2,
        dt: float = 0.05,
    ) -> Dict:
        """
        TVST 2024 準拠の in vitro IOL バイオフィルム形成 + 治療シミュレーション。
        Phase 1 (0 -> biofilm_hours): 1e4 CFU/mL からバイオフィルム形成。
        洗浄: 生理食塩水洗浄により浮遊菌を 98% 除去。
        Phase 2 (0 -> treat_hours): ファージ / VCM 処置。
        """
        strain = self.strains[strain_name]
        y0 = np.zeros(N_STATES, dtype=float)
        y0[0] = 1.0e4
        t1, y1 = self._integrate(y0, biofilm_hours, dt, strain, in_vivo=False, vitrectomized=False)

        # 洗浄後、治療溶液 (0.2 mL) を添加
        y_treat0 = y1[-1].copy()
        y_treat0[0] *= 0.02  # 非付着浮遊菌を洗浄除去
        y_treat0[2] *= 0.02
        y_treat0[8] *= 0.02  # 非付着の感染浮遊菌も同様に除去
        y_treat0[4] = phage_pfu / well_vol_ml if phage_pfu > 0 else 0.0
        y_treat0[5] = vcm_ug_ml

        if treat_hours > 0:
            t2, y2 = self._integrate(y_treat0, treat_hours, dt, strain, in_vivo=False, vitrectomized=False)
            t_all = np.concatenate([t1, biofilm_hours + t2[1:]])
            y_all = np.vstack([y1, y2[1:]])
        else:
            t_all = t1
            y_all = y1

        y_end = y_all[-1]
        total_cfu = float(y_end[0] + y_end[1] + y_end[2])
        od595 = float(y_end[3] + 0.03)  # クリスタルバイオレット基底吸光度 0.03
        return {
            "t": t_all,
            "y": y_all,
            "final_od595": od595,
            "final_total_cfu_ml": total_cfu,
            "final_log10_cfu_ml": math.log10(max(1.0, total_cfu)),
            "final_biofilm_cfu_ml": float(y_end[1]),
            "final_resistant_cfu_ml": float(y_end[2]),
            "final_phage_pfu_ml": float(y_end[4]),
            "detached_warning": biofilm_hours >= 48.0,
        }

    def simulate_in_vivo_endophthalmitis(
        self,
        strain_name: str = "GU02",
        init_cfu_eye: float = 1.0e4,
        treat_delay_h: float = 6.0,
        phage_pfu: float = 0.0,
        vcm_ug_ml: float = 0.0,
        t_end: float = 48.0,
        vitreous_vol_ml: float = 0.01,
        homogenate_vol_ml: float = 1.0,
        vitrectomized: bool = False,
        dt: float = 0.05,
    ) -> Dict:
        """
        Microorganisms 2021 (PMC7909552) 準拠の in vivo マウス眼内炎シミュレーション。
        感染 (0h) -> treat_delay_h に硝子体内ボーラス投与 -> t_end まで追跡。
        """
        strain = self.strains[strain_name]
        init_conc = init_cfu_eye / vitreous_vol_ml
        y0 = np.zeros(N_STATES, dtype=float)
        y0[0] = init_conc

        t_pre = min(treat_delay_h, t_end)
        t1, y1 = self._integrate(y0, t_pre, dt, strain, in_vivo=True, vitrectomized=vitrectomized)

        if t_end > treat_delay_h:
            y_trt0 = y1[-1].copy()
            y_trt0[4] += phage_pfu / vitreous_vol_ml if phage_pfu > 0 else 0.0
            y_trt0[5] += vcm_ug_ml
            t2, y2 = self._integrate(
                y_trt0, t_end - treat_delay_h, dt, strain, in_vivo=True, vitrectomized=vitrectomized
            )
            t_all = np.concatenate([t1, treat_delay_h + t2[1:]])
            y_all = np.vstack([y1, y2[1:]])
        else:
            t_all = t1
            y_all = y1

        y_end = y_all[-1]
        total_cfu_ml_vit = float(y_end[0] + y_end[1] + y_end[2])
        total_cfu_eye = total_cfu_ml_vit * vitreous_vol_ml
        homogenate_cfu_ml = total_cfu_eye / homogenate_vol_ml

        return {
            "t": t_all,
            "y": y_all,
            "final_cfu_eye": total_cfu_eye,
            "final_homogenate_cfu_ml": homogenate_cfu_ml,
            "final_homogenate_log10_cfu": math.log10(max(1.0, homogenate_cfu_ml)),
            "final_biofilm_od595": float(y_end[3]),
            "final_resistant_cfu_eye": float(y_end[2] * vitreous_vol_ml),
            "final_phage_pfu_ml": float(y_end[4]),
            "final_vcm_ug_ml": float(y_end[5]),
            "final_mpo_od450": float(y_end[6]),
            "final_clinical_score": float(y_end[7]),
        }

    def to_dict(self) -> Dict:
        return {
            "params": asdict(self.params),
            "strains": {k: asdict(v) for k, v in self.strains.items()},
        }

    @classmethod
    def from_json(cls, path: Path) -> "BiofilmEndophthalmitisModel":
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        params = ModelParams(**data["params"])
        strains = {k: StrainSpec(**v) for k, v in data["strains"].items()}
        return cls(params=params, strains=strains)
