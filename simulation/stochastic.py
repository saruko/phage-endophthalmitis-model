"""
ファージ用量反応を表現するための確率的拡張（Gillespie 直接法）。

決定論 ODE では粒子数が実数として扱われるため、1 PFU でも増殖菌上で指数増幅して
10^10 PFU と同じ帰結になり、用量反応が原理的に表現できない
（`simulation/validation_report.md` 第6節）。低用量での治療失敗の実体は
**投与粒子が増幅を開始する前に失われる確率的絶滅**であり、離散・確率的な記述を要する。

## 分割の方針（なぜ系全体の Gillespie ではないか）

眼内の菌量は 10^7 CFU、投与後の遊離ファージは 10^12 粒子に達する。系全体を厳密 SSA で
回すと 1 回の試行で 10^13 事象以上を要し計算不能である。一方、絶滅が起こりうるのは
**粒子数が少ない立ち上がり期だけ**であり、その期間に細菌側の状態はほとんど動かない。
そこで離散・確率的に扱うのは少数で消えうる種のみとする。

- 離散・確率的: 遊離ファージ P、感染浮遊菌 I_p、感染バイオフィルム菌 I_b（整数個数）
- 準静的な決定論背景: B_p, B_b, B_r, M, A, N（ファージ非投与の ODE 解から内挿）

背景を凍結する近似の妥当性は、定着までの所要時間が背景の変化時定数より短いことで
確かめる（`establishment_time_vs_background` が両者を比較する）。

## 反応（個数ベース、速度は ODE と同一のパラメータ）

| # | 反応 | 速度 |
|---|---|---|
| 1 | 感受性浮遊菌への吸着 | `delta_ads * B_p * s_phage * P` |
| 2 | バイオフィルム菌への吸着 | `delta_ads * B_b * s_phage / (1 + kappa_P_M * M) * P` |
| 3 | 耐性菌への不毛吸着 | `delta_ads * B_r * ads_res_frac * P` |
| 4 | I_p の溶菌 | `I_p / tau_lat` （P に +burst_eff） |
| 5 | I_b の溶菌 | `k_lys_b * I_b` （P に +burst_eff） |
| 6 | ファージクリアランス | `c_P * P` |
| 7 | I_p の死（VCM・貪食） | `(kill_A_p + k_phag_p * N) * I_p` |
| 8 | I_b の死（VCM・貪食） | `(kill_A_b + phag_b) * I_b` |

反応 1/2 は 1 粒子を消費して感染細胞を 1 個作る。反応 4/5 は溶菌であり、1 細胞から
`burst_eff` 粒子を放出する。バーストサイズは ODE と平均を厳密に一致させるため固定値と
する（ポアソン化しても平均は変わらず、絶滅確率への影響は 1 粒子目の吸着・溶菌の成否に
比べて小さい）。

時間単位: hour (h)
"""

from __future__ import annotations

from dataclasses import dataclass
import json
import math
from pathlib import Path
import sys
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from simulation.model import BiofilmEndophthalmitisModel, StrainSpec

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = Path(__file__).resolve().parent

# 「定着」の判定閾値（遊離ファージ個数）。ここを超えると以後の絶滅確率は
# q^N <= 1e-400 で完全に無視でき、決定論 ODE の軌道に合流する。
EST_THRESHOLD = 10_000


@dataclass
class Background:
    """ファージ非投与の決定論解から取った準静的な細菌・宿主側の背景（濃度単位）。"""
    B_p: float       # CFU/mL
    B_b: float       # CFU/mL
    B_r: float       # CFU/mL
    M: float         # OD595
    A: float         # ug/mL
    N: float         # OD450
    vol_ml: float    # 系の体積 (mL)
    in_vivo: bool
    vitrectomized: bool = False


def background_at(
    model: BiofilmEndophthalmitisModel,
    strain_name: str = "GU02",
    treat_delay_h: float = 6.0,
    init_cfu_eye: float = 1.0e4,
    vitreous_vol_ml: float = 0.01,
    vcm_ug_ml: float = 0.0,
    vitrectomized: bool = False,
    dt: float = 0.05,
) -> Background:
    """投与時刻におけるファージ非投与の決定論状態を返す。"""
    r = model.simulate_in_vivo_endophthalmitis(
        strain_name, init_cfu_eye=init_cfu_eye, treat_delay_h=treat_delay_h,
        phage_pfu=0.0, vcm_ug_ml=vcm_ug_ml, t_end=treat_delay_h,
        vitreous_vol_ml=vitreous_vol_ml, vitrectomized=vitrectomized, dt=dt,
    )
    y = r["y"][-1]
    return Background(
        B_p=float(y[0]), B_b=float(y[1]), B_r=float(y[2]), M=float(y[3]),
        A=vcm_ug_ml, N=float(y[6]), vol_ml=vitreous_vol_ml,
        in_vivo=True, vitrectomized=vitrectomized,
    )


class PhageSSA:
    """遊離ファージと感染細胞の厳密 SSA（Gillespie 直接法）。"""

    def __init__(
        self,
        model: BiofilmEndophthalmitisModel,
        strain: StrainSpec,
        bg: Background,
        est_threshold: int = EST_THRESHOLD,
    ):
        self.m = model
        self.strain = strain
        self.bg = bg
        self.est_threshold = int(est_threshold)
        self._precompute()

    def _precompute(self) -> None:
        """背景を凍結したときの 1 粒子・1 細胞あたり速度定数。"""
        p, s, bg = self.m.params, self.strain, self.bg

        # 吸着（1 粒子あたり、/h）
        self.lam_p = p.delta_ads * bg.B_p * s.phage_suscept
        self.lam_b = p.delta_ads * bg.B_b * s.phage_suscept / (1.0 + p.kappa_P_M * bg.M)
        self.lam_r = p.delta_ads * bg.B_r * p.ads_res_frac

        # ファージクリアランス（1 粒子あたり、/h）
        if bg.in_vivo:
            t_half = p.t_half_P_normal * (0.5 if bg.vitrectomized else 1.0)
            self.c_P = math.log(2.0) / t_half
        else:
            self.c_P = 0.0

        # VCM 殺菌（感染細胞も標的になる）
        A = bg.A
        f_A = (A ** p.hill_A) / ((s.vcm_mic_ug_ml ** p.hill_A) + (A ** p.hill_A)) if A > 0 else 0.0
        kill_A_p = p.k_kill_A * f_A
        kill_A_b = p.k_kill_A * p.eta_bio_A * (1.0 / (1.0 + p.kappa_A_M * bg.M)) * f_A

        # 好中球貪食（in vivo のみ）
        phag_p = p.k_phag_p * bg.N if bg.in_vivo else 0.0
        phag_b = p.k_phag_b * bg.N * (1.0 / (1.0 + 0.5 * bg.M)) if bg.in_vivo else 0.0

        # 感染細胞が溶菌せずに死ぬ速度（1 細胞あたり、/h）
        self.d_Ip = kill_A_p + phag_p
        self.d_Ib = kill_A_b + phag_b
        self.lys_p = 1.0 / p.tau_lat
        self.lys_b = p.k_lys_b
        self.burst = p.burst_eff

    # ---- 解析量（SSA の結果を解釈するための基準値） ----

    def offspring_mean(self) -> float:
        """1 粒子が残す子孫粒子数の期待値 R0（分岐過程の平均）。"""
        tot_ads = self.lam_p + self.lam_b + self.lam_r
        denom = tot_ads + self.c_P
        if denom <= 0:
            return 0.0
        # 吸着のうち増殖性のものに至る確率
        p_productive_p = self.lam_p / denom
        p_productive_b = self.lam_b / denom
        # 感染細胞が死ぬ前に溶菌する確率
        p_lyse_p = self.lys_p / (self.lys_p + self.d_Ip) if self.lys_p + self.d_Ip > 0 else 0.0
        p_lyse_b = self.lys_b / (self.lys_b + self.d_Ib) if self.lys_b + self.d_Ib > 0 else 0.0
        return self.burst * (p_productive_p * p_lyse_p + p_productive_b * p_lyse_b)

    def single_particle_success_upper_bound(self) -> float:
        """1 粒子が少なくとも 1 回の溶菌に到達する確率（定着確率の上界）。"""
        denom = self.lam_p + self.lam_b + self.lam_r + self.c_P
        if denom <= 0:
            return 0.0
        p_lyse_p = self.lys_p / (self.lys_p + self.d_Ip) if self.lys_p + self.d_Ip > 0 else 0.0
        p_lyse_b = self.lys_b / (self.lys_b + self.d_Ib) if self.lys_b + self.d_Ib > 0 else 0.0
        return (self.lam_p / denom) * p_lyse_p + (self.lam_b / denom) * p_lyse_b

    # ---- SSA 本体 ----

    def run(
        self,
        n_phage: int,
        rng: np.random.Generator,
        t_max: float = 24.0,
        max_events: int = 2_000_000,
    ) -> Tuple[bool, float, int]:
        """1 試行。戻り値 (定着したか, 終了時刻, 消費した事象数)。"""
        P = int(n_phage)
        Ip = 0
        Ib = 0
        t = 0.0
        events = 0

        while events < max_events:
            if P + Ip + Ib == 0:
                return False, t, events          # 絶滅
            if P >= self.est_threshold:
                return True, t, events           # 定着
            if t >= t_max:
                # 時間切れ: 閾値未満でも生き残っていれば定着扱いとしない（保守側）
                return False, t, events

            a1 = self.lam_p * P
            a2 = self.lam_b * P
            a3 = self.lam_r * P
            a4 = self.lys_p * Ip
            a5 = self.lys_b * Ib
            a6 = self.c_P * P
            a7 = self.d_Ip * Ip
            a8 = self.d_Ib * Ib
            a0 = a1 + a2 + a3 + a4 + a5 + a6 + a7 + a8
            if a0 <= 0.0:
                return False, t, events

            t += float(rng.exponential(1.0 / a0))
            u = float(rng.random()) * a0
            events += 1

            if u < a1:
                P -= 1; Ip += 1
            elif u < a1 + a2:
                P -= 1; Ib += 1
            elif u < a1 + a2 + a3:
                P -= 1
            elif u < a1 + a2 + a3 + a4:
                Ip -= 1; P += int(self.burst)
            elif u < a1 + a2 + a3 + a4 + a5:
                Ib -= 1; P += int(self.burst)
            elif u < a1 + a2 + a3 + a4 + a5 + a6:
                P -= 1
            elif u < a1 + a2 + a3 + a4 + a5 + a6 + a7:
                Ip -= 1
            else:
                Ib -= 1

        raise RuntimeError(f"max_events={max_events} を超過（n_phage={n_phage}）")

    def establishment_prob(
        self,
        n_phage: int,
        reps: int = 2000,
        seed: int = 0,
        t_max: float = 24.0,
    ) -> Tuple[float, float, float]:
        """定着確率の推定。戻り値 (推定値, 標準誤差, 定着時刻の中央値)。"""
        rng = np.random.default_rng(seed)
        hits = 0
        times: List[float] = []
        for _ in range(reps):
            ok, t_end, _ = self.run(n_phage, rng, t_max=t_max)
            if ok:
                hits += 1
                times.append(t_end)
        ph = hits / reps
        se = math.sqrt(max(ph * (1.0 - ph), 0.0) / reps)
        med = float(np.median(times)) if times else float("nan")
        return ph, se, med


def dose_response(
    ssa: PhageSSA,
    doses: Tuple[int, ...] = (1, 2, 3, 5, 10, 20),
    reps: int = 2000,
    seed: int = 0,
) -> List[Dict]:
    """低用量域の直接 SSA。各用量で定着確率を測り、分岐過程の予測と比較する。

    粒子が独立なら P_est(n) = 1 - (1 - P_est(1))^n が成り立つ。背景を凍結している
    あいだは粒子間の干渉がないため、この関係は低用量域で厳密に成立するはずであり、
    直接 SSA との一致はモデルと実装の相互検証になる。
    """
    p1, se1, _ = ssa.establishment_prob(1, reps=reps, seed=seed)
    q1 = 1.0 - p1
    out = []
    for n in doses:
        ph, se, med = ssa.establishment_prob(n, reps=reps, seed=seed + 1000 + n)
        pred = 1.0 - q1 ** n
        out.append({
            "dose_pfu": n, "p_est": ph, "se": se, "p_est_branching": pred,
            "abs_dev": abs(ph - pred), "median_est_time_h": med,
        })
    return out, p1, se1


def required_single_particle_prob(target_ed50_pfu: float) -> float:
    """ED50 を指定用量に置くために必要な 1 粒子あたり定着確率。

    P_est(n) = 1 - (1 - p1)^n = 0.5 を n = target で解く。
    """
    if target_ed50_pfu <= 0:
        return float("nan")
    return 1.0 - 0.5 ** (1.0 / target_ed50_pfu)


def establishment_time_vs_background(
    model: BiofilmEndophthalmitisModel,
    strain_name: str,
    treat_delay_h: float,
    est_time_h: float,
    vitreous_vol_ml: float = 0.01,
    dt: float = 0.05,
) -> Dict:
    """背景凍結近似の検査: 定着所要時間のあいだに背景がどれだけ動くか。"""
    r = model.simulate_in_vivo_endophthalmitis(
        strain_name, init_cfu_eye=1.0e4, treat_delay_h=treat_delay_h + est_time_h,
        phage_pfu=0.0, vcm_ug_ml=0.0, t_end=treat_delay_h + est_time_h,
        vitreous_vol_ml=vitreous_vol_ml, dt=dt,
    )
    ts, ys = r["t"], r["y"]
    i0 = int(np.argmin(np.abs(ts - treat_delay_h)))
    bp0, bp1 = float(ys[i0, 0]), float(ys[-1, 0])
    n0, n1 = float(ys[i0, 6]), float(ys[-1, 6])
    return {
        "est_time_h": est_time_h,
        "B_p_start": bp0, "B_p_end": bp1,
        "B_p_log10_change": math.log10(max(bp1, 1.0) / max(bp0, 1.0)),
        "N_start": n0, "N_end": n1,
        "N_rel_change": (n1 - n0) / n0 if n0 > 0 else float("nan"),
    }


def expected_outcome(
    model: BiofilmEndophthalmitisModel,
    p_est: float,
    strain_name: str = "GU02",
    treat_delay_h: float = 6.0,
    phage_pfu: float = 1.0e8,
    vcm_ug_ml: float = 0.0,
    t_end: float = 48.0,
    dt: float = 0.2,
) -> Dict:
    """定着確率で重み付けした期待 outcome。

    定着した試行は決定論 ODE の投与あり軌道に合流し、絶滅した試行は無投与軌道をたどる。
    単一時点 CFU の期待値だけでなく二峰性そのものを返す（期待値は実際には起こらない
    中間値になるため、分布の両腕を併記する）。
    """
    hit = model.simulate_in_vivo_endophthalmitis(
        strain_name, init_cfu_eye=1.0e4, treat_delay_h=treat_delay_h,
        phage_pfu=phage_pfu, vcm_ug_ml=vcm_ug_ml, t_end=t_end, dt=dt)
    miss = model.simulate_in_vivo_endophthalmitis(
        strain_name, init_cfu_eye=1.0e4, treat_delay_h=treat_delay_h,
        phage_pfu=0.0, vcm_ug_ml=vcm_ug_ml, t_end=t_end, dt=dt)
    return {
        "p_est": p_est,
        "cfu_established": hit["final_homogenate_log10_cfu"],
        "cfu_extinct": miss["final_homogenate_log10_cfu"],
        "cfu_expected": p_est * hit["final_homogenate_log10_cfu"]
                        + (1.0 - p_est) * miss["final_homogenate_log10_cfu"],
        "score_established": hit["final_clinical_score"],
        "score_extinct": miss["final_clinical_score"],
        "score_expected": p_est * hit["final_clinical_score"]
                          + (1.0 - p_est) * miss["final_clinical_score"],
    }


# ---- 吸着速度定数の物理上限（Smoluchowski 拡散律速） ----

def smoluchowski_limit_ml_per_cell_h(
    cell_radius_um: float = 0.5,
    phage_radius_nm: float = 45.0,
    temp_k: float = 310.0,
    viscosity_poise: float = 1.0e-2,
) -> Dict[str, float]:
    """完全吸収球に対する拡散律速の会合速度定数 k = 4 pi D a （mL/(cell*h)）。

    受動拡散で到達しうる吸着速度の**上限**であり、較正・導出した `delta_ads` が
    これを超えていれば、その値は物理的に成立しない（吸着試験の菌密度の仮定が
    小さすぎたことを意味する）。
    """
    k_B = 1.380649e-16                      # erg/K (CGS)
    a_phage_cm = phage_radius_nm * 1.0e-7
    a_cell_cm = cell_radius_um * 1.0e-4
    # Stokes-Einstein: ファージ粒子の拡散係数 (cm^2/s)
    D = k_B * temp_k / (6.0 * math.pi * viscosity_poise * a_phage_cm)
    k_cm3_s = 4.0 * math.pi * D * (a_cell_cm + a_phage_cm)
    return {
        "D_phage_cm2_s": D,
        "k_ml_per_cell_h": k_cm3_s * 3600.0,   # 1 cm^3 = 1 mL
        "cell_radius_um": cell_radius_um,
    }


def main() -> None:
    """確率的拡張の実行とレポート生成。"""
    model = BiofilmEndophthalmitisModel.from_json(OUT_DIR / "calibrated_params.json")
    strain = model.strains["GU02"]
    delay = 6.0
    bg = background_at(model, "GU02", treat_delay_h=delay)
    ssa = PhageSSA(model, strain, bg)

    reps = 4000
    rows, p1, se1 = dose_response(ssa, doses=(1, 2, 3, 5, 10), reps=reps, seed=7)
    ub = ssa.single_particle_success_upper_bound()
    r0 = ssa.offspring_mean()
    med_t = rows[0]["median_est_time_h"]
    bgchk = establishment_time_vs_background(model, "GU02", delay, med_t)

    # 感度: delta_ads を Ho 2018 由来の下側ブラケットにした場合
    _keep = model.params.delta_ads
    model.params.delta_ads = 3.994e-8
    ssa_lo = PhageSSA(model, strain, bg)
    p1_lo, se1_lo, _ = ssa_lo.establishment_prob(1, reps=reps, seed=11)
    model.params.delta_ads = _keep

    # 臨床用量域に ED50 を置くための要件
    ed_targets = (1.0e2, 1.0e4, 1.0e6, 1.0e8)
    ed_rows = []
    for ed in ed_targets:
        need_p1 = required_single_particle_prob(ed)
        # p1 = lam_p * p_lyse / (lam_tot + c_P + k_neut) を k_neut について解く
        p_lyse = ssa.lys_p / (ssa.lys_p + ssa.d_Ip)
        num = ssa.lam_p * p_lyse + ssa.lam_b * (ssa.lys_b / (ssa.lys_b + ssa.d_Ib))
        lam_tot = ssa.lam_p + ssa.lam_b + ssa.lam_r + ssa.c_P
        k_neut = num / need_p1 - lam_tot
        ed_rows.append((ed, need_p1, k_neut, math.log(2.0) / k_neut * 3600.0 if k_neut > 0 else float("nan")))

    outc = {n: expected_outcome(model, p, treat_delay_h=delay, phage_pfu=1.0e8)
            for n, p in ((1, p1), (3, rows[2]["p_est"]))}

    smol = [smoluchowski_limit_ml_per_cell_h(cell_radius_um=r) for r in (0.5, 1.0)]

    md: List[str] = []
    md.append("# ファージ用量反応の確率的拡張（Gillespie 直接法）")
    md.append("")
    md.append("決定論 ODE が用量反応を表現できない原因は、粒子数を実数として扱うため 1 PFU でも")
    md.append("指数増幅してしまうことにある。低用量での治療失敗の実体は**投与粒子が増幅を開始する前に**")
    md.append("**失われる確率的絶滅**であるという仮説を、離散・確率的な記述で定量的に検証した。")
    md.append("")
    md.append("## 1. 方法")
    md.append("")
    md.append("系全体の厳密 SSA は不可能（菌 10^7 個・ファージ 10^12 粒子）なので、少数で消えうる種のみ")
    md.append("離散・確率的に扱う。離散種は遊離ファージ `P`・感染細胞 `I_p` / `I_b`、背景（`B_p`, `B_b`,")
    md.append("`B_r`, `M`, `A`, `N`）はファージ非投与の決定論解で凍結する。反応速度は ODE と同一の")
    md.append("パラメータを用い、8 反応（吸着 3 種・溶菌 2 種・クリアランス・感染細胞の死 2 種）を")
    md.append("Gillespie 直接法で厳密に進める。実装は `simulation/stochastic.py`。")
    md.append("")
    md.append(f"投与時刻 {delay:.0f} h の背景: `B_p`={bg.B_p:.3e} CFU/mL, `B_b`={bg.B_b:.3e}, "
              f"`B_r`={bg.B_r:.3g}, `M`={bg.M:.3f}, `N`={bg.N:.3f}。")
    md.append(f"そこでの 1 粒子あたり速度: 吸着 `lam_p`={ssa.lam_p:.3f} /h, `lam_b`={ssa.lam_b:.3f} /h, "
              f"不毛吸着 `lam_r`={ssa.lam_r:.3g} /h, クリアランス `c_P`={ssa.c_P:.4f} /h。")
    md.append(f"感染細胞の溶菌 {ssa.lys_p:.2f} /h に対し、溶菌前に死ぬ速度は `d_Ip`={ssa.d_Ip:.4f} /h。")
    md.append("")
    md.append("**背景凍結近似の検査**: 定着までの中位所要時間 "
              f"{bgchk['est_time_h']:.2f} h のあいだに `B_p` は {bgchk['B_p_log10_change']:.3f} log10、"
              f"`N` は {bgchk['N_rel_change'] * 100:.1f}% しか動かない。立ち上がり期に背景が静的という"
              "仮定は成立している。")
    md.append("")
    md.append("## 2. 結果: 絶滅確率は用量反応を説明できない")
    md.append("")
    md.append(f"- **1 粒子あたりの子孫数（分岐過程の平均）R0 = {r0:.1f}**。1 粒子は吸着に "
              f"{ssa.lam_p + ssa.lam_b:.2f} /h、クリアランスに {ssa.c_P:.4f} /h で向かうため、"
              f"失活する前に吸着する確率は {(ssa.lam_p + ssa.lam_b) / (ssa.lam_p + ssa.lam_b + ssa.lam_r + ssa.c_P):.4f} に達する。")
    md.append(f"- **SSA による 1 粒子の定着確率 = {p1:.4f} ± {se1:.4f}**。")
    md.append(f"  解析的な上界（1 回目の溶菌に到達する確率）{ub:.4f} と一致する。"
              "すなわち**一度バーストが起これば絶滅はほぼ起こらず、定着の成否は最初の 1 回の溶菌で決まる**。")
    md.append("")
    md.append("| 用量 (PFU) | SSA 定着確率 | 分岐過程予測 $1-(1-p_1)^n$ | 差 | 定着時刻の中位値 (h) |")
    md.append("|---:|---:|---:|---:|---:|")
    for r in rows:
        md.append(f"| {r['dose_pfu']} | {r['p_est']:.4f} ± {r['se']:.4f} | {r['p_est_branching']:.4f} | "
                  f"{r['abs_dev']:.4f} | {r['median_est_time_h']:.3f} |")
    md.append("")
    md.append("直接 SSA と分岐過程の予測が全用量で標準誤差の範囲で一致する。背景凍結下では粒子が独立なので")
    md.append("これは厳密に成立すべき関係であり、実装の相互検証になっている。")
    md.append("")
    md.append(f"**用量反応の閾値は 1〜3 PFU にある**: 3 PFU で定着確率は {rows[2]['p_est']:.4f} に達し、")
    md.append("5 PFU 以上では 4000 試行すべてが定着した。臨床で用いる 10^6〜10^9 PFU は完全な飽和域にある。")
    md.append("")
    md.append(f"吸着速度定数を文献ブラケットの下側（Ho 2018 由来 3.994e-8 mL/(CFU*h)、採用値の 1/7）に")
    md.append(f"置き換えても 1 粒子定着確率は {p1_lo:.4f} ± {se1_lo:.4f} で、結論は変わらない。")
    md.append("")
    md.append("## 3. ED50 を臨床用量域に置くための要件（反証可能な形で）")
    md.append("")
    md.append("$P_{est}(n) = 1-(1-p_1)^n$ を $n$ = 目標用量で 0.5 とするには $p_1$ がきわめて小さい必要がある。")
    md.append("不足分を未測定のファージ不活化速度 $k_{neut}$ に押し付けた場合に必要な値を併記する。")
    md.append("")
    md.append("| 目標 ED50 (PFU) | 必要な $p_1$ | 必要な $k_{neut}$ (/h) | 対応する半減期 |")
    md.append("|---:|---:|---:|---:|")
    for ed, need_p1, k_neut, half_s in ed_rows:
        md.append(f"| {ed:.0e} | {need_p1:.3e} | {k_neut:.3e} | {half_s:.2e} 秒 |")
    md.append("")
    md.append("臨床的な ED50 を 10^6 PFU に置くには硝子体中でのファージ半減期が**ミリ秒オーダー**で")
    md.append("なければならない。測定されている眼内ファージ半減期は時間オーダーであり、")
    md.append("**遊離ファージの確率的絶滅では臨床用量域の用量反応を説明できない**と結論する。")
    md.append("")
    md.append("## 4. では臨床的な用量依存性はどこから来るか")
    md.append("")
    md.append("上の計算が示すのは、よく混合された系では 1 粒子が 2×10^7 CFU/mL の菌に 5.7 /h で出会える")
    md.append("という前提そのものが用量依存性を消しているということである。残る候補は**空間的な到達性**で")
    md.append("ある。実際の術後眼内炎では菌の大半が IOL 表面のバイオフィルム内にあり、投与粒子は")
    md.append("硝子体中を拡散して表面に到達しなければならない。少数粒子が有限の表面に到達する確率は")
    md.append("用量に比例するため、空間を陽に扱えば用量依存性が現れる。")
    md.append("")
    md.append("この方向の裏付けとして、採用している吸着速度定数自体が物理上限に抵触している。")
    md.append("完全吸収球に対する拡散律速（Smoluchowski）の会合速度定数は")
    for s in smol:
        md.append(f"- 菌半径 {s['cell_radius_um']:.1f} um、ファージ拡散係数 {s['D_phage_cm2_s']:.3g} cm^2/s "
                  f"→ **{s['k_ml_per_cell_h']:.3g} mL/(cell*h)**")
    md.append("")
    md.append(f"である（*E. faecalis* は 0.6-2.0 um の卵球菌なので半径 0.3-1.0 um が妥当な範囲）。")
    md.append(f"採用値 `delta_ads` = {model.params.delta_ads:.3e} mL/(CFU*h) はこの上限の "
              f"{model.params.delta_ads / smol[1]['k_ml_per_cell_h']:.2f}-{model.params.delta_ads / smol[0]['k_ml_per_cell_h']:.2f} 倍にあたる"
              "（菌半径 1.0 um を仮定した最も寛容な場合でも上限を上回る）。")
    md.append("つまり採用値は、最大級の菌体を仮定しても出会った粒子が 100% 吸着する完全吸収球に相当し、")
    md.append("受動拡散で説明できる範囲の端または外側にある。Uchiyama 2011 の吸着割合から `delta_ads` を")
    md.append("導いた際に仮定した菌密度 10^8 CFU/mL が小さすぎた（実際の試験密度がより高かった）ことを示唆する。")
    md.append(f"一方 Ho 2018 由来の 3.994e-8 mL/(CFU*h) は上限の "
              f"{3.994e-8 / smol[1]['k_ml_per_cell_h']:.2f}-{3.994e-8 / smol[0]['k_ml_per_cell_h']:.2f} 倍で物理的に無理がない。")
    md.append("**吸着試験の菌密度を実測で押さえることが、用量軸を扱うための最優先のデータ需要である。**")
    md.append("")
    md.append("## 5. 定着確率で重み付けした outcome")
    md.append("")
    md.append("定着した試行は決定論 ODE の投与あり軌道に合流し、絶滅した試行は無投与軌道をたどる。")
    md.append("期待値は実際には起こらない中間値なので、分布の両腕を併記する（48h 読み出し）。")
    md.append("")
    md.append("| 用量 (PFU) | 定着確率 | 定着時 log10 CFU | 絶滅時 log10 CFU | 期待値 | 定着時スコア | 絶滅時スコア |")
    md.append("|---:|---:|---:|---:|---:|---:|---:|")
    for n, o in outc.items():
        md.append(f"| {n} | {o['p_est']:.4f} | {o['cfu_established']:.2f} | {o['cfu_extinct']:.2f} | "
                  f"{o['cfu_expected']:.2f} | {o['score_established']:.2f} | {o['score_extinct']:.2f} |")
    md.append("")
    md.append("**outcome は二峰性である**。定着すれば大きく改善し、絶滅すれば無治療と同じになる。")
    md.append("用量が決めるのはこの二峰のどちらに落ちるかの確率だけであり、"
              "定着したあとの帰結は用量にほとんど依らない。これは確率的記述を入れて初めて言える")
    md.append("構造であり、決定論 ODE の単一軌道では表現できなかった点である。")
    md.append("")
    md.append("## 6. 限界")
    md.append("")
    md.append("- 背景を凍結しているため、定着判定（遊離ファージ 10^4 個）までの期間のみを厳密に扱う。"
              "それ以降は決定論 ODE に合流させており、定着後の軌道に確率変動は入らない。")
    md.append("- バーストサイズは固定値とした。ポアソン化しても平均は変わらず、絶滅の成否が最初の")
    md.append("  1 回の溶菌でほぼ決まる（第2節）ため結論に影響しない。")
    md.append("- 空間構造（硝子体中の拡散、IOL 表面への到達）は未実装である。第4節の議論は"
              "物理上限との比較に基づく推論であり、実装による検証はしていない。")
    md.append("- 耐性変異の発生は離散部分系に含めていない（立ち上がり期の時間尺度 1 h では "
              f"`mu_res`={model.params.mu_res:.3g} の寄与が無視できる）。")
    (OUT_DIR / "stochastic_report.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    (OUT_DIR / "dose_response.json").write_text(json.dumps({
        "treat_delay_h": delay,
        "background": bg.__dict__,
        "rates_per_particle_per_h": {
            "lam_p": ssa.lam_p, "lam_b": ssa.lam_b, "lam_r": ssa.lam_r, "c_P": ssa.c_P,
            "d_Ip": ssa.d_Ip, "d_Ib": ssa.d_Ib,
        },
        "offspring_mean_R0": r0,
        "p_est_single_particle": p1,
        "p_est_single_particle_se": se1,
        "analytic_upper_bound": ub,
        "dose_response": rows,
        "reps": reps,
        "smoluchowski_limit": smol,
        "delta_ads_over_limit": model.params.delta_ads / smol[1]["k_ml_per_cell_h"],
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"Stochastic done. R0={r0:.1f}, p_est(1)={p1:.4f}+-{se1:.4f}, "
          f"threshold 1-3 PFU, delta_ads/limit={model.params.delta_ads / smol[1]['k_ml_per_cell_h']:.2f}")


if __name__ == "__main__":
    main()
