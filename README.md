# phage-endophthalmitis-model

**English** | [日本語](#日本語)

A mechanistic mathematical model and in-silico simulator of bacteriophage `phiEF14H1` plus vancomycin (VCM) therapy against *Enterococcus faecalis* postoperative endophthalmitis and intraocular lens (IOL) biofilm.

The model is calibrated exclusively against quantitative data extracted from published literature, and is built to answer one question: **how should the phage dose be designed?** The conclusion reached is that dose-response does not arise from the balance of bacterial growth and killing, but from the probability that an injected particle reaches the infection focus. This in turn establishes that the published mouse injection model is structurally incapable of showing dose-response, and fixes quantitatively the conditions under which a measurable experiment can exist.

> **Status of the numbers.** Every value in this repository is a **model prediction based on published literature**, not a new experimental measurement. Predicted quantities such as ED50 are unvalidated and are intended as the design basis for validation experiments. The observations that would falsify the model are stated explicitly in §6.7 of the protocol.

---

## 1. What was done

```
literature extraction  ->  mechanistic ODE model  ->  calibration + identifiability  ->  is the prediction usable?
                                                                                         | no (no dose-response)
                                                                                         v
            isolate the cause:  stochastic extinction  ->  spatial accessibility  ->  spatial stochastic process
                                                                                         |
                                                                                         v
                                                                        a measurable experimental design
```

1. **Structuring the literature.** Quantitative values were extracted from published papers into a single source-of-truth CSV, recording per row the provenance (`value_source`) and evidence tier (T1-T3, N). Parameters were split into those fixed from literature and those determined by calibration.
2. **Mechanistic ODE model.** Ten state variables (planktonic, biofilm and resistant bacteria; EPS; phage; VCM; neutrophils; tissue damage; two infected-cell compartments). Phage adsorption follows mass action; the latent period is represented explicitly by infected-cell compartments.
3. **Two-stage calibration with explicit identifiability.** Calibration proceeds in an in vitro stage and an in vivo stage. A profile-loss scan identifies the parameters this dataset cannot determine; those are fixed at literature values, each with a recorded source ID.
4. **Testing whether the prediction is usable.** After calibration, the dose axis and the timing axis were checked for clinical design usefulness. **They were not usable** - 1 PFU and 10^10 PFU differ by only 0.15 log - so the cause was isolated step by step.
5. **Three extensions to identify the cause.** Stochastic extinction (Gillespie) -> rejected. Spatial accessibility (reaction-diffusion) -> dose-response appears. Spatial stochastic process (RDME) -> ED50 pinned to within 30%.
6. **Translation into an experimental design.** From the established mechanism, the conditions under which dose-response is measurable (species, intervention time, injection position, dose ladder, endpoint, sample size) were derived.

Each stage implements a test capable of rejecting the previous stage's conclusion (§4).

---

## 2. Main findings

### Dose-response originates in spatial accessibility

The governing length is the **screening length $\sqrt{D/k} = 0.69$ mm**, set by the phage clearance rate $k$ and the diffusion coefficient $D$. The probability that an injected particle reaches the focus (IOL / lens capsule) depends exponentially on distance, so geometry alone moves ED50 by five orders of magnitude.

| Condition | Predicted ED50 |
|---|---:|
| Mouse eye (vitreous 0.01 mL) | 1.2 PFU |
| Rabbit eye (vitreous 1.5 mL, mid-vitreous injection) | 171 PFU |
| Human eye (vitreous 4 mL, 5 mm from focus) | 3.4 × 10² PFU |
| Human eye (9 mm from focus) | 1.7 × 10⁵ PFU |

In a well-mixed system (deterministic ODE and non-spatial Gillespie alike) the establishment probability of a single particle reaches 0.88, so **dose-response cannot appear in principle**. The hypothesis that low-dose failure reflects stochastic extinction was rejected: placing ED50 at 10⁶ PFU would require a vitreous phage half-life on the order of milliseconds.

### Dose-response has a precondition: bacterial localization

Once the planktonic density in the vitreous exceeds a critical value of **4.12 × 10³ CFU/mL**, phage can amplify autonomously on surrounding planktonic cells without ever reaching the focus (local $R_0 > 1$). ED50 then collapses to a few PFU and dose-response vanishes. **Dose design is therefore meaningful only in the early postoperative phase, while bacteria remain localized on the IOL and lens capsule.**

### The published mouse model cannot measure dose-response

It fails for two independent reasons. (1) The eye spans only 1.5 screening lengths, so essentially any dose reaches the focus. (2) The planktonic density at the time of dosing, 2 × 10⁷ CFU/mL, is roughly 5000× the critical density. **Dose design must not be extrapolated from mouse data.**

### Outcome is bimodal, so single-timepoint CFU is the wrong endpoint

If the phage establishes, the outcome improves greatly; if it goes extinct, the outcome equals no treatment (4.4 vs 6.8 log₁₀ CFU at a 48 h readout). Dose determines only the probability of landing in one mode or the other. The primary endpoint should therefore be **binary (proportion of treatment successes)**, not mean log CFU. On the timing axis as well, CFU at a fixed absolute time is confounded by the readout window - earlier dosing leaves longer for post-treatment regrowth - so a clinical score at a matched post-treatment interval is used instead.

### The in vitro survivor floor is not spatial in origin

The quasi-steady penetration depth is 0.39 µm, under 1% of the 49.8 µm thickness, but this is not the depth to which killing extends. Progeny released by lysis infect their neighbours, making the front autocatalytic (Fisher-KPP type) with velocity $2\sqrt{D_{\text{eps}} k_{\text{lys},b}} = 93$ µm/h, which sweeps the full thickness in 0.53 h. Reproducing the observed 2.67 log reduction by the front alone would require intra-EPS diffusion at 7.6 × 10⁻⁴ of the value in water - outside the reported range of 1/10 to 1/100 - and would in any case be non-robust, since ±3% in front velocity swings the result from 1.4 log to complete clearance. **A refractory fraction (the generation rate of phage-insusceptible cells) remains necessary.**

---

## 3. What it can and cannot do

### Can

- **Mechanistic comparison of treatment scenarios.** Time courses of bacterial load, EPS, neutrophils and clinical score under varying strain (esp-positive/negative, VRE), phage dose, VCM concentration, treatment delay and vitrectomy status. Interactive in `simulation/app.html`, which runs in a browser with no dependencies.
- **Quantitative conditions for dose design.** Given species, eye size, injection position, intervention time and vitreous bacterial load, it predicts whether dose-response is measurable at all, and its ED50.
- **Numbers for experimental design.** Dose-ladder spacing (the 10-90% width of the curve is 1.34 log), required sample size (binary endpoint), and the intervention time window.
- **Parameter provenance tracking.** For every number: which paper, which figure or table, whether it is an assumption, and whether it was fixed or calibrated - traceable per row.
- **Assumption-failure checks.** Physical consistency tests, e.g. whether the adsorption rate constant exceeds the diffusion-limited (Smoluchowski) upper bound.

### Cannot (known limitations)

- **Predict absolute treatment outcomes.** The calibration data are single timepoints only - 6 h in vitro and 24 h in vivo, 36 rows in total. With no time series, individual parameters are constrained only as products or ratios.
- **Guarantee the absolute value of ED50.** ED50 depends **exponentially on the intraocular phage half-life** through the screening length $\sqrt{D/k}$. That value (currently 18 h) is an unmeasured fixed input, and over the range 3-54 h ED50 moves by 3.6 log. This is the single largest uncertainty.
- **Describe the spatial structure realistically.** The geometry is an idealized 1-D spherically symmetric concentric arrangement. The actual non-concentric placement of injection site and lens capsule, and mixing by vitreous convection or liquefaction, are not represented. Convection would raise the reach probability and lower ED50.
- **Separate genetic resistance from persisters.** No study reports the persister cell fraction in *E. faecalis*, so both are represented jointly as the generation rate of a phage-insusceptible fraction.
- **Reproduce spontaneous IOL biofilm detachment beyond 48 h.** This is instability under physical washing and is out of scope (flagged with a warning only).
- **Claim `phiEF14H1`-specific kinetics.** Burst size, adsorption and resistance emergence frequency are all extrapolated from related phages.

The full list of limitations is enumerated in §6 of `simulation/validation_report.md`.

---

## 4. Verification approach

Each extension is verified by computing the same quantity with two or more independent methods and checking agreement. 46 automated tests (`unittest`).

| Quantity | Method A | Method B | Agreement |
|---|---|---|---|
| Phage particle balance | Split-step adsorption | Comparison with the dose | exact |
| Shape of the dose-response | Direct SSA | Branching process $1-(1-p_1)^n$ | within standard error |
| Single-particle establishment probability | Direct SSA | Analytic upper bound (first-lysis probability) | 0.8828 vs 0.8827 |
| Diffusion solver | Particle conservation (reflecting boundary) | Analytic limit (absorbing boundary, zero clearance) | 10⁻¹³ / exact |
| Reach probability to the focus | Numerical solution on concentric shells | Steady-state analytic point source | within 20% |
| Lytic front velocity | Reaction-diffusion numerics | Fisher-KPP $2\sqrt{Dk}$ | 3% |
| Spatial stochastic process | Backward equations on the lattice | Direct spatial SSA | 0.3-1.8 standard errors |
| Spatial stochastic process (limit) | Backward equations in the well-mixed limit | Non-spatial SSA | 0.09 standard errors |
| ED50 | Spatially exact (RDME) | Factorization $p_{\text{reach}} \times p_{\text{lyse}}$ | 1.03-1.47× |
| Browser build | JavaScript implementation | Python implementation | 6 significant figures |

Grid-spacing and time-step convergence checks, and numerical agreement between the Python and JavaScript implementations, are also part of the automated test suite.

---

## 5. Repository layout

```text
phage-endophthalmitis-model/
├── README.md                                        # this file (EN / JA)
├── LICENSE                                           # MIT (code)
├── LICENSE-DATA                                      # CC BY 4.0 (data and prose)
├── research_protocol_biofilm_v1.md                  # research protocol (background, hypotheses, equations, validation plan)
├── search_log.md                                    # literature search, extraction, exclusion and open-gap log
├── previous research/
│   └── README.md                                    # index of source full texts and how to obtain them
├── data/
│   ├── biofilm_endophthalmitis_literature_data.csv  # quantitative dataset extracted from the literature
│   └── source_citations.json                        # source metadata, evidence tiers, parameter provenance
└── simulation/
    ├── model.py                                     # 10-state ODE (split-step adsorption + pure-NumPy RK4)
    ├── calibrate.py                                 # two-stage calibration, identifiability, PRCC, figures
    ├── calibrated_params.json                       # calibrated parameters
    ├── validation_report.md                         # goodness of fit, residuals, sensitivity analysis, limitations
    ├── validation_fit.png                           # observed vs predicted
    ├── combination_synergy.png                      # dose × delay / dose × VCM landscapes
    ├── stochastic.py                                # stochastic extension (Gillespie direct method)
    ├── stochastic_report.md                         # test and rejection of the stochastic-extinction hypothesis
    ├── dose_response.json                           # dose-response curve and SSA diagnostics
    ├── spatial.py                                   # spatial reaction-diffusion (finite volume + implicit diffusion)
    ├── spatial_report.md                            # reach probability, ED50 by geometry, lytic front
    ├── spatial_results.json                         # machine-readable form of the above
    ├── spatial_stochastic.py                        # spatial stochastic process (RDME backward equations)
    ├── spatial_stochastic_report.md                 # ED50 determination and the critical planktonic density
    ├── spatial_stochastic_results.json              # machine-readable form of the above
    ├── build_ui.py                                  # standalone HTML generator
    ├── app.html                                     # self-contained interactive simulator (runs in a browser)
    └── test_*.py                                    # 46 automated verification tests (unittest)
```

**Not included in this repository.** Source-paper full texts (PDF / XML) are publisher-copyrighted and are not redistributed; `previous research/README.md` lists each source with its PMCID and how to obtain it. An internal working record is kept unpublished.

---

## 6. Composition of the literature dataset

`data/biofilm_endophthalmitis_literature_data.csv` holds 141 rows from 32 sources. The `system_mode` column separates their roles.

| Role | `system_mode` | Rows | Use |
|---|---|---:|---|
| Calibration | `in_vitro_plate`, `in_vitro_iol`, `in_vivo_mouse` | 36 | loss function in `calibrate.py` (`CALIBRATION_MODES`) |
| Excluded from analysis | `in_vitro_iol_excluded` | 2 | 48 h / 72 h IOL biofilm detachment |
| Reference only | `param_phage_kinetics`, `param_vcm_pk`, `param_vcm_pd`, `param_resistance`, `param_synergy`, `in_vitro_plate_other`, `in_vitro_device_other`, `in_vivo_mouse_other`, `clinical_cohort` | 103 | parameter prior ranges, external validity, discussion |

`evidence_tier` is T1 (primary value from the full text of a directly relevant study), T2 (abstract only, or extrapolation from another species or body site), T3 (review or reference value), N (a control arm the original paper reported as ineffective).

Caveats - rows reported as lower or upper bounds, aqueous versus vitreous sampling, differing visual-acuity thresholds, rows whose companion antibiotic is not VCM - are recorded in `data/source_citations.json` (`calibration_modes`, `bounded_values`, `identified_not_extracted`, `parameter_provenance`) and in §2 and §6 of `search_log.md`.

### Highest-priority data needs

1. **Intraocular phage half-life** (never measured) - ED50 depends on it exponentially.
2. **Phage diffusion coefficient within EPS** (never measured) - sets the lytic front velocity.
3. **Bacterial density used in the adsorption assay** (not stated in the original paper) - the adsorption rate constant depends on it linearly, and the current value exceeds the diffusion-limited upper bound.
4. **Stage-specific vitreous bacterial load in postoperative endophthalmitis** (not obtained) - sets the time window in which dose design is meaningful.
5. **Intraocular fitness cost of resistant cells** (not obtained) - currently extrapolated from gut data, and the ocular data reject a penalty roughly 30× larger.

---

## 7. Reproducing the results

Runs on standard Python with NumPy and Matplotlib only (no scipy, no pandas).

```powershell
python -u simulation/calibrate.py
```

```powershell
python -u simulation/build_ui.py
```

```powershell
python -u simulation/stochastic.py
```

```powershell
python -u simulation/spatial.py
```

```powershell
python -u simulation/spatial_stochastic.py
```

```powershell
python -m unittest simulation.test_model simulation.test_stochastic simulation.test_spatial simulation.test_spatial_stochastic -v
```

In order: calibration and the goodness-of-fit report; generation of the browser simulator; the stochastic extension; spatial reaction-diffusion; the spatial stochastic process; and the automated verification tests (about 200 s).

---

## 8. License

| Part | License |
|---|---|
| Software (`simulation/*.py`, `simulation/app.html`) | MIT - see [LICENSE](LICENSE) |
| Data and prose (`data/*`, all `*.md`, `simulation/*.json`, `simulation/*.png`) | CC BY 4.0 - see [LICENSE-DATA](LICENSE-DATA) |

`LICENSE` holds the bare MIT text so that it is machine-detectable; the per-file scope of each license is the table above.

If you use the dataset or the model predictions, please cite:

```
phage-endophthalmitis-model (saruko), CC BY 4.0,
https://github.com/saruko/phage-endophthalmitis-model
```

Full texts of the cited publications are not part of this repository and
remain the copyright of their respective publishers.

**Not clinical advice.** Every value here is an unvalidated model prediction
from published literature, not a new measurement, and must not be used to
guide the treatment of patients.

---

<a id="日本語"></a>

# 日本語

[English](#phage-endophthalmitis-model) | **日本語**

*Enterococcus faecalis* 術後眼内炎および眼内レンズ（IOL）上バイオフィルムに対する、バクテリオファージ `phiEF14H1` ＋バンコマイシン（VCM）治療の**機構的数理モデルと仮想シミュレータ**です。

公開文献から抽出した定量データのみを用いて機構モデルを較正し、**ファージ用量をどう設計すべきか**という問いに答えることを目的としています。到達した結論は「用量反応は菌の増殖・死滅の釣り合いからは生じず、投与粒子が感染巣へ到達する確率から生じる」というものです。これにより、既報のマウス注射モデルでは用量反応が原理的に観測できないこと、測定可能な実験系の条件が定量的に定まりました。

> **位置づけ**: 本リポジトリの数値はすべて**公開文献に基づくモデル予測**であり、新規の実験測定ではありません。ED50 等の予測値は未検証であり、検証実験の設計根拠として用いることを意図しています。モデルを棄却する観測条件をプロトコル第 6.7 節に明示しています。

---

## 1. 何をしたか（方針）

```
文献データ抽出  →  機構 ODE モデル  →  較正と識別可能性診断  →  予測が臨床的に使えるか検査
                                                                    ↓ 使えない（用量反応が出ない）
                                        原因の切り分け: 確率的絶滅 →  空間的到達性 →  空間確率過程
                                                                    ↓
                                                            測定可能な実験設計
```

1. **文献データの構造化**: 公開文献から定量データを抽出し、出所と証拠階層（T1〜T3, N）を行単位で記録した正本 CSV を作成。パラメータを「文献で固定するもの」と「較正で決めるもの」に分離した。
2. **機構 ODE モデル**: 10 状態変数（浮遊菌・バイオフィルム菌・耐性菌・EPS・ファージ・VCM・好中球・組織障害・感染細胞 2 種）。ファージ吸着は質量作用則、潜伏期は感染細胞コンパートメントで陽に表現。
3. **2 段階較正と識別可能性の明示**: in vitro / in vivo の 2 段階で較正し、profile loss 走査で「このデータでは決まらないパラメータ」を特定して文献値に固定した。固定の根拠はすべて出典 ID 付きで記録。
4. **予測が使えるかの検査**: 較正後、用量軸・タイミング軸の予測が臨床設計に使えるかを診断した。**使えなかった**（1 PFU と 10¹⁰ PFU で 0.15 log しか変わらない）ため、原因を順に切り分けた。
5. **3 段の拡張で原因を特定**: 確率的絶滅（Gillespie）→ 棄却。空間的到達性（反応拡散）→ 用量反応が出現。空間確率過程（RDME）→ ED50 を 30% 以内で確定。
6. **実験設計への落とし込み**: 確定した機構から、用量反応を測定できる実験条件（種・介入時刻・投与位置・用量ラダー・エンドポイント・例数）を導出した。

各段階で「前段の結論を棄却しうる検証」を実装しています（下記 §4）。

---

## 2. 主要な知見

### 用量反応の起源は空間的到達性である

ファージクリアランス $k$ と拡散係数 $D$ から決まる**遮蔽長 $\sqrt{D/k} = 0.69$ mm** が支配長さであり、投与粒子が感染巣（IOL・水晶体嚢）に到達する確率は距離に指数的に依存します。これにより ED50 は幾何だけで 5 桁動きます。

| 条件 | 予測 ED50 |
|---|---:|
| マウス眼（硝子体 0.01 mL） | 1.2 PFU |
| ウサギ眼（硝子体 1.5 mL、中部硝子体投与） | 171 PFU |
| ヒト眼（硝子体 4 mL、感染巣から 5 mm） | 3.4 × 10² PFU |
| ヒト眼（感染巣から 9 mm） | 1.7 × 10⁵ PFU |

一方、よく混合された系（決定論 ODE および非空間 Gillespie）では 1 粒子の定着確率が 0.88 に達するため、**用量反応は原理的に現れません**。低用量での失敗を「確率的絶滅」で説明する仮説は、ED50 を 10⁶ PFU に置くには硝子体中のファージ半減期がミリ秒オーダーである必要があることから棄却されました。

### 用量反応には菌の局在という前提条件がある

硝子体の浮遊菌密度が臨界値 **4.12 × 10³ CFU/mL** を超えると、ファージは感染巣に到達せずとも周囲の浮遊菌上で自走的に増幅でき（局所 $R_0 > 1$）、ED50 が数 PFU に崩れて用量反応が消失します。したがって**用量設計が意味を持つのは菌が IOL・水晶体嚢に局在している術後早期に限られます**。

### 既報のマウスモデルでは用量反応を測定できない

二重の理由で測定不能です。(1) 眼が遮蔽長の 1.5 倍しかなく、どの用量でもほぼ確実に到達する。(2) 投与時点の硝子体浮遊菌 2 × 10⁷ CFU/mL が臨界密度の約 5000 倍である。**用量設計をマウスデータから外挿してはなりません。**

### outcome は二峰性であり、単一時点 CFU は評価指標に適さない

定着すれば大きく改善し、絶滅すれば無治療と同じになります（48 h 読み出しで 4.4 対 6.8 log₁₀ CFU）。用量が決めるのは二峰のどちらに落ちるかの確率だけです。したがって主要評価は**二値（治療成功の割合）**であるべきで、平均 log CFU ではありません。タイミング軸についても、絶対時刻の CFU は読み出し窓の交絡（早期投与ほど治療後の再増殖時間が長い）を受けるため、治療後経過時間を揃えた臨床スコアを用います。

### バイオフィルム内の生存菌の床は空間では説明できない

準定常の浸透深さは 0.39 µm（厚さ 49.8 µm の 1% 未満）ですが、これは殺菌が及ぶ深さではありません。溶菌で放出された子孫が近傍を感染させるため前線は自触媒的（Fisher–KPP 型）になり、速度 $2\sqrt{D_{\text{eps}} k_{\text{lys},b}} = 93$ µm/h で厚さ全体を 0.53 h で掃過します。観測の 2.67 log 低下を前線だけで出すには EPS 内拡散が水中の 7.6 × 10⁻⁴ 倍（報告値 1/10〜1/100 の範囲外）でなければならず、しかも前線速度の ±3% で 1.4 log から完全消失まで振れるため再現性のある床を作れません。**不応性画分（ファージ非感受性画分の発生率）が依然として必要です。**

---

## 3. できること / できないこと

### できること

- **治療シナリオの機構的比較**: 菌株（esp 陽性/陰性、VRE）、ファージ用量、VCM 濃度、投与遅延、硝子体切除の有無を変えたときの菌量・EPS・好中球・臨床スコアの時間推移。ブラウザ単体で動く `simulation/app.html` で操作できます。
- **用量設計の条件を定量的に与える**: 種・眼の大きさ・投与位置・介入時刻・硝子体菌量から、用量反応が測定可能かどうかとその ED50 を予測します。
- **実験設計の数値化**: 用量ラダーの刻み（曲線の 10–90% 幅は 1.34 log）、必要例数（二値エンドポイント）、介入の時間窓を与えます。
- **パラメータの出所追跡**: どの数値がどの文献のどの図表から来たか、どれが仮定か、どれが較正で決まったかを行単位で辿れます。
- **仮定の破綻検査**: 吸着速度定数が拡散律速（Smoluchowski）の上限を超えていないか等の物理整合性を検査します。

### できないこと（既知の限界）

- **絶対的な治療成績の予測**: 較正データは in vitro 6 h 後と in vivo 24 h 後の単一時点のみ（計 36 行）です。時系列データがないため、個別のパラメータは積や比としてのみ拘束されます。
- **ED50 の絶対値の保証**: ED50 は遮蔽長 $\sqrt{D/k}$ を通じて**眼内ファージ半減期に指数的に依存**します。この値（現行 18 h）は未実測の固定値であり、3〜54 h の範囲で ED50 は 3.6 log 動きます。これが最大の不確かさです。
- **空間構造の現実的な記述**: 1 次元球対称・同心配置の理想化です。実際の注射位置と水晶体嚢の非同心配置、硝子体の対流・液化による混合は扱っていません。対流があれば到達確率は上がり ED50 は下がります。
- **耐性と persister の区別**: *E. faecalis* で persister の細胞画分を測った報告がないため、両者を「ファージ非感受性画分の発生率」として一括して表しています。
- **48 h 以降の IOL 上バイオフィルム自然剥離**: 物理的洗浄による不安定性であり再現対象外です（警告フラグのみ）。
- **`phiEF14H1` 固有の動態**: バースト・吸着・耐性出現頻度はすべて近縁ファージからの外挿です。

限界の全量は `simulation/validation_report.md` 第 6 節に列挙しています。

---

## 4. 検証の方針

各拡張は「独立な 2 つ以上の方法で同じ量を出し、一致を確認する」方針で検証しています。自動テスト 46 件（`unittest`）。

| 検証 | 方法 A | 方法 B | 一致 |
|---|---|---|---|
| ファージ粒子数収支 | 分離解法の吸着 | 投与量との比較 | 厳密 |
| 用量反応の形 | 直接 SSA | 分岐過程 $1-(1-p_1)^n$ | 標準誤差内 |
| 1 粒子の定着確率 | 直接 SSA | 解析的上界（初回溶菌確率） | 0.8828 vs 0.8827 |
| 拡散ソルバ | 粒子数保存（反射境界） | 解析極限（吸収境界・クリアランス 0） | 10⁻¹³ / 厳密 |
| 感染巣への到達確率 | 同心球殻の数値解 | 点源の定常解析解 | 20% 以内 |
| 溶菌前線速度 | 反応拡散の数値解 | Fisher–KPP $2\sqrt{Dk}$ | 3% |
| 空間確率過程 | 格子上の後退方程式 | 直接空間 SSA | 0.3–1.8 標準誤差 |
| 空間確率過程（極限） | 完全混合極限の後退方程式 | 非空間 SSA | 0.09 標準誤差 |
| ED50 | 空間厳密（RDME） | 因子分解 $p_{\text{reach}} \times p_{\text{lyse}}$ | 1.03–1.47 倍 |
| ブラウザ版 | JavaScript 実装 | Python 実装 | 6 桁一致 |

格子幅・時間刻みの収束確認、および Python/JavaScript 実装間の数値一致も自動テストに含めています。

---

## 5. ディレクトリ構成

```text
phage-endophthalmitis-model/
├── README.md                                        # 本ファイル（EN / JA）
├── LICENSE                                           # MIT（コード）
├── LICENSE-DATA                                      # CC BY 4.0（データ・文書）
├── research_protocol_biofilm_v1.md                  # 研究プロトコル（背景・仮説・数式・検証実験計画）
├── search_log.md                                    # 文献検索・データ抽出・除外・未充足ログ
├── previous research/
│   └── README.md                                    # 出典全文の索引と取得方法
├── data/
│   ├── biofilm_endophthalmitis_literature_data.csv  # 公開文献から抽出した定量データセット（正本）
│   └── source_citations.json                        # 出典メタデータ・エビデンス階層・パラメータ出所
└── simulation/
    ├── model.py                                     # 10 状態変数 ODE（吸着は分離解法＋純粋 NumPy RK4）
    ├── calibrate.py                                 # 2 段階較正・識別可能性診断・PRCC・図表生成
    ├── calibrated_params.json                       # 較正済みパラメータ
    ├── validation_report.md                         # 適合度・残差・感度解析・限界
    ├── validation_fit.png                           # 実測 vs 予測
    ├── combination_synergy.png                      # 用量 × 遅延 / 用量 × VCM ランドスケープ
    ├── stochastic.py                                # 確率的拡張（Gillespie 直接法）
    ├── stochastic_report.md                         # 確率的絶滅仮説の検証と棄却
    ├── dose_response.json                           # 用量反応曲線と SSA 診断量
    ├── spatial.py                                   # 空間反応拡散（有限体積＋陰解法拡散）
    ├── spatial_report.md                            # 到達確率・幾何別 ED50・溶菌前線
    ├── spatial_results.json                         # 同結果の機械可読版
    ├── spatial_stochastic.py                        # 空間確率過程（RDME の分岐過程後退方程式）
    ├── spatial_stochastic_report.md                 # ED50 の確定と浮遊菌密度の臨界値
    ├── spatial_stochastic_results.json              # 同結果の機械可読版
    ├── build_ui.py                                  # スタンドアロン HTML 生成
    ├── app.html                                     # ブラウザ単体動作インタラクティブシミュレータ
    └── test_*.py                                    # 自動検証テスト 46 件（unittest）
```

**本リポジトリに含めていないもの**: 出典論文の全文（PDF / XML）は出版社の著作物であり再配布しません。各出典の PMCID と取得方法は `previous research/README.md` に記載しています。内部作業記録は非公開です。


---

## 6. 文献データセットの構成

`data/biofilm_endophthalmitis_literature_data.csv` は 141 行・32 出典。`system_mode` 列で用途が分かれます。

| 区分 | `system_mode` | 行数 | 用途 |
|---|---|---:|---|
| 較正対象 | `in_vitro_plate`, `in_vitro_iol`, `in_vivo_mouse` | 36 | `calibrate.py` の損失関数（`CALIBRATION_MODES`） |
| 解析除外 | `in_vitro_iol_excluded` | 2 | 48h/72h の IOL 上バイオフィルム剥離 |
| 参照のみ | `param_phage_kinetics`, `param_vcm_pk`, `param_vcm_pd`, `param_resistance`, `param_synergy`, `in_vitro_plate_other`, `in_vitro_device_other`, `in_vivo_mouse_other`, `clinical_cohort` | 103 | パラメータの事前範囲、外部妥当性の照合、考察 |

`evidence_tier` は T1（直接関連研究の全文由来一次値）、T2（抄録のみ・他菌種・他部位からの外挿）、T3（総説・参考値）、N（無効と報告された対照アーム）。

下限値・上限値として報告された行、房水／硝子体の違い、視力閾値の違い、併用薬が VCM でない行などの注意点は `data/source_citations.json`（`calibration_modes`, `bounded_values`, `identified_not_extracted`, `parameter_provenance`）と `search_log.md` 第 2 節・第 6 節に記録しています。

### 最優先の追加データ需要

1. **眼内ファージ半減期**（未実測）— ED50 が指数的に依存します。
2. **EPS 内のファージ拡散係数**（未実測）— 溶菌前線速度を決めます。
3. **吸着試験時の菌密度**（原著に記載なし）— 吸着速度定数が線形に依存し、現行値は拡散律速の上限を超えています。
4. **術後眼内炎の病期別の硝子体菌量**（未取得）— 用量設計が意味を持つ時間窓を決めます。
5. **眼内での耐性菌の適応度コスト**（未取得）— 現行は腸管データからの外挿で、眼内データはその約 30 倍のペナルティを棄却しています。

---

## 7. 再現コマンド

標準 Python + NumPy + Matplotlib のみで動作します（scipy / pandas 不使用）。

```powershell
python -u simulation/calibrate.py
```

```powershell
python -u simulation/build_ui.py
```

```powershell
python -u simulation/stochastic.py
```

```powershell
python -u simulation/spatial.py
```

```powershell
python -u simulation/spatial_stochastic.py
```

```powershell
python -m unittest simulation.test_model simulation.test_stochastic simulation.test_spatial simulation.test_spatial_stochastic -v
```

順に、較正と適合度レポート、ブラウザ版シミュレータの生成、確率的拡張、空間反応拡散、空間確率過程、自動検証テスト（約 200 秒）です。

---

## 8. ライセンス

| 対象 | ライセンス |
|---|---|
| コード（`simulation/*.py`, `simulation/app.html`） | MIT―[LICENSE](LICENSE) |
| データ・文書（`data/*`, 全 `*.md`, `simulation/*.json`, `simulation/*.png`） | CC BY 4.0―[LICENSE-DATA](LICENSE-DATA) |

`LICENSE` は機械判定のため MIT の法文のみを置いています。ファイル種別ごとの適用範囲は上記の表で定めます。

データセットまたはモデル予測を利用する場合は次を引用してください。

```
phage-endophthalmitis-model (saruko), CC BY 4.0,
https://github.com/saruko/phage-endophthalmitis-model
```

引用した論文の全文は本リポジトリに含まれず、著作権は各出版社に帰属します。

**臨床判断に用いないでください。** 本リポジトリの数値はすべて公開文献に基づく未検証のモデル予測であり、新規の実測値ではありません。患者の治療方針の決定に使用してはなりません。
