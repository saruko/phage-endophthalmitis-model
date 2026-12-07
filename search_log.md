# 文献検索・データ抽出ログ (`search_log.md`)

作成日: 2026-12-06  
対象プロジェクト: *Enterococcus faecalis* 術後眼内炎・IOL バイオフィルムに対するファージ療法仮想シミュレータ

## 1. 取得・採用データソース

| 出典 ID | 論文情報 | 取得方法 | 採否 | 用途・備考 |
|---|---|---|---|---|
| `Kishimoto_2024_TVST` | Kishimoto et al., *TVST* 2024; 13(12):25 (`10.1167/tvst.13.12.25`) | ローカル PDF (`previous research/2024-TVST-Biofilm.pdf`) | **採用 (T1)** | in vitro プレート (Fig. 1, 2) およびアクリル IOL 上バイオフィルム (Fig. 4, 5, 6) の OD595・生菌数データ。48h/72h IOL データは原著記載の洗浄剥離により解析除外 (`in_vitro_iol_excluded`)。 |
| `Kishimoto_2021_Microorg` | Kishimoto et al., *Microorganisms* 2021; 9(2):212 (`PMC7909552`) | Europe PMC Full-Text XML + PMC Fig. 4 画像 | **採用 (T1)** | マウス *E. faecalis* 眼内炎モデル（1×10⁴ CFU 接種、6h 後 `phiEF14H1` 1×10⁸ PFU 硝子体内投与、24h 評価）の眼内生菌数・MPO 活性（GU02, GU03）。 |
| `Kishimoto_2019_AAC` | Kishimoto et al., *AAC* 2019; 63(11):e01088-19 (`PMC6811408`) | Europe PMC メタデータ・抄録（非OAのため本文未取得） | **補助採用 (T2)** | 感染条件（1×10⁴ cells、6h後投与、24h無処理群 >10⁷ CFU）の裏付けのみ使用。図表数値は推測せず。 |
| `Uchiyama_2008_FEMS` | Uchiyama et al., *FEMS Microbiol Lett* 2008; 278:200–206 | Web 検索（要旨・文献固定値） | **固定参照 (T3)** | 近縁エンテロコッカスファージ `phiEF24C` の潜伏期（約30分）およびバーストサイズ（110–120 virions/cell）の参照値。 |
| `Intravitreal_VCM_PK` | 硝子体内バンコマイシン PK 既報 | Web 検索（文献固定値） | **固定参照 (T3)** | 非硝子体切除眼半減期 ~25–30h、炎症/硝子体切除眼半減期 ~8–15h、標準 1 mg 硝子体内投与初期濃度 ~150–200 μg/mL。 |

## 2. 第2次拡張（2026-12-06、PubMed/PMC 経由）

較正に使う直接データ（上記 3 報）に加え、`validation_report.md` 第4節が指摘した識別不能性（ファージ吸着速度とバーストサイズ、VCM のバイオフィルム内休止係数と EPS 遮蔽係数）を埋めるため、5 領域に分けて公開データを追加収集した。追加 90 行・出典 24 報。

| 領域 | 追加 `system_mode` | 行数 | 主な出典 |
|---|---|---:|---|
| A ファージ動態 | `param_phage_kinetics` | 14 | Uchiyama 2011 *PLoS One*（EOP・吸着改善変異株）、Kishimoto 2021（宿主域 39 株） |
| B 他施設 in vitro バイオフィルム | `in_vitro_plate_other`, `in_vitro_device_other` | 25 | Shlezinger 2019 *Viruses*/*PLoS One*、Sahu 2025、Moryl 2023、El-Atrees 2022、Oh 2021、Khalifa 2018/2016 |
| C VCM の PK/PD | `param_vcm_pk`, `param_vcm_pd` | 18 | Imamura 2021（カニクイザル）、Aguilar 1995、Coco 1998/2000、Park 1999、LaPlante 2009（MBEC）、Lee 2021（VRE MIC） |
| D in vivo・臨床 | `in_vivo_mouse_other`, `clinical_cohort` | 16 | LaGrow 2017（マウス ERG・眼内菌数）、Chen 2021（n=37）、Chen 2009、Rishi 2009 |
| E 耐性・併用相乗性 | `param_resistance`, `param_synergy` | 17 | Sahu 2025（投与順序）、Shlezinger 2019、Ho 2018（*epaR* 耐性の適応度コスト）、Fanaei Pirlar 2026、Kalangadan 2026 |

### 検証と運用上の注意

- 追加 24 報すべてについて PubMed メタデータ（著者・誌名・年・DOI）を照合し、記載と一致することを確認した。
- 較正は `in_vitro_plate` / `in_vitro_iol` / `in_vivo_mouse` の 36 行のみを使う（`simulation/calibrate.py` の `CALIBRATION_MODES`）。追加行は参照・事前分布・考察用であり、較正結果は第1次と同一。
- **下限値・上限値を含む行**: `LAPLANTE2009_VCM_MBEC_EFAE`（MBEC ≥512）、`LEE2021_VCM_MIC_VRE`（MIC ≥40）、`KISH2019_VRE2_24H_CFU`（>10⁷）、`SHLEZ2019_EF_PLANK_COMBO` / `SHLE2019V_EFLK1_VCM15_72H_CFU`（検出限界以下）、`SAHU2025_BF_PHAGEONLY_BM` / `SHLE2019V_VCM15_72H_CFU`（上限）。点推定として扱わない。
- **単位・種差**: Imamura 2021 の半減期と Cmax は**房水中**の値で硝子体内濃度ではない。Cmax 行の `vcm_ug_ml`=10000 は 1 mg/0.1 mL を抽出者が換算した投与濃度であり原論文の値ではない。Coco 1998 のウサギ正常眼 69 h は他報告（25–56 h）に対する外れ値。
- **菌種・部位の非一致**: `Lefevre_2012_AAC`（MRSA）、`Coco_*` / `Park_1999`（S. aureus / S. pneumoniae）、`Oh_2021_Viruses`（腸管上皮）、`Khalifa_2018`（フィブリンクロット）、`El-Atrees_2022`（尿路カテーテル）、`Kalangadan_2026` / `FanaeiPirlar_2026`（併用薬が VCM ではない）。いずれも T2 とし `notes` に明記。
- **視力の閾値**: Chen 2021 は 20/400 以上、Chen 2009 は 5/200 以上であり、読み出し名を `va_better_than_20_400_pct` / `va_better_than_5_200_pct` に分けた（20/200 ではない）。
- **`evidence_tier` = N の運用**: 既存の「VCM がバイオフィルムに無効」行と同様に、無効と報告された単剤対照アーム（`SHLE2019V_VCM15_*`、`SAHU2025_EF_VCM_ALONE_LOG`、`MORY2023_2E_168H_MTT`）を N とした。
- **`time_to_regrowth_h` の二義性**: Fanaei Pirlar 2026 の行は絶対 tMax と対照との差（Δ tMax）が混在するため、`unit` 列と `notes` で区別した。

## 3. 除外ファイル・未採用文献

| ファイル／文献 | 除外理由 |
|---|---|
| `previous research/Kishimoto_Biofilm keratitis figure 04.pdf` | 対象菌種が *Pseudomonas aeruginosa*（緑膿菌）、対象疾患がソフトコンタクトレンズ関連角膜炎（眼表面）、使用ファージが `φKPP12`・抗菌薬がトブラマイシンであり、本プロジェクトのスコープ（*E. faecalis* 術後眼内炎・IOL バイオフィルム・`phiEF14H1` + VCM）外のため較正データから除外。 |
| ローカル文献フォルダ（手元の PDF 群） | 5 領域すべてで *Enterococcus* / phage / endophthalmitis / vancomycin / biofilm を含むファイルを検索したが該当 0 件。 |
| Khalifa 2015 *AEM*（PMID 25662974） | `EFDG1` バイオフィルム効果の一次文献だが PMC 全文が空で出版社サイトも取得不可。総説 Khalifa 2016 経由の 1 行（T3）のみ採用し、一次値は未確認。 |
| Ather 2026 *Am J Ophthalmol*（PMID 41317830） | 視力予後が *Streptococcus* と *Enterococcus* の混合群の値で、*E. faecalis* 単独の値ではないため不採用。 |
| Todokoro 2017 *Jpn J Ophthalmol*、Nippon Ganka Gakkai Zasshi 2014（n=30） | 抄録に症例別の視力値がなく、検証可能な定量値を抽出できず。 |
| Uchiyama 2008 *FEMS*（PMID 18096017） | 潜伏期・バーストサイズの一次文献だが全文が PMC になく抄録にも数値がない。Uchiyama 2011 が引用する既報値を T2 として採用。 |
| Xiang 2026、Nacaroglu 2026、Hakim 2025、Jin 2023、Moryl 2022、D'Andrea 2020、Al-Zubidi 2019、Fujiki 2025 | 定量値が図のみ（本文に数値なし）または全文未取得。デジタイズすれば追加可能な候補として保留。 |

## 4. 全文の格納（2026-12-06）

`previous research/` に出典の全文を格納した。内訳と一覧は [`previous research/README.md`](previous%20research/README.md)。

- オープンアクセス 16 報を Europe PMC から取得（PDF 3 報・JATS 全文 XML 13 報）。既存のローカル PDF と合わせて 29 出典中 17 件の全文を保持。
- 非オープンアクセスで取得できなかったのは `Kishimoto_2019_AAC`、`Lefevre_2012_AAC`、`Khalifa_2015_ApplEnvironMicrobiol` の 3 報（いずれも 403/500）。抄録のみを根拠とする行は CSV の `value_source` が `abstract`・`evidence_tier` が `T2`。
- ファイル名は `出典ID__PMCID.拡張子` で `source_citations.json` の `id` と 1 対 1 に対応する。
- 取得時に外部へ送信したのは PMCID と汎用 User-Agent のみで、個人情報は送っていない。

## 5. 未充足のデータ需要（次回の収集対象）

- ファージ**吸着速度定数**（mL/(CFU·h)）: Uchiyama 2011 の「EF24 で 5 分で 90% 吸着」から `delta_ads` = 2.763e-7 を導出し `UCHI2011_PHIEF24C_ADS_DERIVED` として収載したが、吸着試験の菌密度 1e8 CFU/mL という本文に記載のない仮定に線形依存する（T3）。菌密度を明記した一次文献または Fig 2B/2D のデジタイズで確定させたい。第6節で Ho 2018 から独立に 3.99e-8 を導出し約 1 桁の幅に挟んだが、同じ菌密度仮定の問題は残る。
- 眼内**ファージ力価の減衰半減期**: ウサギ前房内の消失は図のみ（7–14 日でほぼ検出不能）。硝子体内の半減期は未取得。
- ~~**ファージ耐性変異の出現頻度**（per cell per generation）: 0 行。~~ → **第6節で解決**（Lossouarn 2019 の 1.56e-4 /細胞分裂を上限として採用）。
- *E. faecalis* の VCM **MIC50/MIC90・MBEC/MIC 比・時間依存殺菌速度**: 該当文献を特定できず。MBEC は下限値 1 行のみ（第6節で Kaviar 2022 の MBCB > 2500 µg/mL を参照値として追加したが MBEC とは別エンドポイント）。
- 硝子体内 VCM の**分布容積・クリアランス**および硝子体内（房水ではない）濃度推移。
- Kishimoto 2019 *AAC* / 2021 *Microorganisms* の図中の治療効果数値（CFU・MPO・臨床スコア）の図デジタイズ。

## 6. 第3次拡張: 耐性サブモデルの拘束（2026-12-07）

`validation_report.md` 第6節が指摘した**投与遅延の反応方向の反転**は、耐性菌パラメータ `mu_res`（出現頻度）と `cost_r`（適応度コスト）を同時に拘束する観測が無いことが原因と考えられたため、3 領域に分けて収集した。追加 12 行・出典 5 報（既存の `Ho_2018_AAC` から 2 行を追加）。

| 領域 | 追加 `system_mode` | 行数 | 主な出典 |
|---|---|---:|---|
| A ファージ耐性変異の出現頻度 | `param_resistance` | 1 | Lossouarn 2019 *Viruses* |
| B 耐性菌の適応度コストと表現型 | `param_resistance` | 7 | Chatterjee 2019 *Infect Immun*、Fujiki 2025 *Microbiol Spectr*、Ho 2018 *AAC*、Arens 2026 *PLoS One* |
| C persister・寛容画分 | `param_resistance`, `param_vcm_pd` | 2 | Kaviar 2022 *Mol Biol Rep* |
| 副産物: 吸着速度の独立導出 | `param_phage_kinetics` | 2 | Ho 2018 *AAC* |

### 得られた主な値

- **`mu_res` に初の一次値**: Lossouarn 2019 が Luria–Delbrück 揺動試験で **1.56 ± 0.54 × 10⁻⁴ /細胞分裂**（T1、全文で原文確認済み）。耐性機構は epa 可変領域（*epaX* と隣接 o-polymerase）の IS256 挿入・組換えによる吸着欠損で、Ho 2018 の *epaR* と同じ経路。
  - **点推定として固定せず上限として課した**。測定株は prophage 6 を除去して Abi-α 防御系を欠き、著者自身が「防御系を欠く株では高頻度」と述べているため。固定すると適合が in vitro CFU 1.16→1.25、in vivo CFU 0.85→1.13 に悪化する。上限 1.56e-4 のもとでの較正値は **1.25e-5** で、データ由来の profile 区間の内側に収まる。
- **`cost_r` は in vitro と in vivo で約 30 倍食い違う**（本収集の最重要知見）。
  - in vitro 増殖比: Ho 2018 で 0.90（30.4→33.9 min）と 0.71（→42.7 min）、Chatterjee 2019 で 0.886（31→35 min）と 0.939（31→33 min）。いずれも BHI。現行の `cost_r`=0.103（比 0.897）はこの範囲内。
  - in vivo 定着比: Chatterjee 2019 で **0.030**（マウス腸管、21日目以降で約33倍低下）、Fujiki 2025 で **0.022**（72h、2.2×10⁶ → 4.75×10⁴）。第2変異株は検出限界で **≤1.1×10⁻⁴**（上限値）。
  - この差は増殖速度ではなく、表面多糖 Epa の欠損に伴う胆汁酸耐性低下と付着能低下（Caco-2 付着が野生型比 56.3% / 62.3%）に由来する。単一の増殖コスト係数では表現できない。
- **`ads_res_frac` の直接の一次値**: Ho 2018 で *epaR* 変異株への吸着は野生型の **1–2%**（野生型は 15 分で約95%吸着、Δ*bgsB* は約90%）。モデルの固定値 0.02 はこの一次値に直接対応することを確認した。
- **`delta_ads` を独立な 2 件で挟んだ**: Uchiyama 2011 の「5 分で約90%吸着」から 2.763×10⁻⁷、Ho 2018 の「15 分で約95%吸着」から 3.99×10⁻⁸ mL/(CFU·h)。約 1 桁の幅。両者とも吸着試験の菌密度が本文に数値で書かれておらず仮定依存（T3）。
- **VCM のバイオフィルム内寛容の強い下限**: Kaviar 2022 で臨床分離株 91 株すべてが MBCB **> 2500 µg/mL**（下限値）、浮遊菌 MIC は 95.8% の株で < 1 µg/mL。`eta_bio_A` の固定に使った LaPlante 2009 の MBEC/MIC ≥ 256 より約 10 倍強い。ただし MBCB は MBEC と同一エンドポイントではないため参照値に留め、`eta_bio_A` は再固定していない。

### 検証と運用上の注意

- 採用した全数値を原典で逐語確認した。Chatterjee 2019 と Fujiki 2025 は出版社が PMC への全文 XML 提供を withhold しているため、PMC の本文ページを逐語で読んで照合した（要約経由の一次報告には誤りが含まれていたため再確認した）。
- **`Ho_2018_AAC` の「非オープンアクセス」記録は誤りだった**。`PMC6153818` で全文が取得でき、既存 2 行の根拠（世代時間 30.4 / 33.9 / 27.8 / 42.7 min, BHI）を全文で確認した。全文を `previous research/` に格納し `source_citations.json` に訂正を記録した。
- **単位の論文内不一致**: Fujiki 2025 の腸管菌数は Results 本文が `CFU/mL`、Methods と Fig 4A 凡例が `CFU/mg 便`と書いており論文内で矛盾する。採用値は比であるためどちらでも影響しないが `notes` に明記した。
- **MOI の論文内不一致**: Ho 2018 の吸着試験は Methods が MOI 10⁻³、Fig 2 凡例が 10⁻² と書いている。吸着割合はこの比では MOI に依存しないため導出には影響しない。
- **株単位と細胞単位の区別**: Kaviar 2022 の persister は「91 株のうち 3 株が persister 形成能を持つ」という**株単位の割合** 0.033 であり、`mu_res` が表す細胞あたりの非感受性画分ではない。`notes` と `readout_type` で区別した。
- **菌種・部位の非一致**: Chatterjee 2019 / Fujiki 2025 の定着データはマウス**腸管**（眼内ではない）、Arens 2026 は**根管**感染由来株と別ファージ、Lossouarn 2019 は別ファージ（Idefix）。いずれも T2 とした（Lossouarn の変異頻度自体は *E. faecalis* の一次値なので T1）。
- **遺伝子操作株と自然変異株の区別**: Chatterjee 2019 の Δ*epaS* / Δ*epaAC* は in-frame 欠失株、Fujiki 2025 の変異株は自然変異だが IS256 関連欠失と *galE* 欠失を併せ持つ。いずれも交絡を `notes` に明記した。
- 取得時に外部へ送信したのは PubMed 検索語・PMID・PMCID・論文 URL と汎用 User-Agent のみで、個人情報は送っていない。

### 残った未充足（本領域）

- **眼内（腸管ではない）での耐性菌の適応度コスト**: 0 行。腸管由来の約 30 倍を眼内に移植する妥当性は検証できない。
  - ただし 2026-12-07 に in vivo 専用ペナルティ `res_phag_gain`（耐性菌の貪食感受性倍率）としてモデルに実装し、腸管由来の 30 倍を課すと眼内 in vivo 損失が約 5 倍悪化して観測された生存菌の床を失うことを確認した。**眼内データ自身が 30 倍を棄却し、約 1.8 倍を支持する**（`simulation/validation_report.md` 第6節）。眼内での実測値が得られれば固定できる。
- **persister の細胞画分**: *E. faecalis* で 0 行。ファージ処理後の生存菌を再培養して再感受性率を測った研究は見つからず、生存菌を「遺伝的耐性」と「表現型寛容」に分ける定量的根拠がない。したがって `mu_res` の一括表現は維持した。
- **耐性菌の VCM MIC の数値**: Chatterjee 2019 は定性的に高感受性と述べるのみで、MIC 値は Fig 6 のみ。図のデジタイズで追加可能。
- **phiEF14H1 自体の耐性出現頻度・バースト・吸着**: 0 行。採用値はすべて近縁ファージ（Idefix, phiNPV1, phiEF24C, phi4）からの外挿である。
- **吸着試験の菌密度（最優先）**: Uchiyama 2011 も Ho 2018 も吸着割合のみを報告し、試験時の菌密度を本文に数値で書いていない。`delta_ads` はこの仮定に線形依存する。2026-12-07 の確率的拡張で、採用値 2.763e-7 mL/(CFU*h) が完全吸収球に対する拡散律速（Smoluchowski）の上限の 1.16-2.22 倍にあたり物理的に成立しないことが判明した（Ho 2018 由来の 3.994e-8 は上限の 0.17-0.32 倍で妥当）。**吸着試験の菌密度の実測が用量軸を扱うための最優先のデータ需要である**（`simulation/stochastic_report.md` 第4節）。
- **眼内ファージ半減期（最優先）**: 0 行。`t_half_P_normal`=18 h は較正されていない固定値である。2026-12-07 の空間反応拡散拡張で、到達性を決める遮蔽長が `sqrt(D/k)` であり **ED50 が半減期に指数的に依存する**ことが判明した（`simulation/spatial_report.md` 第3節）。確率的絶滅が単独で臨床用量域の用量反応を生むには半減期がミリ秒オーダーである必要があり、その仮説は棄却されたが、半減期そのものは用量設計の最重要パラメータである。
- **EPS 内のファージ拡散係数（最優先）**: 0 行。現行は水中の 10% という仮定 (T3)。溶菌前線の速度は `2*sqrt(D_eps*k_lys_b)` なので、この値の平方根で前線速度が決まる。in vitro の生存菌の床を前線の掃過で説明するには水中の 7.6e-4 倍が必要で、報告値 1/10-1/100 の範囲外である（`simulation/spatial_report.md` 第2節）。
- **ヒト眼での注射位置と感染巣の距離**: 0 行。ED50 はこの距離に指数的に依存し、5 mm で 3.4e2 PFU、9 mm で 1.7e5 PFU と 3 桁変わる（空間確率過程で確定、誤差 30% 以内）。臨床試験の用量設定に直接関わる。
- **術後眼内炎の病期別の硝子体浮遊菌密度**: 0 行。2026-12-07 の空間確率過程拡張で、用量反応が存在するのは硝子体の浮遊菌が**臨界密度 4.12e3 CFU/mL を下回るあいだだけ**であることが判明した（これを超えると局所増幅が自走し数 PFU で定着するため用量反応が消える）。したがって「発症後どの時点までなら用量設計が意味を持つか」は病期別の硝子体菌量に依存する（`simulation/spatial_stochastic_report.md` 第4節）。ヒト術後眼内炎の硝子体サンプルでの定量培養データが必要である。
