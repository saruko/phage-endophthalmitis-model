"""
較正済みパラメータ (simulation/calibrated_params.json) を埋め込んだ
スタンドアロン・インタラクティブ HTML/JS シミュレータ (simulation/app.html) を生成する。
外部サーバーや CDN に一切依存しない。
"""

from __future__ import annotations

import json
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent
PARAMS_JSON = OUT_DIR / "calibrated_params.json"
APP_HTML = OUT_DIR / "app.html"


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="ja">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>E. faecalis 術後眼内炎・IOLバイオフィルム ファージ療法仮想シミュレータ</title>
<style>
  :root {
    --bg: #0f172a;
    --panel: #1e293b;
    --card: #0b1220;
    --border: #334155;
    --text: #e2e8f0;
    --muted: #94a3b8;
    --accent: #38bdf8;
    --ok: #22c55e;
    --warn: #f59e0b;
    --bad: #ef4444;
    --purple: #a855f7;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", "Hiragino Kaku Gothic ProN", "Meiryo", sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.45;
  }
  header {
    padding: 14px 22px;
    border-bottom: 1px solid var(--border);
    background: #0b1220;
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 10px;
  }
  header h1 { margin: 0; font-size: 18px; font-weight: 700; }
  header .sub { font-size: 12px; color: var(--muted); }
  .layout {
    display: grid;
    grid-template-columns: 350px 1fr;
    gap: 16px;
    padding: 16px;
    max-width: 1600px;
    margin: 0 auto;
  }
  @media (max-width: 1024px) {
    .layout { grid-template-columns: 1fr; }
  }
  .panel {
    background: var(--panel);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 14px;
  }
  .section-title {
    font-size: 12px;
    font-weight: 700;
    color: var(--accent);
    letter-spacing: 0.04em;
    margin: 14px 0 8px;
    border-bottom: 1px solid var(--border);
    padding-bottom: 4px;
  }
  .section-title:first-child { margin-top: 0; }
  .mode-tabs, .view-tabs {
    display: flex;
    gap: 6px;
    margin-bottom: 10px;
  }
  button.tab {
    flex: 1;
    background: #0f172a;
    color: var(--muted);
    border: 1px solid var(--border);
    border-radius: 6px;
    padding: 7px 10px;
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
  }
  button.tab.active {
    background: rgba(56, 189, 248, 0.15);
    color: var(--accent);
    border-color: var(--accent);
  }
  .preset-row { display: flex; flex-wrap: wrap; gap: 6px; margin-bottom: 10px; }
  button.preset {
    background: #0f172a;
    color: var(--text);
    border: 1px solid var(--border);
    border-radius: 6px;
    padding: 5px 8px;
    font-size: 11px;
    cursor: pointer;
  }
  button.preset:hover { border-color: var(--accent); color: var(--accent); }
  .ctrl { margin-bottom: 11px; }
  .ctrl label {
    display: flex;
    justify-content: space-between;
    font-size: 12px;
    margin-bottom: 3px;
  }
  .ctrl .val { color: var(--accent); font-weight: 600; font-variant-numeric: tabular-nums; }
  input[type="range"] { width: 100%; accent-color: var(--accent); }
  select {
    width: 100%;
    background: #0f172a;
    color: var(--text);
    border: 1px solid var(--border);
    border-radius: 6px;
    padding: 6px 8px;
    font-size: 12px;
  }
  .chk-row {
    display: flex;
    align-items: center;
    gap: 8px;
    font-size: 12px;
    margin-top: 6px;
  }
  .kpi-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(170px, 1fr));
    gap: 10px;
    margin-bottom: 14px;
  }
  .kpi {
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 10px 12px;
  }
  .kpi .k-label { font-size: 11px; color: var(--muted); }
  .kpi .k-val { font-size: 20px; font-weight: 700; margin-top: 2px; font-variant-numeric: tabular-nums; }
  .kpi .k-sub { font-size: 11px; color: var(--muted); margin-top: 2px; }
  .charts-grid {
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 12px;
  }
  @media (max-width: 900px) {
    .charts-grid { grid-template-columns: 1fr; }
  }
  .chart-card {
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 10px;
  }
  .chart-card.full { grid-column: 1 / -1; }
  .chart-title { font-size: 12px; font-weight: 700; margin-bottom: 6px; color: var(--text); }
  canvas { width: 100%; height: 260px; display: block; }
  .note-box {
    margin-top: 10px;
    padding: 10px;
    background: rgba(56, 189, 248, 0.08);
    border: 1px solid rgba(56, 189, 248, 0.25);
    border-radius: 8px;
    font-size: 12px;
    color: var(--text);
  }
  .warn-box {
    margin-top: 8px;
    padding: 8px 10px;
    background: rgba(245, 158, 11, 0.12);
    border: 1px solid rgba(245, 158, 11, 0.35);
    border-radius: 8px;
    font-size: 11px;
    color: #fcd34d;
    display: none;
  }
</style>
</head>
<body>
<header>
  <div>
    <h1>E. faecalis 術後眼内炎・IOLバイオフィルム ファージ療法仮想シミュレータ</h1>
    <div class="sub">機構的 10 状態変数 ODE モデル（phiEF14H1 + バンコマイシン + 好中球応答）| 較正出典: TVST 2024 / Microorganisms 2021</div>
  </div>
  <div class="sub">RK4 Solver (dt = 0.05 h)</div>
</header>

<div class="layout">
  <aside class="panel">
    <div class="section-title">シミュレーションモード</div>
    <div class="mode-tabs">
      <button class="tab active" id="modeVivo" onclick="setMode('in_vivo')">in vivo 術後眼内炎</button>
      <button class="tab" id="modeVitro" onclick="setMode('in_vitro')">in vitro IOL バイオフィルム</button>
    </div>

    <div class="section-title">検証プリセット</div>
    <div class="preset-row">
      <button class="preset" onclick="applyPreset('vitro_gu02_phage')">TVST24 GU02 24h Phage</button>
      <button class="preset" onclick="applyPreset('vitro_gu02_vcm')">TVST24 GU02 24h VCM</button>
      <button class="preset" onclick="applyPreset('vitro_ef24_phage')">TVST24 EF24 24h Phage</button>
      <button class="preset" onclick="applyPreset('vivo_6h_phage')">in vivo 6h Phage単独</button>
      <button class="preset" onclick="applyPreset('vivo_6h_vcm')">in vivo 6h VCM単独</button>
      <button class="preset" onclick="applyPreset('vivo_6h_combo')">in vivo 6h Phage+VCM</button>
      <button class="preset" onclick="applyPreset('vivo_24h_delay')">in vivo 24h遅延投与</button>
      <button class="preset" onclick="applyPreset('vivo_vitrect')">硝子体切除眼 (高CL)</button>
    </div>

    <div class="section-title">菌株・バイオフィルム条件</div>
    <div class="ctrl">
      <label><span>E. faecalis 株</span><span class="val" id="strainInfo">esp+ / VCM感受性</span></label>
      <select id="strainSel" onchange="updateAndRun()">
        <option value="GU02">GU02 (眼内炎由来, esp陽性, VCM感受性)</option>
        <option value="EF24">EF24 (esp陽性, VCM感受性)</option>
        <option value="GU03">GU03 (眼内炎由来, esp陰性, 低バイオフィルム)</option>
        <option value="VRE2">VRE2 (esp陽性, バンコマイシン耐性 VRE)</option>
      </select>
    </div>

    <div class="ctrl">
      <label><span id="lblDelay">治療開始遅延時間 (感染後)</span><span class="val" id="valDelay">6.0 h</span></label>
      <input type="range" id="rngDelay" min="1" max="48" step="1" value="6" oninput="updateAndRun()" />
    </div>

    <div class="ctrl">
      <label><span id="lblDuration">治療後追跡時間</span><span class="val" id="valDuration">42.0 h</span></label>
      <input type="range" id="rngDuration" min="6" max="72" step="2" value="42" oninput="updateAndRun()" />
    </div>

    <div class="section-title">治療介入 (phiEF14H1 + VCM)</div>
    <div class="ctrl">
      <label><span>phiEF14H1 投与量 (0=無投与)</span><span class="val" id="valPhage">1.0e8 PFU</span></label>
      <input type="range" id="rngPhage" min="0" max="12" step="0.5" value="8" oninput="updateAndRun()" />
    </div>

    <div class="ctrl">
      <label><span>バンコマイシン初期濃度</span><span class="val" id="valVcm">0 ug/mL</span></label>
      <input type="range" id="rngVcm" min="0" max="2000" step="25" value="0" oninput="updateAndRun()" />
    </div>

    <div class="chk-row" id="rowVitrect">
      <input type="checkbox" id="chkVitrect" onchange="updateAndRun()" />
      <label for="chkVitrect">硝子体切除眼・高度炎症 (VCM/ファージ 高クリアランス)</label>
    </div>

    <div id="spatialBox">
      <div class="section-title">空間到達性・予測治癒率 (RDME 結合)</div>
      <div class="ctrl">
        <label><span>眼サイズ (種)</span><span class="val" id="valSpecies">ウサギ</span></label>
        <select id="speciesSel" onchange="onSpeciesChange()">
          <option value="mouse">マウス (0.01 mL, a=0.3mm)</option>
          <option value="rabbit" selected>ウサギ (1.5 mL, a=1.5mm)</option>
          <option value="human">ヒト (4.0 mL, a=1.5mm)</option>
        </select>
      </div>
      <div class="ctrl">
        <label><span>IOL〜投与位置の距離 d</span><span class="val" id="valDist">4.6 mm</span></label>
        <input type="range" id="rngDist" min="0.5" max="9.5" step="0.1" value="4.6" oninput="updateAndRun()" />
      </div>
      <div class="ctrl">
        <label><span>投与時 硝子体浮遊菌 Bp</span><span class="val" id="valBpInit">1.0e3 CFU/mL</span></label>
        <input type="range" id="rngBpInit" min="1" max="7" step="0.2" value="3" oninput="updateAndRun()" />
      </div>
      <div class="ctrl">
        <label><span>硝子体状態 (3D サッケード対流)</span><span class="val" id="valVitState">健常ゲル</span></label>
        <select id="vitStateSel" onchange="onVitStateChange()">
          <option value="gel" selected>健常ゲル硝子体 (若年/ウサギ: 拡散支配 1x)</option>
          <option value="liquefied">加齢液化硝子体 (高齢ヒト: サッケード対流 100x)</option>
          <option value="ppv">硝子体切除眼 (PPV/BSS置換: 強対流 500x)</option>
        </select>
      </div>
      <div class="ctrl">
        <label><span>実効拡散倍率 Deff / Dwater</span><span class="val" id="valDeff">1.0x</span></label>
        <input type="range" id="rngDeff" min="-1" max="3" step="0.1" value="0" oninput="updateAndRun()" />
      </div>
    </div>

    <div class="warn-box" id="detachWarn">
      注意: TVST 2024 原著では 48h 以上の in vitro IOL バイオフィルムは洗浄操作で物理的に剥離するため実験解析対象外とされています。
    </div>

    <div class="note-box" id="summaryNote">
      パラメータを変更すると即座に ODE が再計算されます。
    </div>
  </aside>

  <main>
    <div class="kpi-grid">
      <div class="kpi">
        <div class="k-label">最終総生菌数</div>
        <div class="k-val" id="kpiCfu">-</div>
        <div class="k-sub" id="kpiCfuSub">-</div>
      </div>
      <div class="kpi">
        <div class="k-label">バイオフィルム EPS (OD595)</div>
        <div class="k-val" id="kpiOd">-</div>
        <div class="k-sub" id="kpiBioCfu">バイオフィルム内菌: -</div>
      </div>
      <div class="kpi">
        <div class="k-label">ファージ耐性変異菌</div>
        <div class="k-val" id="kpiRes">-</div>
        <div class="k-sub">VCM併用で抑制可能</div>
      </div>
      <div class="kpi">
        <div class="k-label" id="kpiInflamLabel">眼内炎症 (MPO OD450)</div>
        <div class="k-val" id="kpiMpo">-</div>
        <div class="k-sub" id="kpiScore">臨床スコア: - / 4.0</div>
      </div>
      <div class="kpi">
        <div class="k-label">治療効果・IOL温存評価</div>
        <div class="k-val" id="kpiJudge">-</div>
        <div class="k-sub" id="kpiJudgeSub">-</div>
      </div>
      <div class="kpi">
        <div class="k-label">空間定着確率 (予測治癒率)</div>
        <div class="k-val" id="kpiCure">-</div>
        <div class="k-sub" id="kpiCureSub">ED50 [95%予測区間]: -</div>
      </div>
    </div>

    <div class="panel">
      <div class="view-tabs">
        <button class="tab active" id="tabTime" onclick="setView('time')">時系列動態プロット</button>
        <button class="tab" id="tabHeat" onclick="setView('heat')">2D 用量×遅延 / 併用ランドスケープ</button>
      </div>

      <div id="viewTime" class="charts-grid">
        <div class="chart-card">
          <div class="chart-title">1. 生菌数推移 (log10 CFU/mL): 浮遊菌 / バイオフィルム菌 / 耐性菌</div>
          <canvas id="cvBacteria"></canvas>
        </div>
        <div class="chart-card">
          <div class="chart-title">2. バイオフィルム EPS (OD595) & 遊離ファージ (log10 PFU/mL)</div>
          <canvas id="cvBioPhage"></canvas>
        </div>
        <div class="chart-card full">
          <div class="chart-title">3. 宿主好中球浸潤 (MPO OD450) & 臨床スコア (0-4) / VCM 濃度推移</div>
          <canvas id="cvHost"></canvas>
        </div>
      </div>

      <div id="viewHeat" class="charts-grid" style="display:none;">
        <div class="chart-card">
          <div class="chart-title">A. ファージ用量 (log10 PFU) × 投与遅延 (h) → 48h 臨床スコア</div>
          <canvas id="cvHeatDelay"></canvas>
        </div>
        <div class="chart-card">
          <div class="chart-title">B. ファージ用量 (log10 PFU) × VCM (ug/mL) → 48h 総生菌数 (Delay=12h)</div>
          <canvas id="cvHeatCombo"></canvas>
        </div>
      </div>
    </div>
  </main>
</div>

<script>
const MODEL_CONFIG = __MODEL_CONFIG_JSON__;

let currentMode = "in_vivo";
let currentView = "time";

function rhs(y, strain, inVivo, vitrect) {
  const p = MODEL_CONFIG.params;
  const Bp = Math.max(0, y[0]);
  const Bb = Math.max(0, y[1]);
  const Br = Math.max(0, y[2]);
  const M  = Math.max(0, y[3]);
  const P  = Math.max(0, y[4]);
  const A  = Math.max(0, y[5]);
  const N  = Math.max(0, y[6]);
  const D  = Math.max(0, y[7]);
  const Ip = Math.max(0, y[8]);
  const Ib = Math.max(0, y[9]);

  const Btot = Bp + Bb + Br;
  const fCapP = Math.max(0, 1.0 - (Bp + Br) / p.K_cap_p);
  const capB = p.K_cap_b * strain.bio_cap_factor;
  const fCapB = Math.max(0, 1.0 - Bb / capB);

  const fA = A > 0 ? Math.pow(A, p.hill_A) / (Math.pow(strain.vcm_mic_ug_ml, p.hill_A) + Math.pow(A, p.hill_A)) : 0.0;
  const killAp = p.k_kill_A * fA;
  const killAb = p.k_kill_A * p.eta_bio_A * (1.0 / (1.0 + p.kappa_A_M * M)) * fA;

  // 吸着は adsorbStep で分離解法により厳密に処理する（実力価では 1e5 /h に達し RK4 が発散する）。
  // ここでは離脱速度の修飾に使う 1 細胞あたり吸着速度のみを計算する。
  const lamBpc = p.delta_ads * P * strain.phage_suscept * (1.0 / (1.0 + p.kappa_P_M * M));
  const lyseP = Ip / p.tau_lat;
  const lyseB = Ib * p.k_lys_b;

  const phagP = inVivo ? p.k_phag_p * N : 0.0;
  const phagB = inVivo ? p.k_phag_b * N * (1.0 / (1.0 + 0.5 * M)) : 0.0;
  // 耐性菌は Epa 欠損により宿主環境で不利 (res_phag_gain >= 1; in vivo のみ)
  const phagR = phagP * p.res_phag_gain;

  const growthP = p.r_p * fCapP * Bp;
  // 耐性変異は複製時に生じる (Luria-Delbruck)。吸着比例項は高用量ほど耐性菌を増やす誤りになる。
  const fluxMut = p.mu_res * growthP;

  const attRate = p.k_att * strain.esp_factor * (0.4 + 0.6 * Math.min(1.0, M / 0.5));
  const detRate = p.k_det * (1.0 + 0.5 * lamBpc);

  const dBp = growthP - fluxMut - attRate * Bp * fCapB + detRate * Bb - killAp * Bp - phagP * Bp;
  const dBb = p.r_b * fCapB * Bb + attRate * Bp * fCapB - detRate * Bb - killAb * Bb - phagB * Bb;
  const dBr = p.r_p * (1.0 - p.cost_r) * fCapP * Br + fluxMut - killAp * Br - phagR * Br;
  // 感染細胞はコロニー形成能を持たないが VCM・貪食の標的にはなる
  const dIp = -lyseP - killAp * Ip - phagP * Ip;
  const dIb = -lyseB - killAb * Ib - phagB * Ib;

  const fDepol = P > 0 ? P / (p.K_P_depol + P) : 0.0;
  const dM = p.k_eps * strain.esp_factor * (Bb / (p.K_B_eps + Bb)) * Math.max(0, 1.0 - M / p.M_max)
           - p.k_depol * fDepol * M - p.k_deg_M * M;

  let clP = 0.0;
  if (inVivo) {
    const thP = p.t_half_P_normal * (vitrect ? 0.5 : 1.0);
    clP = Math.LN2 / thP;
  }
  // 潜伏期後の溶菌で burst_eff 粒子が放出される。吸着による消費は adsorbStep が担う。
  const dP = p.burst_eff * (lyseP + lyseB) - clP * P;

  let clA = 0.0;
  if (inVivo) {
    const thA = vitrect ? p.t_half_A_vitrect : p.t_half_A_normal;
    clA = Math.LN2 / thA;
  }
  const dA = -clA * A;

  let dN = 0.0, dD = 0.0;
  if (inVivo) {
    const lysed = lyseP + lyseB;
    const stimB = Btot / (p.K_B_N + Btot);
    const stimPamp = p.k_pamp_lys * (lysed / (p.K_B_N + lysed));
    dN = p.k_inf_N * (stimB + stimPamp) * Math.max(0, 1.0 - N / p.N_max) - p.k_deg_N * N;
    const dmgDrive = p.k_dmg_B * (Btot / (1.0e7 + Btot)) + p.k_dmg_N * (N / p.N_max);
    dD = dmgDrive * Math.max(0, 4.0 - D) - p.k_heal_D * (1.0 - stimB) * D;
  }
  return [dBp, dBb, dBr, dM, dP, dA, dN, dD, dIp, dIb];
}

// ファージ吸着の分離解法ステップ。model.py の _adsorb_step と対応。
function adsorbStep(y, strain, h) {
  const p = MODEL_CONFIG.params;
  const Bp = y[0], Bb = y[1], Br = y[2], M = y[3], P = y[4];
  if (P <= 0) return y;
  const lamP = p.delta_ads * P * strain.phage_suscept;
  const lamB = lamP * (1.0 / (1.0 + p.kappa_P_M * M));
  const lamR = p.delta_ads * Br * p.ads_res_frac;
  const frac = r => (r > 0 ? 1.0 - Math.exp(-r * h) : 0.0);
  let infP = Bp * frac(lamP);
  let infB = Bb * frac(lamB);
  let dead = P * frac(lamR);
  let consumed = infP + infB + dead;
  if (consumed > P && consumed > 0) {
    const sc = P / consumed;
    infP *= sc; infB *= sc; dead *= sc; consumed = P;
  }
  const out = y.slice();
  out[0] = Math.max(0, Bp - infP);
  out[1] = Math.max(0, Bb - infB);
  out[4] = Math.max(0, P - consumed);
  out[8] = Math.max(0, y[8] + infP);
  out[9] = Math.max(0, y[9] + infB);
  return out;
}

// 安定性のための内部細分割数。model.py の _substeps と対応。
function nSubsteps(dt) {
  const p = MODEL_CONFIG.params;
  const rate = Math.max(1.0 / p.tau_lat, p.k_lys_b, p.r_p);
  return Math.max(1, Math.min(64, Math.ceil(rate * dt / 0.10)));
}

function integrate(y0, tSpan, dt, strain, inVivo, vitrect) {
  if (tSpan <= 0) return { ts: [0], ys: [y0.slice()] };
  const nSteps = Math.max(1, Math.round(tSpan / dt));
  const h = tSpan / nSteps;
  const ts = [0];
  const ys = [y0.map(v => Math.max(0, v))];
  let y = ys[0].slice();

  const nSub = nSubsteps(h);
  const hs = h / nSub;
  for (let i = 0; i < nSteps; i++) {
    for (let sub = 0; sub < nSub; sub++) {
      y = adsorbStep(y, strain, hs);
      const k1 = rhs(y, strain, inVivo, vitrect);
      const y2 = y.map((v, idx) => Math.max(0, v + 0.5 * hs * k1[idx]));
      const k2 = rhs(y2, strain, inVivo, vitrect);
      const y3 = y.map((v, idx) => Math.max(0, v + 0.5 * hs * k2[idx]));
      const k3 = rhs(y3, strain, inVivo, vitrect);
      const y4 = y.map((v, idx) => Math.max(0, v + hs * k3[idx]));
      const k4 = rhs(y4, strain, inVivo, vitrect);
      y = y.map((v, idx) => Math.max(0, v + (hs / 6.0) * (k1[idx] + 2 * k2[idx] + 2 * k3[idx] + k4[idx])));
    }
    ts.push((i + 1) * h);
    ys.push(y);
  }
  return { ts, ys };
}

function runSimulation(cfg) {
  const strain = MODEL_CONFIG.strains[cfg.strainName];
  if (cfg.mode === "in_vitro") {
    const y0 = [1e4, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    const r1 = integrate(y0, cfg.delayH, cfg.dt, strain, false, false);
    const yt = r1.ys[r1.ys.length - 1].slice();
    yt[0] *= 0.02;
    yt[2] *= 0.02;
    yt[8] *= 0.02;
    yt[4] = cfg.phagePfu > 0 ? cfg.phagePfu / 0.2 : 0;
    yt[5] = cfg.vcmUgMl;
    const r2 = integrate(yt, cfg.durationH, cfg.dt, strain, false, false);
    const ts = r1.ts.concat(r2.ts.slice(1).map(t => cfg.delayH + t));
    const ys = r1.ys.concat(r2.ys.slice(1));
    return { ts, ys, mode: "in_vitro", strain };
  } else {
    const vitVol = 0.01;
    const y0 = [1e4 / vitVol, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    const r1 = integrate(y0, cfg.delayH, cfg.dt, strain, true, cfg.vitrect);
    const yt = r1.ys[r1.ys.length - 1].slice();
    yt[4] += cfg.phagePfu > 0 ? cfg.phagePfu / vitVol : 0;
    yt[5] += cfg.vcmUgMl;
    const r2 = integrate(yt, cfg.durationH, cfg.dt, strain, true, cfg.vitrect);
    const ts = r1.ts.concat(r2.ts.slice(1).map(t => cfg.delayH + t));
    const ys = r1.ys.concat(r2.ys.slice(1));
    return { ts, ys, mode: "in_vivo", strain };
  }
}

function drawLineChart(canvasId, ts, seriesList, yMin, yMax, yLabel, rightSeries = null) {
  const cv = document.getElementById(canvasId);
  const dpr = window.devicePixelRatio || 1;
  const w = cv.clientWidth || 500;
  const h = cv.clientHeight || 260;
  cv.width = w * dpr;
  cv.height = h * dpr;
  const ctx = cv.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, w, h);

  const pad = { l: 52, r: rightSeries ? 48 : 16, t: 24, b: 32 };
  const pw = w - pad.l - pad.r;
  const ph = h - pad.t - pad.b;
  const tMax = ts[ts.length - 1] || 1;

  // Grid
  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const yy = pad.t + (ph * i) / 4;
    ctx.beginPath(); ctx.moveTo(pad.l, yy); ctx.lineTo(pad.l + pw, yy); ctx.stroke();
    const yv = yMax - ((yMax - yMin) * i) / 4;
    ctx.fillStyle = "#94a3b8";
    ctx.font = "10px sans-serif";
    ctx.textAlign = "right";
    ctx.fillText(yv.toFixed(1), pad.l - 6, yy + 3);
  }
  for (let i = 0; i <= 4; i++) {
    const xx = pad.l + (pw * i) / 4;
    const tv = (tMax * i) / 4;
    ctx.fillStyle = "#94a3b8";
    ctx.textAlign = "center";
    ctx.fillText(tv.toFixed(0) + "h", xx, h - 10);
  }

  // Left axis label
  ctx.fillStyle = "#cbd5e1";
  ctx.font = "10px sans-serif";
  ctx.textAlign = "left";
  ctx.fillText(yLabel, pad.l, 14);

  // Series
  for (const s of seriesList) {
    ctx.strokeStyle = s.color;
    ctx.lineWidth = 2;
    ctx.beginPath();
    for (let i = 0; i < ts.length; i++) {
      const x = pad.l + (ts[i] / tMax) * pw;
      const clamped = Math.max(yMin, Math.min(yMax, s.data[i]));
      const y = pad.t + ph * (1 - (clamped - yMin) / (yMax - yMin || 1));
      if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.stroke();
  }

  // Right axis series
  if (rightSeries) {
    const rMin = rightSeries.yMin, rMax = rightSeries.yMax;
    ctx.strokeStyle = rightSeries.color;
    ctx.lineWidth = 2;
    ctx.setLineDash([4, 3]);
    ctx.beginPath();
    for (let i = 0; i < ts.length; i++) {
      const x = pad.l + (ts[i] / tMax) * pw;
      const clamped = Math.max(rMin, Math.min(rMax, rightSeries.data[i]));
      const y = pad.t + ph * (1 - (clamped - rMin) / (rMax - rMin || 1));
      if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = rightSeries.color;
    ctx.textAlign = "right";
    ctx.fillText(rightSeries.label, w - 6, 14);
    for (let i = 0; i <= 4; i += 2) {
      const yy = pad.t + (ph * i) / 4;
      const rv = rMax - ((rMax - rMin) * i) / 4;
      ctx.fillText(rv.toFixed(1), pad.l + pw + 34, yy + 3);
    }
  }

  // Legend
  let lx = pad.l + 100;
  for (const s of seriesList) {
    ctx.fillStyle = s.color;
    ctx.fillRect(lx, 7, 10, 8);
    ctx.fillStyle = "#e2e8f0";
    ctx.textAlign = "left";
    ctx.fillText(s.label, lx + 14, 14);
    lx += 14 + ctx.measureText(s.label).width + 12;
  }
}

function getControls() {
  const expP = parseFloat(document.getElementById("rngPhage").value);
  return {
    mode: currentMode,
    strainName: document.getElementById("strainSel").value,
    delayH: parseFloat(document.getElementById("rngDelay").value),
    durationH: parseFloat(document.getElementById("rngDuration").value),
    phagePfu: expP <= 0 ? 0 : Math.pow(10, expP),
    expPhage: expP,
    vcmUgMl: parseFloat(document.getElementById("rngVcm").value),
    vitrect: document.getElementById("chkVitrect").checked,
    dt: 0.05
  };
}

function updateAndRun() {
  const cfg = getControls();
  const st = MODEL_CONFIG.strains[cfg.strainName];
  document.getElementById("strainInfo").textContent =
    `${st.esp_positive ? "esp陽性" : "esp陰性"} / VCM MIC=${st.vcm_mic_ug_ml} ug/mL`;
  document.getElementById("valDelay").textContent = `${cfg.delayH.toFixed(1)} h`;
  document.getElementById("valDuration").textContent = `${cfg.durationH.toFixed(1)} h`;
  document.getElementById("valPhage").textContent =
    cfg.phagePfu === 0 ? "0 PFU (無投与)" : `10^${cfg.expPhage.toFixed(1)} PFU`;
  document.getElementById("valVcm").textContent = `${cfg.vcmUgMl.toFixed(0)} ug/mL`;

  document.getElementById("detachWarn").style.display =
    (cfg.mode === "in_vitro" && cfg.delayH >= 48) ? "block" : "none";

  const sim = runSimulation(cfg);
  const ts = sim.ts;
  const ys = sim.ys;
  const last = ys[ys.length - 1];

  const scale = cfg.mode === "in_vivo" ? 0.01 : 1.0; // 1 mL ホモジネート換算 vs 培養液濃度
  const logBp = ys.map(r => Math.log10(Math.max(1, r[0] * scale)));
  const logBb = ys.map(r => Math.log10(Math.max(1, r[1] * scale)));
  const logBr = ys.map(r => Math.log10(Math.max(1, r[2] * scale)));
  const epsArr = ys.map(r => r[3] + (cfg.mode === "in_vitro" ? 0.03 : 0.0));
  const logP = ys.map(r => Math.log10(Math.max(1, r[4])));
  const mpoArr = ys.map(r => r[6]);
  const scoreArr = ys.map(r => r[7]);
  const vcmArr = ys.map(r => r[5] / 500.0); // 表示スケール調整

  // KPI 更新
  const totCfu = (last[0] + last[1] + last[2]) * scale;
  const logTot = Math.log10(Math.max(1, totCfu));
  const bioCfu = last[1] * scale;
  const resCfu = last[2] * scale;
  const od = last[3] + (cfg.mode === "in_vitro" ? 0.03 : 0.0);

  document.getElementById("kpiCfu").textContent = `${logTot.toFixed(2)} log10`;
  document.getElementById("kpiCfuSub").textContent = cfg.mode === "in_vivo" ? "CFU/mL (1mLホモジネート)" : "CFU/mL (IOL上+浮遊)";
  document.getElementById("kpiOd").textContent = od.toFixed(3);
  document.getElementById("kpiBioCfu").textContent = `バイオフィルム内菌: ${Math.log10(Math.max(1, bioCfu)).toFixed(2)} log10`;
  document.getElementById("kpiRes").textContent = `${Math.log10(Math.max(1, resCfu)).toFixed(2)} log10`;

  if (cfg.mode === "in_vivo") {
    document.getElementById("kpiMpo").textContent = last[6].toFixed(3);
    document.getElementById("kpiScore").textContent = `臨床スコア: ${last[7].toFixed(2)} / 4.0`;
  } else {
    document.getElementById("kpiMpo").textContent = "N/A (in vitro)";
    document.getElementById("kpiScore").textContent = "免疫細胞なし";
  }

  let judge = "不良", jColor = "var(--bad)", jSub = "感染制御不十分・IOL摘出リスク高";
  if (logTot < 3.0 && od < 0.3) {
    judge = "著効 (治癒圏)"; jColor = "var(--ok)"; jSub = "バイオフィルム破壊・IOL温存見込み高";
  } else if (logTot < 5.5 && od < 0.5) {
    judge = "部分奏効"; jColor = "var(--warn)"; jSub = "減菌成功・残存菌/耐性菌監視が必要";
  }
  const jEl = document.getElementById("kpiJudge");
  jEl.textContent = judge;
  jEl.style.color = jColor;
  document.getElementById("kpiJudgeSub").textContent = jSub;

  updateSpatialKpi(cfg);

  drawLineChart("cvBacteria", ts, [
    { label: "Bp(浮遊)", data: logBp, color: "#38bdf8" },
    { label: "Bb(バイオフィルム)", data: logBb, color: "#f59e0b" },
    { label: "Br(耐性菌)", data: logBr, color: "#ef4444" },
  ], 0, 10, "log10 CFU/mL");

  drawLineChart("cvBioPhage", ts, [
    { label: "EPS (OD595)", data: epsArr, color: "#22c55e" },
  ], 0, 1.8, "OD595", { label: "Phage (log10 PFU/mL)", data: logP, color: "#a855f7", yMin: 0, yMax: 13 });

  if (cfg.mode === "in_vivo") {
    drawLineChart("cvHost", ts, [
      { label: "MPO (OD450)", data: mpoArr, color: "#fb923c" },
      { label: "VCM/500", data: vcmArr, color: "#94a3b8" },
    ], 0, 0.6, "MPO / VCM", { label: "臨床スコア (0-4)", data: scoreArr, color: "#f43f5e", yMin: 0, yMax: 4 });
  } else {
    drawLineChart("cvHost", ts, [
      { label: "VCM (ug/mL / 2000)", data: ys.map(r => r[5] / 2000.0), color: "#94a3b8" },
    ], 0, 1.1, "VCM相対濃度");
  }

  if (currentView === "heat") {
    renderHeatmaps(cfg.strainName, cfg.vitrect);
  }
}

function renderHeatmaps(strainName, vitrect) {
  const strain = MODEL_CONFIG.strains[strainName];
  // Heat 1: Phage (4..10) x Delay (2..24) -> Score at 48h
  drawHeat("cvHeatDelay", 11, 10, (j, i) => {
    const expP = 4 + (6 * j) / 10;
    const dly = 2 + (22 * i) / 9;
    const sim = runSimulationWith(strainName, Math.pow(10, expP), 0, dly, 48 - dly, vitrect);
    return sim.ys[sim.ys.length - 1][7];
  }, 0, 4, "Phage (log10 PFU): 4 -> 10", "Delay (h): 2 -> 24", true);

  // Heat 2: Phage (4..10) x VCM (0..1000) -> Total log10 CFU at 48h (Delay=12h)
  const vcms = [0, 10, 50, 100, 250, 500, 1000];
  drawHeat("cvHeatCombo", 10, vcms.length, (j, i) => {
    const expP = 4 + (6 * j) / 9;
    const vcm = vcms[i];
    const sim = runSimulationWith(strainName, Math.pow(10, expP), vcm, 12, 36, vitrect);
    const last = sim.ys[sim.ys.length - 1];
    return Math.log10(Math.max(1, (last[0] + last[1] + last[2]) * 0.01));
  }, 0, 8, "Phage (log10 PFU): 4 -> 10", "VCM (ug/mL): 0 -> 1000", false);
}

function runSimulationWith(strainName, phagePfu, vcmUgMl, delayH, durationH, vitrect) {
  return runSimulation({
    mode: "in_vivo",
    strainName,
    delayH,
    durationH,
    phagePfu,
    vcmUgMl,
    vitrect,
    dt: 0.25
  });
}

function drawHeat(canvasId, nx, ny, valFn, vMin, vMax, xLabel, yLabel, isScore) {
  const cv = document.getElementById(canvasId);
  const dpr = window.devicePixelRatio || 1;
  const w = cv.clientWidth || 500;
  const h = cv.clientHeight || 260;
  cv.width = w * dpr;
  cv.height = h * dpr;
  const ctx = cv.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, w, h);

  const pad = { l: 48, r: 16, t: 18, b: 32 };
  const pw = w - pad.l - pad.r;
  const ph = h - pad.t - pad.b;
  const cw = pw / nx;
  const ch = ph / ny;

  for (let i = 0; i < ny; i++) {
    for (let j = 0; j < nx; j++) {
      const val = valFn(j, i);
      const t = Math.max(0, Math.min(1, (val - vMin) / (vMax - vMin || 1)));
      const r = Math.round(34 + t * 205);
      const g = Math.round(197 - t * 145);
      const b = Math.round(94 - t * 40);
      ctx.fillStyle = `rgb(${r},${g},${b})`;
      const x = pad.l + j * cw;
      const y = pad.t + (ny - 1 - i) * ch;
      ctx.fillRect(x, y, cw + 0.5, ch + 0.5);
      ctx.fillStyle = t > 0.55 ? "#fff" : "#0f172a";
      ctx.font = "9px sans-serif";
      ctx.textAlign = "center";
      ctx.fillText(val.toFixed(1), x + cw / 2, y + ch / 2 + 3);
    }
  }
  ctx.fillStyle = "#cbd5e1";
  ctx.font = "11px sans-serif";
  ctx.textAlign = "center";
  ctx.fillText(xLabel, pad.l + pw / 2, h - 8);
  ctx.textAlign = "left";
  ctx.fillText(yLabel, pad.l, 12);
}

function onSpeciesChange() {
  const sp = document.getElementById("speciesSel").value;
  const presets = { mouse: 1.0, rabbit: 4.6, human: 6.1 };
  document.getElementById("rngDist").value = presets[sp];
  if (sp === "human") {
    document.getElementById("vitStateSel").value = "liquefied";
    onVitStateChange();
    return;
  }
  updateAndRun();
}

function onVitStateChange() {
  const st = document.getElementById("vitStateSel").value;
  const multExp = { gel: 0.0, liquefied: 2.0, ppv: 2.7 }; // 1x, 100x (Bonfiglio 2013), 500x
  const labels = { gel: "健常ゲル", liquefied: "加齢液化", ppv: "PPV後" };
  document.getElementById("rngDeff").value = multExp[st];
  document.getElementById("valVitState").textContent = labels[st];
  if (st === "ppv") {
    document.getElementById("chkVitrect").checked = true;
  }
  updateAndRun();
}

function computeSingleP1(dMm, aMm, tHalfH, deffMult, bpCfuMl, deltaAds, burstEff) {
  const k = Math.LN2 / tHalfH; // 1/h
  const dWater = 1.82e-4; // cm^2/h
  const dEff = dWater * deffMult;
  const ellMm = Math.sqrt(dEff / k) * 10.0; // mm
  const pLyse = 0.883;
  const lamP = deltaAds * bpCfuMl;
  const r0Local = burstEff * (lamP / (lamP + k)) * pLyse;
  if (r0Local > 1.0) {
    return Math.min(pLyse, 1.0 - 1.0 / r0Local);
  }
  const dEffMm = Math.max(aMm, dMm);
  const pReach = (aMm / dEffMm) * Math.exp(-(dEffMm - aMm) / ellMm);
  return Math.max(1e-12, Math.min(1.0, pReach * pLyse));
}

function updateSpatialKpi(cfg) {
  const cEl = document.getElementById("kpiCure");
  const sEl = document.getElementById("kpiCureSub");
  const spBox = document.getElementById("spatialBox");
  spBox.style.display = cfg.mode === "in_vivo" ? "block" : "none";
  if (cfg.mode !== "in_vivo") {
    cEl.textContent = "N/A (in vitro)";
    cEl.style.color = "var(--muted)";
    sEl.textContent = "in vivo モードで有効";
    return;
  }
  const sp = document.getElementById("speciesSel").value;
  const aMm = sp === "mouse" ? 0.3 : 1.5;
  const dMm = parseFloat(document.getElementById("rngDist").value);
  const bpExp = parseFloat(document.getElementById("rngBpInit").value);
  const bpCfuMl = Math.pow(10, bpExp);
  const deffMult = Math.pow(10, parseFloat(document.getElementById("rngDeff").value));

  document.getElementById("valSpecies").textContent = sp === "mouse" ? "マウス" : sp === "rabbit" ? "ウサギ" : "ヒト";
  document.getElementById("valDist").textContent = `${dMm.toFixed(1)} mm`;
  document.getElementById("valBpInit").textContent = `${bpCfuMl.toExponential(1)} CFU/mL`;
  document.getElementById("valDeff").textContent = `${deffMult.toFixed(1)}x`;

  const p = MODEL_CONFIG.params;
  const tHalfBase = cfg.vitrect ? (p.t_half_P_normal * 0.5) : p.t_half_P_normal;
  const kBase = Math.LN2 / tHalfBase;
  const pLyse = 0.883;
  const bCrit = kBase / (p.delta_ads * (p.burst_eff * pLyse - 1.0));

  const p1 = computeSingleP1(dMm, aMm, tHalfBase, deffMult, bpCfuMl, p.delta_ads, p.burst_eff);
  const nDose = cfg.phagePfu;
  const pCure = nDose <= 0 ? 0.0 : (1.0 - Math.exp(-nDose * p1));
  const ed50 = Math.LN2 / p1;

  // 95% 予測区間 (未実測 t_half [0.33x..2x], Deff [0.2x..5x] の決定論的グリッド)
  const ed50s = [];
  const cures = [];
  const tMults = [0.33, 0.5, 0.75, 1.0, 1.4, 2.0];
  const dMults = [0.2, 0.5, 1.0, 2.0, 5.0];
  for (const tm of tMults) {
    for (const dm of dMults) {
      const pi = computeSingleP1(dMm, aMm, tHalfBase * tm, deffMult * dm, bpCfuMl, p.delta_ads, p.burst_eff);
      ed50s.push(Math.LN2 / pi);
      cures.push(nDose <= 0 ? 0.0 : (1.0 - Math.exp(-nDose * pi)));
    }
  }
  ed50s.sort((a, b) => a - b);
  cures.sort((a, b) => a - b);
  const loEd = ed50s[1], hiEd = ed50s[ed50s.length - 2];
  const loC = cures[1], hiC = cures[cures.length - 2];

  const regime = bpCfuMl >= bCrit ? "播種期 (自走増幅)" : "局在期 (距離律速)";
  // Phase 3 暫定 Clinical Linkage: 空間定着確率 × ODE での IOL 温存条件（最終スコア < 2.5 かつ OD < 0.5）
  const odePreserved = (parseFloat(document.getElementById("kpiOd").textContent) < 0.5) ? 1.0 : 0.3;
  const iolSaveProb = Math.min(0.95, pCure * odePreserved + (1.0 - pCure) * 0.15);
  cEl.textContent = `${(pCure * 100).toFixed(1)}% [${(loC * 100).toFixed(0)}-${(hiC * 100).toFixed(0)}%]`;
  cEl.style.color = pCure >= 0.8 ? "var(--ok)" : pCure >= 0.3 ? "var(--warn)" : "var(--bad)";
  sEl.textContent = `ED50: ${ed50.toExponential(1)} [${loEd.toExponential(0)}-${hiEd.toExponential(0)}] | ${regime} | IOL温存見込: ${(iolSaveProb * 100).toFixed(0)}%`;
}

function setMode(m) {
  currentMode = m;
  document.getElementById("modeVivo").classList.toggle("active", m === "in_vivo");
  document.getElementById("modeVitro").classList.toggle("active", m === "in_vitro");
  document.getElementById("lblDelay").textContent = m === "in_vivo" ? "治療開始遅延時間 (感染後)" : "バイオフィルム形成時間";
  document.getElementById("lblDuration").textContent = m === "in_vivo" ? "治療後追跡時間" : "薬剤/ファージ処置時間";
  document.getElementById("rowVitrect").style.display = m === "in_vivo" ? "flex" : "none";
  updateAndRun();
}

function setView(v) {
  currentView = v;
  document.getElementById("tabTime").classList.toggle("active", v === "time");
  document.getElementById("tabHeat").classList.toggle("active", v === "heat");
  document.getElementById("viewTime").style.display = v === "time" ? "grid" : "none";
  document.getElementById("viewHeat").style.display = v === "heat" ? "grid" : "none";
  updateAndRun();
}

function applyPreset(name) {
  const presets = {
    vitro_gu02_phage: { mode: "in_vitro", strain: "GU02", delay: 24, dur: 6, phage: 11.5, vcm: 0, vit: false },
    vitro_gu02_vcm:   { mode: "in_vitro", strain: "GU02", delay: 24, dur: 6, phage: 0,    vcm: 2000, vit: false },
    vitro_ef24_phage: { mode: "in_vitro", strain: "EF24", delay: 24, dur: 6, phage: 11.5, vcm: 0, vit: false },
    vivo_6h_phage:    { mode: "in_vivo",  strain: "GU02", delay: 6,  dur: 18, phage: 8,   vcm: 0, vit: false },
    vivo_6h_vcm:      { mode: "in_vivo",  strain: "GU02", delay: 6,  dur: 42, phage: 0,   vcm: 200, vit: false },
    vivo_6h_combo:    { mode: "in_vivo",  strain: "GU02", delay: 6,  dur: 42, phage: 8,   vcm: 200, vit: false },
    vivo_24h_delay:   { mode: "in_vivo",  strain: "GU02", delay: 24, dur: 24, phage: 8,   vcm: 0, vit: false },
    vivo_vitrect:     { mode: "in_vivo",  strain: "GU02", delay: 6,  dur: 42, phage: 8,   vcm: 200, vit: true },
  };
  const pr = presets[name];
  document.getElementById("strainSel").value = pr.strain;
  document.getElementById("rngDelay").value = pr.delay;
  document.getElementById("rngDuration").value = pr.dur;
  document.getElementById("rngPhage").value = pr.phage;
  document.getElementById("rngVcm").value = pr.vcm;
  document.getElementById("chkVitrect").checked = pr.vit;
  setMode(pr.mode);
}

window.addEventListener("load", updateAndRun);
window.addEventListener("resize", updateAndRun);
</script>
</body>
</html>
"""


def main() -> None:
    params_obj = json.loads(PARAMS_JSON.read_text(encoding="utf-8"))
    html = HTML_TEMPLATE.replace("__MODEL_CONFIG_JSON__", json.dumps(params_obj, ensure_ascii=False))
    APP_HTML.write_text(html, encoding="utf-8")
    print(f"Generated {APP_HTML} ({len(html)} bytes)")


if __name__ == "__main__":
    main()
