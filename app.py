#!/usr/bin/env python3
"""Local web tool for the OrbitCell cloud API.

Run with the SDK venv python:
    NO_PROXY=localhost,127.0.0.1 ~/workspace/.orbitcell-venv/bin/python app.py
Then open http://localhost:8765

The API key is read server-side from ORBITCELL_API_KEY or
~/workspace/orbitcell-api-key.txt and never sent to the browser.
"""
import json
import os
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

os.environ.setdefault("NO_PROXY", "localhost,127.0.0.1")
os.environ.setdefault("no_proxy", "localhost,127.0.0.1")

from orbitcell import OrbitCellClient

PORT = 8765
PRESETS = ["jurkat", "k562", "hepg2", "rpe1", "pbmc"]


def load_key():
    key = os.environ.get("ORBITCELL_API_KEY", "").strip()
    if key:
        return key
    path = Path.home() / "workspace" / "orbitcell-api-key.txt"
    if path.exists():
        return path.read_text().strip()
    return None


_client = None


def client():
    global _client
    if _client is None:
        _client = OrbitCellClient(api_key=load_key())
    return _client


def build_action(action_type, target):
    target = target.strip()
    if action_type in ("crispri", "crispra"):
        return {"type": action_type, "target": target.upper()}
    if action_type == "compound":
        # SMILES strings contain characters gene/drug names do not.
        if any(ch in target for ch in "()[]=#@/\\"):
            return {"type": "drug", "smiles": target}
        return {"type": "drug", "name": target}
    if action_type == "cytokine":
        return {"type": "cytokine", "name": target}
    raise ValueError(f"unknown action type: {action_type}")


def run_predict(preset, action_type, target, hours):
    if preset not in PRESETS:
        raise ValueError(f"unknown preset: {preset}")
    if not target.strip():
        raise ValueError("target is empty")
    pred = client().predict(
        actions=[build_action(action_type, target)],
        preset=preset,
        hours=float(hours),
    )
    summary = json.loads(pred.uns["orbitcell_summary_json"])

    var = pred.var
    sym_col = None
    for col in var.columns:
        if "symbol" in col.lower() or "gene" in col.lower():
            sym_col = col
            break
    symbols = list(var[sym_col]) if sym_col else list(var.index)
    ens_col = next((c for c in var.columns if "ensembl" in c.lower()), None)
    ensembl = list(var[ens_col]) if ens_col else [""] * len(symbols)

    import numpy as np

    delta = np.asarray(pred.layers["delta"], dtype=float)
    if delta.ndim == 2:
        delta = delta.mean(axis=0)
    delta = delta.ravel()

    genes = [
        {"symbol": str(s), "ensembl_id": str(e), "delta": round(float(d), 5)}
        for s, e, d in zip(symbols, ensembl, delta)
    ]
    genes.sort(key=lambda g: g["delta"], reverse=True)

    s = summary.get("summary", {})
    return {
        "preset": preset,
        "action_type": action_type,
        "target": target.strip(),
        "hours": float(hours),
        "n_genes": summary.get("n_genes", len(genes)),
        "viability": s.get("viability_mean"),
        "delta_l2": s.get("delta_l2"),
        "delta_mean_abs": s.get("delta_mean_abs"),
        "top_up": genes[:15],
        "top_down": genes[-15:][::-1],
        "genes": genes,
    }


PAGE = r"""<!DOCTYPE html>
<html lang="zh">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>OrbitCell 本地工具</title>
<style>
  :root{
    --bg:#f4f6fb; --card:#fff; --ink:#17203a; --muted:#68738d; --line:#e3e8f2;
    --accent:#2563eb; --accent2:#7c3aed; --up:#dc2626; --down:#2563eb;
    --radius:16px; --shadow:0 10px 30px rgba(23,32,58,.08),0 2px 6px rgba(23,32,58,.05);
  }
  *{box-sizing:border-box}
  html{scroll-behavior:smooth}
  body{font-family:system-ui,-apple-system,"Segoe UI",sans-serif;margin:0;color:var(--ink);
    background:radial-gradient(900px 420px at 15% -80px,#dbeafe 0,transparent 60%),
               radial-gradient(800px 400px at 90% -60px,#ede9fe 0,transparent 55%),var(--bg)}
  .wrap{max-width:1020px;margin:0 auto;padding:2.2rem 1rem 3.5rem}
  header{margin-bottom:1.4rem;animation:rise .55s ease both}
  h1{font-size:1.9rem;margin:0 0 .35rem;letter-spacing:-.02em}
  h1 .grad{background:linear-gradient(90deg,var(--accent),var(--accent2));
    -webkit-background-clip:text;background-clip:text;color:transparent}
  .sub{color:var(--muted);font-size:.92rem;line-height:1.55;margin:0;max-width:44rem}
  .card{background:var(--card);border:1px solid var(--line);border-radius:var(--radius);
    box-shadow:var(--shadow);padding:1.35rem 1.4rem;margin-bottom:1.2rem;animation:rise .55s ease both}
  .card.d1{animation-delay:.07s}.card.d2{animation-delay:.14s}
  @keyframes rise{from{opacity:0;transform:translateY(14px)}to{opacity:1;transform:none}}
  .label{font-size:.8rem;font-weight:600;color:var(--muted);text-transform:uppercase;
    letter-spacing:.06em;margin:0 0 .55rem}
  .field{margin-bottom:1.15rem}
  /* preset pills */
  .pills{display:flex;gap:.5rem;flex-wrap:wrap}
  .pill{border:1.5px solid var(--line);background:#fbfcff;border-radius:999px;
    padding:.5rem 1rem;cursor:pointer;font-size:.95rem;color:var(--ink);
    transition:all .18s ease;display:flex;gap:.45rem;align-items:baseline}
  .pill small{color:var(--muted);font-size:.72rem}
  .pill:hover{border-color:#b9c8ee;transform:translateY(-1px)}
  .pill:active{transform:scale(.97)}
  .pill.on{background:linear-gradient(90deg,var(--accent),var(--accent2));color:#fff;
    border-color:transparent;box-shadow:0 6px 16px rgba(37,99,235,.32)}
  .pill.on small{color:#dbeafe}
  /* segmented */
  .seg{display:inline-flex;background:#eef1f8;border-radius:12px;padding:4px;gap:2px;flex-wrap:wrap}
  .seg button{border:0;background:transparent;padding:.5rem 1rem;border-radius:9px;
    font-size:.92rem;cursor:pointer;color:var(--muted);transition:all .18s ease}
  .seg button:hover{color:var(--ink)}
  .seg button.on{background:#fff;color:var(--ink);font-weight:600;
    box-shadow:0 2px 8px rgba(23,32,58,.14)}
  /* inputs */
  .grid{display:grid;grid-template-columns:1fr 1fr;gap:1.2rem}
  @media(max-width:700px){.grid{grid-template-columns:1fr}}
  .textin{width:100%;font-size:1.05rem;padding:.7rem .9rem;border:1.5px solid var(--line);
    border-radius:12px;outline:none;transition:border-color .15s,box-shadow .15s;background:#fbfcff}
  .textin:focus{border-color:var(--accent);box-shadow:0 0 0 4px rgba(37,99,235,.14);background:#fff}
  textarea.textin{min-height:8.5rem;resize:vertical;font-family:ui-monospace,monospace;font-size:.95rem}
  .hint{font-size:.85rem;color:var(--muted);margin:.5rem 0 0;line-height:1.5}
  .hint code{background:#eef1f8;padding:.08rem .35rem;border-radius:5px;font-size:.82rem}
  /* slider */
  .sliderbox{position:relative;padding-top:1.7rem}
  .bubble{position:absolute;top:0;transform:translateX(-50%);background:var(--ink);color:#fff;
    font-size:.8rem;font-weight:600;padding:.18rem .55rem;border-radius:999px;white-space:nowrap;
    transition:left .15s ease;pointer-events:none}
  .bubble::after{content:"";position:absolute;left:50%;bottom:-4px;transform:translateX(-50%);
    border:5px solid transparent;border-top-color:var(--ink);border-bottom:0}
  input[type=range]{-webkit-appearance:none;appearance:none;width:100%;height:6px;border-radius:99px;
    background:linear-gradient(90deg,var(--accent),var(--accent2));outline:none;cursor:pointer}
  input[type=range]::-webkit-slider-thumb{-webkit-appearance:none;width:22px;height:22px;border-radius:50%;
    background:#fff;border:3px solid var(--accent);box-shadow:0 3px 10px rgba(37,99,235,.4);
    transition:transform .15s}
  input[type=range]::-webkit-slider-thumb:hover{transform:scale(1.15)}
  input[type=range]::-moz-range-thumb{width:16px;height:16px;border-radius:50%;background:#fff;
    border:3px solid var(--accent);box-shadow:0 3px 10px rgba(37,99,235,.4)}
  .ticks{display:flex;justify-content:space-between;color:var(--muted);font-size:.78rem;margin-top:.35rem}
  /* buttons */
  .btn{font-size:1rem;font-weight:600;padding:.72rem 1.7rem;border:0;border-radius:12px;cursor:pointer;
    background:linear-gradient(90deg,var(--accent),var(--accent2));color:#fff;
    box-shadow:0 8px 20px rgba(37,99,235,.32);transition:all .18s ease;
    display:inline-flex;align-items:center;gap:.55rem}
  .btn:hover:not(:disabled){transform:translateY(-2px);box-shadow:0 12px 26px rgba(37,99,235,.4)}
  .btn:active:not(:disabled){transform:scale(.97)}
  .btn:disabled{opacity:.55;cursor:wait;transform:none}
  .btn.ghost{background:#eef1f8;color:var(--ink);box-shadow:none}
  .btn.ghost:hover:not(:disabled){background:#e2e8f6;box-shadow:none}
  .spin{width:16px;height:16px;border-radius:50%;border:2.5px solid rgba(255,255,255,.4);
    border-top-color:#fff;animation:rot .7s linear infinite;display:none}
  .btn.loading .spin{display:block}
  @keyframes rot{to{transform:rotate(360deg)}}
  .actions{display:flex;gap:.7rem;flex-wrap:wrap;align-items:center}
  /* tabs */
  .tabs{display:flex;gap:.4rem;margin-bottom:1.2rem}
  .tab{border:0;background:transparent;font-size:1.02rem;font-weight:600;color:var(--muted);
    padding:.55rem 1.1rem;border-radius:999px;cursor:pointer;transition:all .18s ease;position:relative}
  .tab:hover{color:var(--ink)}
  .tab.on{color:#fff;background:var(--ink);box-shadow:0 6px 16px rgba(23,32,58,.25)}
  .pane{display:none}
  .pane.on{display:block;animation:fadeSlide .35s ease both}
  @keyframes fadeSlide{from{opacity:0;transform:translateY(10px)}to{opacity:1;transform:none}}
  /* stat cards */
  .stats{display:grid;grid-template-columns:repeat(4,1fr);gap:.9rem;margin-bottom:1.2rem}
  @media(max-width:700px){.stats{grid-template-columns:repeat(2,1fr)}}
  .stat{background:linear-gradient(160deg,#fbfcff,#f1f5ff);border:1px solid var(--line);
    border-radius:14px;padding:1rem 1.1rem;animation:rise .5s ease both}
  .stat:nth-child(2){animation-delay:.06s}.stat:nth-child(3){animation-delay:.12s}
  .stat:nth-child(4){animation-delay:.18s}
  .stat b{display:block;font-size:1.65rem;letter-spacing:-.02em;font-variant-numeric:tabular-nums}
  .stat span{font-size:.78rem;color:var(--muted)}
  .result-title{font-size:1.05rem;margin:.2rem 0 1rem}
  .result-title .tag{background:#eef1f8;border-radius:999px;padding:.15rem .65rem;
    font-size:.82rem;margin-right:.35rem;color:var(--muted)}
  /* chart */
  .chart{width:100%;height:auto;display:block}
  .chart text{font-family:system-ui,sans-serif;fill:var(--ink)}
  .chart .val{fill:var(--muted);font-variant-numeric:tabular-nums}
  .bar{transform-box:fill-box;animation:grow .75s cubic-bezier(.22,.9,.3,1) both}
  .bar.up{transform-origin:left center}
  .bar.down{transform-origin:right center}
  @keyframes grow{from{transform:scaleX(0)}to{transform:scaleX(1)}}
  .legend{display:flex;gap:1.4rem;font-size:.85rem;color:var(--muted);margin:.4rem 0 1.1rem}
  .legend i{display:inline-block;width:12px;height:12px;border-radius:3px;margin-right:.4rem;vertical-align:-1px}
  /* table */
  .tabletools{display:flex;gap:.7rem;align-items:center;margin-bottom:.7rem;flex-wrap:wrap}
  .searchbox{position:relative;flex:0 1 280px}
  .searchbox input{width:100%;padding:.6rem 2.2rem .6rem .9rem;border:1.5px solid var(--line);
    border-radius:12px;font-size:.95rem;outline:none;background:#fbfcff;transition:all .15s}
  .searchbox input:focus{border-color:var(--accent);box-shadow:0 0 0 4px rgba(37,99,235,.14);background:#fff}
  .clearbtn{position:absolute;right:.35rem;top:50%;transform:translateY(-50%);border:0;
    background:#eef1f8;width:26px;height:26px;border-radius:50%;cursor:pointer;color:var(--muted);
    font-size:.85rem;line-height:1;display:none;transition:all .15s}
  .clearbtn:hover{background:#dbe3f5;color:var(--ink)}
  .scroll{max-height:440px;overflow:auto;border:1px solid var(--line);border-radius:14px}
  table{border-collapse:collapse;width:100%;font-size:.92rem}
  thead th{position:sticky;top:0;background:#f6f8fd;z-index:1;text-align:left;
    padding:.65rem .8rem;border-bottom:1.5px solid var(--line);cursor:pointer;user-select:none;
    white-space:nowrap;transition:background .15s}
  thead th:hover{background:#eaf0fd}
  thead th .arrow{color:var(--accent);font-size:.75rem;margin-left:.3rem}
  tbody td{padding:.45rem .8rem;border-bottom:1px solid #eef1f8}
  tbody tr{transition:background .12s}
  tbody tr:hover{background:#f6f9ff}
  td.num,th.num{text-align:right;font-variant-numeric:tabular-nums}
  .up{color:var(--up);font-weight:600}.down{color:var(--down);font-weight:600}
  .plain-table{border:1px solid var(--line);border-radius:14px;overflow:auto}
  .plain-table thead th{cursor:default}
  .plain-table tbody tr{animation:fadeSlide .4s ease both}
  /* skeleton */
  .skel{border-radius:12px;background:linear-gradient(100deg,#edf1f9 40%,#f7faff 50%,#edf1f9 60%);
    background-size:200% 100%;animation:shimmer 1.2s infinite}
  @keyframes shimmer{from{background-position:180% 0}to{background-position:-20% 0}}
  .skel-stats{display:grid;grid-template-columns:repeat(4,1fr);gap:.9rem;margin-bottom:1rem}
  .skel-stats .skel{height:82px}
  .skel-chart{height:300px;margin-bottom:1rem}
  .skel-line{height:18px;margin-bottom:.6rem}
  /* toast */
  #toasts{position:fixed;right:1.1rem;bottom:1.1rem;z-index:50;display:flex;
    flex-direction:column;gap:.55rem;align-items:flex-end}
  .toast{background:var(--ink);color:#fff;padding:.75rem 1.1rem;border-radius:12px;font-size:.92rem;
    box-shadow:0 12px 30px rgba(23,32,58,.35);animation:toastIn .35s cubic-bezier(.2,.9,.3,1.2) both;
    max-width:min(90vw,380px)}
  .toast.err{background:#b91c1c}
  .toast.out{animation:toastOut .3s ease both}
  @keyframes toastIn{from{opacity:0;transform:translateY(16px) scale(.96)}to{opacity:1;transform:none}}
  @keyframes toastOut{to{opacity:0;transform:translateY(10px) scale(.97)}}
  .error{background:#fef2f2;border:1px solid #fca5a5;color:#7f1d1d;padding:.9rem 1.1rem;
    border-radius:12px;white-space:pre-wrap;animation:fadeSlide .3s ease both}
  .empty{color:var(--muted);text-align:center;padding:2rem 1rem;font-size:.95rem}
  @media (prefers-reduced-motion: reduce){
    *,*::before,*::after{animation-duration:.01ms !important;animation-iteration-count:1 !important;
      transition-duration:.01ms !important}
    html{scroll-behavior:auto}
  }
</style>
</head>
<body>
<div class="wrap">
<header>
  <h1>OrbitCell <span class="grad">本地工具</span></h1>
  <p class="sub">人类虚拟细胞预测：选细胞 preset 和扰动，看基因表达变化。
  preset 是小面板（jurkat/k562/hepg2/rpe1 各 2000 基因，pbmc 1324 基因）；
  viability 是相对分数，0.5 为中性基线。</p>
</header>

<div class="card d1">
  <div class="field">
    <p class="label">细胞 preset</p>
    <div class="pills" id="presetPills"></div>
  </div>
  <div class="field">
    <p class="label">扰动类型</p>
    <div class="seg" id="typeSeg"></div>
  </div>
  <div class="tabs" role="tablist">
    <button class="tab on" id="tabSingle" role="tab">单次预测</button>
    <button class="tab" id="tabBatch" role="tab">批量筛选</button>
  </div>

  <div class="pane on" id="paneSingle">
    <div class="grid">
      <div>
        <p class="label">目标</p>
        <input class="textin" id="target" value="MYC" autocomplete="off">
        <p class="hint">示例：基因 <code>MYC</code>；化合物 <code>dexamethasone</code>；
        细胞因子 <code>IFN-beta</code>（<code>IFN-alpha</code> 不被接受，用 <code>IFNA2</code>）。</p>
      </div>
      <div>
        <p class="label">时长</p>
        <div class="sliderbox">
          <div class="bubble" id="hoursBubble">24h</div>
          <input id="hours" type="range" min="0" max="2" step="1" value="1">
          <div class="ticks"><span>6h</span><span>24h</span><span>72h</span></div>
        </div>
      </div>
    </div>
    <div class="actions" style="margin-top:1.2rem">
      <button class="btn" id="predictBtn"><span class="spin"></span>Predict</button>
    </div>
  </div>

  <div class="pane" id="paneBatch">
    <p class="label">目标列表（一行一个，最多 50 个）</p>
    <textarea class="textin" id="batchInput" placeholder="MYC&#10;TP53&#10;EGFR"></textarea>
    <p class="hint">用上面的 preset / 扰动类型 / 时长逐个运行，单个失败不影响其余。</p>
    <div class="actions" style="margin-top:1rem">
      <button class="btn" id="batchBtn"><span class="spin"></span>批量运行</button>
      <button class="btn ghost" id="batchCsv" disabled>下载 CSV</button>
    </div>
  </div>
</div>

<div class="card d2" id="resultCard" hidden>
  <div id="singleOut"></div>
  <div id="batchOut"></div>
</div>
</div>
<div id="toasts"></div>

<script>
const HOURS = [6, 24, 72];
const PRESETS = [["jurkat","2000 基因"],["k562","2000 基因"],["hepg2","2000 基因"],
                 ["rpe1","2000 基因"],["pbmc","1324 基因"]];
const TYPES = [["crispri","CRISPRi 敲低"],["crispra","CRISPRa 激活"],
               ["compound","化合物"],["cytokine","细胞因子"]];
const $ = id => document.getElementById(id);
const state = { preset: "jurkat", type: "crispri" };
let lastGenes = [], lastBatch = [], sortKey = "delta", sortAsc = false;

function esc(s){return String(s).replace(/[&<>"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]))}
function fmt(x,n=3){return x==null?"—":Number(x).toFixed(n)}

/* toast */
function toast(msg, err=false){
  const t = document.createElement("div");
  t.className = "toast" + (err ? " err" : "");
  t.textContent = msg;
  $("toasts").appendChild(t);
  setTimeout(()=>{ t.classList.add("out"); setTimeout(()=>t.remove(), 320); }, 3400);
}

/* preset pills + type segmented */
$("presetPills").innerHTML = PRESETS.map(([name,note]) =>
  `<button class="pill${name===state.preset?" on":""}" data-p="${name}">${name}<small>${note}</small></button>`).join("");
$("presetPills").querySelectorAll(".pill").forEach(b => b.onclick = () => {
  state.preset = b.dataset.p;
  $("presetPills").querySelectorAll(".pill").forEach(x => x.classList.toggle("on", x===b));
});
$("typeSeg").innerHTML = TYPES.map(([v,label]) =>
  `<button class="${v===state.type?"on":""}" data-t="${v}">${label}</button>`).join("");
$("typeSeg").querySelectorAll("button").forEach(b => b.onclick = () => {
  state.type = b.dataset.t;
  $("typeSeg").querySelectorAll("button").forEach(x => x.classList.toggle("on", x===b));
});

/* tabs */
function setTab(batch){
  $("tabSingle").classList.toggle("on", !batch);
  $("tabBatch").classList.toggle("on", batch);
  $("paneSingle").classList.toggle("on", !batch);
  $("paneBatch").classList.toggle("on", batch);
}
$("tabSingle").onclick = () => setTab(false);
$("tabBatch").onclick = () => setTab(true);

/* slider bubble */
function syncBubble(){
  const v = Number($("hours").value);
  $("hoursBubble").textContent = HOURS[v] + "h";
  $("hoursBubble").style.left = (v/2*100) + "%";
}
$("hours").oninput = syncBubble; syncBubble();

function params(){
  return { preset: state.preset, action_type: state.type, hours: HOURS[$("hours").value] };
}
async function post(path, body){
  const r = await fetch(path, { method:"POST", headers:{"Content-Type":"application/json"},
                                body: JSON.stringify(body) });
  const data = await r.json();
  if (!r.ok) throw new Error(data.error || ("HTTP " + r.status));
  return data;
}
function downloadCsv(name, rows){
  const csv = rows.map(r => r.map(v => `"${String(v ?? "").replace(/"/g,'""')}"`).join(",")).join("\n");
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([csv], {type:"text/csv"}));
  a.download = name; a.click(); URL.revokeObjectURL(a.href);
  toast("CSV 已下载");
}
function skeleton(){
  return `<div class="skel-stats">${'<div class="skel"></div>'.repeat(4)}</div>
    <div class="skel skel-chart"></div>
    <div class="skel skel-line" style="width:72%"></div>
    <div class="skel skel-line" style="width:55%"></div>`;
}
function countUp(el, target, digits){
  if (target == null){ el.textContent = "—"; return; }
  const t0 = performance.now(), dur = 750;
  const step = now => {
    const p = Math.min((now - t0) / dur, 1), e = 1 - Math.pow(1 - p, 3);
    el.textContent = (target * e).toFixed(digits);
    if (p < 1) requestAnimationFrame(step);
  };
  requestAnimationFrame(step);
}

/* Diverging bar chart. Layout reserves a fixed label column on the left and
   value space on both sides of the bars, so nothing is clipped:
   labels 0..118, bars span center±320, values sit outside bar ends. */
function barChart(topUp, topDown){
  const rows = [...topDown.slice().reverse(), ...topUp];
  const max = Math.max(...rows.map(g => Math.abs(g.delta)), 0.01);
  const W = 960, rowH = 22, labelW = 118, center = 500, half = 318;
  const scale = half / max;
  let y = 4, parts = [];
  rows.forEach((g, i) => {
    const w = Math.max(Math.abs(g.delta) * scale, 1.5), up = g.delta >= 0;
    const x = up ? center : center - w;
    const delay = (i * 28) + "ms";
    parts.push(`<text x="${labelW - 10}" y="${y + 15}" text-anchor="end" font-size="12.5" font-weight="600">${esc(g.symbol)}</text>`);
    parts.push(`<rect class="bar ${up ? "up" : "down"}" style="animation-delay:${delay}"
      x="${x}" y="${y + 4}" width="${w}" height="14" rx="4"
      fill="${up ? "#dc2626" : "#2563eb"}" opacity="${up ? 0.92 : 0.88}"/>`);
    parts.push(`<text class="val" x="${up ? center + w + 8 : center - w - 8}" y="${y + 15}"
      text-anchor="${up ? "start" : "end"}" font-size="12">${fmt(g.delta)}</text>`);
    y += rowH;
  });
  parts.push(`<line x1="${center}" y1="0" x2="${center}" y2="${y}" stroke="#c3cbdd" stroke-width="1.5"/>`);
  return `<svg class="chart" viewBox="0 0 ${W} ${y + 4}" role="img"
    aria-label="上下调基因条形图">${parts.join("")}</svg>`;
}

function geneRows(genes){
  return genes.map(g =>
    `<tr><td><b>${esc(g.symbol)}</b></td><td>${esc(g.ensembl_id)}</td>
     <td class="num ${g.delta >= 0 ? "up" : "down"}">${fmt(g.delta, 4)}</td></tr>`).join("");
}
function renderGenes(){
  const q = ($("geneSearch")?.value || "").toLowerCase();
  $("clearSearch").style.display = q ? "block" : "none";
  let genes = lastGenes.filter(g => !q || g.symbol.toLowerCase().includes(q));
  genes.sort((a, b) => {
    const va = a[sortKey], vb = b[sortKey];
    const c = typeof va === "number" ? va - vb : String(va).localeCompare(String(vb));
    return sortAsc ? c : -c;
  });
  $("geneBody").innerHTML = genes.length ? geneRows(genes)
    : `<tr><td colspan="3" class="empty">没有匹配的基因</td></tr>`;
  document.querySelectorAll("th[data-k]").forEach(th => {
    const arrow = th.querySelector(".arrow");
    arrow.textContent = th.dataset.k === sortKey ? (sortAsc ? "▲" : "▼") : "";
  });
}

function showResult(html, isBatch){
  $("resultCard").hidden = false;
  $(isBatch ? "batchOut" : "singleOut").innerHTML = html;
  $(isBatch ? "singleOut" : "batchOut").innerHTML = "";
}
function scrollToResult(){
  $("resultCard").scrollIntoView({ behavior: "smooth", block: "start" });
}

$("predictBtn").onclick = async () => {
  const btn = $("predictBtn");
  btn.disabled = true; btn.classList.add("loading");
  showResult(skeleton(), false);
  try {
    const d = await post("/api/predict", { ...params(), target: $("target").value });
    lastGenes = d.genes; sortKey = "delta"; sortAsc = false;
    showResult(`
      <p class="result-title"><span class="tag">${esc(d.preset)}</span>
        <span class="tag">${esc(d.action_type)}</span><b>${esc(d.target)}</b>
        <span class="tag">${d.hours}h</span></p>
      <div class="stats">
        <div class="stat"><b data-count="${d.viability}" data-digits="3">0</b><span>viability（0.5 = 中性）</span></div>
        <div class="stat"><b data-count="${d.delta_l2}" data-digits="2">0</b><span>delta L2</span></div>
        <div class="stat"><b data-count="${d.delta_mean_abs}" data-digits="4">0</b><span>平均 |delta|</span></div>
        <div class="stat"><b data-count="${d.n_genes}" data-digits="0">0</b><span>面板基因数</span></div>
      </div>
      ${barChart(d.top_up, d.top_down)}
      <div class="legend"><span><i style="background:#dc2626"></i>上调</span>
        <span><i style="background:#2563eb"></i>下调</span></div>
      <div class="tabletools">
        <div class="searchbox">
          <input id="geneSearch" placeholder="搜索基因…" autocomplete="off">
          <button class="clearbtn" id="clearSearch" title="清空">✕</button>
        </div>
        <button class="btn ghost" id="geneCsv">下载 CSV</button>
      </div>
      <div class="scroll"><table><thead><tr>
        <th data-k="symbol">基因<span class="arrow"></span></th>
        <th data-k="ensembl_id">Ensembl<span class="arrow"></span></th>
        <th data-k="delta" class="num">delta<span class="arrow"></span></th></tr></thead>
        <tbody id="geneBody"></tbody></table></div>`, false);
    document.querySelectorAll("[data-count]").forEach(el =>
      countUp(el, el.dataset.count === "null" ? null : Number(el.dataset.count),
              Number(el.dataset.digits)));
    renderGenes();
    $("geneSearch").oninput = renderGenes;
    $("clearSearch").onclick = () => { $("geneSearch").value = ""; renderGenes(); $("geneSearch").focus(); };
    $("geneCsv").onclick = () => downloadCsv(
      `orbitcell_${d.preset}_${d.target}_${d.hours}h.csv`,
      [["symbol","ensembl_id","delta"], ...lastGenes.map(g => [g.symbol, g.ensembl_id, g.delta])]);
    document.querySelectorAll("th[data-k]").forEach(th => th.onclick = () => {
      if (sortKey === th.dataset.k) sortAsc = !sortAsc;
      else { sortKey = th.dataset.k; sortAsc = sortKey !== "delta"; }
      renderGenes();
    });
    toast(`预测完成：${d.target} · viability ${fmt(d.viability)}`);
    scrollToResult();
  } catch (e) {
    showResult(`<div class="error">${esc(e.message)}</div>`, false);
    toast("预测失败", true);
  } finally { btn.disabled = false; btn.classList.remove("loading"); }
};
$("target").addEventListener("keydown", e => { if (e.key === "Enter") $("predictBtn").click(); });

$("batchBtn").onclick = async () => {
  const btn = $("batchBtn");
  const targets = $("batchInput").value.split("\n").map(s => s.trim()).filter(Boolean);
  if (!targets.length){ toast("先输入目标，一行一个", true); return; }
  btn.disabled = true; btn.classList.add("loading");
  showResult(skeleton(), true);
  try {
    const d = await post("/api/batch", { ...params(), targets });
    lastBatch = d.results;
    $("batchCsv").disabled = false;
    showResult(`<p class="result-title"><b>批量结果</b>
      <span class="tag">${esc(state.preset)}</span><span class="tag">${esc(state.type)}</span>
      <span class="tag">${HOURS[$("hours").value]}h</span></p>
      <div class="plain-table"><table><thead><tr><th>目标</th><th class="num">viability</th>
      <th>最强上调</th><th class="num">delta</th><th>最强下调</th><th class="num">delta</th>
      <th class="num">delta L2</th></tr></thead><tbody>` +
      d.results.map((r, i) => r.error
        ? `<tr style="animation-delay:${i*60}ms"><td><b>${esc(r.target)}</b></td>
           <td colspan="6" class="down">${esc(r.error)}</td></tr>`
        : `<tr style="animation-delay:${i*60}ms"><td><b>${esc(r.target)}</b></td>
           <td class="num">${fmt(r.viability)}</td>
           <td>${esc(r.top_up?.symbol ?? "")}</td><td class="num up">${fmt(r.top_up?.delta)}</td>
           <td>${esc(r.top_down?.symbol ?? "")}</td><td class="num down">${fmt(r.top_down?.delta)}</td>
           <td class="num">${fmt(r.delta_l2, 2)}</td></tr>`).join("") +
      "</tbody></table></div>", true);
    toast(`批量完成：${d.results.length} 个目标`);
    scrollToResult();
  } catch (e) {
    showResult(`<div class="error">${esc(e.message)}</div>`, true);
    toast("批量运行失败", true);
  } finally { btn.disabled = false; btn.classList.remove("loading"); }
};
$("batchCsv").onclick = () => downloadCsv("orbitcell_batch.csv",
  [["target","viability","top_up","top_up_delta","top_down","top_down_delta","delta_l2","error"],
   ...lastBatch.map(r => [r.target, r.viability, r.top_up?.symbol, r.top_up?.delta,
                          r.top_down?.symbol, r.top_down?.delta, r.delta_l2, r.error || ""])]);
</script>
</body>
</html>
"""


class Handler(BaseHTTPRequestHandler):
    def log_message(self, fmt, *args):
        pass

    def send_json(self, obj, status=200):
        body = json.dumps(obj).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def read_json(self):
        length = int(self.headers.get("Content-Length", 0))
        return json.loads(self.rfile.read(length) or b"{}")

    def do_GET(self):
        if self.path == "/":
            body = PAGE.encode()
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        elif self.path == "/api/health":
            try:
                self.send_json({"ok": True, "api": client().health()})
            except Exception as e:
                self.send_json({"ok": False, "error": str(e)[:500]}, 502)
        else:
            self.send_json({"error": "not found"}, 404)

    def do_POST(self):
        try:
            data = self.read_json()
            if self.path == "/api/predict":
                result = run_predict(
                    data.get("preset", "jurkat"),
                    data.get("action_type", "crispri"),
                    data.get("target", ""),
                    data.get("hours", 24),
                )
                self.send_json(result)
            elif self.path == "/api/batch":
                targets = [t for t in data.get("targets", []) if str(t).strip()][:50]
                results = []
                for i, target in enumerate(targets):
                    if i:
                        time.sleep(2)
                    try:
                        r = run_predict(
                            data.get("preset", "jurkat"),
                            data.get("action_type", "crispri"),
                            str(target),
                            data.get("hours", 24),
                        )
                        results.append({
                            "target": r["target"],
                            "viability": r["viability"],
                            "delta_l2": r["delta_l2"],
                            "top_up": r["top_up"][0] if r["top_up"] else None,
                            "top_down": r["top_down"][0] if r["top_down"] else None,
                        })
                    except Exception as e:
                        results.append({"target": str(target), "error": str(e)[:300]})
                self.send_json({"results": results})
            else:
                self.send_json({"error": "not found"}, 404)
        except Exception as e:
            self.send_json({"error": str(e)[:500]}, 400)


if __name__ == "__main__":
    if not load_key():
        raise SystemExit("No API key: set ORBITCELL_API_KEY or save ~/workspace/orbitcell-api-key.txt")
    print(f"OrbitCell tool at http://localhost:{PORT}")
    ThreadingHTTPServer(("127.0.0.1", PORT), Handler).serve_forever()
