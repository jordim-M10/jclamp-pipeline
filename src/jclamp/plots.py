"""
Figures. Every figure is written twice:
  * SVG (matplotlib, Agg backend)  - vector, zoomable, for papers/notebook
  * HTML (Plotly)                  - pan / zoom / hover on full-resolution traces
Plotly JS is written ONCE per figures folder ("plotly.min.js") and referenced
relatively, so HTML files are small and work offline on the cluster.

Colour roles (validated reference palette, dataviz skill):
  episodes  -> one-hue blue ramp, light (small X) -> dark (large X)  [ordinal]
  I50 trace -> orange accent;   fits -> categorical slots 1/2;   cells -> slots 1..3
"""
from __future__ import annotations

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import plotly.graph_objects as go  # noqa: E402
from plotly.subplots import make_subplots  # noqa: E402

from . import stiff_probe as sp  # noqa: E402
from .protocols import volts_to_um  # noqa: E402

BLUE_RAMP = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be",
             "#1757ac", "#0f4a96", "#0e3d7e"]
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
ACCENT = CAT[1]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
CRIT = "#dc3c3d"
LW = 0.6

plt.rcParams.update({
    "svg.fonttype": "none", "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.5, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "axes.titlesize": 10,
})


def ramp(n):
    if n <= 1:
        return [BLUE_RAMP[5]]
    idx = np.linspace(0, len(BLUE_RAMP) - 1, n).round().astype(int)
    return [BLUE_RAMP[i] for i in idx]


def _write_html(fig, path):
    fig.update_layout(template="plotly_white", font=dict(size=12, color=INK), hovermode="closest")
    fig.write_html(path, include_plotlyjs="directory", full_html=True)


# ============================================================================
# Stiff probe
# ============================================================================
def stiff_figures(R, res, outdir, meta_line=""):
    """Writes <name>_stiff.svg and <name>_stiff.html. Returns (svg, html, mpl_fig)."""
    ep, m = res.episodes, res.metrics
    t_ms = R.t * 1e3
    cols = ramp(R.n_episodes)
    on = float(ep.t_onset_ms.median())
    i50 = m.get("I50_episode")
    imax = m.get("Imax_episode")

    # ---------------- SVG (matplotlib) ---------------------------------------
    fig = plt.figure(figsize=(12, 8.5))
    gs = fig.add_gridspec(3, 2, height_ratios=[2.2, 0.8, 2.2], hspace=0.45, wspace=0.25)
    axT = fig.add_subplot(gs[0, 0]); axP = fig.add_subplot(gs[1, 0], sharex=axT)
    axD = fig.add_subplot(gs[0:2, 1]); axIX = fig.add_subplot(gs[2, 0]); axTxt = fig.add_subplot(gs[2, 1])

    xlim = (on - 5, on + 60)
    for _, r in ep.iterrows():
        e = int(r.episode) - 1
        if not r.valid:
            continue
        lw, c, z = (1.0, ACCENT, 5) if r.episode == i50 else (LW, cols[e], 2)
        axT.plot(t_ms, R.current_pA[e] - r.baseline_mean_pA, lw=lw, color=c, zorder=z)
        axP.plot(t_ms, volts_to_um(R.piezo_V[e]), lw=LW, color=cols[e])
        if r.responding:
            axT.plot(r.t_peak_ms, r.peak_pA, "o", ms=3.5, mfc="white", mec=INK, mew=0.7, zorder=6)
    b0, b1 = ep.blank_start_ms.min(), ep.blank_end_ms.max()
    axT.axvspan(b0, b1, color=INK2, alpha=0.12, lw=0, label="artifact blank")
    axT.axvspan(0, ep.baseline_window_ms.min(), color=CAT[2], alpha=0.10, lw=0, label="baseline window")
    axT.axhline(0, color=INK2, lw=0.5)
    if imax:
        axT.axhline(m["Imax_pA"], color=INK2, lw=0.5, ls="--")
        axT.axhline(m["Imax_pA"] / 2, color=ACCENT, lw=0.5, ls="--", label="50 % of max peak")
    axT.set_xlim(*xlim)
    lo = np.nanmin(ep[ep.valid].peak_pA) if ep.valid.any() else -100
    axT.set_ylim(min(lo * 1.15, -60), max(-0.1 * lo, 40))
    axT.set_ylabel("Current (pA, baseline-subtracted)")
    axT.set_title(f"{R.name} - valid episodes (dark = deeper; orange = I50 trace, ep {i50})")
    axT.legend(loc="lower right", fontsize=7)
    axP.set_ylabel("Probe (um)"); axP.set_xlabel("Time in episode (ms)")
    for y in ep.X_um.round(1).unique():
        pass

    # I50 decay fit
    tf = res.tau_fit
    if tf is not None:
        e = tf["episode"] - 1
        r = ep.iloc[e]
        axD.plot(t_ms, R.current_pA[e] - r.baseline_mean_pA, lw=0.4, color=BLUE_RAMP[2], label="raw")
        axD.plot(t_ms, res.filtered_pA[e], lw=0.8, color=INK, label="2 kHz low-pass")
        fit, pol = tf["fit"], tf["pol"]
        tt = tf["t_ms"]
        if fit["choice"] == "single":
            s = fit["single"]; yfit = sp._exp1(tt, s["A"], s["tau"], s["C"])
            lab = f"single exp, tau = {s['tau']:.2f} ms (R2 {s['r2']:.3f})"
        elif fit["choice"] == "double":
            d = fit["double"]; yfit = sp._exp2(tt, d["A1"], d["tau1"], d["A2"], d["tau2"], d["C"])
            lab = f"double exp, tau_f {d['tau1']:.2f} / tau_s {d['tau2']:.2f} ms (wtd {fit['tau_ms']:.2f})"
        else:
            yfit, lab = None, "fit failed"
        if yfit is not None:
            axD.plot(tt + tf["t0_ms"], pol * yfit, color=ACCENT, lw=1.6, label=lab)
        axD.axvline(r.t_onset_ms, color=INK2, lw=0.6, ls=":", label="stimulus onset (2H)")
        axD.plot(r.t_peak_ms, r.peak_pA, "o", ms=5, mfc="white", mec=INK, label=f"peak, TTP {r.ttp_from_onset_ms:.2f} ms")
        axD.axvspan(r.blank_start_ms, r.blank_end_ms, color=INK2, alpha=0.12, lw=0)
        axD.axhline(0, color=INK2, lw=0.5)
        axD.set_xlim(on - 3, min(tf["t0_ms"] + tt[-1] + 5, on + 120))
        pk = float(r.peak_pA)
        axD.set_ylim(min(pk * 1.25, pk - 30), max(-0.2 * pk, 30))
        axD.set_title(f"I50 trace: ep {tf['episode']}, X = {r.X_um:.2f} um, peak {r.peak_pA:.0f} pA")
        axD.set_xlabel("Time in episode (ms)"); axD.set_ylabel("Current (pA)")
        axD.legend(fontsize=7, loc="lower right")

    # I-X
    v = ep[ep.valid]
    axIX.plot(v.X_um, v.peak_pA, "o", ms=4.5, mfc="white", mec=INK, mew=0.8, label="peak current", zorder=4)
    rr = v[v.responding]
    axIX.plot(rr.X_um, rr.peak_pA, "o", ms=4.5, color=INK, zorder=5, label="responding (thr + slope)")
    bad = ep[~ep.valid]
    if len(bad):
        axIX.plot(bad.X_um, np.zeros(len(bad)), "x", color=CRIT, ms=5, label="excluded (cell lost)")
    ix = res.ix_fits or {}
    xx = np.linspace(v.X_um.min(), v.X_um.max(), 300) if len(v) else np.array([])
    sign = -1 if m["polarity"] == "inward" else 1
    for k, (mod, f, fs_, c) in enumerate([("boltzmann", sp.boltzmann, sp.boltzmann_slope, CAT[0]),
                                          ("exponential", sp.expgrowth, sp.expgrowth_slope, CAT[1])]):
        d = ix.get(mod, {})
        if "aicc" not in d:
            continue
        p = [d["Imax"], d["X50"], d["s"]] if mod == "boltzmann" else [d["A"], d["k"], d["c"]]
        pref = " (preferred, AICc)" if ix.get("preferred") == mod else ""
        axIX.plot(xx, sign * f(xx, *p), color=c, lw=1.4, label=f"{mod}{pref}, AICc {d['aicc']:.1f}")
        xh, sl = d.get("X_at_I50_um"), d.get("slope_at_I50_pA_per_um")
        if xh is not None and np.isfinite(xh):
            yh = sign * f(xh, *p)
            dx = 0.4
            axIX.plot([xh - dx, xh + dx], [yh - sign * sl * dx, yh + sign * sl * dx], color=c, lw=0.8, ls="--")
            axIX.plot(xh, yh, "D", ms=4, color=c)
    if "Imax_pA" in m:
        axIX.axhline(m["Imax_pA"] / 2, color=ACCENT, lw=0.5, ls="--")
        axIX.axhline(m["Imax_pA"], color=INK2, lw=0.5, ls="--")
    if np.isfinite(m.get("X_thresh_um", np.nan)):
        axIX.axvline(m["X_thresh_um"], color=CAT[2], lw=0.8, ls=":", label=f"X_thresh {m['X_thresh_um']:.2f} um")
    axIX.axhline(0, color=INK2, lw=0.5)
    axIX.set_xlabel("Indentation depth X (um)  [x = V_cmd / 0.799]")
    axIX.set_ylabel("Peak current (pA)")
    axIX.set_title("I-X  (dashed tangents = slope at I50 on each fit; fits PROVISIONAL)")
    axIX.legend(fontsize=7, loc="lower left")

    # text panel
    axTxt.axis("off")
    lines = [meta_line, ""] + _metric_lines(m) + [""] + [f"! {f}" for f in res.flags]
    axTxt.text(0, 1, "\n".join(_wrap(lines, 95)), va="top", ha="left", fontsize=7, family="monospace", color=INK)

    svg = os.path.join(outdir, f"{R.name}_stiff.svg")
    fig.savefig(svg, bbox_inches="tight")

    # ---------------- HTML (plotly) ------------------------------------------
    pf = make_subplots(rows=3, cols=1, shared_xaxes=False, row_heights=[0.5, 0.15, 0.35], vertical_spacing=0.08,
                       subplot_titles=("Current, all episodes (full resolution, baseline-subtracted)",
                                       "Probe position from 2H monitor (um)", "I-X"))
    for _, r in ep.iterrows():
        e = int(r.episode) - 1
        name = f"ep {int(r.episode)} | X={r.X_um:.2f} um" + ("" if r.valid else " (EXCLUDED)")
        c = ACCENT if r.episode == i50 else cols[e]
        pf.add_trace(go.Scattergl(x=t_ms.astype(np.float32), y=(R.current_pA[e] - r.baseline_mean_pA).astype(np.float32), name=name, legendgroup=name,
                                  line=dict(width=1.2 if r.episode == i50 else 0.7, color=c),
                                  visible=True if r.valid else "legendonly"), 1, 1)
        pf.add_trace(go.Scattergl(x=t_ms.astype(np.float32), y=volts_to_um(R.piezo_V[e]).astype(np.float32), name=name, legendgroup=name, showlegend=False,
                                  line=dict(width=0.7, color=cols[e])), 2, 1)
    rr = ep[ep.responding]
    pf.add_trace(go.Scatter(x=rr.t_peak_ms, y=rr.peak_pA, mode="markers", name="detected peaks",
                            marker=dict(size=8, color="white", line=dict(color=INK, width=1)),
                            customdata=np.c_[rr.episode, rr.X_um, rr.criterion],
                            hovertemplate="ep %{customdata[0]} X=%{customdata[1]:.2f} um<br>%{y:.0f} pA @ %{x:.2f} ms"
                                          "<br>%{customdata[2]}<extra></extra>"), 1, 1)
    pf.add_vrect(x0=b0, x1=b1, fillcolor=INK2, opacity=0.12, line_width=0, row=1, col=1)
    if "Imax_pA" in m:
        pf.add_hline(y=m["Imax_pA"] / 2, line=dict(color=ACCENT, dash="dash", width=1), row=1, col=1)
    pf.add_trace(go.Scatter(x=v.X_um, y=v.peak_pA, mode="markers", name="peak vs X",
                            marker=dict(size=9, color=INK), customdata=np.c_[v.episode, v.criterion],
                            hovertemplate="ep %{customdata[0]}: X=%{x:.2f} um, %{y:.0f} pA<br>%{customdata[1]}<extra></extra>"),
                 3, 1)
    for mod, f, c in [("boltzmann", sp.boltzmann, CAT[0]), ("exponential", sp.expgrowth, CAT[1])]:
        d = ix.get(mod, {})
        if "aicc" in d:
            p = [d["Imax"], d["X50"], d["s"]] if mod == "boltzmann" else [d["A"], d["k"], d["c"]]
            pf.add_trace(go.Scatter(x=xx, y=sign * f(xx, *p), name=f"{mod} fit", line=dict(color=c, width=2)), 3, 1)
    pf.update_xaxes(title_text="Time in episode (ms)", row=1, col=1, range=list(xlim))
    pf.update_xaxes(title_text="Time in episode (ms)", row=2, col=1, matches="x")
    pf.update_xaxes(title_text="Indentation depth X (um)", row=3, col=1)
    pf.update_yaxes(title_text="Current (pA)", row=1, col=1)
    pf.update_yaxes(title_text="um", row=2, col=1)
    pf.update_yaxes(title_text="Peak current (pA)", row=3, col=1)
    pf.update_layout(height=1100, title=f"{R.name} - stiff probe   {meta_line}")
    html = os.path.join(outdir, f"{R.name}_stiff.html")
    _write_html(pf, html)
    return svg, html, fig


def _fmt(v, nd=2):
    if v is None:
        return "-"
    if isinstance(v, (float, np.floating)):
        return "nan" if not np.isfinite(v) else f"{v:.{nd}f}"
    return str(v)


def _metric_lines(m):
    return [
        f"Holding (measured)   {_fmt(m.get('holding_mV_measured'),1)} mV   ramp {_fmt(m.get('ramp_um_per_ms_median'),1)} um/ms",
        f"Valid / responding   {m.get('n_valid')}/{m.get('n_episodes')}  /  {m.get('n_responding')}",
        f"X_thresh             {_fmt(m.get('X_thresh_um'))} um (ep {m.get('X_thresh_episode')}, {m.get('X_thresh_criterion')})"
        f"   [3SD-only: {_fmt(m.get('X_thresh_thresholdonly_um'))} um]",
        f"Max current          {_fmt(m.get('Imax_pA'),0)} pA  (ep {m.get('Imax_episode')}, X {_fmt(m.get('Imax_X_um'))} um)",
        f"I50 trace            ep {m.get('I50_episode')}, X {_fmt(m.get('I50_X_um'))} um, peak {_fmt(m.get('I50_peak_pA'),0)} pA "
        f"(target {_fmt(m.get('I50_target_pA'),0)})",
        f"  time-to-peak       {_fmt(m.get('I50_ttp_from_onset_ms'))} ms from onset "
        f"({_fmt(m.get('I50_ttp_from_ramp_end_ms'))} ms from ramp end)",
        f"  tau decay          {_fmt(m.get('tau_decay_ms'))} ms  [{m.get('tau_fit_model')}]",
        f"I-X preferred        {m.get('IX_preferred_model')}  slope@I50 {_fmt(m.get('IX_slope_at_I50_pA_per_um'),0)} pA/um "
        f"at X {_fmt(m.get('IX_X_at_I50_um'))} um",
        f"Boltzmann            Imax {_fmt(m.get('IX_boltzmann_Imax'),0)} pA, X50 {_fmt(m.get('IX_boltzmann_X50'))} um, "
        f"s {_fmt(m.get('IX_boltzmann_s'))} um, plateau reached: {m.get('IX_boltzmann_plateau_reached')}",
    ]


def _wrap(lines, width):
    import textwrap
    out = []
    for ln in lines:
        out += textwrap.wrap(ln, width, subsequent_indent="    ") or [""]
    return out


# ============================================================================
# IV
# ============================================================================
def iv_figures(R, res, outdir, time_label=""):
    tab, m = res.table, res.metrics
    t_ms = R.t * 1e3
    cols = ramp(R.n_episodes)
    fig, (axT, axIV) = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw=dict(width_ratios=[1.2, 1]))
    for e in range(R.n_episodes):
        axT.plot(t_ms, R.current_pA[e], lw=LW, color=cols[e])
    a, b = [float(x) for x in m["ss_window_ms"].split("-")]
    axT.axvspan(a, b, color=ACCENT, alpha=0.15, lw=0, label="steady-state window")
    lim = np.percentile(np.abs(tab.I_pA), 100) * 1.6 + 50
    axT.set_ylim(-lim, lim); axT.axhline(0, color=INK2, lw=0.5)
    axT.set_xlabel("Time in episode (ms)"); axT.set_ylabel("Current (pA)")
    axT.set_title(f"{R.name} - current (dark = more depolarised step)"); axT.legend(fontsize=7, loc="lower right")

    d = tab.sort_values("V_mV")
    axIV.plot(d.V_mV, d.I_pA, "-o", color=CAT[0], lw=1.2, ms=4, mfc="white", mec=CAT[0])
    axIV.axhline(0, color=INK2, lw=0.6); axIV.axvline(0, color=INK2, lw=0.6)
    for vref in (-120, -70, 110):
        axIV.axvline(vref, color=GRID, lw=0.8, ls="--")
    if np.isfinite(m["Erev_mV"]):
        axIV.plot(m["Erev_mV"], 0, "D", color=ACCENT, ms=7, zorder=5)
        axIV.annotate(f"Erev = {m['Erev_mV']:.1f} mV\n(command, LJP-uncorrected)", (m["Erev_mV"], 0),
                      xytext=(12, -28), textcoords="offset points", fontsize=8, color=INK,
                      arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
    axIV.text(0.98, 0.98, time_label, transform=axIV.transAxes, ha="right", va="top", fontsize=8, color=INK,
              bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=GRID))
    axIV.set_xlabel("Membrane voltage, measured 10xVm/10 (mV, LJP-uncorrected)")
    axIV.set_ylabel(f"Steady-state current (pA), {m['ss_window_ms']} ms")
    axIV.set_title(f"{R.name} - IV")
    if res.flags:
        axIV.text(0.02, 0.02, "\n".join("! " + f for f in res.flags), transform=axIV.transAxes, fontsize=6.5,
                  color=CRIT, va="bottom")
    fig.tight_layout()
    svg = os.path.join(outdir, f"{R.name}_IV.svg")
    fig.savefig(svg, bbox_inches="tight")

    pf = make_subplots(rows=1, cols=2, column_widths=[0.55, 0.45], subplot_titles=("Current traces", "IV"))
    for e in range(R.n_episodes):
        pf.add_trace(go.Scattergl(x=t_ms, y=R.current_pA[e], line=dict(width=0.7, color=cols[e]),
                                  name=f"ep {e+1} ({tab.V_mV[e]:.0f} mV)"), 1, 1)
    pf.add_vrect(x0=a, x1=b, fillcolor=ACCENT, opacity=0.15, line_width=0, row=1, col=1)
    pf.add_trace(go.Scatter(x=d.V_mV, y=d.I_pA, mode="lines+markers", name="IV", line=dict(color=CAT[0]),
                            customdata=d.episode, hovertemplate="ep %{customdata}: %{x:.1f} mV, %{y:.1f} pA<extra></extra>"),
                 1, 2)
    if np.isfinite(m["Erev_mV"]):
        pf.add_trace(go.Scatter(x=[m["Erev_mV"]], y=[0], mode="markers+text", name="Erev",
                                text=[f"Erev {m['Erev_mV']:.1f} mV"], textposition="bottom right",
                                marker=dict(symbol="diamond", size=11, color=ACCENT)), 1, 2)
    pf.add_annotation(text=time_label, xref="x2 domain", yref="y2 domain", x=1, y=1, showarrow=False,
                      xanchor="right", yanchor="top", bgcolor="white", bordercolor=GRID)
    pf.update_yaxes(range=[-lim, lim], title_text="Current (pA)", row=1, col=1)
    pf.update_xaxes(title_text="Time in episode (ms)", row=1, col=1)
    pf.update_xaxes(title_text="Vm (mV, LJP-uncorrected)", row=1, col=2)
    pf.update_yaxes(title_text="Steady-state current (pA)", row=1, col=2)
    pf.update_layout(height=550, title=f"{R.name} - voltage steps")
    html = os.path.join(outdir, f"{R.name}_IV.html")
    _write_html(pf, html)
    return svg, html, fig


# ============================================================================
# Day summary I-X
# ============================================================================
def day_ix_figures(curves, mean_df, outdir, day, policy_note):
    """
    curves : list of dicts {cell, name, X (array), I (array, signed pA), used (bool)}
    mean_df: DataFrame X_um, mean_pA, sem_pA, n, mean_norm, sem_norm
    """
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.8))
    used_cells = [c for c in curves if c["used"]]
    for k, c in enumerate(used_cells):
        col = CAT[k % 3]
        a1.plot(c["X"], c["I"], "-o", lw=0.9, ms=3, color=col, label=f"cell {c['cell']} ({c['name']})")
        a2.plot(c["X"], c["I"] / np.abs(c["I"]).max(), "-o", lw=0.9, ms=3, color=col, label=f"cell {c['cell']}")
    for c in curves:
        if not c["used"]:
            a1.plot(c["X"], c["I"], lw=0.5, color=INK2, alpha=0.35)
    # the mean is only drawn where >= 2 cells contribute (n=1 "means" are just that cell)
    mean_df = mean_df[mean_df.n >= 2] if len(mean_df) else mean_df
    if len(mean_df):
        a1.errorbar(mean_df.X_um, mean_df.mean_pA, yerr=mean_df.sem_pA, color=INK, lw=1.8, capsize=2, marker="s",
                    ms=5, label="mean +/- SEM across cells (n>=2 only)")
        a2.errorbar(mean_df.X_um, mean_df.mean_norm, yerr=mean_df.sem_norm, color=INK, lw=1.8, capsize=2, marker="s",
                    ms=5, label="mean +/- SEM (n>=2 only)")
        for _, r in mean_df.iterrows():
            a1.annotate(f"n={int(r.n)}", (r.X_um, r.mean_pA), xytext=(0, 6), textcoords="offset points",
                        fontsize=6, ha="center", color=INK2)
    for a in (a1, a2):
        a.axhline(0, color=INK2, lw=0.5); a.set_xlabel("Indentation depth X (um)")
        a.legend(fontsize=7, loc="lower left")
    a1.set_ylabel("Peak current (pA)"); a2.set_ylabel("Peak / cell's max |peak|")
    a1.set_title(f"{day} - I-X per cell and mean (grey = recordings not used)")
    a2.set_title("Normalised I-X")
    fig.text(0.01, -0.02, policy_note, fontsize=7, color=INK2)
    fig.tight_layout()
    svg = os.path.join(outdir, f"{day}_summary_IX.svg")
    fig.savefig(svg, bbox_inches="tight")

    pf = go.Figure()
    for k, c in enumerate(used_cells):
        pf.add_trace(go.Scatter(x=c["X"], y=c["I"], mode="lines+markers", name=f"cell {c['cell']} ({c['name']})",
                                line=dict(color=CAT[k % 3], width=1.5)))
    for c in curves:
        if not c["used"]:
            pf.add_trace(go.Scatter(x=c["X"], y=c["I"], mode="lines", name=f"{c['name']} (not used)",
                                    line=dict(color=INK2, width=1), opacity=0.4, visible="legendonly"))
    if len(mean_df):
        pf.add_trace(go.Scatter(x=mean_df.X_um, y=mean_df.mean_pA, name="mean +/- SEM", mode="lines+markers",
                                error_y=dict(array=mean_df.sem_pA), line=dict(color=INK, width=3),
                                customdata=mean_df.n, hovertemplate="X=%{x:.1f} um: %{y:.0f} pA (n=%{customdata})<extra></extra>"))
    pf.update_layout(title=f"{day} summary I-X<br><sup>{policy_note}</sup>", xaxis_title="Indentation depth X (um)",
                     yaxis_title="Peak current (pA)", height=600)
    html = os.path.join(outdir, f"{day}_summary_IX.html")
    _write_html(pf, html)
    return svg, html, fig
