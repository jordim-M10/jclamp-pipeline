"""
Mechano-IV analysis: B27-B30 (FIXED probe depth + voltage steps -120 -> +110 mV).

First seen JM261218 (B29 = 6 um, B30 = 7 um). No partition rows exist for B27-B30 in
docs/protocol_partitions.csv, so the timing below was read from the DATA:
    hold -70 mV (~0-45 ms) -> voltage step (episode-specific, -120..+110 mV, 10 mV/episode)
    -> probe ramp at ~79.2 ms (8 um/ms, same depth every episode) -> 500 ms probe hold
    -> probe off ~580 ms -> back to -70 mV -> -10 mV test pulse (-80 mV, 50 ms) -> -70 mV.

Per episode
-----------
* baseline   = mean RAW current in [onset - 10 ms, onset - 0.5 ms]: i.e. AT the step voltage,
               after the step's capacitive transient, before the probe. Subtracting it removes
               the voltage-dependent leak, so what is left is the mechanically-activated (MA) current.
* blank      = [onset - 0.1 ms, ramp end + 1.2 ms]  (AGENTS.md ISSUE #7), never searched.
* PEAK       = sample of largest |I - baseline| on the 2 kHz low-pass trace within
               [blank end, ramp end + 60 ms]. Signed. Near the reversal potential the "largest
               excursion" is dominated by noise / artifact residue, so the peak IV is ragged there.
* ISOCHRONAL = mean (I - baseline) in a 1 ms window centred on a FIXED time after ramp end
               (= the peak time of the most-negative clean episodes). Measuring every voltage at the
               same moment gives a clean sign change through zero -> used for Erev.
* late       = mean (I - baseline) over the last 20 ms of the probe hold; a large late/peak ratio
               means non-inactivating current (or seal breakdown at strong depolarisation).

Caveats (also written to flags)
* Episodes run in ONE direction (-120 -> +110 mV), one 7 um poke every ~10 s: any rundown /
  desensitisation / membrane damage is CONFOUNDED with voltage (outward side measured last).
* Command-side Vm, LJP-uncorrected, no Rs correction (V error = I*Rs can be several mV at nA currents).
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import stiff_probe as sp

BASE_PRE_MS = (10.0, 0.5)    # baseline window before probe onset
PEAK_SEARCH_MS = 60.0        # after ramp end
ISO_WIN_MS = 1.0
LATE_MS = 20.0
RAIL_PA = sp.RAIL_PA


@dataclass
class MechIVResult:
    name: str
    table: pd.DataFrame
    metrics: dict
    flags: list = field(default_factory=list)
    filtered_pA: np.ndarray | None = None   # baseline-subtracted, blank-bridged, 2 kHz LP


def _erev(v, i):
    """Zero crossings of I(V) by linear interpolation. Returns list."""
    o = np.argsort(v)
    v, i = np.asarray(v)[o], np.asarray(i)[o]
    ok = np.isfinite(i)
    v, i = v[ok], i[ok]
    k = np.where(np.diff(np.sign(i)) != 0)[0]
    return [float(v[j] - i[j] * (v[j + 1] - v[j]) / (i[j + 1] - i[j])) for j in k]


def analyze(R) -> MechIVResult:
    fs, t = R.fs, R.t
    tms = t * 1e3
    I, V = R.current_pA, R.vm_mV
    stim = sp.stimulus_timing(R)
    flags = []
    n = R.n_episodes
    filt = np.zeros_like(I)
    rows = []
    for e in range(n):
        on, rend, off = stim.t_onset_ms[e], stim.t_ramp_end_ms[e], stim.t_off_ms[e]
        b = (tms >= on - BASE_PRE_MS[0]) & (tms < on - BASE_PRE_MS[1])
        base = float(I[e, b].mean())
        bsd = float(I[e, b].std())
        y = I[e] - base
        # bridge the blank with a straight line so the filter doesn't smear the artifact
        i0 = int(np.searchsorted(tms, on - sp.BLANK_PRE_MS))
        i1 = int(np.searchsorted(tms, rend + sp.BLANK_POST_MS))
        y = y.copy()
        y[i0:i1] = np.linspace(y[i0 - 1], y[i1], i1 - i0)
        f = sp.lowpass(y, fs)
        filt[e] = f
        w = (tms >= rend + sp.BLANK_POST_MS) & (tms <= rend + PEAK_SEARCH_MS)
        k = int(np.argmax(np.abs(f[w])))
        late = (tms >= off - LATE_MS - 1) & (tms < off - 1)
        rail = bool((np.abs(I[e, w | late]) >= R.rail_pA).any())
        rows.append(dict(episode=e + 1, V_mV=float(np.median(V[e, w])), X_um=float(stim.X_um[e]),
                         baseline_pA=base, baseline_sd_pA=bsd, peak_pA=float(f[w][k]),
                         t_peak_from_ramp_end_ms=float(tms[w][k] - rend), late_pA=float(f[late].mean()),
                         rail=rail, t_onset_ms=on, t_ramp_end_ms=rend, t_off_ms=off))
    tab = pd.DataFrame(rows)
    tab["late_over_peak"] = tab.late_pA / tab.peak_pA

    # ---- isochronal time: median peak time of the 4 most-negative non-rail episodes ----
    neg = tab[(tab.V_mV < -50) & ~tab.rail & (tab.peak_pA < 0)].sort_values("V_mV").head(4)
    t_iso = float(neg.t_peak_from_ramp_end_ms.median()) if len(neg) else 3.0
    t_iso = max(t_iso, sp.BLANK_POST_MS + ISO_WIN_MS / 2)
    iso = []
    for e in range(n):
        c = tab.t_ramp_end_ms[e] + t_iso
        w = (tms >= c - ISO_WIN_MS / 2) & (tms <= c + ISO_WIN_MS / 2)
        iso.append(float(filt[e, w].mean()))
    tab["iso_pA"] = iso
    tab.loc[tab.rail, ["peak_pA", "iso_pA"]] = np.nan

    e_iso = _erev(tab.V_mV, tab.iso_pA)
    e_pk = _erev(tab.V_mV, tab.peak_pA)
    # choose the crossing nearest 0 mV (PIEZO1 is non-selective cationic, Erev ~ 0 mV expected)
    pick = lambda L: min(L, key=abs) if L else np.nan
    m = dict(X_um_fixed=float(np.median(stim.X_um)), X_um_sd=float(np.std(stim.X_um)),
             t_iso_from_ramp_end_ms=t_iso, Erev_iso_mV=pick(e_iso), Erev_peak_mV=pick(e_pk),
             n_Erev_crossings_iso=len(e_iso), n_rail=int(tab.rail.sum()),
             holding_mV_measured=float(np.median(V[:, tms < 9])),
             I_hold_first_pA=float(I[0, tms < 9].mean()), I_hold_last_pA=float(I[-1, tms < 9].mean()))
    v = tab.dropna(subset=["iso_pA"])
    for vt in (-80, -70, 40):
        r = v.iloc[(v.V_mV - vt).abs().argsort()[:1]]
        m[f"iso_at_{vt}_pA".replace("-", "m")] = float(r.iso_pA.iloc[0]) if len(r) and abs(r.V_mV.iloc[0] - vt) < 5 else np.nan
        m[f"peak_at_{vt}_pA".replace("-", "m")] = float(r.peak_pA.iloc[0]) if len(r) and abs(r.V_mV.iloc[0] - vt) < 5 else np.nan
    # rectification: |I(+80)| / |I(-80)| on the isochronal IV
    def at(vt):
        r = v.iloc[(v.V_mV - vt).abs().argsort()[:1]]
        return float(r.iso_pA.iloc[0]) if len(r) and abs(r.V_mV.iloc[0] - vt) < 5 else np.nan
    m["rect_ratio_iso_p80_over_m80"] = abs(at(80) / at(-80)) if np.isfinite(at(80)) and at(-80) else np.nan

    # ---- flags ------------------------------------------------------------------
    flags.append("Voltage episodes run monotonically -120 -> +110 mV (one poke per ~10 s at the same depth): "
                 "rundown/desensitisation is confounded with voltage")
    if m["n_rail"]:
        flags.append(f"{m['n_rail']} episode(s) hit the ADC rail (±{R.rail_pA/1000:.0f} nA) in the peak/late window -> excluded from IV: "
                     + ", ".join(f"ep {int(r.episode)} ({r.V_mV:.0f} mV)" for _, r in tab[tab.rail].iterrows()))
    if len(e_iso) > 1:
        flags.append(f"isochronal IV crosses zero {len(e_iso)} times ({', '.join(f'{x:.0f}' for x in e_iso)} mV); "
                     "Erev = crossing nearest 0 mV")
    if not e_iso:
        flags.append("isochronal IV never crosses zero -> no Erev")
    hd = m["I_hold_last_pA"] - m["I_hold_first_pA"]
    if abs(hd) > 100:
        flags.append(f"holding current at -70 mV drifted {m['I_hold_first_pA']:.0f} -> {m['I_hold_last_pA']:.0f} pA "
                     "from first to last episode (seal/cell deteriorating during the run)")
    big_base = tab[(tab.V_mV > 50)].baseline_pA
    if len(big_base) and big_base.max() > 1500:
        flags.append(f"large pre-probe current at depolarised steps (up to {big_base.max():.0f} pA): leaky cell; "
                     "baseline subtraction is large relative to the MA current")
    sus = tab[(tab.V_mV > 10) & (tab.late_over_peak > 0.5) & tab.peak_pA.notna()]
    if len(sus):
        flags.append("non-inactivating / growing outward current at "
                     + ", ".join(f"{r.V_mV:.0f}" for _, r in sus.iterrows())
                     + " mV (late/peak > 0.5): peak may be set by the 60 ms search limit, inspect")
    if m["X_um_sd"] > 0.1:
        flags.append(f"probe depth not constant across episodes (SD {m['X_um_sd']:.2f} um)")
    if abs(m["holding_mV_measured"] + 70) > 3:
        flags.append(f"holding {m['holding_mV_measured']:.1f} mV (expected -70)")
    return MechIVResult(R.name, tab, m, flags, filt)


def figures(R, res, outdir, meta_line=""):
    from .plots import plt, go, make_subplots, _write_html, ramp, CAT, ACCENT, INK, INK2, GRID, CRIT, LW
    tab, m = res.table, res.metrics
    tms = R.t * 1e3
    cols = ramp(R.n_episodes)
    t0 = tab.t_ramp_end_ms.values
    fig, (axT, axIV) = plt.subplots(1, 2, figsize=(12.5, 5), gridspec_kw=dict(width_ratios=[1.2, 1]))
    for e in range(R.n_episodes):
        rel = tms - t0[e]
        vis = (rel > -5) & (rel < 80)
        axT.plot(rel[vis], (R.current_pA[e] - tab.baseline_pA[e])[vis], lw=0.3, color=cols[e], alpha=0.35)
        axT.plot(rel[vis], res.filtered_pA[e][vis], lw=0.9, color=cols[e])
    axT.axvspan(-(tab.t_ramp_end_ms - tab.t_onset_ms).median() - sp.BLANK_PRE_MS, sp.BLANK_POST_MS, color=GRID, lw=0)
    axT.axvline(m["t_iso_from_ramp_end_ms"], color=ACCENT, lw=0.8, ls="--")
    lim = np.nanmax(np.abs(tab.peak_pA)) * 1.15 + 50
    axT.set_ylim(-lim, lim)
    axT.axhline(0, color=INK2, lw=0.5)
    axT.set_xlabel("Time from ramp end (ms)")
    axT.set_ylabel("MA current, baseline-subtracted (pA)")
    axT.set_title(f"{R.name}: {m['X_um_fixed']:.1f} µm poke at each step\nlight = -120 mV → dark = +110 mV; "
                  "dashed = isochronal time; grey = artifact blank", fontsize=9)

    d = tab.sort_values("V_mV")
    axIV.plot(d.V_mV, d.peak_pA, "-o", color=CAT[0], lw=1, ms=3.5, mfc="white", label="peak (largest excursion)")
    axIV.plot(d.V_mV, d.iso_pA, "-s", color=ACCENT, lw=1.2, ms=3.5,
              label=f"isochronal ({m['t_iso_from_ramp_end_ms']:.1f} ms after ramp end)")
    axIV.axhline(0, color=INK2, lw=0.6); axIV.axvline(0, color=INK2, lw=0.6)
    if np.isfinite(m["Erev_iso_mV"]):
        axIV.plot(m["Erev_iso_mV"], 0, "D", color=ACCENT, ms=7, zorder=5)
        axIV.annotate(f"Erev (isochronal) = {m['Erev_iso_mV']:.1f} mV\n(command, LJP-uncorrected)",
                      (m["Erev_iso_mV"], 0), xytext=(-150, 40), textcoords="offset points", fontsize=8,
                      arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
    axIV.set_xlabel("Membrane voltage (mV, measured, LJP-uncorrected)")
    axIV.set_ylabel("MA current (pA)")
    axIV.set_title(f"{R.name}: mechano-IV")
    axIV.legend(fontsize=7, loc="upper left")
    if res.flags:
        axIV.text(0.99, 0.01, "\n".join("! " + f[:110] for f in res.flags), transform=axIV.transAxes,
                  fontsize=5.5, color=CRIT, va="bottom", ha="right")
    if meta_line:
        fig.suptitle(meta_line, fontsize=8, color=INK2)
    fig.tight_layout()
    svg = os.path.join(outdir, f"{R.name}_mechIV.svg")
    fig.savefig(svg, bbox_inches="tight")

    pf = make_subplots(rows=1, cols=2, column_widths=[0.55, 0.45],
                       subplot_titles=("MA current (baseline-subtracted), aligned to ramp end", "Mechano-IV"))
    for e in range(R.n_episodes):
        rel = tms - t0[e]
        vis = (rel > -5) & (rel < 80)
        pf.add_trace(go.Scattergl(x=rel[vis], y=res.filtered_pA[e][vis], line=dict(width=0.9, color=cols[e]),
                                  name=f"ep {e+1} ({tab.V_mV[e]:.0f} mV)"), 1, 1)
    pf.add_trace(go.Scatter(x=d.V_mV, y=d.peak_pA, mode="lines+markers", name="peak", line=dict(color=CAT[0])), 1, 2)
    pf.add_trace(go.Scatter(x=d.V_mV, y=d.iso_pA, mode="lines+markers", name="isochronal", line=dict(color=ACCENT)), 1, 2)
    pf.update_xaxes(title_text="Time from ramp end (ms)", row=1, col=1)
    pf.update_yaxes(title_text="pA", range=[-lim, lim], row=1, col=1)
    pf.update_xaxes(title_text="Vm (mV, LJP-uncorrected)", row=1, col=2)
    pf.update_yaxes(title_text="MA current (pA)", row=1, col=2)
    pf.update_layout(height=560, title=f"{R.name}: mechano-IV, Erev(iso) {m['Erev_iso_mV']:.1f} mV")
    html = os.path.join(outdir, f"{R.name}_mechIV.html")
    _write_html(pf, html)
    return svg, html, fig
