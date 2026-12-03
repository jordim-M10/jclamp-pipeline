#!/usr/bin/env python
"""
PRELIMINARY Experiment-1 style IV overlay (docs/experiment1_dialysis.md).

Usage:  python scripts/prelim_iv_overlay.py patch_data/JM261117

For every cell in the folder:
  * load every A01 recording (io.load handles KNOWN ISSUES #1-#5)
  * steady-state current = mean over 45-55 ms INTO the voltage step
    (step onset detected from the measured Vm channel, not assumed)
  * Erev = linear interpolation between the two points bracketing I = 0
  * elapsed time = this A01's start time - start time of the cell's FIRST
    recording in the folder (proxy for break-in)
  * one figure per cell: IV curves overlaid, coloured by elapsed time,
    Erev marked with a dot. Saved as SVG + interactive HTML.

Why "preliminary": the 45-55 ms window width is marked CONFIRM in the doc,
the folder name does not follow JM26XXXX_<exp>_<condition> (so the internal
solution is unknown), and no Ileak / inclusion criteria are applied yet.
"""
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")  # headless cluster
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.graph_objects as go

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))
from jclamp import io  # noqa: E402

SS_START_MS, SS_END_MS = 45.0, 55.0   # window measured from step onset
STEP_DETECT_MV = 5.0                  # |Vm - holding| above this = inside the step

# Single-hue time colormap: light red (first A01) -> maroon (latest A01).
# One hue keeps every trace visibly "the same cell"; darkness encodes time.
# The scale runs from 0 to each cell's LAST A01, so the latest trace is always maroon.
TIME_CMAP = matplotlib.colors.LinearSegmentedColormap.from_list(
    "lightred_maroon", ["#f4a3a3", "#d62728", "#800000"])


def steady_state_iv(R):
    """Return a DataFrame (episode, V_mV, I_pA) and the detected step onset (ms)."""
    t, V, I = R.t, R.vm_mV, R.current_pA
    hold = np.median(V[:, t < 0.015])
    # onset from the episode with the biggest excursion (cleanest edge)
    e_big = int(np.argmax(np.abs(np.median(V[:, (t > 0.05) & (t < 0.1)], axis=1) - hold)))
    t_on = t[int(np.argmax(np.abs(V[e_big] - hold) > STEP_DETECT_MV))]
    w = (t >= t_on + SS_START_MS / 1e3) & (t < t_on + SS_END_MS / 1e3)
    tab = pd.DataFrame(dict(episode=np.arange(1, R.n_episodes + 1),
                            V_mV=V[:, w].mean(1), I_pA=I[:, w].mean(1)))
    return tab.sort_values("V_mV").reset_index(drop=True), t_on * 1e3, hold


def erev_interp(v, i):
    """Zero crossing by linear interpolation; prefer upward crossing nearest 0 mV."""
    k = np.where(np.diff(np.sign(i)) != 0)[0]
    if len(k) == 0:
        return np.nan, 0
    er = v[k] - i[k] * (v[k + 1] - v[k]) / (i[k + 1] - i[k])
    up = er[i[k] < 0]
    cand = up if len(up) else er
    return float(cand[np.argmin(np.abs(cand))]), len(k)


def main(folder):
    day = os.path.basename(os.path.normpath(folder))
    outdir = os.path.join("data", day, "prelim_IV_overlay")
    os.makedirs(outdir, exist_ok=True)

    # first recording time per cell (any protocol) = break-in proxy
    files = io.list_recordings(folder)
    by_cell = defaultdict(list)
    for p in files:
        by_cell[io.parse_name(p)[0]].append(p)

    rows = []
    for cell, paths in sorted(by_cell.items()):
        recs = [io.load(p) for p in paths]
        t0 = min(R.start_time for R in recs)
        first_rec = min(R.rec for R in recs)
        a01 = [R for R in recs if R.protocol == "A01"]
        if not a01:
            continue
        curves = []
        for R in a01:
            tab, t_on, hold = steady_state_iv(R)
            erev, ncross = erev_interp(tab.V_mV.values, tab.I_pA.values)
            el = (R.start_time - t0).total_seconds()
            curves.append((R, tab, erev, el))
            rows.append(dict(cell=cell, recording=R.name, elapsed_s=el, step_onset_ms=round(t_on, 2),
                             holding_mV=round(hold, 1), Erev_mV=erev, n_zero_crossings=ncross,
                             breakin_proxy=f"rec {first_rec:02d} @ {t0:%H:%M:%S}"))

        # ---------- static SVG ----------
        els = [c[3] for c in curves]
        norm = plt.Normalize(0, max(max(els), 1))
        cmap = TIME_CMAP
        fig, ax = plt.subplots(figsize=(7, 5))
        for R, tab, erev, el in curves:
            col = cmap(norm(el))
            ax.plot(tab.V_mV, tab.I_pA / 1e3, "-o", lw=1, ms=3, color=col,
                    label=f"{R.name}  t={el/60:.1f} min  Erev={erev:.1f} mV")
            if np.isfinite(erev):
                ax.plot(erev, 0, "o", ms=8, mfc=col, mec="k", zorder=5)
        ax.axhline(0, color="0.4", lw=0.6)
        ax.axvline(0, color="0.4", lw=0.6)
        sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
        fig.colorbar(sm, ax=ax, label="Elapsed time since first recording (s)")
        ax.set_xlabel("Membrane voltage, measured (mV, command/LJP-uncorrected)")
        ax.set_ylabel(f"Steady-state current (nA), {SS_START_MS:.0f}-{SS_END_MS:.0f} ms into step")
        ax.set_title(f"{day} cell {cell} - A01 IV over time (PRELIMINARY)")
        ax.legend(fontsize=7, loc="upper left")
        note = f"t=0: first recording in folder (rec {first_rec:02d}); condition: unknown from folder name"
        ax.text(0.98, 0.02, note, transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5, color="0.3")
        fig.tight_layout()
        svg = os.path.join(outdir, f"cell{cell}_IV_overlay.svg")
        fig.savefig(svg); fig.savefig(svg[:-4] + ".png", dpi=110)
        plt.close(fig)

        # ---------- interactive HTML ----------
        pf = go.Figure()
        for R, tab, erev, el in curves:
            r, g, b, _ = [int(255 * x) for x in cmap(norm(el))]
            col = f"rgb({r},{g},{b})"
            pf.add_trace(go.Scatter(x=tab.V_mV, y=tab.I_pA / 1e3, mode="lines+markers", line=dict(color=col, width=1.5),
                                    name=f"{R.name} ({el/60:.1f} min)",
                                    hovertemplate="V=%{x:.1f} mV<br>I=%{y:.3f} nA"))
            if np.isfinite(erev):
                pf.add_trace(go.Scatter(x=[erev], y=[0], mode="markers", showlegend=False,
                                        marker=dict(size=11, color=col, line=dict(color="black", width=1)),
                                        hovertemplate=f"{R.name}<br>Erev={erev:.1f} mV<extra></extra>"))
        pf.add_hline(y=0, line_width=0.6, line_color="gray")
        pf.add_vline(x=0, line_width=0.6, line_color="gray")
        pf.update_layout(title=f"{day} cell {cell} - A01 IV over time (PRELIMINARY)", template="plotly_white",
                         xaxis_title="Membrane voltage (mV, LJP-uncorrected)",
                         yaxis_title=f"Steady-state current (nA), {SS_START_MS:.0f}-{SS_END_MS:.0f} ms into step")
        pf.write_html(os.path.join(outdir, f"cell{cell}_IV_overlay.html"), include_plotlyjs="cdn")

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(outdir, f"{day}_prelim_Erev.csv"), index=False)
    print(df.to_string(index=False))
    print("outputs in", outdir)


if __name__ == "__main__":
    main(sys.argv[1])
