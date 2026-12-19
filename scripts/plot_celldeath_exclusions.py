#!/usr/bin/env python
"""
Show the episodes excluded by the 'current did not return after probe-off' (cell-death) QC rule
(AGENTS.md issue #10), next to the episode before and after, so the operator can confirm by eye.

    python scripts/plot_celldeath_exclusions.py
Writes data/QC_celldeath/celldeath_exclusions.svg and .html.
"""
import glob, os, sys, warnings
warnings.filterwarnings("ignore")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))
import numpy as np
from jclamp import io, stiff_probe as sp, experiment
from jclamp.plots import plt, go, make_subplots, _write_html, CAT, CRIT, INK2, GRID

# only episodes that ONLY this rule excludes (others were already excluded by rail / baseline-jump tests)
cases = []
for p in sorted(glob.glob(os.path.join(REPO, "patch_data", "**", "[0-9]_*_B*.?bf"), recursive=True)):
    if "averages" in p:
        continue
    R = io.load(p)
    if R.piezo_V is None or experiment.classify_from_data(R) != "stiff_probe":
        continue
    res = sp.analyze(R)
    ep = res.episodes
    for _, r in ep[ep.excluded_reason.str.startswith("current did not return")].iterrows():
        cases.append((p, R, res, int(r.episode)))

n = len(cases)
fig, axs = plt.subplots(n, 1, figsize=(11, 2.9 * n), squeeze=False)
pf = make_subplots(rows=n, cols=1, subplot_titles=[
    f"{os.path.relpath(p, os.path.join(REPO, 'patch_data'))} - ep {e}" for p, _, _, e in cases], vertical_spacing=0.06)
for k, (p, R, res, e) in enumerate(cases):
    ax = axs[k, 0]
    ep = res.episodes.set_index("episode")
    tms = R.t * 1e3
    rel = os.path.relpath(p, os.path.join(REPO, "patch_data"))
    for ee, col, lab in ((e - 1, INK2, "previous"), (e, CRIT, "EXCLUDED"), (e + 1, CAT[0], "next")):
        if ee < 1 or ee > R.n_episodes:
            continue
        y = R.current_pA[ee - 1]
        txt = f"ep {ee} ({ep.loc[ee].X_um:.2f} µm) {lab}" + ("" if ep.loc[ee].valid else " [excluded]")
        ax.plot(tms, y, lw=0.5 if ee != e else 0.8, color=col, label=txt)
        pf.add_trace(go.Scattergl(x=tms, y=y, name=f"{rel} {txt}", line=dict(width=0.8, color=col),
                                  legendgroup=str(k), showlegend=True), k + 1, 1)
    r = ep.loc[e]
    for x0, x1, c in ((r.t_onset_ms, r.t_off_ms, "#f2a60022"),):
        ax.axvspan(x0, x1, color=c, lw=0)
    ax.axvspan(r.t_off_ms + sp.POSTOFF_WIN_MS[0], r.t_off_ms + sp.POSTOFF_WIN_MS[1], color=GRID, lw=0)
    ax.set_title(f"{rel}: ep {e} ({r.X_um:.2f} µm). {r.excluded_reason}", fontsize=8)
    ax.set_ylabel("Current (pA, raw)")
    ax.legend(fontsize=7, loc="lower right")
    pf.add_vrect(x0=r.t_onset_ms, x1=r.t_off_ms, fillcolor="#f2a600", opacity=0.12, line_width=0, row=k + 1, col=1)
    pf.add_vrect(x0=r.t_off_ms + sp.POSTOFF_WIN_MS[0], x1=r.t_off_ms + sp.POSTOFF_WIN_MS[1], fillcolor="grey",
                 opacity=0.2, line_width=0, row=k + 1, col=1)
axs[-1, 0].set_xlabel("Time in episode (ms)")
fig.suptitle("Episodes excluded as cell death (current persists after probe-off). Yellow = probe down; "
             "grey = post-off test window", fontsize=9)
fig.tight_layout()
out = os.path.join(REPO, "data", "QC_celldeath")
os.makedirs(out, exist_ok=True)
fig.savefig(os.path.join(out, "celldeath_exclusions.svg"), bbox_inches="tight")
if len(sys.argv) > 1:
    fig.savefig(sys.argv[1], dpi=80, bbox_inches="tight")
pf.update_layout(height=330 * n, title="Cell-death exclusions (raw current)")
pf.update_xaxes(title_text="Time in episode (ms)")
# Self-contained (plotly.js embedded, ~9 MB): opens on its own, e.g. after download or in a sandboxed viewer
pf.update_layout(template="plotly_white", hovermode="closest")
pf.write_html(os.path.join(out, "celldeath_exclusions.html"), include_plotlyjs=True, full_html=True)
for p, R, res, e in cases:
    print(os.path.relpath(p, os.path.join(REPO, "patch_data")), "ep", e)
