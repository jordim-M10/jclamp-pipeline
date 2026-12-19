"""
Voltage-step (IV) analysis.

* Step window found from the MEASURED Vm channel (not assumed from the protocol).
* Current and Vm are averaged over the last 20 ms of each step (ending 1 ms before
  the step ends) -> quasi steady-state IV. Capacitive transients at the step edges
  (which clip at the +/-5 nA ADC rail in some files) are far outside this window.
* No leak subtraction, no series-resistance correction.
* Reversal potential = zero crossing of I(V) by linear interpolation between the
  two bracketing points. Voltages are COMMAND-side Vm (10xVm monitor, KNOWN ISSUE #1
  corrected), NOT corrected for the liquid junction potential.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

SS_WIN_MS = 20.0       # steady-state window length
SS_END_GAP_MS = 1.0    # stop this long before step end
STEP_DETECT_MV = 5.0   # |Vm - holding| above this = inside the step


@dataclass
class IVResult:
    name: str
    table: pd.DataFrame
    metrics: dict
    flags: list = field(default_factory=list)


def analyze(R) -> IVResult:
    t, V, I = R.t, R.vm_mV, R.current_pA
    flags = []
    hold = float(np.median(V[:, t < 0.015]))
    # step boundaries from the episode with the largest excursion
    e_big = int(np.argmax(np.abs(np.median(V[:, (t > 0.05) & (t < 0.1)], axis=1) - hold)))
    inside = np.abs(V[e_big] - hold) > STEP_DETECT_MV
    i_on = int(np.argmax(inside))
    i_off = len(inside) - 1 - int(np.argmax(inside[::-1]))
    t_on, t_off = t[i_on], t[i_off]
    w = (t >= t_off - (SS_WIN_MS + SS_END_GAP_MS) / 1e3) & (t <= t_off - SS_END_GAP_MS / 1e3)
    base = t < t_on - 1e-3

    tab = pd.DataFrame(dict(
        episode=np.arange(1, R.n_episodes + 1),
        V_mV=V[:, w].mean(axis=1),
        I_pA=I[:, w].mean(axis=1),
        I_sd_pA=I[:, w].std(axis=1),
        I_hold_pA=I[:, base].mean(axis=1),
    ))
    if (np.abs(I[:, w]) >= getattr(R, "rail_pA", 4990.0)).any():
        flags.append("Current at ADC rail inside steady-state window")

    # reversal: zero crossings of I(V), sorted by V
    d = tab.sort_values("V_mV")
    v, i = d.V_mV.values, d.I_pA.values
    cross = np.where(np.diff(np.sign(i)) != 0)[0]
    erevs = [v[k] - i[k] * (v[k + 1] - v[k]) / (i[k + 1] - i[k]) for k in cross]
    erev = np.nan
    if len(erevs) == 0:
        flags.append("No zero crossing of steady-state current within the tested range")
    else:
        # prefer an upward (neg -> pos) crossing closest to 0 mV
        up = [er for k, er in zip(cross, erevs) if i[k] < 0 < i[k + 1]]
        cand = up if up else erevs
        erev = float(min(cand, key=abs))
        if len(erevs) > 1:
            flags.append(f"Multiple I(V) zero crossings {np.round(erevs, 1).tolist()} mV; reported {erev:.1f}")
    # slope conductance around reversal (nS) from the bracketing points
    g = np.nan
    if np.isfinite(erev):
        k = int(np.argmin(np.abs(v - erev)))
        lo, hi = max(k - 1, 0), min(k + 1, len(v) - 1)
        g = (i[hi] - i[lo]) / (v[hi] - v[lo])   # pA/mV = nS
    m = dict(holding_mV_measured=hold, step_start_ms=t_on * 1e3, step_end_ms=t_off * 1e3,
             ss_window_ms=f"{(t_off*1e3 - SS_WIN_MS - SS_END_GAP_MS):.1f}-{(t_off*1e3 - SS_END_GAP_MS):.1f}",
             Erev_mV=erev, G_at_Erev_nS=g, I_at_max_V_pA=float(i[-1]), I_at_min_V_pA=float(i[0]),
             holding_current_pA=float(tab.I_hold_pA.median()))
    return IVResult(name=R.name, table=tab, metrics=m, flags=flags)
