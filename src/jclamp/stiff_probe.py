"""
Stiff-probe (mechanical indentation) analysis.

Pipeline per recording
----------------------
1. Stimulus timing per episode from the 2H piezo monitor (Ch2):
   onset (2 % of plateau), ramp end (98 %), probe-off (last >50 %), plateau -> X (um).
2. QC: drop episodes where the cell/seal was lost (current at the ADC rail,
   baseline current or Vm far from the file's typical value).
3. Stimulus ARTIFACT handling. During the piezo ramp the current trace shows a
   flat pedestal (~ -100 pA at 1 um/ms, ~ -330 pA at 8 um/ms) lasting exactly as
   long as the ramp — capacitive pick-up from the piezo drive, not channel current.
   We BLANK [onset - 0.1 ms, ramp end + 1.2 ms], bridge it with a straight line
   (only so the low-pass filter doesn't smear the artifact), and never search for
   peaks inside it. Caveat: for slow ramps (several ms) a peak occurring DURING
   the ramp would be missed -> flagged via `peak_at_blank_edge`.
4. Detection ("by-eye" classifier):
   * THRESHOLD: baseline = first 5 ms (verified to end >= 0.5 ms before stimulus
     onset). Threshold = mean +/- 3 SD of the RAW (unfiltered) baseline - i.e. the
     noise band you see by eye. The crossing is tested on a 2 kHz zero-phase
     low-pass trace and must be SUSTAINED >= 1 ms.
     (Why raw SD: with SD from the filtered trace (~1-2 pA) every episode
     "responds", because after the artifact there is a slow ~ -10 pA offset that
     relaxes over ~20 ms even when no channel current is present - JM261117.)
   * SLOPE/PEAK: derivative of a 1 kHz low-pass trace must show a sustained
     (>= 0.2 ms) rising phase above 3 SD of the baseline-derivative noise, followed
     by a sign change (+ -> -) = a genuine peak. The slow relaxing offset never
     rises, so it fails this test.
   * An episode "responds" when BOTH fire and the slope-defined peak lies within
     [-1, +20] ms of the threshold crossing. Columns record which criterion fired.
5. Metrics: X threshold, max current (+episode, X), I50 trace (peak closest in
   AMPLITUDE to 50 % of max), its time-to-peak and inactivation tau, I-X fits.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import optimize, signal

from .protocols import volts_to_um

# ---- tunable parameters (documented defaults) --------------------------------
BASELINE_MS = 5.0          # baseline window END from episode start (AGENTS.md)
BASELINE_START_MS = 1.0    # baseline window START. JM261214: the first ~0.5 ms of every file's episode 1
                           # holds a ~240 pA acquisition-start transient (SD ~250 pA) that inflated the
                           # 3-SD threshold of episode 1. Skipping 1 ms is harmless for all episodes.
RAMP_CV_MIN_X_UM = 3.0     # ramp-speed constancy is judged only on episodes >= this depth: the 1 kHz
                           # Cygnus filter (rise ~0.35 ms) makes small steps LOOK slower (1 um -> ~2 um/ms)
SD_K = 3.0                 # threshold = mean +/- 3 SD
SUSTAIN_MS = 1.0           # crossing must persist this long
LP_HZ = 2000.0             # detection/peak low-pass (zero-phase Butterworth, 4th order)
LP_SLOPE_HZ = 1000.0       # heavier low-pass used only for the derivative criterion
SLOPE_SUSTAIN_MS = 0.2     # rising phase must persist this long
BLANK_PRE_MS = 0.1         # artifact blank before onset
BLANK_POST_MS = 1.2        # artifact blank after ramp end (ringing seen to ~ +1 ms, JM261117)
SEARCH_MS = 100.0          # peak search window after blank
PEAK_AFTER_THR_MS = 20.0   # slope-peak must follow threshold crossing within this
RAIL_PA = 4990.0           # DEFAULT only: the per-file rail comes from the header gain (R.rail_pA; 5 or 10 nA)
VM_DEV_MV = 3.0            # episode Vm baseline deviation -> cell lost
IBASE_DEV_PA = 200.0       # episode baseline-current jump -> cell lost
TAU_FIT_MAX_MS = 150.0     # max decay-fit window after peak
POSTOFF_WIN_MS = (30.0, 48.0)  # window after probe-off (before the partition-5 test pulse at +50 ms)
POSTOFF_DEV_PA = 200.0     # current offset this far from the pre-stim baseline AFTER the probe is retracted (and still at episode end)
                           # = membrane broke during this poke (JM261218 P1_T16-C 3_07_B05 ep 14: -3.4 nA that
                           # never decayed and persisted after probe-off; the next episode's baseline was -1.9 nA).
                           # The baseline-jump test only flags the FOLLOWING episodes, so the breakdown episode
                           # itself used to survive QC and enter the I-X curve as Imax.
# -------------------------------------------------------------------------------


def lowpass(x, fs, fc=LP_HZ):
    b, a = signal.butter(4, fc / (fs / 2), btype="low")
    return signal.filtfilt(b, a, x, axis=-1)


@dataclass
class StiffResult:
    name: str
    episodes: pd.DataFrame                 # one row per episode
    metrics: dict                          # scalar summary
    flags: list = field(default_factory=list)
    filtered_pA: np.ndarray | None = None  # baseline-subtracted, artifact-bridged, filtered
    tau_fit: dict | None = None            # for plotting the I50 decay fit
    ix_fits: dict | None = None


# ============================================================================
# Stimulus timing
# ============================================================================
def stimulus_timing(R):
    """Per-episode onset / ramp end / probe-off (s) and plateau X (um) from Ch2."""
    t, rows = R.t, []
    for e in range(R.n_episodes):
        pz = volts_to_um(R.piezo_V[e])
        pz = pz - np.median(pz[t < 0.004])          # remove monitor offset
        hi = pz > 0.5 * pz.max()
        i_on_half, i_off = np.argmax(hi), len(hi) - 1 - np.argmax(hi[::-1])
        # plateau: middle of the "probe down" period
        mid = slice(i_on_half + (i_off - i_on_half) // 4, i_off - (i_off - i_on_half) // 4)
        X = float(np.median(pz[mid]))
        i_on = int(np.argmax(pz > 0.02 * X))
        i_end = int(np.argmax(pz > 0.98 * X))
        rows.append(dict(episode=e + 1, X_um=X, t_onset_ms=t[i_on] * 1e3, t_ramp_end_ms=t[i_end] * 1e3,
                         t_off_ms=t[i_off] * 1e3))
    df = pd.DataFrame(rows)
    df["ramp_ms"] = df.t_ramp_end_ms - df.t_onset_ms
    # 10-90 % rise is a cleaner speed estimate than 2-98 % (monitor bandwidth)
    sp = []
    for e in range(R.n_episodes):
        pz = volts_to_um(R.piezo_V[e]); pz = pz - np.median(pz[t < 0.004]); X = df.X_um[e]
        i10, i90 = np.argmax(pz > 0.1 * X), np.argmax(pz > 0.9 * X)
        sp.append(0.8 * X / max((i90 - i10) / R.fs * 1e3, 1e3 / R.fs))
    df["ramp_um_per_ms"] = sp
    return df


# ============================================================================
# Exponential fits
# ============================================================================
def _exp1(t, A, tau, C):
    return A * np.exp(-t / tau) + C


def _exp2(t, A1, tau1, A2, tau2, C):
    return A1 * np.exp(-t / tau1) + A2 * np.exp(-t / tau2) + C


def _bic(resid, k):
    n = len(resid)
    return n * math.log(np.sum(resid ** 2) / n) + k * math.log(n)


def tau_for_episode(R, res, episode):
    """Inactivation tau of ANY episode (1-based), same method as the I50 fit in analyze().
    Used for Analysis 5 (locked-depth tau at -10 / +40 mV). Polarity from the episode's own peak."""
    ep = res.episodes.set_index("episode").loc[episode]
    if not np.isfinite(ep.t_peak_ms):
        return None
    t, fs = R.t, R.fs
    e = int(episode) - 1
    pol = 1.0 if ep.peak_pA > 0 else -1.0
    ipk = int(np.searchsorted(t, ep.t_peak_ms / 1e3))
    iend = min(int(np.searchsorted(t, ep.t_peak_ms / 1e3 + TAU_FIT_MAX_MS / 1e3)),
               int(np.searchsorted(t, ep.t_off_ms / 1e3 - 2e-3)))
    dec = max(int(fs // 5000), 1)
    yy = pol * res.filtered_pA[e, ipk:iend:dec]
    tt = (t[ipk:iend:dec] - t[ipk]) * 1e3
    fit = fit_decay(tt, yy)
    return dict(episode=int(episode), X_um=float(ep.X_um), peak_pA=float(ep.peak_pA), tau_ms=fit["tau_ms"],
                model=fit["choice"], r2=fit["single"].get("r2", np.nan), t0_ms=float(t[ipk] * 1e3), t_ms=tt,
                fit=fit, pol=pol)


def fit_decay(t_ms, y):
    """
    Fit inactivation decay starting AT the peak. y is polarity-normalised
    (positive-going peak). Single exponential is the default; a double is only
    preferred when it lowers BIC by > 10 AND its two taus differ > 3x AND each
    component carries >= 10 % of the amplitude (otherwise it's over-fitting).
    """
    out = {}
    A0, C0 = y[0] - y[-1], y[-1]
    try:
        p1, _ = optimize.curve_fit(_exp1, t_ms, y, p0=[A0, max(t_ms[-1] / 10, 1), C0],
                                   bounds=([0, 0.05, -np.inf], [np.inf, 5 * t_ms[-1], np.inf]), maxfev=20000)
        r1 = y - _exp1(t_ms, *p1)
        out["single"] = dict(A=p1[0], tau=p1[1], C=p1[2], bic=_bic(r1, 3),
                             r2=1 - np.sum(r1 ** 2) / np.sum((y - y.mean()) ** 2))
    except Exception as ex:  # noqa: BLE001
        out["single"] = dict(error=str(ex))
    try:
        t1 = out["single"].get("tau", 10)
        # both taus capped at the fit-window length: a "slow" component longer than
        # the window is baseline drift, not inactivation
        p2, _ = optimize.curve_fit(_exp2, t_ms, y, p0=[A0 * 0.7, t1 / 3, A0 * 0.3, min(t1 * 3, t_ms[-1] * 0.9), C0],
                                   bounds=([0, 0.05, 0, 0.05, -np.inf], [np.inf, t_ms[-1]] * 2 + [np.inf]),
                                   maxfev=40000)
        if p2[1] > p2[3]:   # order fast / slow
            p2 = np.array([p2[2], p2[3], p2[0], p2[1], p2[4]])
        r2 = y - _exp2(t_ms, *p2)
        out["double"] = dict(A1=p2[0], tau1=p2[1], A2=p2[2], tau2=p2[3], C=p2[4], bic=_bic(r2, 5),
                             r2=1 - np.sum(r2 ** 2) / np.sum((y - y.mean()) ** 2))
    except Exception as ex:  # noqa: BLE001
        out["double"] = dict(error=str(ex))

    s, d = out["single"], out["double"]
    choose = "single"
    if "bic" in s and "bic" in d:
        frac1 = d["A1"] / (d["A1"] + d["A2"])
        if (s["bic"] - d["bic"] > 10 and d["tau2"] / d["tau1"] > 3 and 0.1 <= frac1 <= 0.9
                and d["tau2"] < 0.5 * t_ms[-1]):
            choose = "double"
    elif "bic" in d:
        choose = "double"
    out["choice"] = choose if ("bic" in out[choose]) else None
    if out["choice"] == "single":
        out["tau_ms"] = s["tau"]
    elif out["choice"] == "double":
        out["tau_ms"] = (d["A1"] * d["tau1"] + d["A2"] * d["tau2"]) / (d["A1"] + d["A2"])  # amplitude-weighted
    else:
        out["tau_ms"] = np.nan
    return out


# ---- I-X models (fit on |I|, i.e. magnitude of the peak) ----------------------
def boltzmann(x, Imax, x50, s):
    return Imax / (1 + np.exp((x50 - x) / s))


def boltzmann_slope(x, Imax, x50, s):
    e = np.exp((x50 - x) / s)
    return Imax * e / (s * (1 + e) ** 2)


def expgrowth(x, A, k, c):
    return c + A * np.exp(x / k)


def expgrowth_slope(x, A, k, c):
    return A / k * np.exp(x / k)


def _aicc(resid, k):
    n = len(resid)
    rss = max(np.sum(resid ** 2), 1e-12)
    aic = n * math.log(rss / n) + 2 * k
    return aic + (2 * k * (k + 1) / (n - k - 1) if n - k - 1 > 0 else np.inf)


def fit_ix(X, Imag, I_half):
    """
    Fit BOTH candidate I-X models (decision still open per AGENTS.md) and
    evaluate each at the 50 %-of-max-peak point.
      Boltzmann  : |I| = Imax / (1 + exp((X50 - X)/s))      (saturating)
      Exponential: |I| = c + A*exp(X/k)                       (non-saturating)
    Returns dict with params, AICc, X at |I|=I_half on the fitted curve and the
    slope d|I|/dX there (pA/um). Also checks whether data reach a plateau.
    """
    X, Imag = np.asarray(X, float), np.asarray(Imag, float)
    res = {}
    if len(X) < 4:
        return {"error": "fewer than 4 valid episodes"}
    span = X.max() - X.min()
    # --- Boltzmann
    try:
        p0 = [Imag.max() * 1.2, X[np.argmin(abs(Imag - Imag.max() / 2))], max(span / 6, 0.2)]
        p, _ = optimize.curve_fit(boltzmann, X, Imag, p0=p0,
                                  bounds=([0, X.min() - 3 * span, 0.05], [Imag.max() * 20, X.max() + 3 * span, 5 * span]),
                                  maxfev=20000)
        r = Imag - boltzmann(X, *p)
        b = dict(Imax=p[0], X50=p[1], s=p[2], aicc=_aicc(r, 3))
        b["plateau_reached"] = bool(p[1] + 2 * p[2] <= X.max())   # data reach >= 88 % of Imax
        b.update(_eval_half(boltzmann, boltzmann_slope, p, X, I_half))
        res["boltzmann"] = b
    except Exception as ex:  # noqa: BLE001
        res["boltzmann"] = {"error": str(ex)}
    # --- Exponential growth
    try:
        k0 = max(span / 3, 0.3)
        A0 = max(Imag.max(), 1) / np.exp(X.max() / k0)
        p, _ = optimize.curve_fit(expgrowth, X, Imag, p0=[A0, k0, 0],
                                  bounds=([0, 0.05, -np.inf], [np.inf, 50, np.inf]), maxfev=20000)
        r = Imag - expgrowth(X, *p)
        e = dict(A=p[0], k=p[1], c=p[2], aicc=_aicc(r, 3))
        e.update(_eval_half(expgrowth, expgrowth_slope, p, X, I_half))
        res["exponential"] = e
    except Exception as ex:  # noqa: BLE001
        res["exponential"] = {"error": str(ex)}
    ok = [m for m in ("boltzmann", "exponential") if "aicc" in res.get(m, {})]
    res["preferred"] = min(ok, key=lambda m: res[m]["aicc"]) if ok else None
    return res


def _eval_half(f, fslope, p, X, I_half):
    grid = np.linspace(X.min(), X.max(), 4000)
    y = f(grid, *p) - I_half
    idx = np.where(np.diff(np.sign(y)) != 0)[0]
    if not len(idx):
        return {"X_at_I50_um": np.nan, "slope_at_I50_pA_per_um": np.nan}
    xh = optimize.brentq(lambda x: f(x, *p) - I_half, grid[idx[0]], grid[idx[0] + 1])
    return {"X_at_I50_um": xh, "slope_at_I50_pA_per_um": float(fslope(xh, *p))}


# ============================================================================
# Main per-recording analysis
# ============================================================================
def analyze(R, holding_mV: float | None = None) -> StiffResult:
    fs, t = R.fs, R.t
    flags = []
    stim = stimulus_timing(R)
    n = R.n_episodes
    I = R.current_pA

    # ---------- QC: which episodes are usable --------------------------------
    b_idx_default = (t >= BASELINE_START_MS / 1e3) & (t < BASELINE_MS / 1e3)
    ibase = I[:, b_idx_default].mean(axis=1)
    vbase = R.vm_mV[:, b_idx_default].mean(axis=1)
    RAIL_PA = getattr(R, "rail_pA", globals()["RAIL_PA"])
    sat = (np.abs(I) >= RAIL_PA).mean(axis=1)
    med_i, med_v = np.median(ibase[sat < 0.5]) if (sat < 0.5).any() else 0, np.median(vbase)
    # A quiet-episode reference for the jump test: median of the first 3 episodes
    # Seal-loss test (revised JM261214): compare each episode's baseline current with the LAST VALID
    # episode, not with the first 3. Leaky cells drift slowly (e.g. -585 -> -814 pA over 13 episodes)
    # without losing the seal; a true seal loss is an abrupt jump (e.g. -174 -> -2290 pA).
    ref_i, ref_v = np.median(ibase[:3]), np.median(vbase[:3])
    last_valid_i = ref_i
    valid, why = [], []
    for e in range(n):
        reasons = []
        win = (t >= stim.t_onset_ms[e] / 1e3) & (t <= stim.t_ramp_end_ms[e] / 1e3 + SEARCH_MS / 1e3)
        if sat[e] > 0 or (np.abs(I[e, win]) >= RAIL_PA).any():
            # brief rail hits confined to the artifact are tolerated below
            post = (t > stim.t_ramp_end_ms[e] / 1e3 + BLANK_POST_MS / 1e3) & win
            if (np.abs(I[e, post]) >= RAIL_PA).any() or (np.abs(I[e, b_idx_default]) >= RAIL_PA).any():
                reasons.append("current at ADC rail")
        if abs(ibase[e] - last_valid_i) > IBASE_DEV_PA:
            reasons.append(f"baseline current jump ({last_valid_i:.0f} -> {ibase[e]:.0f} pA)")
        if abs(vbase[e] - ref_v) > VM_DEV_MV:
            reasons.append(f"Vm deviates ({vbase[e]:.1f} mV)")
        po = (t >= (stim.t_off_ms[e] + POSTOFF_WIN_MS[0]) / 1e3) & (t <= (stim.t_off_ms[e] + POSTOFF_WIN_MS[1]) / 1e3)
        tail = t >= t[-1] - 5e-3     # last 5 ms of the episode
        hold_end = (t >= (stim.t_off_ms[e] - 21) / 1e3) & (t <= (stim.t_off_ms[e] - 1) / 1e3)
        if po.any():
            dpo = float(I[e, po].mean() - ibase[e])
            dend = float(I[e, tail].mean() - ibase[e])
            dhold = float(I[e, hold_end].mean() - ibase[e])
            # (a) must PERSIST to the episode end: at +40 mV slow deactivation leaves a decaying post-off tail
            #     (P1 2_09_B25 ep 9: +213 pA at +30-48 ms, +86 pA at episode end) that is not cell death.
            # (b) must ALREADY be present at the end of the probe hold (current never decayed while the probe
            #     was down). If the cell fails only AFTER retraction, the response during the poke is valid
            #     (operator review, JM261214 P1_T16-C 2_03_B09 ep 3: end-of-hold -170 pA, failure after retraction).
            same = np.sign(dpo) == np.sign(dend) == np.sign(dhold)
            if min(abs(dpo), abs(dend), abs(dhold)) > POSTOFF_DEV_PA and same:
                reasons.append(f"current did not return after probe-off ({dpo:+.0f} pA vs pre-stim baseline): "
                               "membrane breakdown / cell death during this poke")
        valid.append(not reasons)
        if not reasons:
            last_valid_i = ibase[e]
        why.append("; ".join(reasons))
    valid = np.array(valid)
    if (~valid).any():
        bad = list(np.where(~valid)[0] + 1)
        flags.append(f"EXCLUDED episodes {[int(b) for b in bad]} (cell/seal lost or saturated: {why[bad[0]-1]})")

    # ---------- polarity -----------------------------------------------------
    # PIEZO1 reverses ~0 mV: inward (negative) at negative holding potentials.
    hp = holding_mV if holding_mV is not None else float(np.median(vbase[valid] if valid.any() else vbase))
    pol = -1.0 if hp < 0 else 1.0

    # ---------- per-episode detection ---------------------------------------
    rows, filt_all = [], np.zeros_like(I)
    n_sus = int(math.ceil(SUSTAIN_MS / 1e3 * fs))
    for e in range(n):
        on, rend = stim.t_onset_ms[e] / 1e3, stim.t_ramp_end_ms[e] / 1e3
        # baseline window: first 5 ms, but must end >= 0.5 ms before stimulus onset
        b_end = min(BASELINE_MS / 1e3, on - 0.5e-3)
        if b_end < BASELINE_MS / 1e3 and e == 0:
            flags.append(f"Baseline window shortened to {b_end*1e3:.2f} ms (stimulus onset intrudes)")
        bi = (t >= BASELINE_START_MS / 1e3) & (t < b_end)
        x = I[e].copy()
        # bridge the artifact with a straight line between median edge values
        i0 = int(np.searchsorted(t, on - BLANK_PRE_MS / 1e3))
        i1 = int(np.searchsorted(t, rend + BLANK_POST_MS / 1e3))
        e0 = np.median(x[max(i0 - 7, 0):i0]); e1 = np.median(x[i1:i1 + 7])
        x[i0:i1] = np.linspace(e0, e1, i1 - i0)
        xf = lowpass(x, fs)
        mu = xf[bi].mean()
        sd_raw = I[e, bi].std(ddof=1)             # by-eye noise band (unfiltered)
        sd_f = xf[bi].std(ddof=1)                 # filtered-trace noise (for reference)
        thr = SD_K * sd_raw
        s = pol * (xf - mu)                       # deflection, positive = channel current
        filt_all[e] = xf - mu
        # derivative of a more heavily filtered trace, in pA/ms
        s1 = pol * (lowpass(x, fs, LP_SLOPE_HZ) - mu)
        ds = np.gradient(s1) * fs / 1e3
        dsd = ds[bi].std(ddof=1)

        i_end = min(int(np.searchsorted(t, rend + (BLANK_POST_MS + SEARCH_MS) / 1e3)),
                    int(np.searchsorted(t, stim.t_off_ms[e] / 1e3 - 1e-3)))
        seg = s[i1:i_end]
        # --- threshold, sustained
        above = seg > thr
        run = np.convolve(above.astype(int), np.ones(n_sus, int), "valid") == n_sus
        thr_ok = bool(run.any())
        t_thr = t[i1 + int(np.argmax(run))] * 1e3 if thr_ok else np.nan
        # --- peak (largest deflection in window)
        ip = int(np.argmax(seg))
        peak_defl = float(seg[ip])
        t_pk = t[i1 + ip] * 1e3
        # --- slope/peak-shape criterion: sustained rise in derivative, then + -> - sign change
        dseg = ds[i1:i_end]
        n_rise = max(int(SLOPE_SUSTAIN_MS / 1e3 * fs), 1)
        rising = np.convolve((dseg > SD_K * dsd).astype(int), np.ones(n_rise, int), "valid") == n_rise
        slope_ok, t_slope_pk = False, np.nan
        for j in np.where(np.diff(np.r_[False, rising].astype(int)) == 1)[0]:   # start of each rising run
            after = np.where(dseg[j:] <= 0)[0]                                   # next zero crossing = peak
            if not len(after):
                continue
            k = j + int(after[0])
            tk = t[i1 + k] * 1e3
            if thr_ok and not (t_thr - 1.0 <= tk <= t_thr + PEAK_AFTER_THR_MS):
                continue
            if seg[k] > SD_K * sd_f:          # the peak itself must stand above filtered noise
                slope_ok, t_slope_pk = True, tk
                break
        # if the main peak sits right at the blank edge and the trace is falling,
        # the true peak may have occurred during the ramp (hidden by artifact)
        edge = ip < int(0.2e-3 * fs) and seg[min(ip + int(1e-3 * fs), len(seg) - 1)] < seg[ip]
        rows.append(dict(
            episode=e + 1, valid=bool(valid[e]), excluded_reason=why[e],
            baseline_mean_pA=mu, baseline_sd_raw_pA=sd_raw, baseline_sd_filt_pA=sd_f,
            baseline_window_ms=b_end * 1e3, thr_pA=thr, thr_crossed=thr_ok, t_thr_ms=t_thr,
            slope_peak=slope_ok, t_slope_peak_ms=t_slope_pk,
            responding=bool(valid[e] and thr_ok and slope_ok),
            peak_pA=pol * peak_defl,               # signed, baseline-subtracted
            t_peak_ms=t_pk, peak_at_blank_edge=bool(edge),
            blank_start_ms=t[i0] * 1e3, blank_end_ms=t[min(i1, len(t) - 1)] * 1e3,
        ))
    ep = stim.merge(pd.DataFrame(rows), on="episode")
    ep["criterion"] = np.select(
        [ep.thr_crossed & ep.slope_peak, ep.thr_crossed, ep.slope_peak],
        ["threshold+slope", "threshold only", "slope only"], "none")
    ep["ttp_from_onset_ms"] = ep.t_peak_ms - ep.t_onset_ms
    ep["ttp_from_ramp_end_ms"] = ep.t_peak_ms - ep.t_ramp_end_ms

    # ---------- recording-level metrics -------------------------------------
    m = {"polarity": "inward" if pol < 0 else "outward",
         "holding_mV_measured": float(np.median(vbase[valid])) if valid.any() else float(np.median(vbase)),
         "n_episodes": n, "n_valid": int(valid.sum()), "n_responding": int(ep.responding.sum())}
    v = ep[ep.valid]
    resp = ep[ep.responding]
    # X threshold = first responding episode
    if len(resp):
        first = resp.iloc[0]
        m["X_thresh_um"] = first.X_um
        m["X_thresh_episode"] = int(first.episode)
        m["X_thresh_criterion"] = first.criterion
        nxt = ep[(ep.episode == first.episode + 1)]
        m["X_thresh_confirmed_by_next"] = bool(len(nxt) and nxt.responding.iloc[0]) if len(nxt) and nxt.valid.iloc[0] else None
        if first.episode == v.episode.min():
            flags.append("Current already present in FIRST valid episode -> X_thresh is an UPPER BOUND "
                         f"(true threshold <= {first.X_um:.2f} um)")
        if m["X_thresh_confirmed_by_next"] is False:
            flags.append(f"X_thresh episode {int(first.episode)} not followed by a responding episode - inspect")
    else:
        m.update(X_thresh_um=np.nan, X_thresh_episode=None, X_thresh_criterion="none")
        flags.append("No responding episode detected")
    # Pure AGENTS.md threshold rule (mean +/- 3 SD sustained 1 ms) without the slope
    # test - reported alongside for comparison (more sensitive, more false positives)
    thr_only = ep[ep.valid & ep.thr_crossed]
    m["X_thresh_thresholdonly_um"] = float(thr_only.X_um.iloc[0]) if len(thr_only) else np.nan

    if len(resp):
        imax_row = resp.loc[(pol * resp.peak_pA).idxmax()]
        m.update(Imax_pA=float(imax_row.peak_pA), Imax_episode=int(imax_row.episode), Imax_X_um=float(imax_row.X_um))
        if imax_row.episode == v.episode.max():
            flags.append("Max current is on the LAST valid episode - I-X may not saturate; true max unknown")
        # I50 trace: peak closest in AMPLITUDE to 50 % of max
        half = 0.5 * imax_row.peak_pA
        i50 = resp.loc[(resp.peak_pA - half).abs().idxmin()]
        m.update(I50_target_pA=half, I50_episode=int(i50.episode), I50_X_um=float(i50.X_um),
                 I50_peak_pA=float(i50.peak_pA), I50_ttp_from_onset_ms=float(i50.ttp_from_onset_ms),
                 I50_ttp_from_ramp_end_ms=float(i50.ttp_from_ramp_end_ms))
        if i50.episode == imax_row.episode:
            flags.append("I50 episode == Imax episode (too few responding episodes to resolve 50 %)")
        if i50.peak_at_blank_edge:
            flags.append("I50 peak at artifact-blank edge: true peak may be inside ramp; TTP is a lower bound")
        # ---- tau of decay on the I50 trace
        e = int(i50.episode) - 1
        ipk = int(np.searchsorted(t, i50.t_peak_ms / 1e3))
        iend = min(int(np.searchsorted(t, i50.t_peak_ms / 1e3 + TAU_FIT_MAX_MS / 1e3)),
                   int(np.searchsorted(t, ep.t_off_ms[e] / 1e3 - 2e-3)))
        # fit on the 2 kHz-filtered trace (unbiased for tau >> 0.1 ms), decimated to ~5 kHz
        dec = max(int(fs // 5000), 1)
        yy = pol * filt_all[e, ipk:iend:dec]
        tt = (t[ipk:iend:dec] - t[ipk]) * 1e3
        fit = fit_decay(tt, yy)
        m["tau_fit_model"] = fit["choice"]
        m["tau_decay_ms"] = fit["tau_ms"]
        m["tau_single_ms"] = fit["single"].get("tau", np.nan)
        m["tau_single_r2"] = fit["single"].get("r2", np.nan)
        m["tau_double_fast_ms"] = fit["double"].get("tau1", np.nan)
        m["tau_double_slow_ms"] = fit["double"].get("tau2", np.nan)
        m["tau_fit_window_ms"] = float(tt[-1]) if len(tt) else np.nan
        tau_fit = dict(episode=e + 1, t0_ms=float(t[ipk] * 1e3), t_ms=tt, fit=fit, pol=pol)
    else:
        tau_fit = None

    # ---------- I-X fit -------------------------------------------------------
    ix = None
    if len(resp) >= 1 and len(v) >= 4:
        ix = fit_ix(v.X_um.values, pol * v.peak_pA.values, abs(m["Imax_pA"]) / 2)
        for mod in ("boltzmann", "exponential"):
            d = ix.get(mod, {})
            for k_, val in d.items():
                if k_ != "error":
                    m[f"IX_{mod}_{k_}"] = val
        m["IX_preferred_model"] = ix.get("preferred")
        if "boltzmann" in ix and not ix["boltzmann"].get("plateau_reached", True):
            flags.append("Boltzmann fit: data do NOT reach plateau (X50+2s > max X) - Imax/X50 are extrapolations")
        pref = ix.get("preferred")
        if pref:
            m["IX_slope_at_I50_pA_per_um"] = ix[pref].get("slope_at_I50_pA_per_um", np.nan)
            m["IX_X_at_I50_um"] = ix[pref].get("X_at_I50_um", np.nan)

    # ---------- stimulus sanity ---------------------------------------------
    m["ramp_um_per_ms_median"] = float(stim.ramp_um_per_ms.median())
    deep = stim[stim.X_um >= RAMP_CV_MIN_X_UM].ramp_um_per_ms
    deep = deep if len(deep) >= 2 else stim.ramp_um_per_ms
    m["ramp_speed_cv"] = float(deep.std() / deep.mean())
    m["ramp_um_per_ms_deep_median"] = float(deep.median())
    m["onset_ms_median"] = float(stim.t_onset_ms.median())
    m["onset_jitter_ms"] = float(stim.t_onset_ms.max() - stim.t_onset_ms.min())
    if stim.ramp_ms.max() > 2.0:
        flags.append(f"SLOW RAMP (up to {stim.ramp_ms.max():.1f} ms): current during the ramp is hidden by the "
                     "blanked stimulus artifact; peaks may be underestimated / TTP biased")
    if m["ramp_speed_cv"] > 0.15:
        flags.append(f"Ramp speed NOT constant across episodes >= {RAMP_CV_MIN_X_UM:g} um ({deep.min():.1f}-"
                     f"{deep.max():.1f} um/ms): I-X confounds depth with speed")
    m["X_first_um"], m["X_last_um"] = float(stim.X_um.iloc[0]), float(stim.X_um.iloc[-1])
    m["X_step_um"] = float(np.median(np.diff(stim.X_um))) if n > 1 else np.nan

    return StiffResult(name=R.name, episodes=ep, metrics=m, flags=flags, filtered_pA=filt_all,
                       tau_fit=tau_fit, ix_fits=ix)
