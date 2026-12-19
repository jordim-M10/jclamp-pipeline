"""
Experiment 2 — PIEZO1 vs PIEZO1 + TMEM16F-M522K mechanical kinetics
(docs/experiment2_mechano_kinetics.md).

One DAY = several condition folders (JM26XXXX_2_<condition>). Per-recording work
(loading, detection, per-recording figures) is done by `experiment.run`; this
module assembles ONE ROW PER CELL and builds the cross-condition analyses:

  Analysis 0  fluorescence vs function correlations
  Analysis 1  X-threshold (first B05 of each cell = authoritative)
  Analysis 2  slope at I50 of the DENSITY (pA/pF) I-X exponential fit
  Analysis 3  time-to-peak of the I50 trace
  Analysis 4  tau of decay of the I50 trace
  Analysis 5  tau vs holding voltage (needs B13-B19 / B20-B26)

Decisions taken here (all also written to the per-cell CSV / notebook):
  * Xthresh source = the cell's FIRST B05 (earliest = least probe drift / run-down;
    it is step 2 of the standard sequence). Later B05s are listed as repeats.
    If no current appears within the recorded range, Xthresh is CENSORED
    (reported as "> last valid depth") and left out of the bar mean.
  * I-X / I50 source = the saved B06-B12 file if it has >= 3 responding episodes
    (doc: daily analysis includes partial recordings with >= 3 current steps);
    otherwise the first B05 with >= 3 responding episodes (doc fallback; B05 has
    the same 8 um/ms ramp but a 250 ms hold instead of 500 ms — irrelevant for
    peak / TTP / tau, whose windows end well before 250 ms).
  * Density I-X fit (provisional, doc): |J| = c + A * exp(X / k)  (pA/pF),
    fit on ALL valid episodes of the source file (sub-threshold points anchor the
    foot of the curve). Slope reported = dJ/dX at the X where the FITTED curve
    equals 50 % of the cell's measured max density.
"""
from __future__ import annotations

import importlib.util
import math
import os
import re

import numpy as np
import pandas as pd
from scipy import optimize, stats

from . import experiment, mechano_iv, plots, stiff_probe as sp
from .plots import CAT, INK, INK2, GRID, CRIT, plt, go, make_subplots, _write_html

ILEAK_MAX_NA = 0.05          # recording_sequence.md: only use cells with Ileak < 0.05 nA
MIN_STEPS = 3                # doc: daily analysis includes partial recordings with >= 3 current steps
COND_COLORS = {"P1": CAT[0], "P1_T16-C": CAT[1]}
COND_ORDER = ["P1", "P1_T16-C"]
BLOCK_70 = [f"B{i:02d}" for i in range(6, 13)]
BLOCK_M10 = [f"B{i:02d}" for i in range(13, 20)]
BLOCK_P40 = [f"B{i:02d}" for i in range(20, 27)]
START_UM = {p: 1.0 + 0.5 * k for blk in (BLOCK_70, BLOCK_M10, BLOCK_P40) for k, p in enumerate(blk)}
BLOCK_MIV = [f"B{i:02d}" for i in range(27, 31)]      # fixed depth + voltage steps (mechano-IV)
LOCK_TOL_UM = 0.15          # Analysis 5: episode depth must match the locked I50 depth within this
COMMON_X_UM = 7.0           # repeatability: amplitude compared at this depth (in 1-7, 3-8, 4-8 um ranges)


# ============================================================================
# condition / folder handling
# ============================================================================
def condition_from_folder(folder):
    """Map folder suffix -> canonical condition label. Returns (label, note)."""
    tag = os.path.basename(os.path.normpath(folder))
    m = re.match(r"^[A-Za-z]+\d{6}_(\d+)_(.+)$", tag)
    if not m:
        return None, f"folder name {tag!r} does not follow JM26XXXX_<exp#>_<condition>"
    cond = m.group(2)
    if cond == "P1":
        return "P1", ""
    if cond in ("P1_T16-C",):
        return "P1_T16-C", ""
    if re.fullmatch(r"P1[_-]T(M)?16F?-C", cond):
        return "P1_T16-C", (f"folder condition string {cond!r} differs from the doc's 'P1_T16-C'; "
                            "treated as P1 + PIEZO1-IRES2-EGFP + TMEM16F-M522K-mScarlet")
    return cond, f"unrecognised condition string {cond!r}"


def load_cell_stats(folder):
    p = os.path.join(folder, "cell_stats.csv")
    if not os.path.exists(p):
        return None, ["cell_stats.csv missing"]
    cs = pd.read_csv(p, encoding="utf-8-sig")
    notes = []
    expected = ["cell_id", "Cm_pF", "Rs_MOhm", "Ileak_nA", "CTCF_EGFP", "mean_cell_EGFP", "mean_bg_EGFP",
                "exp_time_EGFP_ms", "CTCF_mScarlet", "mean_cell_mScarlet", "mean_bg_mScarlet", "exp_time_mScarlet_ms"]
    if "exp_time_mScarlet" in cs.columns and "exp_time_mScarlet_ms" not in cs.columns:
        cs = cs.rename(columns={"exp_time_mScarlet": "exp_time_mScarlet_ms"})
        notes.append("cell_stats.csv column 'exp_time_mScarlet' (no _ms) read as exp_time_mScarlet_ms")
    missing = [c for c in expected if c not in cs.columns]
    if missing:
        notes.append(f"cell_stats.csv missing expected columns: {missing}")
    for fl in ("EGFP", "mScarlet"):
        try:
            cs[f"meanInt_{fl}"] = (cs[f"mean_cell_{fl}"] - cs[f"mean_bg_{fl}"]) / cs[f"exp_time_{fl}_ms"]
        except KeyError:
            cs[f"meanInt_{fl}"] = np.nan
    return cs.set_index("cell_id"), notes


# ============================================================================
# density I-X fit
# ============================================================================
def fit_density_ix(X, J, J_half):
    """|J| = c + A*exp(X/k). Returns dict(params, r2, X_at_half, slope_at_half, dof)."""
    X, J = np.asarray(X, float), np.asarray(J, float)
    out = {"n_points": len(X)}
    if len(X) < 3:
        out["error"] = "fewer than 3 points"
        return out
    span = max(X.max() - X.min(), 0.5)
    k0 = max(span / 3, 0.3)
    A0 = max(J.max(), 1e-3) / np.exp(X.max() / k0)
    try:
        p, _ = optimize.curve_fit(sp.expgrowth, X, J, p0=[A0, k0, 0],
                                  bounds=([0, 0.05, -np.inf], [np.inf, 50, np.inf]), maxfev=40000)
    except Exception as ex:  # noqa: BLE001
        out["error"] = str(ex)
        return out
    r = J - sp.expgrowth(X, *p)
    ss = np.sum((J - J.mean()) ** 2)
    out.update(A=p[0], k=p[1], c=p[2], r2=1 - np.sum(r ** 2) / ss if ss > 0 else np.nan, dof=len(X) - 3)
    if np.isfinite(J_half):
        out.update({kk.replace("pA_per_um", "per_um"): v
                    for kk, v in sp._eval_half(sp.expgrowth, sp.expgrowth_slope, p, X, J_half).items()})
    return out


# ============================================================================
# correlation stats
# ============================================================================
def corr_stats(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    out = dict(n=n, pearson_r=np.nan, r2=np.nan, pearson_p=np.nan, spearman_rho=np.nan, spearman_p=np.nan,
               r_ci95=(np.nan, np.nan))
    if n < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return out
    r, p = stats.pearsonr(x, y)
    rho, ps = stats.spearmanr(x, y)
    # with n = 3 a perfect rank order gives Spearman p = 0 from scipy, which is meaningless -> need n >= 4
    out.update(pearson_r=r, r2=r * r, pearson_p=p, spearman_rho=rho, spearman_p=ps if n >= 4 else np.nan)
    if n >= 4 and abs(r) < 1:
        z, se = math.atanh(r), 1 / math.sqrt(n - 3)
        out["r_ci95"] = (math.tanh(z - 1.96 * se), math.tanh(z + 1.96 * se))
    return out


def stats_text(s):
    if s["n"] < 3:
        return f"n = {s['n']}: too few points for statistics"
    ci = s["r_ci95"]
    ci_s = f" [95% CI {ci[0]:.2f}, {ci[1]:.2f}]" if np.isfinite(ci[0]) else " (CI needs n>=4)"
    return (f"n = {s['n']}   Pearson r = {s['pearson_r']:.2f}{ci_s}, r² = {s['r2']:.2f}, p = {s['pearson_p']:.3f}\n"
            f"Spearman ρ = {s['spearman_rho']:.2f}, p = " + (f"{s['spearman_p']:.3f}" if np.isfinite(s['spearman_p'])
                                                              else "n/a (n<4)"))


# ============================================================================
# per-cell assembly
# ============================================================================
def _stiff(results, names):
    return [results[n] for n in names if results[n]["kind"] == "stiff_probe"]


def assemble_cells(run, condition, cs, cs_notes):
    """One row per cell + per-cell detail objects used by the figures."""
    results, summ = run["results"], run["summary"]
    rows, detail, b05_rows, xval_rows = [], {}, [], []
    for cell in sorted(summ.cell.unique()):
        s = summ[summ.cell == cell].sort_values("rec")
        names = list(s.recording)
        flags = []
        row = dict(condition=condition, folder=os.path.basename(run["outroot"]), cell=int(cell),
                   prefix_postfix="post-fix (>= 2026-11-19)" if not s.vm_x100_correction.iloc[0] else "PRE-FIX")
        # ---- cell_stats ----------------------------------------------------
        st = cs.loc[cell] if (cs is not None and cell in cs.index) else None
        for col in ("Cm_pF", "Rs_MOhm", "Rp_MOhm", "Ileak_nA", "CTCF_EGFP", "CTCF_mScarlet", "meanInt_EGFP", "meanInt_mScarlet"):
            row[col] = float(st[col]) if (st is not None and col in st.index and pd.notna(st[col])) else np.nan
        if st is None:
            flags.append("cell not in cell_stats.csv (no Cm -> no density)")
        row["Ileak_pass"] = bool(row["Ileak_nA"] < ILEAK_MAX_NA) if np.isfinite(row["Ileak_nA"]) else None
        if row["Ileak_pass"] is False:
            flags.append(f"Ileak {row['Ileak_nA']:.2f} nA >= {ILEAK_MAX_NA} nA criterion (recording_sequence.md)")
        Cm = row["Cm_pF"]

        prot = dict(zip(s.recording, s.protocol_csv))
        b05 = [n for n in names if prot[n] == "B05"]
        b70 = [n for n in names if prot[n] in BLOCK_70]
        bm10 = [n for n in names if prot[n] in BLOCK_M10]
        bp40 = [n for n in names if prot[n] in BLOCK_P40]
        row["recordings"] = ", ".join(names)
        row["n_A01"] = int(sum(prot[n] == "A01" for n in names))

        # ---- Analysis 1: Xthresh from FIRST B05 ------------------------------
        b05_ok = _stiff(results, b05)
        for d in b05_ok:
            m = d["res"].metrics
            b05_rows.append(dict(condition=condition, cell=cell, recording=d["rec"].name,
                                 time=d["rec"].start_time.strftime("%H:%M:%S"),
                                 X_range=f"{m['X_first_um']:.2f}-{m['X_last_um']:.2f}",
                                 n_valid=m["n_valid"], n_episodes=m["n_episodes"], n_responding=m["n_responding"],
                                 X_thresh_um=m.get("X_thresh_um"), Imax_pA=m.get("Imax_pA", np.nan),
                                 used_for_Xthresh=(d is b05_ok[0])))
        row["Xthresh_source"] = b05_ok[0]["rec"].name if b05_ok else None
        row["Xthresh_um"] = np.nan
        row["Xthresh_censored_gt_um"] = np.nan
        row["n_B05_recordings"] = len(b05_ok)
        thr_trace = None
        if not b05_ok:
            row["A1_included"], row["A1_reason"] = False, "no B05 recording"
        else:
            d = b05_ok[0]
            m, ep = d["res"].metrics, d["res"].episodes
            partial = m["n_valid"] < m["n_episodes"]
            if partial:
                lost = ep[~ep.valid].iloc[0]
                flags.append(f"Xthresh B05 {d['rec'].name} PARTIAL: seal lost/saturated from ep {int(lost.episode)} "
                             f"(X {lost.X_um:.2f} um)")
            if np.isfinite(m.get("X_thresh_um", np.nan)):
                row["Xthresh_um"] = m["X_thresh_um"]
                row["Xthresh_upper_bound"] = bool(m["X_thresh_episode"] == ep[ep.valid].episode.min())
                row["A1_included"] = True
                row["A1_reason"] = "threshold detected" + (" (before seal loss; partial B05)" if partial else "")
                thr_trace = dict(rec=d["rec"], res=d["res"], episode=int(m["X_thresh_episode"]))
            else:
                last_valid = float(ep[ep.valid].X_um.max()) if ep.valid.any() else np.nan
                row["Xthresh_censored_gt_um"] = last_valid
                row["A1_included"] = False
                row["A1_reason"] = (f"no current detected up to {last_valid:.2f} um in first B05 -> Xthresh > {last_valid:.2f} um "
                                    "(censored, not averaged)")
            if len(b05_ok) > 1:
                others = [f"{x['rec'].name}: " + (f"{x['res'].metrics['X_thresh_um']:.2f}"
                          if np.isfinite(x['res'].metrics.get('X_thresh_um', np.nan)) else "none")
                          for x in b05_ok[1:]]
                flags.append(f"{len(b05_ok)} B05 recordings; later B05 thresholds (not used): " + "; ".join(others))

        # ---- threshold cross-validation (recording_sequence.md) -------------
        op_thr, op_note, agent_bxx = np.nan, "", np.nan
        if b70:
            p0 = prot[b70[0]]
            st_um = START_UM[p0]
            # use the jcl parameter file's start depth if it names one
            pf = str(s[s.recording == b70[0]].jcl_parameter_file.iloc[0] or "")
            mv = re.search(r"_(\d+(?:\.\d+)?)-(\d+(?:\.\d+)?)um", pf)
            if mv:
                st_um = float(mv.group(1))
            op_thr = st_um + 1.0
            op_note = f"{b70[0]} starts {st_um:g} um" + (" (B12: operator threshold >= 5 um, lower bound)" if p0 == "B12" else "")
            bx = _stiff(results, b70[:1])
            if bx:
                agent_bxx = bx[0]["res"].metrics.get("X_thresh_um", np.nan)
        row["Xthresh_operator_implied_um"] = op_thr
        row["Xthresh_agent_on_BXX_um"] = agent_bxx
        xv = dict(condition=condition, cell=cell, agent_B05=row["Xthresh_um"],
                  agent_B05_censored_gt=row["Xthresh_censored_gt_um"], operator_implied=op_thr,
                  operator_note=op_note, agent_BXX=agent_bxx)
        msgs = []
        ref = row["Xthresh_um"]
        if np.isfinite(ref) and np.isfinite(op_thr):
            is_lb = b70 and prot[b70[0]] == "B12"
            if (not is_lb and abs(ref - op_thr) > 1.0) or (is_lb and ref < op_thr - 1.0):
                msgs.append(f"agent-B05 {ref:.2f} vs operator-implied {op_thr:.2f} um differ > 1 um")
        if np.isfinite(ref) and np.isfinite(agent_bxx) and abs(ref - agent_bxx) > 1.0:
            msgs.append(f"agent-B05 {ref:.2f} vs agent-BXX {agent_bxx:.2f} um differ > 1 um")
        xv["flag"] = "; ".join(msgs)
        xval_rows.append(xv)
        if msgs:
            flags.append("THRESHOLD CROSS-CHECK: " + "; ".join(msgs))

        # ---- I-X / I50 source -------------------------------------------------
        src, src_note = None, ""
        for n in b70:
            if results[n]["kind"] != "stiff_probe":
                src_note += f"{n} not analysable (see recording flags); "
                continue
            if results[n]["res"].metrics["n_responding"] >= MIN_STEPS:
                src = results[n]
                break
            src_note += f"{n} has only {results[n]['res'].metrics['n_responding']} responding episodes (< {MIN_STEPS}); "
        if src is None:
            for d in b05_ok:
                if d["res"].metrics["n_responding"] >= MIN_STEPS:
                    src = d
                    src_note += f"FALLBACK to B05 {d['rec'].name} (250 ms hold, same 8 um/ms ramp)"
                    break
        if not b70:
            src_note = "no B06-B12 file saved; " + src_note
        row["IX_source"] = src["rec"].name if src else None
        row["IX_source_note"] = src_note.strip("; ")
        if src_note and src:
            flags.append("IX source: " + row["IX_source_note"])
        for k in ("Imax_pA", "Imax_episode", "Imax_X_um", "I50_episode", "I50_X_um", "I50_peak_pA",
                  "I50_ttp_from_onset_ms", "I50_ttp_from_ramp_end_ms", "tau_decay_ms", "tau_fit_model",
                  "tau_single_r2", "n_responding"):
            row[k] = src["res"].metrics.get(k, np.nan) if src else np.nan
        row["IX_source_partial"] = bool(src and src["res"].metrics["n_valid"] < src["res"].metrics["n_episodes"])
        row["Imax_density_pA_per_pF"] = row["Imax_pA"] / Cm if (src and np.isfinite(Cm)) else np.nan
        row["I50_density_pA_per_pF"] = row["I50_peak_pA"] / Cm if (src and np.isfinite(Cm)) else np.nan
        dens = None
        if src is None:
            for a in ("A2", "A3", "A4"):
                row[f"{a}_included"], row[f"{a}_reason"] = False, ("no recording with >= 3 responding episodes: "
                                                                     + (row["IX_source_note"] or "none"))
        else:
            res = src["res"]
            ep = res.episodes
            v = ep[ep.valid]
            pol = -1.0 if res.metrics["polarity"] == "inward" else 1.0
            if np.isfinite(Cm):
                Jmag = pol * v.peak_pA.values / Cm
                J_half = abs(row["Imax_density_pA_per_pF"]) / 2
                fit = fit_density_ix(v.X_um.values, Jmag, J_half)
                dens = dict(X=v.X_um.values, J=Jmag, fit=fit, resp=v.responding.values, J_half=J_half)
                row["IXd_fit_form"] = "|J| = c + A*exp(X/k)"
                for k in ("A", "k", "c", "r2", "dof", "X_at_I50_um", "slope_at_I50_per_um"):
                    row[f"IXd_{k}"] = fit.get(k, np.nan)
                row["slope_at_I50_pA_per_pF_per_um"] = fit.get("slope_at_I50_per_um", np.nan)
                poor = ("error" in fit) or (fit.get("r2", 0) < 0.9)
                row["A2_included"] = bool(np.isfinite(row["slope_at_I50_pA_per_pF_per_um"]))
                row["A2_reason"] = ("fit ok" if not poor else f"POOR FIT (R² {fit.get('r2', np.nan):.2f})") if row["A2_included"] \
                    else f"density fit failed: {fit.get('error', 'no I50 crossing')}"
                if poor:
                    flags.append(f"density I-X fit poor/failed (R² {fit.get('r2', np.nan):.2f})")
            else:
                row["A2_included"], row["A2_reason"] = False, "no Cm -> no density"
            row["A3_included"] = bool(np.isfinite(row["I50_ttp_from_onset_ms"]))
            row["A3_reason"] = "I50 trace ok" if row["A3_included"] else "no I50 trace"
            row["A4_included"] = bool(np.isfinite(row["tau_decay_ms"]))
            row["A4_reason"] = f"tau fit {row['tau_fit_model']}" if row["A4_included"] else "tau fit failed"
            for a in ("A2", "A3", "A4"):
                if row[f"{a}_included"] and row["IX_source_partial"]:
                    row[f"{a}_reason"] += " | PARTIAL source (seal lost later; >=3 steps kept for daily analysis)"
                if row[f"{a}_included"] and src["rec"].protocol == "B05":
                    row[f"{a}_reason"] += " | from B05 fallback"
            m = res.metrics
            if m.get("I50_episode") == m.get("Imax_episode"):
                flags.append("I50 episode == Imax episode")
            last_resp = ep[ep.responding].iloc[-1] if ep.responding.any() else None
            after = ep[ep.episode > last_resp.episode] if last_resp is not None else ep.iloc[0:0]
            if last_resp is not None and len(after) and not after.valid.iloc[0]:
                flags.append(f"Imax ep {int(last_resp.episode)} is the LAST episode before seal loss -> its amplitude may "
                             "include seal breakdown; inspect")
        # ---- Analysis 5 -----------------------------------------------------
        # Depth is LOCKED to the -70 mV I50 depth; the same-depth episode of the -10 / +40 mV file is fitted.
        row["tau_m70_ms"] = row["tau_decay_ms"]
        a5_traces, a5_msgs = {}, []
        for lab, blk in (("m10", bm10), ("p40", bp40)):
            row[f"tau_{lab}_ms"] = np.nan
            row[f"A5_{lab}_source"] = None
            if not blk:
                continue
            if not (src is not None and np.isfinite(row.get("I50_X_um", np.nan))):
                a5_msgs.append(f"{lab}: no -70 mV I50 depth to lock to")
                continue
            xl = row["I50_X_um"]
            got = False
            for n in blk:
                d = results[n]
                if d["kind"] != "stiff_probe":
                    a5_msgs.append(f"{n}: not analysable")
                    continue
                ep = d["res"].episodes
                k = (ep.X_um - xl).abs()
                if not len(k) or k.min() > LOCK_TOL_UM:
                    a5_msgs.append(f"{n}: no episode at locked depth {xl:.2f} um (range {ep.X_um.min():.1f}-{ep.X_um.max():.1f})")
                    continue
                er = ep.loc[k.idxmin()]
                if not er.valid:
                    a5_msgs.append(f"{n}: locked-depth ep {int(er.episode)} ({er.X_um:.2f} um) excluded ({er.get('excluded_reason', 'QC')})")
                    continue
                if not er.responding:
                    a5_msgs.append(f"{n}: no current detected at locked depth ep {int(er.episode)}")
                    continue
                tf = sp.tau_for_episode(d["rec"], d["res"], int(er.episode))
                if tf is None or not np.isfinite(tf["tau_ms"]):
                    a5_msgs.append(f"{n}: tau fit failed at locked depth")
                    continue
                row[f"tau_{lab}_ms"] = tf["tau_ms"]
                row[f"A5_{lab}_source"] = f"{n} ep {tf['episode']} ({tf['X_um']:.2f} um, peak {tf['peak_pA']:.0f} pA, {tf['model']})"
                win = float(tf["t_ms"][-1]) if len(tf["t_ms"]) else np.nan
                if tf["tau_ms"] > win:
                    a5_msgs.append(f"{lab}: tau {tf['tau_ms']:.0f} ms exceeds the {win:.0f} ms fit window -> decay barely "
                                   "started; value is an extrapolation (read as 'tau >> window', i.e. ~non-inactivating)")
                a5_traces[lab] = dict(rec=d["rec"], res=d["res"], tf=tf)
                got = True
                break
            if not got:
                pass
        have = [lab for lab in ("m10", "p40") if np.isfinite(row[f"tau_{lab}_ms"])]
        row["A5_included"] = bool(have and np.isfinite(row["tau_m70_ms"]))
        if not (bm10 or bp40):
            row["A5_reason"] = "no B13-B19 (-10 mV) or B20-B26 (+40 mV) recording"
        elif row["A5_included"]:
            row["A5_reason"] = "locked-depth tau at -70 and " + " & ".join({"m10": "-10", "p40": "+40"}[x] + " mV" for x in have)
            if a5_msgs:
                row["A5_reason"] += " | " + "; ".join(a5_msgs)
        else:
            row["A5_reason"] = "; ".join(a5_msgs) or "no valid locked-depth trace"
        # ---- Rs voltage error at the largest current (Rs_comp = 0 %) ----------------
        row["Vrs_err_at_Imax_mV"] = (abs(row["Imax_pA"]) * row["Rs_MOhm"] / 1000.0
                                     if np.isfinite(row.get("Imax_pA", np.nan)) and np.isfinite(row["Rs_MOhm"]) else np.nan)
        if np.isfinite(row["Vrs_err_at_Imax_mV"]) and row["Vrs_err_at_Imax_mV"] > 10:
            flags.append(f"uncompensated Rs {row['Rs_MOhm']:.0f} MOhm x Imax {abs(row['Imax_pA'])/1000:.1f} nA = "
                         f"{row['Vrs_err_at_Imax_mV']:.0f} mV voltage error at the peak (cell far from -70 mV)")
        # ---- mechano-IV (B27-B30) --------------------------------------------------
        miv = [n for n in names if results[n]["kind"] == "mechano_iv"]
        row["mechIV_recordings"] = ", ".join(miv)
        if miv:
            d = results[miv[0]]
            mm, tb = d["res"].metrics, d["res"].table
            row["mechIV_source"] = miv[0]
            row["mechIV_X_um"] = mm["X_um_fixed"]
            row["mechIV_Erev_iso_mV"] = mm["Erev_iso_mV"]
            row["mechIV_Erev_peak_mV"] = mm["Erev_peak_mV"]
            row["mechIV_rect_p80_m80"] = mm["rect_ratio_iso_p80_over_m80"]
            row["mechIV_iso_m80_pA"] = mm["iso_at_m80_pA"]
            # Rs-corrected Erev: V_true = V_cmd - I_total * Rs (I_total = pre-probe baseline + MA current)
            if np.isfinite(row["Rs_MOhm"]):
                vc = tb.V_mV - (tb.baseline_pA + tb.iso_pA) * row["Rs_MOhm"] / 1000.0
                er = mechano_iv._erev(vc.values, tb.iso_pA.values)
                row["mechIV_Erev_iso_Rscorr_mV"] = min(er, key=abs) if er else np.nan
            else:
                row["mechIV_Erev_iso_Rscorr_mV"] = np.nan
            if len(miv) > 1:
                flags.append(f"{len(miv)} mechano-IV files; first used")
        row["A5_flags"] = "; ".join(a5_msgs)
        row["flags"] = " | ".join(flags)
        rows.append(row)
        detail[cell] = dict(src=src, dens=dens, thr=thr_trace, row=row, a5=a5_traces)
    return rows, detail, b05_rows, xval_rows


# ============================================================================
# figures
# ============================================================================
def _save(fig, pf, figdir, stem):
    svg = os.path.join(figdir, f"{stem}.svg")
    fig.savefig(svg, bbox_inches="tight")
    if os.environ.get("JCLAMP_PREVIEW_DIR"):   # optional raster previews for quick review
        fig.savefig(os.path.join(os.environ["JCLAMP_PREVIEW_DIR"], f"{stem}.png"), dpi=70, bbox_inches="tight")
    plt.close(fig)
    html = None
    if pf is not None:
        html = os.path.join(figdir, f"{stem}.html")
        _write_html(pf, html)
    return svg, html


def bar_figure(C, col, ylabel, title, figdir, stem, note=""):
    """Bar = mean, error = SEM, dots = cells (hollow = Ileak criterion failed)."""
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    pf = go.Figure()
    rng = np.random.default_rng(0)
    for i, cond in enumerate(COND_ORDER):
        d = C[(C.condition == cond) & C[col].notna()]
        vals = d[col].values.astype(float)
        c = COND_COLORS[cond]
        n = len(vals)
        if n:
            mu = vals.mean()
            sem = vals.std(ddof=1) / np.sqrt(n) if n > 1 else np.nan
            ax.bar(i, mu, width=0.6, color=c, alpha=0.35, edgecolor=c, lw=1)
            if n > 1:
                ax.errorbar(i, mu, yerr=sem, color=INK, capsize=5, lw=1.2)
            jit = rng.uniform(-0.12, 0.12, n)
            ok = d.Ileak_pass.fillna(False).values.astype(bool)
            ax.scatter(i + jit[ok], vals[ok], s=34, color=c, edgecolor=INK, lw=0.7, zorder=5)
            ax.scatter(i + jit[~ok], vals[~ok], s=34, facecolor="white", edgecolor=c, lw=1.2, zorder=5)
            for xj, yv, cl in zip(i + jit, vals, d.cell):
                ax.annotate(f"c{cl}", (xj, yv), xytext=(5, 0), textcoords="offset points", fontsize=6.5,
                            color=INK2, va="center")
            pf.add_trace(go.Bar(x=[cond], y=[mu], marker_color=c, opacity=0.4, name=f"{cond} mean",
                                error_y=dict(array=[sem if n > 1 else 0]), showlegend=False))
            pf.add_trace(go.Scatter(x=[cond] * n, y=vals, mode="markers", name=cond,
                                    marker=dict(size=10, color=[c if o else "white" for o in ok],
                                                line=dict(color=c, width=2)),
                                    customdata=np.c_[d.cell, d.Ileak_nA],
                                    hovertemplate="cell %{customdata[0]}: %{y:.3g}<br>Ileak %{customdata[1]} nA<extra></extra>"))
        ax.text(i, ax.get_ylim()[0], f"n = {n}", ha="center", va="bottom", fontsize=8, color=INK)
    ax.set_xticks(range(len(COND_ORDER)), COND_ORDER)
    ax.set_xlim(-0.6, len(COND_ORDER) - 0.4)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.axhline(0, color=INK2, lw=0.5)
    foot = "bar = mean, error = SEM, dot = cell; hollow = Ileak ≥ 0.05 nA" + (f"\n{note}" if note else "")
    ax.text(0, -0.16, foot, transform=ax.transAxes, fontsize=6.5, color=INK2, va="top")
    pf.update_layout(title=title, yaxis_title=ylabel, height=500, width=520, showlegend=False)
    return _save(fig, pf, figdir, stem)


def trace_overlay(D, C, kind, figdir, stem, title):
    """kind = 'thr' (threshold episode, Analysis 1) or 'i50' (I50 episode + decay fit, Analyses 3/4)."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), sharey=False)
    pf = make_subplots(rows=1, cols=2, subplot_titles=COND_ORDER)
    for j, cond in enumerate(COND_ORDER):
        ax = axes[j]
        cells = [c for c in C[C.condition == cond].cell]
        k = 0
        ylo, yhi = -20.0, 20.0
        for cell in cells:
            det = D[(cond, cell)]
            if kind == "thr":
                if det["thr"] is None:
                    continue
                R, res, epn = det["thr"]["rec"], det["thr"]["res"], det["thr"]["episode"]
            else:
                if det["src"] is None or not np.isfinite(det["row"]["I50_ttp_from_onset_ms"]):
                    continue
                R, res = det["src"]["rec"], det["src"]["res"]
                epn = int(res.metrics["I50_episode"])
            r = res.episodes.iloc[epn - 1]
            t_rel = R.t * 1e3 - r.t_onset_ms
            y = res.filtered_pA[epn - 1]
            col = _cell_color(cond, k)
            lab = f"c{cell} {R.name} ep{epn} X={r.X_um:.2f}µm"
            ax.plot(t_rel, R.current_pA[epn - 1] - r.baseline_mean_pA, lw=0.3, color=col, alpha=0.35)
            ax.plot(t_rel, y, lw=1.0, color=col, label=lab)
            vis = (t_rel > 2.5) & (t_rel < (60 if kind == "i50" else 40))
            ylo, yhi = min(ylo, float(np.nanmin(y[vis]))), max(yhi, float(np.nanmax(y[vis])))
            ax.plot(r.t_peak_ms - r.t_onset_ms, r.peak_pA, "o", ms=5, mfc="white", mec=col, mew=1.2, zorder=6)
            if kind == "thr":
                ax.axhline(-r.thr_pA, color=col, lw=0.5, ls=":")
            pf.add_trace(go.Scattergl(x=t_rel.astype(np.float32), y=y.astype(np.float32), name=lab,
                                      line=dict(color=col, width=1.2)), 1, j + 1)
            pf.add_trace(go.Scatter(x=[r.t_peak_ms - r.t_onset_ms], y=[r.peak_pA], mode="markers", showlegend=False,
                                    marker=dict(size=9, color="white", line=dict(color=col, width=2)),
                                    hovertemplate=f"{lab}<br>peak %{{y:.0f}} pA at %{{x:.2f}} ms<extra></extra>"), 1, j + 1)
            if kind == "i50" and res.tau_fit is not None:
                tf = res.tau_fit
                fit = tf["fit"]
                tt = tf["t_ms"]
                if fit["choice"] == "single":
                    s_ = fit["single"]; yf = sp._exp1(tt, s_["A"], s_["tau"], s_["C"])
                elif fit["choice"] == "double":
                    d_ = fit["double"]; yf = sp._exp2(tt, d_["A1"], d_["tau1"], d_["A2"], d_["tau2"], d_["C"])
                else:
                    yf = None
                if yf is not None:
                    xx = tt + tf["t0_ms"] - r.t_onset_ms
                    ax.plot(xx, tf["pol"] * yf, color=INK, lw=1.0, ls="--")
                    pf.add_trace(go.Scatter(x=xx, y=tf["pol"] * yf, mode="lines", showlegend=False,
                                            line=dict(color=INK, width=1.5, dash="dash"),
                                            hovertemplate=f"{lab} fit, tau {fit['tau_ms']:.2f} ms<extra></extra>"), 1, j + 1)
                    ax.annotate(f"τ {fit['tau_ms']:.1f} ms", (xx[min(len(xx) - 1, int(len(xx) * 0.15))],
                                tf["pol"] * yf[min(len(xx) - 1, int(len(xx) * 0.15))]), fontsize=7, color=col,
                                xytext=(6, -4), textcoords="offset points")
            k += 1
        ax.axvspan(-0.1, 2.5, color=INK2, alpha=0.10, lw=0)
        pad = 0.15 * (yhi - ylo)
        ax.set_ylim(ylo - pad, yhi + pad)
        ax.axhline(0, color=INK2, lw=0.5)
        ax.set_xlim(-3, 60 if kind == "i50" else 40)
        ax.set_xlabel("Time from stimulus onset (ms)")
        ax.set_ylabel("Current (pA, baseline-subtracted)")
        ax.set_title(f"{cond}")
        if k:
            ax.legend(fontsize=6.5, loc="lower right")
        else:
            ax.text(0.5, 0.5, "no cells", transform=ax.transAxes, ha="center", color=INK2)
        pf.update_xaxes(title_text="Time from stimulus onset (ms)", range=[-3, 60 if kind == "i50" else 40], row=1, col=j + 1)
        pf.update_yaxes(title_text="Current (pA)", row=1, col=j + 1)
    sub = ("thin = raw, bold = 2 kHz low-pass, dotted = each cell's 3-SD threshold; grey band ≈ ramp-artifact blank"
           if kind == "thr" else "thin = raw, bold = 2 kHz low-pass, dashed = decay fit; grey band ≈ ramp-artifact blank")
    fig.suptitle(f"{title}\n{sub}", fontsize=9)
    fig.tight_layout()
    pf.update_layout(title=title, height=550)
    return _save(fig, pf, figdir, stem)


def _cell_color(cond, k):
    if cond == "P1":
        pal = ["#0e3d7e", "#257de0", "#6aabf1", "#1757ac", "#84b9f3"]
    else:
        pal = ["#a8410c", "#f47230", "#f9a77a", "#d0570f", "#fbc7a6"]
    return pal[k % len(pal)]


def ix_overlay(D, C, pooled, figdir, stem, day):
    """Analysis 2 overlay: per-cell density fits (translucent) + bold pooled fit per condition."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6))
    pf = make_subplots(rows=1, cols=2, subplot_titles=("Density I-X fits", "Mean ± SEM (0.5 µm bins)"))
    for cond in COND_ORDER:
        c = COND_COLORS[cond]
        pts = []
        for cell in C[C.condition == cond].cell:
            dens = D[(cond, cell)]["dens"]
            if dens is None:
                continue
            X, J, fit = dens["X"], dens["J"], dens["fit"]
            a1.plot(X, J, "o", ms=3, color=c, alpha=0.45)
            pf.add_trace(go.Scatter(x=X, y=J, mode="markers", marker=dict(color=c, size=6, opacity=0.5),
                                    name=f"{cond} c{cell} points", legendgroup=cond, showlegend=False), 1, 1)
            if "A" in fit:
                xx = np.linspace(X.min(), X.max(), 200)
                yy = sp.expgrowth(xx, fit["A"], fit["k"], fit["c"])
                a1.plot(xx, yy, color=c, lw=1.0, alpha=0.4)
                pf.add_trace(go.Scatter(x=xx, y=yy, mode="lines", line=dict(color=c, width=1.5), opacity=0.4,
                                        name=f"{cond} c{cell} fit", legendgroup=cond), 1, 1)
                if np.isfinite(fit.get("X_at_I50_um", np.nan)):
                    a1.plot(fit["X_at_I50_um"], dens["J_half"], "D", ms=4, color=c, alpha=0.7)
                a1.annotate(f"c{cell}", (X.max(), yy[-1]), xytext=(3, 0), textcoords="offset points", fontsize=6.5,
                            color=c)
            for x, j in zip(X, J):
                pts.append(dict(X=round(x * 2) / 2, J=j, cell=cell))
        pfit = pooled.get(cond)
        if pfit and "A" in pfit:
            xx = np.linspace(pfit["xmin"], pfit["xmax"], 200)
            yy = sp.expgrowth(xx, pfit["A"], pfit["k"], pfit["c"])
            a1.plot(xx, yy, color=c, lw=2.8, label=f"{cond} pooled fit (n={pfit['n_cells']} cells, R² {pfit['r2']:.2f})")
            pf.add_trace(go.Scatter(x=xx, y=yy, mode="lines", line=dict(color=c, width=4),
                                    name=f"{cond} pooled fit (n={pfit['n_cells']})", legendgroup=cond), 1, 1)
        P = pd.DataFrame(pts)
        if len(P):
            g = P.groupby("X").J
            M = pd.DataFrame(dict(mean=g.mean(), sem=g.sem(), n=g.count())).reset_index()
            a2.errorbar(M.X, M["mean"], yerr=M["sem"], color=c, marker="o", ms=4, lw=1.5, capsize=2, label=cond)
            for _, r in M.iterrows():
                a2.annotate(f"{int(r.n)}", (r.X, r["mean"]), xytext=(0, 5), textcoords="offset points", fontsize=6,
                            ha="center", color=c)
            pf.add_trace(go.Scatter(x=M.X, y=M["mean"], error_y=dict(array=M["sem"].fillna(0)), mode="lines+markers",
                                    line=dict(color=c, width=2), name=f"{cond} mean ± SEM", customdata=M.n,
                                    hovertemplate="X=%{x} µm: %{y:.1f} pA/pF (n=%{customdata})<extra></extra>"), 1, 2)
    for a in (a1, a2):
        a.set_xlabel("Indentation depth X (µm)")
        a.set_ylabel("|Peak current density| (pA/pF)")
        a.axhline(0, color=INK2, lw=0.5)
        a.legend(fontsize=7, loc="upper left")
    a1.set_title("Density I-X: thin = cell fit, bold = pooled fit\n|J| = c + A·exp(X/k) (provisional); ◆ = I50 point")
    a2.set_title(f"{day} daily mean density I-X per condition\n(numbers = cells per bin; SEM blank when n = 1)")
    fig.tight_layout()
    pf.update_xaxes(title_text="Indentation depth X (µm)")
    pf.update_yaxes(title_text="|Peak current density| (pA/pF)")
    pf.update_layout(title=f"{day} — normalised (density) I-X", height=550)
    return _save(fig, pf, figdir, stem)


CORRS = [
    ("meanInt", "Imax_density_abs", "Mean bg-corrected intensity (a.u./ms)", "|Max current density| (pA/pF)",
     "Expression vs max current density (size-controlled)"),
    ("CTCF", "Imax_abs", "CTCF (a.u./ms)", "|Max current| (pA)", "CTCF vs max current (raw totals)"),
    ("meanInt", "Xthresh_um", "Mean bg-corrected intensity (a.u./ms)", "X-threshold (µm)",
     "Expression vs X-threshold"),
    ("meanInt", "Cm_pF", "Mean bg-corrected intensity (a.u./ms)", "Cm (pF)", "Size check: intensity vs Cm"),
]
PANELS = [("P1", "EGFP"), ("P1_T16-C", "EGFP"), ("P1_T16-C", "mScarlet")]


def correlation_figure(C, figdir, stem):
    C = C.copy()
    C["Imax_density_abs"] = C.Imax_density_pA_per_pF.abs()
    C["Imax_abs"] = C.Imax_pA.abs()
    srows = []
    fig, axes = plt.subplots(len(CORRS), len(PANELS), figsize=(13, 4.0 * len(CORRS)),
                             gridspec_kw=dict(hspace=0.75, wspace=0.3))
    pf = make_subplots(rows=len(CORRS), cols=len(PANELS), horizontal_spacing=0.07, vertical_spacing=0.07,
                       subplot_titles=[f"{cn} · {fl}" for _ in CORRS for cn, fl in PANELS])
    for i, (xk, yk, xl, yl, ttl) in enumerate(CORRS):
        for j, (cond, fl) in enumerate(PANELS):
            ax = axes[i, j]
            d = C[C.condition == cond]
            xcol = f"{xk}_{fl}"
            x, y = d[xcol].values.astype(float), d[yk].values.astype(float)
            s = corr_stats(x, y)
            srows.append(dict(correlation=ttl, condition=cond, fluorophore=fl, x=xcol, y=yk, **{
                k: (v if k != "r_ci95" else f"{v[0]:.2f}..{v[1]:.2f}") for k, v in s.items()}))
            c = COND_COLORS[cond] if fl == "EGFP" else "#c0392b"
            ok = d.Ileak_pass.fillna(False).values.astype(bool)
            fin = np.isfinite(x) & np.isfinite(y)
            ax.scatter(x[ok & fin], y[ok & fin], s=40, color=c, edgecolor=INK, lw=0.7, zorder=5)
            ax.scatter(x[~ok & fin], y[~ok & fin], s=40, facecolor="white", edgecolor=c, lw=1.3, zorder=5)
            for xv, yv, cl in zip(x[fin], y[fin], d.cell.values[fin]):
                ax.annotate(f"c{cl}", (xv, yv), xytext=(5, 3), textcoords="offset points", fontsize=7, color=INK2)
            if s["n"] >= 3 and np.isfinite(s["pearson_r"]):
                b, a = np.polyfit(x[fin], y[fin], 1)
                xx = np.linspace(np.nanmin(x[fin]), np.nanmax(x[fin]), 20)
                ax.plot(xx, a + b * xx, color=c, lw=0.8, ls="--")
            ax.text(0.0, -0.30, stats_text(s), transform=ax.transAxes, fontsize=6.5, va="top", color=INK)
            if not fin.any():
                ax.text(0.5, 0.5, "no data", transform=ax.transAxes, ha="center", color=INK2)
            ax.set_xlabel(xl.replace("intensity", f"{fl} intensity").replace("CTCF", f"CTCF {fl}"), fontsize=8)
            ax.set_ylabel(yl, fontsize=8)
            ax.set_title(f"{ttl}\n{cond} · {fl}", fontsize=8.5)
            ax.ticklabel_format(axis="x", style="sci", scilimits=(-3, 4))
            pf.add_trace(go.Scatter(x=x[fin], y=y[fin], mode="markers+text", text=[f"c{v}" for v in d.cell.values[fin]],
                                    textposition="top right", showlegend=False,
                                    marker=dict(size=10, color=[c if o else "white" for o in ok[fin]],
                                                line=dict(color=c, width=2)),
                                    hovertemplate=f"{xcol}=%{{x:.4g}}<br>{yk}=%{{y:.4g}}<extra>{stats_text(s).replace(chr(10), '<br>')}</extra>"),
                         i + 1, j + 1)
            pf.update_xaxes(title_text=xcol, row=i + 1, col=j + 1)
            pf.update_yaxes(title_text=yl, row=i + 1, col=j + 1)
    fig.suptitle("Analysis 0 / 1 correlations — PRELIMINARY (tiny n). Hollow = Ileak ≥ 0.05 nA. "
                 "EGFP = IRES2 (indirect PIEZO1 proxy); mScarlet = TMEM16F-M522K fusion (direct).", fontsize=9, y=0.995)
    pf.update_layout(height=330 * len(CORRS), width=1300, title="Fluorescence vs function correlations (preliminary)")
    svg, html = _save(fig, pf, figdir, stem)
    return svg, html, pd.DataFrame(srows)


# ---- A01 dialysis overlay (docs/experiment1_dialysis.md style) -------------
def _load_iv_helpers(repo_root):
    spec = importlib.util.spec_from_file_location("prelim_iv_overlay",
                                                  os.path.join(repo_root, "scripts", "prelim_iv_overlay.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def a01_overlays(day_runs, repo_root, figdir):
    """One figure per cell: every A01 IV, darker = later (Exp-1 doc rule), Erev dotted."""
    h = _load_iv_helpers(repo_root)
    import matplotlib
    rows, figs = [], []
    for cond, run in day_runs.items():
        for cell in sorted(run["summary"].cell.unique()):
            recs = [d["rec"] for d in run["results"].values() if d["rec"].cell == cell]
            t0 = min(R.start_time for R in recs)
            a01 = sorted([R for R in recs if R.protocol == "A01"], key=lambda R: R.start_time)
            if not a01:
                continue
            curves = []
            for R in a01:
                tab, t_on, hold = h.steady_state_iv(R)
                erev, nc = h.erev_interp(tab.V_mV.values, tab.I_pA.values)
                el = (R.start_time - t0).total_seconds()
                curves.append((R, tab, erev, el))
                rows.append(dict(condition=cond, cell=cell, recording=R.name, elapsed_s=el, Erev_mV=erev,
                                 n_zero_crossings=nc, holding_mV=round(hold, 1)))
            norm = matplotlib.colors.Normalize(0, max(max(c[3] for c in curves), 1))
            fig, ax = plt.subplots(figsize=(6.4, 4.6))
            pf = go.Figure()
            for R, tab, erev, el in curves:
                col = h.TIME_CMAP(norm(el))
                ax.plot(tab.V_mV, tab.I_pA / 1e3, "-o", lw=1, ms=3, color=col,
                        label=f"{R.name}  {el/60:.1f} min  Erev {erev:.1f} mV")
                if np.isfinite(erev):
                    ax.plot(erev, 0, "o", ms=7, mfc=col, mec="k", zorder=5)
                rgb = "rgb(%d,%d,%d)" % tuple(int(255 * v) for v in col[:3])
                pf.add_trace(go.Scatter(x=tab.V_mV, y=tab.I_pA / 1e3, mode="lines+markers", line=dict(color=rgb),
                                        name=f"{R.name} ({el/60:.1f} min, Erev {erev:.1f} mV)"))
                if np.isfinite(erev):
                    pf.add_trace(go.Scatter(x=[erev], y=[0], mode="markers", showlegend=False,
                                            marker=dict(size=10, color=rgb, line=dict(color="black", width=1))))
            sm = plt.cm.ScalarMappable(norm=norm, cmap=h.TIME_CMAP)
            fig.colorbar(sm, ax=ax, label="Elapsed since cell's first recording (s)")
            ax.axhline(0, color=INK2, lw=0.6); ax.axvline(0, color=INK2, lw=0.6)
            ax.set_xlabel("Membrane voltage (mV, command/LJP-uncorrected)")
            ax.set_ylabel("Steady-state current (nA), 45-55 ms into step")
            ax.set_title(f"{cond} cell {cell} — A01 IV over time (darker = later)")
            ax.legend(fontsize=6.5, loc="upper left")
            fig.tight_layout()
            pf.add_hline(y=0, line_color="gray", line_width=0.6); pf.add_vline(x=0, line_color="gray", line_width=0.6)
            pf.update_layout(title=f"{cond} cell {cell} — A01 IV over time (darker = later)",
                             xaxis_title="Vm (mV, LJP-uncorrected)", yaxis_title="Steady-state current (nA)", height=500)
            stem = f"A01_overlay_{cond}_cell{cell}"
            svg, html = _save(fig, pf, figdir, stem)
            figs.append(dict(condition=cond, cell=cell, svg=svg, html=html))
    return pd.DataFrame(rows), figs


# ============================================================================
# driver
# ============================================================================
def a5_figure(C, D, figdir, stem):
    """Analysis 5: left = tau per condition x voltage (bars = mean, dots = cells, lines join a cell's voltages);
    right = locked-depth traces per A5 cell, each normalised to its own peak (same depth at every voltage)."""
    volts = [("tau_m70_ms", -70), ("tau_m10_ms", -10), ("tau_p40_ms", 40)]
    fig, (ax, axT) = plt.subplots(1, 2, figsize=(11.5, 4.3), gridspec_kw=dict(width_ratios=[1, 1.2]))
    pf = make_subplots(rows=1, cols=2, subplot_titles=("τ vs holding voltage", "Locked-depth traces (normalised)"))
    A = C[C.A5_included.fillna(False).astype(bool)]
    for i, cond in enumerate(COND_ORDER):
        c = COND_COLORS[cond]
        for j, (col, v) in enumerate(volts):
            x = i * 4 + j
            vals = A[A.condition == cond][col].dropna().values
            if len(vals):
                ax.bar(x, vals.mean(), width=0.7, color=c, alpha=0.2 + 0.25 * j, edgecolor=c)
                if len(vals) > 1:
                    ax.errorbar(x, vals.mean(), yerr=vals.std(ddof=1) / np.sqrt(len(vals)), color=INK, capsize=4)
            ax.text(x, 0, f"n={len(vals)}", ha="center", va="bottom", fontsize=6.5)
        for _, r in A[A.condition == cond].iterrows():
            xs = [i * 4 + j for j, (col, v) in enumerate(volts) if np.isfinite(r[col])]
            ys = [r[col] for col, v in volts if np.isfinite(r[col])]
            ax.plot(xs, ys, "-o", color=c, ms=5, lw=0.8, mfc=c if r.Ileak_pass else "white")
            ax.annotate(f"c{r.cell}", (xs[-1], ys[-1]), xytext=(4, 0), textcoords="offset points", fontsize=6.5)
            pf.add_trace(go.Scatter(x=[f"{cond} {v:+d}" for col, v in volts if np.isfinite(r[col])], y=ys,
                                    mode="lines+markers", name=f"{cond} c{r.cell}", line=dict(color=c)), 1, 1)
    ax.set_xticks([i * 4 + j for i in range(len(COND_ORDER)) for j in range(3)],
                  [f"{v:+d}\n{cond if j == 1 else ''}" for cond in COND_ORDER for j, (col, v) in enumerate(volts)], fontsize=7)
    ax.set_ylabel("Inactivation τ (ms)")
    tv = A[[c for c, _ in volts]].values.astype(float)
    if np.isfinite(tv).sum() and np.nanmax(tv) / max(np.nanmin(tv), 1e-3) > 20:
        ax.set_yscale("log"); ax.set_ylabel("Inactivation τ (ms, log scale)")
    ax.set_title("Analysis 5: τ at the locked -70 mV I50 depth")
    ls = {"m70": "-", "m10": ":", "p40": "--"}
    for k, (key, d) in enumerate(D.items()):
        r = d["row"]
        if not r.get("A5_included"):
            continue
        c = COND_COLORS.get(r["condition"], INK2)
        tr = {}
        if d["src"] is not None and np.isfinite(r.get("I50_episode", np.nan)):
            tr["m70"] = dict(rec=d["src"]["rec"], res=d["src"]["res"],
                             tf=sp.tau_for_episode(d["src"]["rec"], d["src"]["res"], int(r["I50_episode"])))
        tr.update(d.get("a5", {}))
        for lab, x in tr.items():
            rec, res, tf = x["rec"], x["res"], x["tf"]
            e = tf["episode"] - 1
            on = res.episodes.set_index("episode").loc[tf["episode"]].t_onset_ms
            tt = rec.t * 1e3 - on
            vis = (tt > 2.5) & (tt < 150)
            y = res.filtered_pA[e][vis] / abs(tf["peak_pA"])
            name = f"{r['condition']} c{r['cell']} {dict(m70='-70', m10='-10', p40='+40')[lab]} mV ({rec.name}, τ {tf['tau_ms']:.1f} ms)"
            axT.plot(tt[vis], y, ls[lab], color=c, lw=0.9, label=name)
            pf.add_trace(go.Scattergl(x=tt[vis], y=y, name=name, line=dict(color=c, width=1,
                         dash={"m70": "solid", "m10": "dot", "p40": "dash"}[lab])), 1, 2)
    axT.axhline(0, color=INK2, lw=0.5)
    axT.set_xlabel("Time from stimulus onset (ms)"); axT.set_ylabel("I / |peak|")
    axT.legend(fontsize=6.5)
    axT.set_title("Same depth at each voltage; solid -70, dotted -10, dashed +40 mV")
    fig.tight_layout()
    pf.update_layout(height=480, title="Analysis 5: tau vs holding voltage")
    return _save(fig, pf, figdir, stem)


def repeatability(run, condition, cs):
    """One row per -70 mV stiff-probe recording (B01-B12), in acquisition order, so repeated
    recordings on the SAME cell show within-cell (re-test) variability vs between-cell variability.
    Amplitude is compared at a COMMON depth (COMMON_X_UM) because protocol ranges differ (1-7 vs 3-8 um)."""
    rows = []
    for name, d in run["results"].items():
        if d["kind"] != "stiff_probe" or not (d["rec"].protocol in BLOCK_70 or d["rec"].protocol <= "B05"):
            continue
        m, ep = d["res"].metrics, d["res"].episodes
        k = (ep.X_um - COMMON_X_UM).abs()
        e7 = ep.loc[k.idxmin()] if len(k) and k.min() < 0.15 else None
        lo = float(ep[ep.valid].X_um.min()) if ep.valid.any() else np.nan
        hi = float(ep[ep.valid].X_um.max()) if ep.valid.any() else np.nan
        thr = m.get("X_thresh_um", np.nan)
        Cm = float(cs.loc[d["rec"].cell, "Cm_pF"]) if (cs is not None and d["rec"].cell in cs.index) else np.nan
        rows.append(dict(condition=condition, cell=d["rec"].cell, recording=name, protocol=d["rec"].protocol,
                         time=d["rec"].start_time, min_since_first=d["row"]["min_since_cell_first_file"],
                         X_range=f"{lo:.1f}-{hi:.1f}", n_valid=m["n_valid"], n_episodes=m["n_episodes"],
                         Xthresh_um=thr,
                         Xthresh_status=("detected" + (" (upper bound: first ep)" if np.isfinite(thr) and abs(thr - lo) < 0.1 else ""))
                         if np.isfinite(thr) else f"none up to {hi:.1f} um",
                         I_at_7um_pA=(float(e7.peak_pA) if (e7 is not None and e7.valid and e7.responding) else
                                      (0.0 if (e7 is not None and e7.valid) else np.nan)),
                         J_at_7um_pA_per_pF=np.nan, Imax_pA=m.get("Imax_pA", np.nan),
                         ttp_I50_ms=m.get("I50_ttp_from_onset_ms", np.nan), tau_I50_ms=m.get("tau_decay_ms", np.nan),
                         I50_X_um=m.get("I50_X_um", np.nan),
                         baseline_I_pA=float(ep.baseline_pA.iloc[0]) if "baseline_pA" in ep else np.nan))
        rows[-1]["J_at_7um_pA_per_pF"] = rows[-1]["I_at_7um_pA"] / Cm if np.isfinite(Cm) else np.nan
    df = pd.DataFrame(rows)
    if len(df):
        df = df.sort_values(["cell", "time"])
        df["order_in_cell"] = df.groupby("cell").cumcount() + 1
        df["time"] = df.time.dt.strftime("%H:%M:%S")
    return df


def repeatability_stats(REP):
    """Within-cell SD (cells with >= 2 recordings) vs between-cell SD (one value per cell = first recording)."""
    out = []
    for metric in ("Xthresh_um", "I_at_7um_pA", "ttp_I50_ms", "tau_I50_ms"):
        for cond in COND_ORDER + ["all"]:
            d = REP if cond == "all" else REP[REP.condition == cond]
            d = d.dropna(subset=[metric])
            if not len(d):
                continue
            g = d.groupby(["condition", "cell"])[metric]
            multi = g.filter(lambda x: len(x) >= 2)
            wsd = (d[d.index.isin(multi.index)].groupby(["condition", "cell"])[metric].std(ddof=1))
            firsts = g.first()
            out.append(dict(metric=metric, condition=cond, n_cells=int(g.ngroups), n_recordings=len(d),
                            n_cells_repeated=len(wsd),
                            within_cell_SD_mean=float(wsd.mean()) if len(wsd) else np.nan,
                            within_cell_range_max=float((g.max() - g.min()).max()),
                            between_cell_SD_first_rec=float(firsts.std(ddof=1)) if len(firsts) > 1 else np.nan,
                            mean_first_rec=float(firsts.mean())))
    return pd.DataFrame(out)


def repeatability_figure(REP, figdir, stem, day):
    panels = [("Xthresh_um", "X-threshold (µm)"), ("I_at_7um_pA", f"Peak current at {COMMON_X_UM:g} µm (pA)"),
              ("ttp_I50_ms", "I50 time-to-peak (ms)"), ("tau_I50_ms", "I50 τ decay (ms)")]
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.9))
    pf = make_subplots(rows=1, cols=4, subplot_titles=[p[1] for p in panels])
    mk = {"B05": "o", "B01": "o"}
    for j, (col, lab) in enumerate(panels):
        ax = axs[j]
        for (cond, cell), g in REP.groupby(["condition", "cell"]):
            c = COND_COLORS.get(cond, INK2)
            ls = "-" if cond == "P1" else "--"
            ax.plot(g.min_since_first, g[col], ls, color=c, lw=0.9, alpha=0.8)
            for _, r in g.iterrows():
                ax.plot(r.min_since_first, r[col], mk.get(r.protocol, "s"), color=c, ms=5,
                        mfc=c if r.protocol <= "B05" else "white")
            if len(g.dropna(subset=[col])):
                last = g.dropna(subset=[col]).iloc[-1]
                ax.annotate(f"{'P1' if cond == 'P1' else 'T16'}-{cell}", (last.min_since_first, last[col]),
                            xytext=(3, 0), textcoords="offset points", fontsize=6.5, color=c)
            pf.add_trace(go.Scatter(x=g.min_since_first, y=g[col], mode="lines+markers", name=f"{cond} cell {cell}",
                                    line=dict(color=c, dash="solid" if cond == "P1" else "dash"),
                                    text=g.recording, legendgroup=f"{cond}{cell}", showlegend=(j == 0),
                                    hovertemplate="%{text}: %{y:.2f}<extra></extra>"), 1, j + 1)
        ax.set_xlabel("Minutes since cell's first file")
        ax.set_ylabel(lab)
        if col == "I_at_7um_pA":
            ax.axhline(0, color=INK2, lw=0.5)
    axs[0].text(0.02, 0.98, "filled circle = B05, open square = B06-B12\nsolid = P1, dashed = P1_T16-C",
                transform=axs[0].transAxes, fontsize=6.5, va="top", color=INK2)
    fig.suptitle(f"{day}: within-cell repeatability of -70 mV stiff-probe recordings (each line = one cell, in "
                 "acquisition order). Thresholds outside a protocol's range are not plotted.", fontsize=9)
    fig.tight_layout()
    pf.update_xaxes(title_text="min since first file")
    pf.update_layout(height=450, title=f"{day}: within-cell repeatability")
    return _save(fig, pf, figdir, stem)


def mechano_iv_overlay(runs, C, figdir, stem, day):
    """All mechano-IV curves of the day on one plot (isochronal IV), normalised to |I(-80)| and raw."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.3))
    pf = make_subplots(rows=1, cols=2, subplot_titles=("Isochronal MA current (pA)", "Normalised to |I(-80 mV)|"))
    for cond, run in runs.items():
        for name, d in run["results"].items():
            if d["kind"] != "mechano_iv":
                continue
            tb = d["res"].table.sort_values("V_mV")
            m = d["res"].metrics
            c = COND_COLORS.get(cond, INK2)
            ls = "-" if cond == "P1" else "--"
            lab = f"{cond} {name} ({m['X_um_fixed']:.0f} µm) Erev {m['Erev_iso_mV']:.1f}"
            norm = abs(m["iso_at_m80_pA"]) if np.isfinite(m["iso_at_m80_pA"]) and m["iso_at_m80_pA"] else np.nan
            a1.plot(tb.V_mV, tb.iso_pA, ls, marker="o", ms=3, lw=1, color=c, label=lab, mfc="white")
            a2.plot(tb.V_mV, tb.iso_pA / norm, ls, marker="o", ms=3, lw=1, color=c, mfc="white")
            pf.add_trace(go.Scatter(x=tb.V_mV, y=tb.iso_pA, mode="lines+markers", name=lab, legendgroup=name,
                                    line=dict(color=c, dash="solid" if cond == "P1" else "dash")), 1, 1)
            pf.add_trace(go.Scatter(x=tb.V_mV, y=tb.iso_pA / norm, mode="lines+markers", name=lab, legendgroup=name,
                                    showlegend=False, line=dict(color=c, dash="solid" if cond == "P1" else "dash")), 1, 2)
    for a in (a1, a2):
        a.axhline(0, color=INK2, lw=0.6); a.axvline(0, color=INK2, lw=0.6)
        a.set_xlabel("Vm (mV, measured, LJP-uncorrected)")
    a1.set_ylabel("MA current at isochronal time (pA)"); a2.set_ylabel("I / |I(-80 mV)|")
    a1.legend(fontsize=6.5, loc="upper left")
    fig.suptitle(f"{day}: mechano-IV (B27-B30). Rail-hit episodes omitted. Episodes run -120 → +110 mV in order "
                 "(rundown confounded with voltage).", fontsize=9)
    fig.tight_layout()
    pf.update_layout(height=480, title=f"{day}: mechano-IV overlay")
    return _save(fig, pf, figdir, stem)


def run_day(folders, repo_root=".", verbose=True):
    folders = [os.path.normpath(f) for f in folders]
    day = re.match(r"^([A-Za-z]+\d{6})", os.path.basename(folders[0])).group(1)
    outroot = os.path.join(repo_root, "data", day)
    figdir = os.path.join(outroot, "figures")
    os.makedirs(figdir, exist_ok=True)
    day_notes, runs, cell_rows, D, b05_all, xval_all, cond_of, rep_all = [], {}, [], {}, [], [], {}, []
    for f in folders:
        cond, note = condition_from_folder(f)
        if note:
            day_notes.append(note)
        cs, cs_notes = load_cell_stats(f)
        day_notes += [f"{os.path.basename(f)}: {n}" for n in cs_notes]
        sub = os.path.join(outroot, os.path.basename(f))
        r = experiment.run(f, repo_root, outroot=sub, verbose=verbose, day_ix=False)
        runs[cond] = r
        cond_of[cond] = os.path.basename(f)
        rows, det, b05r, xv = assemble_cells(r, cond, cs, cs_notes)
        rep_all.append(repeatability(r, cond, cs))
        cell_rows += rows
        b05_all += b05r
        xval_all += xv
        for k, v in det.items():
            D[(cond, k)] = v
    C = pd.DataFrame(cell_rows)

    # ---- pooled density fits per condition (Analysis 2 bold curves) ---------
    pooled = {}
    for cond in COND_ORDER:
        Xs, Js, n = [], [], 0
        for cell in C[(C.condition == cond)].cell:
            dens = D[(cond, cell)]["dens"]
            if dens is None or not C[(C.condition == cond) & (C.cell == cell)].A2_included.iloc[0]:
                continue
            Xs.append(dens["X"]); Js.append(dens["J"]); n += 1
        if n:
            X, J = np.concatenate(Xs), np.concatenate(Js)
            fit = fit_density_ix(X, J, np.nan)
            fit.update(n_cells=n, xmin=X.min(), xmax=X.max())
            pooled[cond] = fit

    figs = {}
    _svg, _html, corr_df = correlation_figure(C, figdir, f"{day}_A0_correlations")
    figs["A0_A1_correlations"] = (_svg, _html)
    figs["A1_bar"] = bar_figure(C[C.A1_included], "Xthresh_um", "X-threshold (µm)",
                                "Analysis 1 — X-threshold (first B05)", figdir, f"{day}_A1_Xthresh_bar",
                                note="censored cells (no current in range) not shown")
    figs["A1_overlay"] = trace_overlay(D, C, "thr", figdir, f"{day}_A1_threshold_overlay",
                                       "Analysis 1 — threshold episode per cell (first B05)")
    figs["A2_bar"] = bar_figure(C[C.A2_included.fillna(False).astype(bool)], "slope_at_I50_pA_per_pF_per_um",
                                "Slope at I50 (pA/pF per µm)", "Analysis 2 — slope at I50 (density fit)",
                                figdir, f"{day}_A2_slope_bar", note="exponential density fit, provisional")
    figs["A2_overlay"] = ix_overlay(D, C, pooled, figdir, f"{day}_A2_IX_density_overlay", day)
    C["I50_ttp_ms"] = C.I50_ttp_from_onset_ms
    figs["A3_bar"] = bar_figure(C[C.A3_included.fillna(False).astype(bool)], "I50_ttp_ms",
                                "Time-to-peak from stimulus onset (ms)", "Analysis 3 — I50 time-to-peak",
                                figdir, f"{day}_A3_TTP_bar")
    figs["A3_A4_overlay"] = trace_overlay(D, C, "i50", figdir, f"{day}_A3_A4_I50_overlay",
                                          "Analyses 3 & 4 — I50 traces with decay fits")
    figs["A4_bar"] = bar_figure(C[C.A4_included.fillna(False).astype(bool)], "tau_decay_ms",
                                "τ decay (ms)", "Analysis 4 — I50 inactivation τ", figdir, f"{day}_A4_tau_bar",
                                note="single-exp default; double only if BIC-justified")
    a01_df, a01_figs = a01_overlays(runs, repo_root, figdir)
    REP = pd.concat([r for r in rep_all if len(r)], ignore_index=True) if any(len(r) for r in rep_all) else pd.DataFrame()
    REPS = repeatability_stats(REP) if len(REP) else pd.DataFrame()
    if len(REP):
        figs["repeatability"] = repeatability_figure(REP, figdir, f"{day}_repeatability", day)
        REP.to_csv(os.path.join(outroot, f"{day}_repeatability_recordings.csv"), index=False)
        REPS.to_csv(os.path.join(outroot, f"{day}_repeatability_stats.csv"), index=False)
    if any(d["kind"] == "mechano_iv" for r in runs.values() for d in r["results"].values()):
        figs["mechIV"] = mechano_iv_overlay(runs, C, figdir, f"{day}_mechanoIV_overlay", day)
    if C.A5_included.any():
        figs["A5_bar"] = a5_figure(C, D, figdir, f"{day}_A5_tau_vs_voltage")

    # ---- tables -------------------------------------------------------------
    first = ["condition", "folder", "cell", "Cm_pF", "Rs_MOhm", "Ileak_nA", "Ileak_pass", "prefix_postfix",
             "Xthresh_um", "Xthresh_censored_gt_um", "Xthresh_source", "Xthresh_operator_implied_um",
             "Xthresh_agent_on_BXX_um", "IX_source", "IX_source_note", "Imax_pA", "Imax_episode", "Imax_X_um",
             "Imax_density_pA_per_pF", "I50_episode", "I50_X_um", "I50_peak_pA", "I50_density_pA_per_pF",
             "I50_ttp_from_onset_ms", "tau_m70_ms", "tau_m10_ms", "tau_p40_ms", "tau_fit_model",
             "slope_at_I50_pA_per_pF_per_um", "IXd_fit_form", "IXd_r2", "IXd_dof",
             "meanInt_EGFP", "meanInt_mScarlet", "CTCF_EGFP", "CTCF_mScarlet",
             "A1_included", "A1_reason", "A2_included", "A2_reason", "A3_included", "A3_reason",
             "A4_included", "A4_reason", "A5_included", "A5_reason", "flags"]
    C = C[[c for c in first if c in C.columns] + [c for c in C.columns if c not in first]]
    C.to_csv(os.path.join(outroot, f"{day}_exp2_cell_summary.csv"), index=False)
    B05 = pd.DataFrame(b05_all)
    B05.to_csv(os.path.join(outroot, f"{day}_B05_recordings.csv"), index=False)
    XV = pd.DataFrame(xval_all)
    XV.to_csv(os.path.join(outroot, f"{day}_threshold_crosscheck.csv"), index=False)
    corr_df.to_csv(os.path.join(outroot, f"{day}_correlation_stats.csv"), index=False)
    a01_df.to_csv(os.path.join(outroot, f"{day}_A01_Erev.csv"), index=False)
    pooled_df = pd.DataFrame([dict(condition=k, **{kk: vv for kk, vv in v.items()}) for k, v in pooled.items()])
    pooled_df.to_csv(os.path.join(outroot, f"{day}_pooled_density_fits.csv"), index=False)
    # condition means (preliminary)
    agg = []
    for metric, inc in [("Xthresh_um", "A1_included"), ("slope_at_I50_pA_per_pF_per_um", "A2_included"),
                        ("I50_ttp_from_onset_ms", "A3_included"), ("tau_decay_ms", "A4_included"),
                        ("Imax_density_pA_per_pF", "A2_included")]:
        for cond in COND_ORDER:
            for subset in ("all included", "Ileak<0.05 only"):
                d = C[(C.condition == cond) & C[inc].fillna(False).astype(bool)]
                if subset != "all included":
                    d = d[d.Ileak_pass.fillna(False).astype(bool)]
                v = d[metric].dropna().values
                agg.append(dict(metric=metric, condition=cond, subset=subset, n=len(v),
                                mean=v.mean() if len(v) else np.nan,
                                sem=v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan,
                                cells=",".join(str(c) for c in d.cell)))
    AGG = pd.DataFrame(agg)
    AGG.to_csv(os.path.join(outroot, f"{day}_condition_means.csv"), index=False)
    return dict(day=day, outroot=outroot, figdir=figdir, runs=runs, cells=C, b05=B05, xval=XV, corr=corr_df,
                a01=a01_df, a01_figs=a01_figs, pooled=pooled_df, agg=AGG, figs=figs, notes=day_notes,
                cond_folder=cond_of, rep=REP, rep_stats=REPS)
