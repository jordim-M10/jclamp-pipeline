"""
Run the whole pipeline on one experiment folder (e.g. patch_data/JM261117).

Outputs (data/<folder>/):
  figures/<rec>_stiff.svg|html, figures/<rec>_IV.svg|html, figures/<day>_summary_IX.svg|html
  npz/<rec>.npz                    corrected data (pA, mV, um, s) per recording
  <day>_summary.csv                one row per recording, all metrics
  <day>_episodes.csv               one row per stiff-probe episode (detector details)
  <day>_IV_points.csv              IV points per voltage-step recording
  <day>_protocol_checks.csv        CSV/jcl prior vs. data cross-check, with flags
"""
from __future__ import annotations

import datetime as dt
import os
import re

import numpy as np
import pandas as pd

from . import io, mechano_iv, plots, protocols, stiff_probe, voltage_step

# ---- which stiff-probe recording represents each cell in the day's mean I-X ----
# "first_eligible": earliest recording that passes the eligibility rules below.
# Alternatives (not yet chosen by operator): average all eligible recordings per cell.
CELL_POLICY = "first_eligible"
ELIGIBLE_SPEED = (6.0, 10.0)   # um/ms - the standard 8 um/ms ramp
ELIGIBLE_MAX_CV = 0.15         # ramp speed must be constant across episodes
ELIGIBLE_MIN_VALID = 4


def _folder_date(folder):
    tag = os.path.basename(os.path.normpath(folder))      # e.g. JM261117 or JM261214_2_P1
    m = re.match(r"^[A-Za-z]+(\d{6})", tag)
    return dt.datetime.strptime(m.group(1), "%y%m%d").date(), tag


# ============================================================================
def classify_from_data(R):
    """Ground-truth file type from contents."""
    if R.piezo_V is not None:
        plat = np.array([np.median(protocols.volts_to_um(R.piezo_V[e][R.t > 0.1][:2000])) for e in range(R.n_episodes)])
        if np.ptp(plat) > 0.4 and np.all(np.diff(plat) > 0):
            return "stiff_probe"
        # B27-B30: probe at ONE fixed depth in every episode while Vm steps (JM261218)
        lv = np.median(R.vm_mV[:, (R.t > 0.1) & (R.t < 0.5)], axis=1)
        if np.ptp(plat) < 0.4 and np.median(plat) > 0.5 and np.ptp(lv) > 50:
            return "mechano_iv"
    lv = np.median(R.vm_mV[:, (R.t > 0.05) & (R.t < 0.1)], axis=1)
    if np.ptp(lv) > 50:
        return "voltage_step"
    return "unknown"


def cross_check(R, kind_data, exp, jcl_row, res=None):
    """List of (field, expected, observed, status) rows."""
    rows = []

    def add(field, e, o, ok, note=""):
        rows.append(dict(recording=R.name, field=field, expected_csv=e, observed_data=o,
                         status="OK" if ok else "MISMATCH", note=note))

    add("jcl_parameter_file", R.protocol, (jcl_row or {}).get("parameter_file"),
        jcl_row is None or R.protocol in str(jcl_row.get("parameter_file", "")),
        f"orig file {(jcl_row or {}).get('orig_file')}" if jcl_row else "no jcl match")
    if not exp.get("known"):
        add("protocol_id", "in jClamp_protocols.csv", R.protocol, False, "protocol not in CSV")
        return rows
    add("file_type", exp["kind"], kind_data, exp["kind"] == kind_data or
        (kind_data == "mechano_iv" and exp["kind"] == "stiff_probe"),
        "fixed-depth probe + voltage steps (mechano-IV)" if kind_data == "mechano_iv" else "")
    n_exp = exp["n_episodes"]
    pf = str((jcl_row or {}).get("parameter_file") or "")
    mv = re.search(r"_(\d+(?:\.\d+)?)-(\d+(?:\.\d+)?)um", pf)
    if mv and exp["kind"] == "stiff_probe":
        n_exp = int(round((float(mv.group(2)) - float(mv.group(1))) / 0.5)) + 1
    if kind_data == "mechano_iv":
        n_exp = exp["n_episodes"]
    add("n_episodes", n_exp, R.n_episodes, n_exp == R.n_episodes,
        "expected count from jcl variant parameter file" if n_exp != exp["n_episodes"] else "")
    dur = R.t[-1] * 1e3 + 1e3 / R.fs
    add("episode_ms", exp["episode_ms"], round(dur, 2), abs(dur - exp["episode_ms"]) < 2)
    nch = 3 if R.piezo_V is not None else 2
    if exp.get("channels"):
        add("channels_saved", exp["channels"], nch, exp["channels"] == nch)
    if kind_data == "stiff_probe" and res is not None:
        m = res.metrics
        # The operator sometimes runs a VARIANT parameter file (e.g. "B05_..._1-7um_..." instead of
        # the CSV's 1-9 um). The jcl log names the file actually used, so take the expected depth range
        # from it when present and record the CSV disagreement as a note rather than a data problem.
        pf = str((jcl_row or {}).get("parameter_file") or "")
        mv = re.search(r"_(\d+(?:\.\d+)?)-(\d+(?:\.\d+)?)um", pf)
        if mv and "x_first_um" in exp:
            jf, jl = float(mv.group(1)), float(mv.group(2))
            if abs(jl - exp["x_last_um"]) > 0.15 or abs(jf - exp["x_first_um"]) > 0.15:
                add("X_range_variant", f"CSV {exp['x_first_um']:.1f}-{exp['x_last_um']:.1f} um",
                    f"jcl {jf:g}-{jl:g} um", True, "operator ran a variant parameter file (per jcl log)")
            exp = dict(exp, x_first_um=jf, x_last_um=jl)
        if "x_first_um" in exp:
            add("X_first_um", round(exp["x_first_um"], 2), round(m["X_first_um"], 2), abs(exp["x_first_um"] - m["X_first_um"]) < 0.15)
            add("X_last_um", round(exp["x_last_um"], 2), round(m["X_last_um"], 2), abs(exp["x_last_um"] - m["X_last_um"]) < 0.15)
            add("X_step_um", round(exp["x_step_um"], 3), round(m["X_step_um"], 3), abs(exp["x_step_um"] - m["X_step_um"]) < 0.05)
        if exp.get("ramp_um_per_ms"):
            sp_ = m["ramp_um_per_ms_median"]
            add("ramp_um_per_ms", exp["ramp_um_per_ms"], f"{sp_:.2f} (CV {m['ramp_speed_cv']:.2f})",
                abs(sp_ - exp["ramp_um_per_ms"]) / exp["ramp_um_per_ms"] < 0.25 and m["ramp_speed_cv"] < 0.15)
        add("holding_mV", exp["holding_mV"], round(m["holding_mV_measured"], 1),
            abs(exp["holding_mV"] - m["holding_mV_measured"]) < 3)
        if "test_pulse_mV" in exp:
            # partition 5 window: after probe retracts, 50 ms in
            off = res.episodes.t_off_ms.median() / 1e3
            w = (R.t > off + 0.06) & (R.t < off + 0.09)
            tp = float(np.median(R.vm_mV[res.episodes.valid.values][:, w])) if w.any() else np.nan
            # compare the STEP relative to holding, not the absolute level
            d_exp = exp["test_pulse_mV"] - exp["holding_mV"]
            d_obs = tp - m["holding_mV_measured"]
            add("test_pulse_step_mV", d_exp, round(d_obs, 1), abs(d_obs - d_exp) < 3,
                "partition 5 Vm step relative to holding (50-100 ms after probe-off)")
        add("stim_onset_ms", 10.0, round(m["onset_ms_median"], 2), True,
            f"2H onset; partition table says 10 ms hold. Offset noted, analysis uses measured onset. "
            f"Episode-to-episode jitter {m['onset_jitter_ms']:.2f} ms")
    if kind_data == "voltage_step":
        lv = np.median(R.vm_mV[:, (R.t > 0.05) & (R.t < 0.1)], axis=1)
        if "v_first_mV" in exp:
            add("V_first_mV", exp["v_first_mV"], round(lv[0], 1), abs(lv[0] - exp["v_first_mV"]) < 3)
            add("V_last_mV", exp["v_last_mV"], round(lv[-1], 1), abs(lv[-1] - exp["v_last_mV"]) < 3)
            add("V_step_mV", exp["v_step_mV"], round(float(np.median(np.diff(lv))), 2),
                abs(np.median(np.diff(lv)) - exp["v_step_mV"]) < 1)
        hold = float(np.median(R.vm_mV[:, R.t < 0.015]))
        if exp.get("holding_mV") is not None:
            add("holding_mV", exp["holding_mV"], round(hold, 1), abs(hold - exp["holding_mV"]) < 3)
    if kind_data == "mechano_iv":
        lv = np.median(R.vm_mV[:, (R.t > 0.1) & (R.t < 0.5)], axis=1)
        add("partition_table", "rows for protocol", "none in protocol_partitions.csv", True,
            "timing taken from data (step ~45 ms, probe ~79 ms, hold 500 ms)")
        add("V_first_mV", -120, round(lv[0], 1), abs(lv[0] + 120) < 3)
        add("V_last_mV", 110, round(lv[-1], 1), abs(lv[-1] - 110) < 3)
        mx = re.search(r"of ([\d.]+) um", exp.get("description", ""))
        if mx and res is not None:
            xo = res.metrics["X_um_fixed"]
            add("X_fixed_um", float(mx.group(1)), round(xo, 2), abs(xo - float(mx.group(1))) < 0.15)
        hold = float(np.median(R.vm_mV[:, R.t < 0.009]))
        add("holding_mV", -70.0, round(hold, 1), abs(hold + 70) < 3)
    return rows


# ============================================================================
def run(folder, repo_root=".", outroot=None, make_figs=True, verbose=True, day_ix=True):
    day_date, day = _folder_date(folder)
    outroot = outroot or os.path.join(repo_root, "data", day)
    figdir, npzdir = os.path.join(outroot, "figures"), os.path.join(outroot, "npz")
    os.makedirs(figdir, exist_ok=True); os.makedirs(npzdir, exist_ok=True)
    prot, parts = protocols.load_protocol_tables(repo_root)
    jcl = protocols.parse_jcl(folder, day_date)

    ignored = sorted(f for f in os.listdir(folder) if f.lower().endswith((".abf", ".anf", ",abf")) and not io.parse_name(f))
    paths = io.list_recordings(folder)
    summary, episodes, ivpts, checks, results = [], [], [], [], {}

    for p in paths:
        R = io.load(p)
        jrow = protocols.match_jcl(R.start_time, jcl)
        first_t, first_f = protocols.cell_first_save_time(jrow["orig_file"], jcl) if jrow else (None, None)
        if first_t is None:   # fall back to the cell's earliest standard file in this folder
            first_t = min(io.load(q).start_time for q in paths if io.parse_name(q)[0] == R.cell)
            first_f = "earliest file of this cell in folder"
        t_into = (R.start_time - first_t).total_seconds() / 60
        exp = protocols.expected(R.protocol, prot, parts)
        kind = classify_from_data(R)
        row = dict(day=day, recording=R.name, cell=R.cell, rec=R.rec, protocol_csv=R.protocol,
                   kind_csv=exp.get("kind"), kind_data=kind, jcl_orig_file=(jrow or {}).get("orig_file"),
                   jcl_parameter_file=(jrow or {}).get("parameter_file"),
                   file_time=R.start_time.strftime("%H:%M:%S"), min_since_cell_first_file=round(t_into, 1),
                   fs_Hz=R.fs, n_episodes=R.n_episodes, vm_x100_correction=R.vm_corrected,
                   n_channels=3 if R.piezo_V is not None else 2)
        pre_flags = []
        if p.lower().endswith(".anf"):
            pre_flags.append("File extension is '.anf' (typo for .abf); content is a valid ABF and was analysed")
        if p.lower().endswith(",abf"):
            pre_flags.append("File name has ',abf' (comma typo for .abf); content is a valid ABF and was analysed")
        if R.protocol.startswith("B") and R.piezo_V is None:
            pre_flags.append("B (stiff-probe) file saved with only 2 channels: NO 2H piezo monitor, so stimulus timing "
                             "and the ramp-artifact blank (Issue #7) cannot be determined -> NOT analysed; "
                             f"sampled at {R.fs/1e3:.0f} kHz so the episode is truncated to {R.t[-1]*1e3:.0f} ms")
        np.savez_compressed(os.path.join(npzdir, f"{R.name}.npz"), t_s=R.t, fs_Hz=R.fs, current_pA=R.current_pA,
                            vm_mV=R.vm_mV, piezo_um=protocols.volts_to_um(R.piezo_V) if R.piezo_V is not None else np.array([]),
                            note="Vm LJP-uncorrected; current alpha*beta=1 assumed; piezo via x=V/0.799")
        res = None
        meta = (f"{day} | cell {R.cell} rec {R.rec:02d} | CSV {R.protocol} | jcl: {row['jcl_parameter_file']} | "
                f"{row['file_time']} (+{t_into:.1f} min)")
        if kind == "stiff_probe":
            res = stiff_probe.analyze(R)
            row.update(res.metrics)
            row["flags"] = " | ".join(pre_flags + res.flags)
            e = res.episodes.copy(); e.insert(0, "recording", R.name); episodes.append(e)
            if make_figs:
                svg, html, fig = plots.stiff_figures(R, res, figdir, meta)
                plots.plt.close(fig); row.update(svg=os.path.relpath(svg, outroot), html=os.path.relpath(html, outroot))
        elif kind == "voltage_step":
            res = voltage_step.analyze(R)
            row.update({(f"IV_{k}" if k != "holding_mV_measured" else k): v for k, v in res.metrics.items()})
            row["flags"] = " | ".join(pre_flags + res.flags)
            tb = res.table.copy(); tb.insert(0, "recording", R.name); ivpts.append(tb)
            tl = (f"t = {t_into:.1f} min into recording\n(file saved {row['file_time']}; "
                  f"cell's first file {first_t.strftime('%H:%M:%S')})")
            if make_figs:
                svg, html, fig = plots.iv_figures(R, res, figdir, tl)
                plots.plt.close(fig); row.update(svg=os.path.relpath(svg, outroot), html=os.path.relpath(html, outroot))
        elif kind == "mechano_iv":
            res = mechano_iv.analyze(R)
            row.update({(f"mIV_{k}" if k != "holding_mV_measured" else k): v for k, v in res.metrics.items()})
            row["flags"] = " | ".join(pre_flags + res.flags)
            if make_figs:
                svg, html, fig = mechano_iv.figures(R, res, figdir, meta)
                plots.plt.close(fig); row.update(svg=os.path.relpath(svg, outroot), html=os.path.relpath(html, outroot))
        if kind not in ("stiff_probe", "voltage_step", "mechano_iv"):
            row["flags"] = " | ".join(pre_flags) or "file type could not be determined from data"
        ch = cross_check(R, kind, exp, jrow, res if kind in ("stiff_probe", "mechano_iv") else None)
        checks += ch
        mism = [c for c in ch if c["status"] == "MISMATCH"]
        row["protocol_mismatches"] = "; ".join(f"{c['field']}: CSV {c['expected_csv']} vs data {c['observed_data']}" for c in mism)
        summary.append(row)
        results[R.name] = dict(rec=R, res=res, kind=kind, row=row)
        if verbose:
            print(f"{R.name:10s} {kind:12s} mismatches={len(mism)}")

    summ = pd.DataFrame(summary)
    # ---- daily summary I-X -------------------------------------------------
    curves, chosen = [], {}
    for name, d in results.items():
        if d["kind"] != "stiff_probe":
            continue
        m, ep = d["res"].metrics, d["res"].episodes
        v = ep[ep.valid]
        elig = (ELIGIBLE_SPEED[0] <= m["ramp_um_per_ms_median"] <= ELIGIBLE_SPEED[1] and m["ramp_speed_cv"] <= ELIGIBLE_MAX_CV
                and m["n_valid"] >= ELIGIBLE_MIN_VALID and m["n_responding"] >= 1)
        curves.append(dict(cell=d["rec"].cell, name=name, X=v.X_um.values, I=v.peak_pA.values, used=False,
                           eligible=elig, t=d["rec"].start_time))
    for c in sorted(curves, key=lambda c: c["t"]):
        if c["eligible"] and c["cell"] not in chosen:
            chosen[c["cell"]] = c["name"]; c["used"] = True
    summ["used_in_day_IX"] = summ.recording.isin(chosen.values())
    summ["eligible_for_day_IX"] = summ.recording.map({c["name"]: c["eligible"] for c in curves})
    used = [c for c in curves if c["used"]]
    pts = []
    for c in used:
        mx = np.abs(c["I"]).max()
        for x, i in zip(c["X"], c["I"]):
            pts.append(dict(cell=c["cell"], X_um=round(x * 2) / 2, I=i, In=i / mx))
    P = pd.DataFrame(pts)
    if len(P):
        g = P.groupby("X_um")
        mean_df = pd.DataFrame(dict(mean_pA=g.I.mean(), sem_pA=g.I.sem(), n=g.I.count(),
                                    mean_norm=g.In.mean(), sem_norm=g.In.sem())).reset_index()
    else:
        mean_df = pd.DataFrame(columns=["X_um", "mean_pA", "sem_pA", "n", "mean_norm", "sem_norm"])
    excluded_cells = sorted({c["cell"] for c in curves} - set(chosen))
    policy_note = (f"Policy: per cell, first recording with constant ~8 um/ms ramp (6-10 um/ms, CV<=0.15) and >=4 valid "
                   f"episodes. Used: {', '.join(f'cell {k}: {v}' for k, v in sorted(chosen.items()))}. "
                   f"Cells with no eligible recording: {excluded_cells or 'none'}. X binned to 0.5 um; SEM blank when n=1.")
    day_fig = None
    if make_figs and curves and day_ix:
        svg, html, day_fig = plots.day_ix_figures(curves, mean_df, figdir, day, policy_note)
    mean_df.to_csv(os.path.join(outroot, f"{day}_summary_IX_mean.csv"), index=False)

    # ---- write tables --------------------------------------------------------
    summ.to_csv(os.path.join(outroot, f"{day}_summary.csv"), index=False)
    if episodes:
        pd.concat(episodes).to_csv(os.path.join(outroot, f"{day}_episodes.csv"), index=False)
    if ivpts:
        pd.concat(ivpts).to_csv(os.path.join(outroot, f"{day}_IV_points.csv"), index=False)
    chk = pd.DataFrame(checks)
    chk.to_csv(os.path.join(outroot, f"{day}_protocol_checks.csv"), index=False)
    return dict(day=day, outroot=outroot, summary=summ, checks=chk, results=results, mean_ix=mean_df,
                curves=curves, policy_note=policy_note, ignored_files=ignored, day_fig=day_fig)
