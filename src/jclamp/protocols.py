"""
Protocol priors (operator CSVs + jClamp session log) and cross-checks against data.

Philosophy (AGENTS.md): the CSV list is a PRIOR, the data is GROUND TRUTH.
Every disagreement is recorded as a flag; nothing is silently "fixed".
"""
from __future__ import annotations

import datetime as dt
import os
import re

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Displacement calibration — "3D-printed large stack"
#   y [V] = 0.799 * x [um]   ->   x = y / 0.799
# ---------------------------------------------------------------------------
CAL_V_PER_UM = 0.799


def volts_to_um(v):
    return np.asarray(v) / CAL_V_PER_UM


# ---------------------------------------------------------------------------
# Operator CSVs
# ---------------------------------------------------------------------------
def load_protocol_tables(repo_root: str):
    prot = pd.read_csv(os.path.join(repo_root, "docs", "jClamp_protocols.csv"), dtype={"protocol_id": str})
    parts = pd.read_csv(os.path.join(repo_root, "docs", "protocol_partitions.csv"), dtype={"protocol_id": str})
    return prot.set_index("protocol_id"), parts


def expected(protocol: str, prot: pd.DataFrame, parts: pd.DataFrame) -> dict:
    """What the operator's CSVs say a protocol should look like."""
    if protocol not in prot.index:
        return {"known": False}
    row = prot.loc[protocol]
    p = parts[parts.protocol_id == protocol]
    desc = str(row["description"])
    kind = "stiff_probe" if "stiff probe" in desc else ("voltage_step" if "voltage step" in desc else "unknown")
    out = {
        "known": True, "kind": kind, "description": desc,
        "n_episodes": int(row["n_episodes"]),
        "episode_ms": float(row["approx_episode_duration_ms"]),
        "channels": int(row["channels_saved"]) if not pd.isna(row["channels_saved"]) else None,
        "holding_mV": float(p.iloc[0]["first_episode_clamp_voltage_mV"]) if len(p) else None,
    }
    # description says e.g. "8 um/ms ramp" (sometimes typo'd as "ms/ms")
    m = re.search(r"([\d.]+)\s*(?:um|ms)/ms", desc)
    out["ramp_um_per_ms"] = float(m.group(1)) if m else None
    pr = p[p.type == "p_hold"]
    if len(pr):
        v0 = float(pr.iloc[0]["first_episode_piezo_voltage_mV"]) / 1000.0
        v1 = float(pr.iloc[0]["last_episode_piezo_voltage"]) / 1000.0
        dv = float(pr.iloc[0]["piezo_voltage_episode_increment_mV"]) / 1000.0
        out.update(x_first_um=v0 / CAL_V_PER_UM, x_last_um=v1 / CAL_V_PER_UM, x_step_um=dv / CAL_V_PER_UM)
    vs = p[p.type == "v_step"]
    if len(vs):
        out.update(v_first_mV=float(vs.iloc[0]["first_episode_clamp_voltage_mV"]),
                   v_last_mV=float(vs.iloc[0]["last_episode_clamp_voltage_mV"]),
                   v_step_mV=float(vs.iloc[0]["clamp_voltage_episode_increment_mV"]))
    # Partitions 4-6 of stiff-probe protocols: hold / test pulse / hold
    tp = p[p.partition == 5]
    if kind == "stiff_probe" and len(tp):
        out["test_pulse_mV"] = float(tp.iloc[0]["first_episode_clamp_voltage_mV"])
    return out


# ---------------------------------------------------------------------------
# jClamp session log (.jcl): which parameter file was actually used per save
# ---------------------------------------------------------------------------
def parse_jcl(folder: str, date: dt.date):
    """Return DataFrame [time, orig_file, parameter_file] for every 'Data File saved' entry."""
    jcls = [f for f in os.listdir(folder) if f.lower().endswith(".jcl")]
    rows = []
    for f in jcls:
        with open(os.path.join(folder, f), "rb") as fh:
            lines = fh.read().decode("latin-1", errors="replace").splitlines()
        for i, ln in enumerate(lines):
            m = re.match(r"(\d\d:\d\d:\d\d)\s+Data File saved:.*\[(.+?)\]", ln)
            if not m:
                continue
            param = None
            for ln2 in lines[i + 1:i + 6]:
                m2 = re.search(r"Parameter file:\s*(.+?)\s*(\(.*\))?\s*$", ln2)
                if m2:
                    param = m2.group(1).strip()
                    break
            t = dt.datetime.combine(date, dt.datetime.strptime(m.group(1), "%H:%M:%S").time())
            rows.append({"time": t, "orig_file": m.group(2), "parameter_file": param})
    return pd.DataFrame(rows)


def match_jcl(start_time: dt.datetime, jcl: pd.DataFrame, tol_s: float = 5.0):
    """Match an ABF (by its header timestamp) to its jcl save entry. Returns row dict or None."""
    if jcl is None or not len(jcl):
        return None
    d = (jcl["time"] - start_time).abs().dt.total_seconds()
    i = d.idxmin()
    return jcl.loc[i].to_dict() if d[i] <= tol_s else None


def cell_first_save_time(orig_file: str, jcl: pd.DataFrame):
    """Earliest jcl save sharing the same cell prefix (e.g. 'B1_' of 'B1_B1110.abf')."""
    prefix = orig_file.split("_")[0] + "_"
    sub = jcl[jcl.orig_file.str.startswith(prefix)]
    if not len(sub):
        return None, None
    r = sub.sort_values("time").iloc[0]
    return r["time"], r["orig_file"]
