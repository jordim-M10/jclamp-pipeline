"""
Loading jClamp-written ABF (v1.2, float) files.

Why a custom loader?
--------------------
* KNOWN ISSUE #2: the header declares 16 channels; `neo.io.AxonIO.read_block()`
  crashes. We use the low-level `AxonRawIO` and keep only the channels that are
  really in the data block.
* KNOWN ISSUE #3: all episodes come back concatenated in ONE segment. We reshape
  to (n_episodes, samples_per_episode) using `lActualEpisodes` from the header.
* SAMPLING RATE (discovered on JM261117): jClamp stores `fADCSampleInterval` as
  the PER-CHANNEL interval (20 us for 2-ch files, 30 us for 3-ch files), but neo
  treats it as the aggregate interval and divides by the channel count again
  (reporting 25 kHz / 11.1 kHz). The correct rate is 1e6 / fADCSampleInterval
  (50 kHz / 33.3 kHz). Verified: episode durations then match the protocol list
  exactly (A01: 7168 samples = 143.36 ms; B11: 22528 samples = 675.8 ms).
* KNOWN ISSUE #1: before 2026-11-19 the 10xVm channel (Ch1) was saved with the
  wrong gain/units. Recorded value (V of the 10x signal) x100 = Vm in mV.
"""
from __future__ import annotations

import datetime as dt
import os
import re
import warnings
from dataclasses import dataclass, field

import numpy as np

# Date the Vm channel configuration was fixed (KNOWN ISSUE #1).
VM_FIX_DATE = dt.date(2026, 11, 19)

# Filenames we analyse: cell_recording_protocol.abf, e.g. "2_01_A01.abf"
FNAME_RE = re.compile(r"^(?P<cell>\d+)_(?P<rec>\d{2})_(?P<protocol>[A-Z]\d{2})[.,]a[bn]f$")


@dataclass
class Recording:
    path: str
    cell: int
    rec: int
    protocol: str
    fs: float                    # Hz, corrected sampling rate
    t: np.ndarray                # s, 0-based time within an episode
    current_pA: np.ndarray       # (n_ep, n_samp)
    vm_mV: np.ndarray            # (n_ep, n_samp)  commanded-side Vm, LJP-uncorrected
    piezo_V: np.ndarray | None   # (n_ep, n_samp)  2H stimulus monitor, if saved
    start_time: dt.datetime
    vm_corrected: bool           # whether the x100 KNOWN-ISSUE-#1 fix was applied
    notes: list[str] = field(default_factory=list)
    rail_pA: float = 4990.0      # |I| at/above this = ADC saturation; set from the header gain in load()

    @property
    def n_episodes(self) -> int:
        return self.current_pA.shape[0]

    @property
    def name(self) -> str:
        return os.path.basename(self.path)[:-4]


def parse_name(fname: str):
    """Return (cell, rec, protocol) or None if the name isn't in the standard format."""
    m = FNAME_RE.match(os.path.basename(fname))
    if not m:
        return None
    return int(m["cell"]), int(m["rec"]), m["protocol"]


def list_recordings(folder: str) -> list[str]:
    """Standard-format .abf files in `folder` (others, e.g. M6N17003.abf, are ignored)."""
    out = [os.path.join(folder, f) for f in os.listdir(folder) if parse_name(f)]
    return sorted(out, key=lambda p: parse_name(p)[:2])


def load(path: str) -> Recording:
    import neo  # imported here so the module can be inspected without neo installed

    cell, rec, protocol = parse_name(path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")      # KNOWN ISSUE #4: harmless 'unit' warnings
        r = neo.rawio.AxonRawIO(filename=path)
        r.parse_header()
        raw = r.get_analogsignal_chunk(block_index=0, seg_index=0, stream_index=0)
        data = r.rescale_signal_raw_to_float(raw, dtype="float64", stream_index=0)

    h = r._axon_info
    n_ch_real = int(h["nADCNumChannels"])
    n_ep = int(h["lActualEpisodes"])
    fs = 1e6 / float(h["fADCSampleInterval"])         # see module docstring
    notes = []
    if data.shape[1] != n_ch_real:
        notes.append(f"neo returned {data.shape[1]} channels but header nADCNumChannels={n_ch_real}")
    n_tot = data.shape[0]
    if n_tot % n_ep:
        raise ValueError(f"{path}: {n_tot} samples not divisible by {n_ep} episodes")
    n_samp = n_tot // n_ep
    if n_samp * n_ch_real != int(h["lNumSamplesPerEpisode"]):
        notes.append("samples/episode disagrees with header lNumSamplesPerEpisode")

    eps = data.reshape(n_ep, n_samp, data.shape[1])
    # Ch0: current. Recorded in nA (alpha*beta scaling assumed = 1 mV/pA; see AGENTS.md).
    current_pA = eps[:, :, 0] * 1000.0
    # Ch1: 10xVm monitor
    start = r.raw_annotations["blocks"][0]["segments"][0].get("rec_datetime") or \
        r.raw_annotations["blocks"][0].get("rec_datetime")
    if start is None:
        start = dt.datetime(1900, 1, 1)
    vm_raw = eps[:, :, 1]
    vm_corrected = start.date() < VM_FIX_DATE
    vm_mV = vm_raw * 100.0 if vm_corrected else vm_raw  # post-fix: assumed already mV
    if not vm_corrected:
        notes.append("Post-fix file: Vm assumed already in mV - VERIFY on first post-fix data")
    piezo = eps[:, :, 2] if data.shape[1] >= 3 else None
    # ADC saturation level of the current channel. The rail is +/-10 V at the ADC; the header's
    # fSignalGain for Ch0 is the amplifier output gain (mV/pA). JM261117 files: gain 2 -> rail 5 nA.
    # JM261214 (some files) and JM261218 (all files): gain 1 -> rail 10 nA (max |I| seen = 9999.7 pA).
    # A fixed 5 nA rail wrongly discarded genuine 5-10 nA episodes in gain-1 files.
    gain = float(h["fSignalGain"][0]) or 1.0
    rail_pA = 10000.0 / gain - 10.0

    return Recording(
        path=path, cell=cell, rec=rec, protocol=protocol, fs=fs,
        t=np.arange(n_samp) / fs, current_pA=current_pA, vm_mV=vm_mV,
        piezo_V=piezo, start_time=start, vm_corrected=vm_corrected, notes=notes, rail_pA=rail_pA,
    )
