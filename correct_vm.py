"""
One-off correction for a single pre-fix trace.

Problem: The 10x-Vm voltage channel (jClamp Ch 1) was misconfigured at
acquisition — exported with gain=1 and spurious 'nA' units. The recorded
numbers are actually the raw 10x-Vm voltage (in volts), mislabeled as nA.

Fix: divide by 10 to undo the 10x amplification -> true Vm in volts.
     (equivalently, x100 to express directly in mV)

Validated on this trace against known command levels:
    -120 mV command -> recorded -1.198 -> /10 = -0.1198 V = -119.8 mV  OK
    +100 mV command -> recorded  0.994 -> /10 =  0.0994 V =   99.4 mV  OK

NOTE: This recovers COMMANDED (amplifier-referenced) membrane voltage.
      The liquid junction potential (LJP) correction is SEPARATE and still
      applies for true membrane potential:  V_true = V_here - V_LJP
"""


import neo
import numpy as np

# ----------------------------------------------------------------------
# CONFIG
# ----------------------------------------------------------------------
FILENAME = "data/2_01_A01.abf"

CH_CURRENT = 0   # current (nA)
CH_VOLTAGE = 1   # 10x-Vm — mislabeled, needs /10 fix

VM_DIVISOR = 10.0

# ----------------------------------------------------------------------
# LOAD  (low-level raw reader — bypasses read_block header bug)
# ----------------------------------------------------------------------
reader = neo.rawio.AxonRawIO(filename=FILENAME)
reader.parse_header()

# --- inspect what's actually in the file ---
print("=" * 55)
print("FILE STRUCTURE")
print("=" * 55)
sig_chans = reader.header['signal_channels']
print(f"Number of signal channels in header: {sig_chans.size}")
for ch in sig_chans:
    print(f"  name={ch['name']!r:16} units={ch['units']!r:8} "
          f"gain={ch['gain']} offset={ch['offset']} stream_id={ch['stream_id']}")
print()

# --- load the actual data for stream 0 ---
raw = reader.get_analogsignal_chunk(block_index=0, seg_index=0, stream_index=0)
scaled = reader.rescale_signal_raw_to_float(raw, dtype='float32', stream_index=0)
sampling_rate = float(reader.get_signal_sampling_rate(stream_index=0))

print(f"Loaded data shape: {scaled.shape}  (samples, channels)")
print(f"Sampling rate: {sampling_rate} Hz")
print()

# Guard: make sure we actually have the 2 channels we expect
n_channels = scaled.shape[1]
if n_channels < 2:
    raise RuntimeError(f"Expected >=2 channels, found {n_channels}")

current_raw = scaled[:, CH_CURRENT]       # Ch 0 — current (nA), correct
voltage_raw = scaled[:, CH_VOLTAGE]       # Ch 1 — mislabeled, actually volts (10x-Vm)

# ----------------------------------------------------------------------
# CORRECT THE VOLTAGE CHANNEL
# ----------------------------------------------------------------------
vm_volts = voltage_raw / VM_DIVISOR       # true Vm in volts
vm_mV    = vm_volts * 1000.0              # true Vm in mV

# ----------------------------------------------------------------------
# SANITY CHECK
# ----------------------------------------------------------------------
print("=" * 55)
print("VOLTAGE CHANNEL CORRECTION (this trace only)")
print("=" * 55)
print(f"Divisor applied: {VM_DIVISOR} (10x-Vm -> true Vm)")
print(f"Vm range: {vm_mV.min():.1f} mV to {vm_mV.max():.1f} mV")
print(f"  most-negative Vm reached: {vm_mV.min():.1f} mV  (expect ~ -120 mV)")
print(f"  most-positive Vm reached: {vm_mV.max():.1f} mV  (expect ~ +100 mV)")
print()
print(f"Current range: {current_raw.min():.3f} to {current_raw.max():.3f} nA")
print()
print("Reminder: LJP correction is SEPARATE.  V_true = Vm_here - V_LJP")
print("=" * 55)

# ----------------------------------------------------------------------
# SAVE
# ----------------------------------------------------------------------
t = np.arange(scaled.shape[0]) / sampling_rate

np.savez(
    "data/2_01_A01_vm_corrected.npz",
    time_s=t,
    current_nA=current_raw,
    voltage_mV=vm_mV,
    sampling_rate_Hz=sampling_rate,
)
print("Saved -> data/2_01_A01_vm_corrected.npz")

import matplotlib
matplotlib.use("Agg")   # headless backend — saves to file, no display needed
import matplotlib.pyplot as plt

fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, figsize=(10, 6))

ax1.plot(t, current_raw, lw=0.5)
ax1.set_ylabel("Current (nA)")
ax1.set_title("2_01_A01 — corrected (Vm ÷10)")

ax2.plot(t, vm_mV, lw=0.5)
ax2.set_ylabel("Vm (mV)")
ax2.set_xlabel("Time (s)")
ax2.axhline(-120, color='r', ls='--', lw=0.5, alpha=0.5, label='-120 mV')
ax2.axhline(110,  color='r', ls='--', lw=0.5, alpha=0.5, label='+110 mV')
ax2.legend(loc='upper right', fontsize=8)

plt.tight_layout()
plt.savefig("data/2_01_A01_corrected.png", dpi=150)
print("Saved plot -> data/2_01_A01_corrected.png")
