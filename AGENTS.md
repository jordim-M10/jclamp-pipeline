# AGENTS.md — jClamp Electrophysiology Analysis Pipeline

## Purpose
This file standardizes context for AI agents working on patch-clamp /
PIEZO1 electrophysiology data analysis. Read this before any analysis task.

## Operator background
- Limited coding background; building rigorous, reproducible, agentic workflows.
- Prefer explicit, well-commented code and explanations of *why*, not just *how*.
- Working on a headless cluster (FarmShare/Sherlock) via AgentView (Open OnDemand).

## PLOTTING REQUIREMENTS (apply to ALL figures)
- Matplotlib `Agg` backend (headless; no X server). Save figures to file; view
  in AgentView viewer pane.
- PREFER VECTORIZED, INTERACTIVE formats so traces can be ZOOMED:
    - Default: SVG (vectorized, scalable, zoomable).
    - For pan/zoom/hover on long traces: interactive HTML (Plotly preferred;
      mpld3/Bokeh acceptable). AgentView renders interactive HTML in viewer pane.
    - PNG only as a quick raster fallback.
- Always include axis labels with units, titles, and reference lines at known
  command/validation levels. Thin line widths so zoomed traces stay legible.

## CURRENT PRIORITY — Build a robust analysis pipeline
Two file types must be auto-detected and routed (see PROTOCOL DECODING):
  (A) STIFF-PROBE files (mechanical indentation / PIEZO1 currents)
  (B) VOLTAGE-STEP files (IV protocols)

### Displacement calibration (stiff-probe) — CRITICAL
- Indentation depth (µm) is encoded via command-voltage → displacement calibration
  measured under the microscope. Operator will provide a file listing
  command-voltage ↔ displacement for each stack.
- CURRENT STACK: "3D-printed large stack"
    - Calibration: y = 0.799·x
        where y = command voltage in **V**, x = displacement in **µm**.
    - To convert command voltage → displacement: x = y / 0.799
- Protocol convention:
    - Protocols START at 1 µm; the first step uses 799 mV exactly
    - Increments are typically 0.5 µm per episode ≈ 399.5 mV per episode.
    - Protocols typically END at 9 µm, but THERE ARE EXCEPTIONS — always
      determine the actual range from the file/protocol list, do not assume 9 µm.
- Each episode → map to its indentation depth (µm) using the above.
  Always CROSS-CHECK derived µm against the protocol list and the stimulus channel.

### (A) STIFF-PROBE pipeline — required outputs
1. **X threshold at which current starts** (indentation depth µm where current
   first appears).
   - Classifier (mimic "by-eye" identification):
       - Baseline mean & SD from FIRST 5 ms of each episode.
         (VERIFY baseline window is stimulus-free; if onset ramp intrudes within
          5 ms, shorten/adjust the baseline window and document.)
       - Current counts as "started" when it exceeds baseline mean ± 3 SD AND
         the crossing is SUSTAINED for ≥1 ms (avoid single-sample noise triggers).
       - ALSO attempt small-peak detection via slope changes (derivative):
         identify a genuine deflection/peak shape, not just a threshold crossing.
       - Combine: prefer a sustained threshold crossing that coincides with a
         slope-defined deflection. Document which criterion fired.
2. **Max current**, and: the EPISODE it occurred on, and the stiff-probe µm at
   that episode.
3. **I50 trace** = the episode whose PEAK current is CLOSEST TO 50% OF MAX PEAK
   CURRENT (closest in current amplitude, NOT along the displacement axis).
   For the I50 trace, extract:
     - **Time-to-peak**.
     - **Tau of decay (inactivation)** fit.  (Fit form: single-exp default;
        allow double-exp fallback if single fits poorly — document choice.)
4. **I–X plot** (peak current vs. indentation depth X) with a fitted curve:
   - Fit form: exponential OR Boltzmann — NOT YET DECIDED (current may not
     plateau → Boltzmann may be inappropriate). DISCUSS before finalizing; flag
     if data doesn't support a saturating fit.
   - From the fitted I–X curve, also extract:
       - **Slope at the I50 point** on the fitted curve (dI/dX evaluated at the
         X corresponding to I50). Report this as a parameter.

### (B) VOLTAGE-STEP pipeline — required outputs
1. **IV plot** (current vs. membrane voltage).
   - Label the TIME INTO THE RECORDING in the TOP-RIGHT of the plot.
2. **Reversal potential** — compute and annotate on the IV plot.
   - Report as command (uncorrected) unless LJP explicitly applied (see LJP).
- (Acquisition details for IV measurement to be provided later by operator.)

## PROTOCOL DECODING (how to route files)
- Use jClamp_protocols.csv to find protocol IDs with associated time frames, stating
  whether each is voltage-step or stiff-probe and the episode structure.
- Use protocol_partitions.csv to get information on voltage steps and piezo commands at each partition in a trace.
- **DO NOT 100% TRUST THIS LIST** — operator makes typos.
- CROSS-VERIFY against actual file contents:
    - Channel contents, episode count, command-waveform shape, value ranges.
    - Confirm a "voltage-step" file actually steps Vm; a "stiff-probe" file has
      graded mechanical/indentation episodes consistent with the calibration.
    - For stiff-probe: check that derived µm steps (via calibration) match the
      claimed range (e.g., 1→9 µm in 0.5 µm steps); flag exceptions.
    - If list and data DISAGREE, FLAG IT clearly; do not silently proceed.
- Use the list as a PRIOR; the data is GROUND TRUTH.
- jClamp has issues with small episode increments so timing of fast stimulations like 8 um/ms may be off by a few ms. Note if present in the data before continuing.

## FILE STRUCTURE
- Operator provides experiment folder with initials (JM) and date (YYMMDD) in patch_data directory
- In each folder live the abf files with structure cellnumber\_recordingnumber\_protocolid.abf. Example: "2\_01\_A01.abf" means cell 2, recording 1, protocol A01. 
- For each experiment folder uploaded, create a notebook that runs all the plots created for those cells, and a summary IX plot averaging all cells for that day. 
- Additionally, output a summary csv that is a table of all the metrics for each cell previously stated (i.e. Max current, Xthresh, Tau decay, etc.)

## Experimental context
- Cell lines: WT and PIEZO1-KO (P1KO) N2a cells.
- Conditions: P1KO, P1KO+PIEZO1-IRES2-EGFP, P1KO+TMEM16F-M522K-EGFP, P1KO+PIEZO1-IRES2-EGFP+TMEM16F-M522K-EGFP.
- Mechanically-activated PIEZO1 currents (whole-cell), ~5 ms time-to-peak. Could be different in my data.
- Mechanical stim via piezo stack + Crawford amplifier; probe indentation.

## Rig / acquisition configuration
- Amplifier: Axopatch 200A. DAQ: IoTech PersonalDaq/3000. Software: jClamp.
- Command sensitivity: 20 mV/V. D/A Vclamp Ch0 scaling = 0.05 (=1/20).
- Scaled output: current, α·β mV/pA; whole-cell typically β=1.
- jClamp channel assignment:
    - Ch 0 = Current (nA)
    - Ch 1 = Voltage (10×Vm monitor)   [see KNOWN ISSUES #1]
    - Ch 2 = Piezo command / stimulus monitor (2H)  [not always saved]
- 10×Vm monitor outputs 10× true Vm; divide by 10 for true Vm.
- Sampling rate: see File format / KNOWN ISSUE #5 (neo misreports it).

## File format
- Files are .abf v1.2 (Axon Binary Format), float data. Data is EPISODIC.
- Read with `neo.rawio.AxonRawIO` (low-level), NOT `read_block()` — see ISSUE #2.
- pyabf CANNOT read these files ("Support for float data is not implemented").
- Sampling rate = 1e6 / `fADCSampleInterval` (header, µs): 50 kHz for 2-channel
  (IV) files, 33.3 kHz for 3-channel (stiff-probe) files. Do NOT use neo's
  reported rate — see ISSUE #5.
- Episode count = header `lActualEpisodes`.

## KNOWN ISSUES (recurring — handle automatically)

### #1 — Pre-fix Vm channel misconfiguration (traces before [11/19/26])
- 10×Vm channel (Ch 1) acquired with WRONG units/gain: exported as 'nA', gain=1.
- Recorded NUMBER is actually raw volts of the 10×Vm signal.
- CORRECTION: multiply recorded value by 100 → mV (÷10 undo 10×, ×1000 V→mV).
- VALIDATED on trace 2_01_A01 at 3 levels:
    -120 mV → -1.198 → -119.8 mV ;  -100 mV → -0.994 → -99.4 mV ;
    +110 mV →  1.099 →  109.9 mV  (slope ≈ 0.01, intercept ≈ 0).
- Post-fix traces do NOT need this correction.

### #2 — ABF header declares 16 channels but only 2–3 saved
- jClamp writes header metadata for all 16 DAQ channels even when fewer saved.
- `read_block()` crashes: "index N out of bounds for axis 1 with size M".
- FIX: `AxonRawIO` + `get_analogsignal_chunk(stream_index=0)`; index only real
  channels. Check `scaled.shape[1]` for actual count.

### #3 — Episodic (sweep) structure not preserved by raw reader
- Flat array from `get_analogsignal_chunk` concatenates all sweeps.
- RESHAPE to (n_sweeps, samples_per_sweep); plot on common 0-based time axis.
- Confirm total_samples divides evenly by n_sweeps; verify against protocol.

### #4 — "units 'unit' cannot be converted" warning
- Placeholder units ('unit' or '') → harmless; assign correct units in code.

### #5 — neo reports the wrong sampling rate
- jClamp stores `fADCSampleInterval` as the PER-CHANNEL interval (20 µs for
  2-ch files, 30 µs for 3-ch files). neo treats it as the aggregate interval
  and divides by the channel count again → reports 25 kHz / 11.1 kHz.
- FIX: fs = 1e6 / fADCSampleInterval → 50 kHz / 33.3 kHz.
- VALIDATED on JM261117: episode durations then match jClamp_protocols.csv
  exactly (A01: 7168 samples = 143.36 ms; B11: 22528 samples = 675.8 ms).

### #6 — Pre-fix command voltage not applied (traces before [11/19/26])
- Same init-file gain/units fault as #1: protocol holding / test-pulse commands
  did not take effect. Cells sat at the −80 mV between-protocol hold (measured
  ≈ −79.5 mV) regardless of protocol (−70, −10, +40 mV), and the −10 mV test
  pulse (partitions 4–6) is absent. NOT intended by operator.
- HANDLING: keep flagging the holding / test-pulse mismatch, but analyze the
  currents as recorded at −80 mV. Pre-fix "B13" files are NOT −10 mV data.
- Recheck on post-fix data that holding matches the protocol.

### #7 — Piezo-ramp stimulus artifact in the current trace
- During the probe ramp the current shows a flat capacitive offset whose
  duration equals the ramp (≈ −100 pA at 1 µm/ms, ≈ −330 pA at 8 µm/ms on
  JM261117), then ringing to ~1 ms after ramp end, then a slow ~−10 pA offset
  that relaxes over ~20 ms — present even in episodes with NO channel current.
- HANDLING: blank [ramp onset − 0.1 ms, ramp end + 1.2 ms] (onset/end from the
  2H monitor) and never search for peaks inside it. Currents that peak during a
  slow ramp (≫ 1 ms) are hidden by the blank → flag those recordings.
- A probe-RETRACTION artifact (sharp, up to ~−1.5 nA) appears at probe-off;
  it is not channel current and lies outside the analysis window.

## ANALYSIS CONVENTIONS

### Liquid Junction Potential (LJP) — UNRESOLVED, flag in outputs
- Separate from gain fix. V_true = V_command − V_LJP.
- JPCalc ~9.1 mV; empirical ~30 mV (DISCREPANCY — likely measurement confound;
  JPCalc probably more reliable). Report "command (uncorrected)" unless applied.

### Units & validation
- Assign units explicitly in code (don't trust .abf metadata).
- Validate scaling against known command levels before trusting output.
- Confirm channel identity by plotting; cross-check vs. protocol list.

## Mechanical stimulation notes
- Ramp commanded ~8 µm/ms; verify DELIVERED speed via 2H monitor.
- Stimulus bandwidth ~400 Hz; Cygnus filter ~5 kHz (can lower to 2–3 kHz).

## OUTPUT EXPECTATIONS
- Flag voltages as LJP-uncorrected unless correction explicitly applied.
- State assumptions/caveats honestly; don't over-claim.
- Save corrected data (.npz) + figures (SVG/interactive HTML) to `data/`.
- When a fit/classifier choice is provisional, say so and explain reasoning.

