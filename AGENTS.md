# AGENTS.md — jClamp Electrophysiology Analysis Pipeline

## Purpose
This file standardizes context for AI agents working on patch-clamp / PIEZO1
electrophysiology data analysis. Read this before any analysis task.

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

## EXPERIMENT & REFERENCE DOCS (read the relevant one per task)
- docs/rig_configuration.md          — full equipment, DAQ connections, calibration,
                                        probe handling (y = 0.799·x; 1 µm=799 mV,
                                        9 µm=7191 mV).
- docs/recording_sequence.md         — standard recording order (A01, B05, B06-B12,
                                        B13-B19, B20-B26), what each is used for, and
                                        the post-stim seal-check test pulse.
- docs/experiment1_dialysis.md       — Exp 1: internal-solution dialysis via IV/Erev
                                        shifts over time (A01 only; 2 internals).
- docs/experiment2_mechano_kinetics.md — Exp 2: PIEZO1 vs PIEZO1+TMEM16F kinetics
                                        (Analyses 1-5: Xthresh, slope@I50, time-to-peak,
                                        tau decay, tau vs holding voltage).
- docs/jClamp_protocols.csv          — protocol feature lookup (IDs, episodes, V, µm).
- docs/protocol_partitions.csv       — within-episode partition timing (incl. the
                                        post-stimulation seal-check test pulse partition).
ALWAYS cross-verify doc/table claims against actual file contents (operator typos).

## CURRENT PRIORITY — Build a robust analysis pipeline
Two file types must be auto-detected and routed (see PROTOCOL DECODING):
  (A) STIFF-PROBE files (mechanical indentation / PIEZO1 currents)
  (B) VOLTAGE-STEP files (IV protocols)

### Displacement calibration (stiff-probe) — CRITICAL
- Indentation depth (µm) is encoded via command-voltage → displacement calibration
  measured under the microscope.
- CURRENT STACK: "3D-printed large stack" (aluminum-wrapped). All protocols are
  calibrated for this stack. A steel-milled stack exists but is NOT yet calibrated.
    - Calibration (PROPORTIONAL, no y-intercept): y = 0.799·x
        where y = command voltage in **V**, x = displacement in **µm**.
    - To convert command voltage → displacement: x = y / 0.799
    - Reference points: 1 µm = 0.799 V (799 mV); 9 µm = 7.191 V (7191 mV);
      0.5 µm increment = 0.3995 V (399.5 mV) per episode.
- Protocol convention:
    - Protocols START at 1 µm (= 799 mV).
    - Increments typically 0.5 µm per episode (≈ 399.5 mV per episode).
    - Protocols typically END at 9 µm, but THERE ARE EXCEPTIONS — always determine
      the actual range from the file/protocol table, do not assume 9 µm.
- Each episode → map to its indentation depth (µm) using the above.
  Always CROSS-CHECK derived µm against the protocol table and the stimulus channel.

### (A) STIFF-PROBE pipeline — required outputs
1. X threshold at which current starts (indentation depth µm where current first appears).
   - Classifier (mimic "by-eye" identification):
       - Baseline mean & SD from FIRST 5 ms of each episode. (VERIFY baseline window
         is stimulus-free; if onset ramp intrudes within 5 ms, shorten/adjust the
         baseline window and document.)
       - Current counts as "started" when it exceeds baseline mean ± 3 SD AND the
         crossing is SUSTAINED for ≥1 ms (avoid single-sample noise triggers).
       - ALSO attempt small-peak detection via slope changes (derivative): identify a
         genuine deflection/peak shape, not just a threshold crossing.
       - Combine: prefer a sustained threshold crossing that coincides with a
         slope-defined deflection. Document which criterion fired.
       - NEVER search inside the ramp-artifact blank window (see KNOWN ISSUE #7).
2. Max current, and: the EPISODE it occurred on, and the stiff-probe µm at that episode.
3. I50 trace = the episode whose PEAK current is CLOSEST TO 50% OF MAX PEAK CURRENT
   (closest in current amplitude, NOT along the displacement axis). For the I50 trace:
       - Time-to-peak.
       - Tau of decay (inactivation) fit. (Single-exp default; double-exp fallback if
         single fits poorly — document choice.)
4. I–X plot (peak current vs. indentation depth X) with a fitted curve:
   - Fit form: EXPONENTIAL (provisional — early data do not plateau; Boltzmann
  inappropriate without saturation). Revisit if later cells saturate; flag poor fits.
   - From the fitted I–X curve, also extract: Slope at the I50 point (dI/dX at the X
     corresponding to I50). Report this as a parameter.

### (B) VOLTAGE-STEP pipeline — required outputs
1. IV plot (current vs. membrane voltage).
   - Label the TIME INTO THE RECORDING in the TOP-RIGHT of the plot.
2. Reversal potential — compute and annotate on the IV plot.
   - Report as command (uncorrected) unless LJP explicitly applied (see LJP).

## PROTOCOL DECODING (how to route files)
- Use docs/jClamp_protocols.csv to find protocol IDs with associated time frames,
  stating whether each is voltage-step or stiff-probe and the episode structure.
- Use docs/protocol_partitions.csv for voltage steps and piezo commands at each
  partition within a trace (including the post-stim seal-check test pulse).
- DO NOT 100% TRUST THESE TABLES — operator makes typos.
- CROSS-VERIFY against actual file contents:
    - Channel contents, episode count, command-waveform shape, value ranges.
    - Confirm a "voltage-step" (A) file actually steps Vm; a "stiff-probe" (B) file has
      graded mechanical/indentation episodes consistent with the calibration.
    - For stiff-probe: check that derived µm steps (via calibration) match the claimed
      range (e.g., 1→9 µm in 0.5 µm steps); flag exceptions.
    - If table and data DISAGREE, FLAG IT clearly; do not silently proceed.
- Use the tables as a PRIOR; the data is GROUND TRUTH.
- jClamp has issues with small episode increments, so timing of fast stimulations like
  8 µm/ms may be off by a few ms. Note if present in the data before continuing.

## FILENAME GRAMMAR
Files follow: <Cell#>_<Recording#>_<ProtocolID>.abf
- Cell#     : 1 digit                (e.g., 2)
- Recording#: 0-padded 2 digits      (e.g., 01)
- ProtocolID: 3 chars = Letter + 0-padded 2 digits  (e.g., A01, B05)
Example: `2_01_A01.abf` → Cell 2, Recording 01, Protocol A01.

### Protocol ID letter convention
- A = VOLTAGE-STEP protocol. No mechanical stimulation. → route to VOLTAGE-STEP pipeline.
- B = STIFF-PROBE protocol. Must include stiff-probe mechanical stimulation; MAY also
      include voltage steps, but mechanical stim is the defining feature. → STIFF-PROBE.
The 2-digit number indexes the protocol table (docs/jClamp_protocols.csv).

## FILE / FOLDER STRUCTURE
- Experiment folders are named: JM26XXXX_<experiment#>_<condition>
    - JM26XXXX = operator initials + date (YYMMDD).
    - experiment# = experiment index.
    - condition = internal solution (Exp 1) or genotype/transfection (other experiments).
    - Examples: JM261201_1_CsMeSO3, JM261201_1_CsCl.
- Cell numbering in .abf filenames RESTARTS for each condition/folder.
- Each folder contains .abf files named <cell>_<recording>_<protocol>.abf
  (e.g., 2_01_A01.abf = cell 2, recording 01, protocol A01).
- The agent determines condition (internal/genotype) from the FOLDER name.
- For each experiment folder uploaded:
    - Create a notebook that runs all plots for those cells, plus a summary IX plot
      averaging all cells for that day (stiff-probe experiments).
    - Output a summary CSV table of all metrics per cell (Max current, Xthresh,
      time-to-peak, tau decay, slope@I50, Erev, etc.)
.
## Experimental context
- Cell lines: WT and PIEZO1-KO (P1KO) N2a cells.
- Conditions: P1KO, P1KO+PIEZO1-IRES2-EGFP, P1KO+TMEM16F-M522K-EGFP,
  P1KO+PIEZO1-IRES2-EGFP+TMEM16F-M522K-EGFP.
- Mechanically-activated PIEZO1 currents (whole-cell), ~5 ms time-to-peak (literature;
  may differ in this data).
- Mechanical stim via piezo stack + Crawford amplifier; probe indentation.

## Rig / acquisition configuration
- Amplifier: Axopatch 200A (gain 2X, low-pass 10 kHz). DAQ: IoTech PersonalDaq/3000.
  Software: jClamp.
- Command sensitivity: 20 mV/V. D/A Vclamp Ch0 scaling = 0.05 (=1/20).
- Scaled output: current, α·β mV/pA; whole-cell typically β=1.
- Cygnus FLA-01 piezo command filter: set to 1 kHz.
- Crawford amplifier bias = 3 (prevents piezo over-compression).
- jClamp channel assignment:
    - Ch 0 = Current (nA)
    - Ch 1 = Voltage (10×Vm monitor) — CURRENTLY ON H1 (an earlier H3 move was
      reverted). [see KNOWN ISSUES #1]
    - Ch 2 = Filtered piezo command / stimulus monitor (2H). SAVED for stiff-probe (B)
      protocols (REQUIRED for ramp-artifact blanking, Issue #7); NOT saved for
      voltage-step (A) protocols.
- 10×Vm monitor outputs 10× true Vm; divide by 10 for true Vm.
- Full rig details: see docs/rig_configuration.md.
- Sampling: 10 µs system clock → per-channel interval 20 µs (2-ch) / 30 µs (3-ch),
  giving fs = 50 kHz (2-ch IV files) / 33.3 kHz (3-ch stiff-probe files).
  See File format / KNOWN ISSUE #5 (neo misreports it).

## File format
- Files are .abf v1.2 (Axon Binary Format), float data. Data is EPISODIC.
- Read with neo.rawio.AxonRawIO (low-level), NOT read_block() — see ISSUE #2.
- pyabf CANNOT read these files ("Support for float data is not implemented").
- Sampling rate = 1e6 / fADCSampleInterval (header, µs, PER-CHANNEL):
    - 50 kHz for 2-channel (IV) files (20 µs/channel).
    - 33.3 kHz for 3-channel (stiff-probe) files (30 µs/channel).
  Do NOT use neo's reported rate — see ISSUE #5.
- Episode count = header lActualEpisodes.

## KNOWN ISSUES (recurring — handle automatically)

### #1 — Pre-fix Vm channel misconfiguration (traces before 11/19/26)
- 10×Vm channel (Ch 1) acquired with WRONG units/gain: exported as 'nA', gain=1.
- Recorded NUMBER is actually raw volts of the 10×Vm signal.
- CORRECTION: multiply recorded value by 100 → mV (÷10 undo 10×, ×1000 V→mV).
- VALIDATED on trace 2_01_A01 at 3 levels: -120 mV → -1.198 → -119.8 mV ;
  -100 mV → -0.994 → -99.4 mV ; +110 mV → 1.099 → 109.9 mV (slope ≈ 0.01, intercept ≈ 0).
- Post-fix traces (on/after 11/19/26) do NOT need this correction.

### #2 — ABF header declares 16 channels but only 2–3 saved
- jClamp writes header metadata for all 16 DAQ channels even when fewer are saved.
- read_block() crashes: "index N out of bounds for axis 1 with size M".
- FIX: AxonRawIO + get_analogsignal_chunk(stream_index=0); index only real channels.
  Check scaled.shape[1] for actual count.

### #3 — Episodic (sweep) structure not preserved by raw reader
- Flat array from get_analogsignal_chunk concatenates all sweeps.
- RESHAPE to (n_sweeps, samples_per_sweep); plot on common 0-based time axis.
- Confirm total_samples divides evenly by n_sweeps; verify against protocol.

### #4 — "units 'unit' cannot be converted" warning
- Placeholder units ('unit' or '') → harmless; assign correct units in code.

### #5 — neo reports the wrong sampling rate
- jClamp stores fADCSampleInterval as the PER-CHANNEL interval (20 µs for 2-ch files,
  30 µs for 3-ch files). neo misinterprets it and reports the wrong rate
  (25 kHz / 11.1 kHz).
- FIX: fs = 1e6 / fADCSampleInterval → 50 kHz (2-ch) / 33.3 kHz (3-ch).
- VALIDATED on JM261117: episode durations then match jClamp_protocols.csv exactly
  (A01: 7168 samples = 143.36 ms; B11: 22528 samples = 675.8 ms).

### #6 — Pre-fix command voltage not applied (traces before 11/19/26)
- Same init-file gain/units fault as #1: protocol holding / test-pulse commands did
  not take effect. Cells sat at the −80 mV between-protocol hold (measured ≈ −79.5 mV)
  regardless of protocol (−70, −10, +40 mV), and the −10 mV test pulse (partitions 4–6)
  is absent. NOT intended by operator.
- IMPORTANT for B13–B19: these are INTENDED to be −10 mV HOLDING protocols (post-fix).
  But PRE-FIX B13–B19 files actually sat at −80 mV, NOT −10 mV. Treat pre-fix B13–B19
  as −80 mV data; post-fix B13–B19 as −10 mV data.
- HANDLING: flag the holding / test-pulse mismatch, but analyze pre-fix currents as
  recorded at −80 mV. Recheck on post-fix data that holding matches the protocol.

### #7 — Piezo-ramp stimulus artifact in the current trace
- During the probe ramp the current shows a flat capacitive offset whose duration
  equals the ramp (≈ −100 pA at 1 µm/ms, ≈ −330 pA at 8 µm/ms on JM261117), then
  ringing to ~1 ms after ramp end, then a slow ~−10 pA offset that relaxes over ~20 ms
  — present even in episodes with NO channel current.
- HANDLING: blank [ramp onset − 0.1 ms, ramp end + 1.2 ms] (onset/end from the 2H
  monitor) and never search for peaks inside it. Currents that peak during a slow ramp
  (≫ 1 ms) are hidden by the blank → flag those recordings.
- A probe-RETRACTION artifact (sharp, up to ~−1.5 nA) appears at probe-off; it is not
  channel current and lies outside the analysis window.

## ANALYSIS CONVENTIONS

### Liquid Junction Potential (LJP) — UNRESOLVED, flag in outputs
- Separate from gain fix. V_true = V_command − V_LJP.
- JPCalc ~9.1 mV; empirical ~30 mV (DISCREPANCY — likely measurement confound; JPCalc
  probably more reliable). Report "command (uncorrected)" unless applied.
- "No reversal at +40 mV" likely a SERIES RESISTANCE error (Rs ≈ 3.6 MΩ; V_error = I×Rs),
  NOT evidence for a large LJP.

### Units & validation
- Assign units explicitly in code (don't trust .abf metadata).
- Validate scaling against known command levels before trusting output.
- Confirm channel identity by plotting; cross-check vs. protocol table.

## Mechanical stimulation notes
- Ramp commanded ~8 µm/ms; verify DELIVERED speed via 2H monitor.
- Cygnus filter set to 1 kHz (NOT 5 kHz — that was an earlier exploratory value).
- Estimated onset-ramp stimulus bandwidth ~400 Hz (below the 1 kHz filter).
- Post-stimulus single-cycle overshoot on retraction = well-damped (expected).
- Post-peak "bumps" on a 2H-clean onset are NOT stack ringing — likely PIEZO1
  inactivation OR holder/pipette mechanical compliance (downstream of 2H monitor).
  Trialing crystal hot glue on the probe mount to reduce drift/compliance.
- Use P1KO condition as a control to distinguish biophysical vs. artifact.

## OUTPUT EXPECTATIONS
- Flag voltages as LJP-uncorrected unless correction explicitly applied.
- State assumptions/caveats honestly; don't over-claim.
- Save corrected data (.npz) + figures (SVG/interactive HTML) to data/.
- When a fit/classifier choice is provisional, say so and explain reasoning.

### #8 — ADC rail depends on the current-channel gain (found JM261218)
- Header `fSignalGain` (Ch0) = 2 → rail ±5 nA (JM261117); = 1 → rail ±10 nA (some JM261214 files, all JM261218).
- HANDLING: `io.load` sets `R.rail_pA = 10000 / gain − 10`; saturation checks use it. A fixed 5 nA rail
  wrongly discarded genuine 5–10 nA episodes. (JM261214 re-checked: no result changes.)

### #9 — B27–B30 = mechano-IV (fixed probe depth + voltage steps; first used JM261218)
- No partition rows in protocol_partitions.csv. From data: −70 mV hold → step (−120…+110 mV, 10 mV/ep) at
  ~45 ms → probe ramp ~79 ms (8 µm/ms) → 500 ms hold → −10 mV test pulse after probe-off.
- Routed as `mechano_iv` (src/jclamp/mechano_iv.py): per-episode pre-probe baseline at the step voltage,
  peak + isochronal MA current, Erev from the isochronal IV (plus Rs-corrected Erev in the day summary).
- Episodes run monotonically in voltage → rundown confounded with voltage. Verify the fixed depth from the
  2H monitor: JM261218 P1_T16-C `2_05_B29` was actually run with the B28 (5 µm) parameter file.

### #10 — Cell-death episode itself must be excluded (found JM261218 P1_T16-C 3_07_B05 ep 14)
- The poke that breaks the membrane shows a large current that does not decay, persists after probe-off,
  and is followed by a baseline jump. The baseline-jump test only caught the FOLLOWING episodes, so the
  breakdown episode entered the I-X curve as Imax.
- HANDLING (stiff_probe QC): exclude an episode when the current in the last 20 ms of the probe hold,
  30–48 ms after probe-off, AND in the episode's last 5 ms all differ from the pre-stim baseline by > 200 pA
  (same sign). End-of-episode requirement: keeps decaying slow-deactivation tails at +40 mV. End-of-hold
  requirement (operator decision): if the current decayed during the poke and the cell fails only AFTER
  retraction (JM261214 P1_T16-C 2_03_B09 ep 3), the episode is kept.
