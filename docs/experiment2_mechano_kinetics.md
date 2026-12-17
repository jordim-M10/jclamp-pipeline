# Experiment 2 — Mechanical Kinetics: PIEZO1 vs PIEZO1+TMEM16F-M522K

## Goal
Compare mechanically-activated current kinetics between PIEZO1-only cells and
PIEZO1 + TMEM16F-M522K (constitutive scramblase) co-transfected cells, using
8 µm/ms stiff-probe stimulation.

## Conditions (folder naming)
- Folders: JM26XXXX_<experiment#>_<condition>
    - "P1"       = P1KO + PIEZO1-IRES2-EGFP.
    - "P1_T16-C" = P1KO + PIEZO1-IRES2-EGFP + TMEM16F-M522K-mScarlet.
                   ("-C" = constitutive; M522K scrambles constitutively.)
    - Examples: JM26XXXX_2_P1 , JM26XXXX_2_P1_T16-C
- Cell numbering in .abf filenames RESTARTS per condition/folder.
- Agent determines condition from the FOLDER name.

## Core definitions (apply throughout)
- ANALYSIS WINDOW: after the ramp-artifact blank (AGENTS.md ISSUE #7), through the
  stimulus hold. Never search for peaks inside the blank.
- PEAK CURRENT (per episode): max current magnitude within the analysis window.
- MAX CURRENT (per cell): the largest peak magnitude across the episodes of the
  saved B06–B12 file for that cell; note the EPISODE and its stiff-probe µm.
- CURRENT DENSITY (pA/pF): for each episode, Peak Current ÷ cell capacitance.
  Capacitance is in the experiment data folder file cell_stats.csv.
- PEAK CURRENT DENSITY (per episode): peak current ÷ cell capacitance (pA/pF).
- MAX CURRENT DENSITY (per cell): max current ÷ cell capacitance (pA/pF).
- I50 TRACE (per cell): the single episode whose peak current is CLOSEST TO 50% of
  that cell's MAX current (closest in current amplitude, NOT along displacement).
  Kinetics (time-to-peak, tau decay) are measured on THIS episode.
    - NOTE: IX curves do NOT saturate, so "MAX current" is the largest MEASURED
      value (~9 µm), not a true physiological max. Thus I50 = 50% of an arbitrary
      endpoint. (Considered I75 for SNR; RETAINING I50 for now — provisional, revisit.)
- I50 DEPTH: the stiff-probe µm (and episode index) of the I50 trace from the
  −70 mV block (B06–B12). This depth is LOCKED and reused for Analysis 5.
- CORRECTED TOTAL CELL FLUORESCENCE — CTCF (arbitrary units / ms): operator computes
  from a 2D FIJI ROI of the cell body, background-subtracted, then EXPOSURE-CORRECTED
  (divided by exposure time). Provided in cell_stats.csv.
- MEAN BACKGROUND-CORRECTED INTENSITY (arbitrary units / ms), per fluorophore,
  EXPOSURE-CORRECTED (matches the CTCF convention):
      mean_bg_corrected_intensity = (mean_cell − mean_bg) / exposure_time
  - Background is subtracted BEFORE dividing by exposure time.
  - Use each fluorophore's OWN exposure time (EGFP vs mScarlet differ).
  - Comparable ACROSS CELLS for the SAME fluorophore only — NOT across fluorophores
    (different filters / quantum yields).
- cell_stats.csv expected columns (CONFIRM exact names): cell_id, Cm_pF, Rs_MOhm,
  Ileak_nA, CTCF_EGFP, mean_cell_EGFP, mean_bg_EGFP, exp_time_EGFP_ms,
  CTCF_mScarlet, mean_cell_mScarlet, mean_bg_mScarlet, exp_time_mScarlet_ms.
  (CTCF values are already background-subtracted and exposure-corrected.)
## Fluorescence-metric caveats (IMPORTANT — flag in outputs)
- EGFP is IRES2-driven: an INDIRECT, non-linear proxy for PIEZO1 (not fused to
  PIEZO1). IRES coupling + trafficking variability impose an interpretive ceiling;
  a weak/absent correlation does NOT prove "expression doesn't drive current."
- mScarlet is a FUSION (TMEM16F-M522K-mScarlet): a MORE DIRECT abundance reporter
  for TMEM16F than the IRES EGFP.
- Use MEAN BACKGROUND-CORRECTED INTENSITY (not raw CTCF) as the primary expression
  metric where size-independence matters; also check mean intensity vs Cm for any
  residual cell-size confound.

## Data sources per analysis
- IX plot + Analyses 2, 3, 4: use the saved B06–B12 file (−70 mV holding), one curve
  per cell. If no such file exists, construct from B01–B05 files and FLAG the cell.
    - Difference: B06–B12 use 500 ms indentation and 8 µm/ms rise; B01–B05 vary speed
      (0.5–8 µm/ms) and use 250 ms indentation. Account for this when mixing sources.
- Analysis 5 (tau vs voltage): use B06–B12 (−70 mV), B13–B19 (−10 mV),
  B20–B26 (+40 mV) at the LOCKED I50 depth (see Analysis 5).
- Ideally the relevant B file(s) are complete (cell did not die / lose seal). FLAG
  partial recordings per analysis; INCLUDE partial recordings for DAILY analysis if
  there are ≥3 current steps. Exclude from FINAL cross-group analysis case-by-case.

================================================================================
## ANALYSIS 0 — Fluorescence vs function correlations
================================================================================
Tests whether expression level predicts mechanosensitivity / response magnitude.

- Correlations to build (scatter plots):
    1. MEAN BACKGROUND-CORRECTED INTENSITY vs MAX CURRENT DENSITY (pA/pF).
    2. CTCF vs MAX CURRENT (raw).
    (Provide both the size-controlled version (#1) and the raw-total version (#2);
     report both transparently.)
- Also correlate against X-THRESHOLD (see Analysis 1 correlation block) so both
  threshold and magnitude are covered.
- Per-condition plots:
    - P1: one plot per correlation (EGFP only).
    - P1_T16-C: TWO plots per correlation — EGFP (PIEZO1 proxy) and mScarlet
      (TMEM16F-M522K proxy).
- Stats on EACH plot: Pearson r, r², p; Spearman ρ, p; and n.
- HYPOTHESES to state in output:
    - EGFP (PIEZO1 proxy): higher PIEZO1 expression may lower threshold / increase
      current (indirect IRES proxy — interpretive ceiling).
    - mScarlet (TMEM16F-M522K proxy): VARYING LEVELS OF TMEM16F EXPRESSION COULD
      VARY THE EXTENT OF SCRAMBLASE ACTIVITY AND THEREBY ALTER THRESHOLDS /
      current kinetics. The mScarlet correlation tests this dose-dependence.
- CAVEATS (flag): IRES2-EGFP is an indirect PIEZO1 proxy; mScarlet is a more direct
  (fusion) TMEM16F reporter; check expression metrics vs Cm for residual size
  confound; frame as preliminary at small n (report CIs where feasible).

================================================================================
## ANALYSIS 1 — X-threshold between conditions
================================================================================
- Metric: X-threshold (µm where current first appears), from the B05 file
  (AUTHORITATIVE; see docs/recording_sequence.md threshold cross-validation).
- Inclusion: cell has a complete B05 trace.
- Trigger: once ≥5 good cells per condition (continue adding as acquired).
- Outputs:
    1. BAR GRAPH: mean X-threshold per condition; n = CELLS as scatter dots;
       SEM error bars.
    2. OVERLAY (one per condition; two current-vs-time figures): overlay the
       onset/threshold traces for each cell so the operator can visually inspect the
       current at threshold and how the detected peaks look.
    3. CORRELATION SCATTER: X-THRESH vs MEAN BACKGROUND-CORRECTED INTENSITY.
       - P1: one plot (EGFP). P1_T16-C: two plots (EGFP = PIEZO1 proxy;
         mScarlet = TMEM16F proxy, testing the scramblase dose hypothesis).
       - Stats on each plot: Pearson r, r², p; Spearman ρ, p; n.
- Cross-validate agent threshold vs operator-implied threshold
  (recording_sequence.md); flag large differences (> ~1 µm). B05 is authoritative
  over B06–B12.

================================================================================
## ANALYSIS 2 — Slope at I50 of the IX curve between conditions
================================================================================
- IX curve (per cell): PEAK CURRENT DENSITY (pA/pF) vs indentation depth (µm), from
  the saved B06–B12 file episodes. (Use DENSITY so curves are comparable across cells.)
- Fit the (density) IX curve with an EXPONENTIAL (e.g., I = A·(1 − e^(−X/τx)) + C or a
  rising single-exponential — document the exact form used).
    - DECISION (provisional): exponential, because early cells do NOT plateau, making
      a saturating Boltzmann inappropriate. Revisit if later cells saturate; flag
      poor fits.
- Metric: SLOPE at the I50 point of the FITTED NORMALIZED (density) curve
  (dI/dX evaluated at the X corresponding to the cell's I50). One value per cell.
  (Slope is computed on the DENSITY-normalized IX fit, NOT the raw-current fit.)
- Inclusion: cell did NOT die / lose seal during B06–B12.
- Outputs:
    1. BAR GRAPH: mean slope@I50 (from normalized IX) per condition; n = CELLS as
       scatter dots; SEM bars.
    2. IX NORMALIZED OVERLAY (one figure, both conditions):
        - Each cell's FITTED density-normalized IX curve plotted translucent,
          colored by condition (two colors).
        - A BOLD "average" fit per condition obtained by FITTING THE POOLED density
          DATA POINTS from all cells of that condition together (not averaging
          params). Individual cell fits sit translucent in the same color.

================================================================================
## ANALYSIS 3 — Time-to-peak between conditions (I50 trace)
================================================================================
- Metric: TIME-TO-PEAK of the I50 TRACE (per cell), within the analysis window
  (post-blank).
- Inclusion: valid I50 trace (complete B06–B12).
- Outputs (same format as Analysis 1):
    1. BAR GRAPH: mean time-to-peak per condition; n = CELLS; SEM bars.
    2. OVERLAY (one per condition): overlay the I50 traces (current vs time) for each
       cell so the operator can visually inspect the peaks being measured.

================================================================================
## ANALYSIS 4 — Tau decay between conditions (I50 trace)
================================================================================
- Metric: TAU of decay (inactivation) of the I50 TRACE (per cell).
    - Single-exp fit default; double-exp fallback if single fits poorly — document
      which was used per trace.
- Inclusion: valid I50 trace (complete B06–B12).
- Outputs (same format as Analyses 1/3):
    1. BAR GRAPH: mean tau per condition; n = CELLS; SEM bars.
    2. OVERLAY (one per condition): overlay the I50 traces with their fitted decay.

================================================================================
## ANALYSIS 5 — Tau decay of I50 at different holding voltages
================================================================================
- Compares tau decay at three voltages, at the SAME (locked) mechanical depth:
    - −70 mV → B06–B12 ; −10 mV → B13–B19 ; +40 mV → B20–B26
- DEPTH LOCKING (important):
    - Determine the I50 DEPTH from the −70 mV block (B06–B12).
    - Use that SAME depth/episode (identical mechanical stimulus) in the B13–B19 and
      B20–B26 files for the tau measurement.
    - Rationale: PIEZO1 current amplitude changes with voltage, so re-deriving
      "50% of max" per block would pick different depths. Locking depth isolates the
      VOLTAGE effect on tau from the mechanical-stimulus effect.
    - If the locked depth episode is missing/invalid in a voltage block, flag and
      exclude that voltage for that cell.
- PRE-FIX CAVEAT (AGENTS.md #6): pre-11/19/26 B13–B19 and B20–B26 did NOT reach
  −10/+40 mV (sat at ≈ −80 mV). EXCLUDE pre-fix data from the Analysis 5 voltage
  comparison (not valid voltage data); flag.
- Inclusion: valid locked-depth I50 trace in each voltage block being compared.
- Outputs:
    1. BAR GRAPH: 2 condition labels (P1, P1_T16-C) × 3 voltage bars each
       (−70, −10, +40 mV) = 6 BARS total; n = CELLS as scatter dots; SEM bars.
    2. (Optional) overlay of locked-depth I50 traces across the 3 voltages per
       condition with fitted decays.

================================================================================
## Per-folder (per-day) outputs
================================================================================
- Notebook running all plots for all cells in the folder.
- Summary IX NORMALIZED (density) plot averaging all cells for that day (per condition).
- Summary CORRELATION plots (Analysis 0 + Analysis 1 correlations):
  fluorescence vs X-thresh, fluorescence vs max current density, CTCF vs max current.
- Summary CSV: per cell — condition, Xthresh (B05), max current + episode + µm,
  max current density (pA/pF), I50 depth/episode, time-to-peak, tau (−70), tau (−10),
  tau (+40), slope@I50 (normalized IX), mean_bg_corrected_intensity (EGFP, mScarlet),
  CTCF (EGFP, mScarlet), Cm, included/excluded per analysis + reason, pre/post-fix flag.

## General inclusion / flagging
- n = CELLS for all bar graphs (one value per cell per analysis; NOT per recording).
- Only include cells meeting per-analysis completeness criteria (no seal loss during
  the relevant protocol). Record seal-loss step if it occurs; include a cell only in
  the analyses for which it has complete, valid data.
- Save all figures as SVG / interactive HTML; corrected data as .npz (AGENTS.md).
- State fit choices (exp/Boltzmann, single/double-exp) and flag provisional ones.
- IX FIT FORM: exponential (provisional, since early data do not plateau). Revisit
  Boltzmann only if saturation appears. State the exact exponential form; flag poor fits.
- Correlation stats: always report Pearson r/r²/p AND Spearman ρ/p AND n; frame
  small-n correlations as preliminary.
