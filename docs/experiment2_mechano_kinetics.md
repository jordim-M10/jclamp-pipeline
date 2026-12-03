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
    - (⚠️ CONFIRM whether experiment# is included for Exp 2.)
- Cell numbering in .abf filenames RESTARTS per condition/folder.
- Agent determines condition from the FOLDER name.

## Core definitions (apply throughout)
- ANALYSIS WINDOW: after the ramp-artifact blank (AGENTS.md ISSUE #7), through the
  stimulus hold. Never search for peaks inside the blank.
- PEAK current (per episode): max current magnitude within the analysis window.
- MAX current (per cell): the largest peak magnitude across the episodes of the
  saved B06–B12 file for that cell; note the EPISODE and its stiff-probe µm.
- I50 TRACE (per cell): the single episode whose peak current is CLOSEST TO 50% of
  that cell's MAX current (closest in current amplitude, NOT along displacement).
  Kinetics (time-to-peak, tau decay) are measured on THIS episode.
- I50 DEPTH: the stiff-probe µm (and episode index) of the I50 trace from the
  −70 mV block (B06–B12). This depth is LOCKED and reused for Analysis 5
  (see below).

## Data sources per analysis
- IX plot + Analyses 2, 3, 4: use the saved B06–B12 file (−70 mV holding), one
  curve per cell.
- Analysis 5 (tau vs voltage): use B06–B12 (−70 mV), B13–B19 (−10 mV), B20–B26
  (+40 mV) at the LOCKED I50 depth (see Analysis 5).
- Inclusion requires the relevant B file(s) to be complete (cell did not die /
  lose seal during that protocol). Flag and exclude partial recordings per analysis.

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
    2. OVERLAY (one per condition, so two current-vs-time figures): overlay the
       onset/threshold traces for each cell, so the operator can visually inspect
       the current at threshold and how the detected peaks look.
- Cross-validate agent threshold vs operator-implied threshold (recording_sequence.md);
  flag large differences (> ~1 µm). B05 is authoritative over B06–B12.

================================================================================
## ANALYSIS 2 — Slope at I50 of the IX curve between conditions
================================================================================
- IX curve (per cell): PEAK current vs. indentation depth (µm), from the saved
  B06–B12 file episodes.
- Fit the IX curve with an EXPONENTIAL (current form, e.g., I = A·(1 − e^(−X/τx)) + C
  or a rising single-exponential — document the exact form used).
    - DECISION (provisional): exponential is used for now because early cells
      (first two) do NOT plateau, making a saturating Boltzmann inappropriate.
    - REVISIT if later cells show saturation; flag if the exponential fits poorly.
- Metric: SLOPE at the I50 point of the FITTED curve (dI/dX evaluated at the X
  corresponding to the cell's I50). One slope value per cell.
- Inclusion: cell did NOT die / lose seal during B06–B12.
- Outputs:
    1. BAR GRAPH: mean slope@I50 per condition; n = CELLS as scatter dots; SEM bars.
    2. IX OVERLAY (one figure, both conditions): 
        - Each cell's FITTED IX curve plotted translucent, colored by condition
          (two colors).
        - A BOLD "average" fit per condition obtained by FITTING THE POOLED DATA
          POINTS from all cells of that condition together (not averaging params).
          Individual cell fits sit translucent in the background of the same color.

================================================================================
## ANALYSIS 3 — Time-to-peak between conditions (I50 trace)
================================================================================
- Metric: TIME-TO-PEAK of the I50 TRACE (per cell), measured within the analysis
  window (post-blank).
- Inclusion: cell has a valid I50 trace (complete B06–B12).
- Outputs (same format as Analysis 1):
    1. BAR GRAPH: mean time-to-peak per condition; n = CELLS; SEM bars.
    2. OVERLAY (one per condition): overlay the I50 traces (current vs time) for
       each cell so the operator can visually inspect the peaks being measured.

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
    - −70 mV  → B06–B12
    - −10 mV  → B13–B19
    - +40 mV  → B20–B26
- DEPTH LOCKING (important):
    - Determine the I50 DEPTH from the −70 mV block (B06–B12).
    - Use that SAME depth/episode (identical mechanical stimulus) in the B13–B19
      and B20–B26 files for the tau measurement.
    - Rationale: PIEZO1 current amplitude changes with voltage, so re-deriving "50%
      of max" per block would pick different depths. Locking depth isolates the
      VOLTAGE effect on tau from the mechanical-stimulus effect.
    - If the locked depth episode is missing/invalid in a voltage block, flag and
      exclude that voltage for that cell.
- PRE-FIX CAVEAT (AGENTS.md #6): pre-11/19/26 B13–B19 and B20–B26 did NOT reach
  −10/+40 mV (sat at ≈ −80 mV). EXCLUDE pre-fix data from Analysis 5 voltage
  comparison (it is not valid voltage data); flag.
- Inclusion: valid locked-depth I50 trace in each voltage block being compared.
- Outputs:
    1. BAR GRAPH: 2 condition labels (P1, P1_T16-C) × 3 voltage bars each
       (−70, −10, +40 mV) = 6 BARS total; n = CELLS as scatter dots; SEM bars.
    2. (Optional) overlay of the locked-depth I50 traces across the 3 voltages per
       condition with fitted decays.

================================================================================
## Per-folder (per-day) outputs
================================================================================
- Notebook running all plots for all cells in the folder.
- Summary IX plot averaging all cells for that day (per condition).
- Summary CSV: per cell — condition, Xthresh (B05), max current + episode + µm,
  I50 depth/episode, time-to-peak, tau (−70), tau (−10), tau (+40), slope@I50,
  included/excluded per analysis + reason, pre/post-fix flag.

## General inclusion / flagging
- n = CELLS for all bar graphs (one value per cell per analysis; NOT per recording).
- Only include cells meeting the per-analysis completeness criteria (no seal loss
  during the relevant protocol).
- Record seal loss step if it occurs; include a cell only in the analyses for which
  it has complete, valid data.
- Save all figures as SVG / interactive HTML; corrected data as .npz (AGENTS.md).
- State fit choices (exp/Boltzmann, single/double-exp) and flag provisional ones.
- IX FIT FORM: exponential (provisional, since early data do not plateau).
  Revisit Boltzmann only if saturation appears. State the exact exponential form
  and flag poor fits.
