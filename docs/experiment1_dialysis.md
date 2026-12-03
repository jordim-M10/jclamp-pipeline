# Experiment 1 — Internal Solution Dialysis via IV / Reversal-Potential Shifts

## Goal
Determine how fast the pipette internal solution dialyzes the cytoplasm by tracking
how the IV curve (and reversal potential, Erev) shifts over time after break-in.
Compare two internal solutions.

## Design
- Cells: N2a P1KO, NO transfection. Whole-cell voltage clamp.
- Two internal solutions compared:
    (1) CsMeSO3 + 5 mM EGTA
    (2) CsCl   + 5 mM BAPTA
- All recordings are A01: voltage steps −120 → 110 mV, 10 mV increments,
  24 episodes, ~100 ms per step.
- A01 is repeated throughout the experiment (interleaved after each B-type
  recording in the full sequence; see docs/recording_sequence.md). For Exp 1,
  ALL A01 recordings for a cell are used.

## Condition encoding (folder naming)
- Folders: JM26XXXX_<experiment#>_<condition>
    - condition = internal solution for Exp 1.
    - Exact strings: "CsMeSO3" (= CsMeSO3 + 5 mM EGTA) and "CsCl" (= CsCl + 5 mM BAPTA).
    - Example: JM261201_1_CsMeSO3 , JM261201_1_CsCl
- Cell numbering in .abf filenames RESTARTS for each condition/folder.
- The agent determines a cell's internal solution from its FOLDER name
  (match the condition string).

## Per-episode current for the IV
- STEADY-STATE current = mean current over a window centered on ~50 ms into each
  100 ms voltage step (mid-step; avoids onset capacitive transients and any
  end-of-step transients). Suggested window: 45–55 ms into the step (CONFIRM width).
- (Dialysis/leak IVs use steady-state, not peak.)

## Reversal potential (Erev)
- For each A01 IV curve: find Erev by LINEAR INTERPOLATION between the two voltage
  points that bracket the zero-current crossing.
- Report Erev as command (uncorrected) voltage unless LJP explicitly applied
  (see AGENTS.md LJP section).

## Timing
- Track TIME from cell break-in (metadata timestamp of the FIRST recording for that
  cell) to each A01's timestamp. Report elapsed seconds per A01.

## Per-cell output: IV overlay over time
- ONE figure per cell.
- Overlay the IV curve from every A01 recording as a separate line, COLORED by
  elapsed time (colormap; include a colorbar/legend labeling elapsed time per line).
- Mark (dot) the Erev crossing on each line.
- Axes: x = membrane voltage (mV, command/uncorrected), y = current (nA).
- Save as SVG / interactive HTML (see AGENTS.md plotting requirements).

## "Good cell" inclusion criteria
A cell is INCLUDED only if ALL of:
1. Ileak < 0.05 nA at break-in.
2. Sufficient A01 recordings across the experiment.
3. Has an A01 recording whose elapsed time is within ±60 s of 600 s (10 min).
   - If NO A01 falls within 1 min of 600 s → FLAG and EXCLUDE the cell.

## ΔErev metric (per cell)
- ΔErev = Erev(A01 closest to 600 s) − Erev(first A01).
    - "closest to 600 s" = the A01 whose elapsed time is nearest to 10 min, provided
      it is within ±60 s of 600 s (else exclude, per criteria above).
- One ΔErev value per included cell.

## Final group output: bar graph (once ≥10 good cells per internal)
- Trigger: ≥10 good cells per internal solution; continue adding cells as acquired.
- Bar graph:
    - x-axis: two groups — (1) CsMeSO3/EGTA, (2) CsCl/BAPTA.
    - y-axis: MEAN ΔErev per group.
    - Error bars: SEM.
    - Overlay individual-cell scatter dots.
- Save as SVG / interactive HTML.

## Output summary CSV
- Per cell: internal solution, break-in time, list of A01 elapsed times + Erev each,
  Erev(first), Erev(~10 min), ΔErev, Ileak, included/excluded + reason.

## Caveats / flags
- LJP uncorrected unless applied; both internals share the recording solutions so the
  between-group comparison is internally consistent (state this).
- Pre-fix command-voltage issue (AGENTS.md #6) does NOT affect A01 IV protocols the
  same way as BXX, BUT verify A01 voltage steps actually reached commanded levels
  (especially for pre-11/19/26 data) — cross-check the Vm channel against command.
- Flag any cell excluded (and why) in the summary CSV.
