# Recording Sequence — Standard Patch Experiment (Mechanical Stimulation)

## Purpose
Defines the standard order of recordings in a single patched-cell experiment,
what each recording is used for, how protocol selection works, and the
post-stimulation seal-check test pulse. See docs/jClamp_protocols.csv for exact
per-protocol features and docs/protocol_partitions.csv for within-episode timing.

## Standard recording order
A01 is interleaved after every B-type recording to track internal-solution
dialysis throughout the experiment.

1. **A01**            — voltage steps (−120 to 110 mV). Dialysis tracking (all A01s).
2. **B05**            — stiff-probe THRESHOLD DETECTION (1→9 µm, 0.5 µm steps).
                        Used for Analysis 1 (X-threshold). AUTHORITATIVE for threshold.
3. **A01**            — dialysis tracking.
4. **B06–B12**        — stiff-probe IX / kinetics at −70 mV holding.
                        ONE protocol is saved per cell (operator-selected; see below).
                        Used for the IX plot and Analyses 2, 3, 4, 5.
5. **A01**            — dialysis tracking.
6. **B13–B19**        — same start-depth logic as B06–B12, but holding = −10 mV.
                        Used for Analysis 5 (tau decay vs holding voltage).
7. **A01**            — dialysis tracking.
8. **B20–B26**        — same start-depth logic, command voltage = +40 mV.
                        Used for Analysis 5.
9. **A01**            — dialysis tracking.

NOTE: This assumes the cell survives the full sequence. If the seal is lost,
RECORD at which step it occurred and stop. Flag partial sequences.

## Protocol selection is done BY THE OPERATOR at the rig (NOT by the agent)
- During B05 (threshold detection), the operator VISUALLY observes where the
  current turns on and SELECTS the appropriate B06–B12 protocol live.
- The operator chooses the protocol that starts ~1 µm before the observed
  threshold (exception: thresholds > 5 µm still use B12, start 4.0 µm).
- THE AGENT DOES NOT choose protocols or compute this mapping. The agent only
  receives the ONE BXX file the operator saved for each block.

### Agent's job (simple):
- For whichever B06–B12 (and mirrored B13–B19 / B20–B26) file EXISTS in the folder,
  read its ACTUAL start depth from the file / docs/jClamp_protocols.csv.
- Do NOT infer "which protocol should have been used" — use the file that is there.
- The start depths below are REFERENCE ONLY (to interpret which protocol was saved):

    | Protocol | Start µm | End µm |
    |----------|----------|--------|
    | B06      | 1.0      | 9      |
    | B07      | 1.5      | 9      |
    | B08      | 2.0      | 9      |
    | B09      | 2.5      | 9      |
    | B10      | 3.0      | 9      |
    | B11      | 3.5      | 9      |
    | B12      | 4.0      | 9      |
  (B13–B19 mirror these start depths at −10 mV holding; B20–B26 at +40 mV command.)

## Threshold cross-validation (agent self-check)
The agent builds its own B05 threshold detector (see AGENTS.md STIFF-PROBE
classifier). Use the recordings to cross-check that detector against the
operator's live, visually-guided decision:

1. **Agent threshold on B05**: run the classifier on the B05 file → agent's Xthresh.
2. **Infer operator's decision**: the SAVED B06–B12 file's start depth implies the
   operator judged the threshold to be ~1 µm ABOVE that start depth
   (e.g., saved B11 = start 3.5 µm → operator saw threshold ≈ 4.5 µm).
   EXCEPTION: if B12 (start 4.0 µm) was saved, the operator's threshold could be
   anywhere ≥ 5 µm (the >5 µm exception) — treat as a lower bound, not exact.
3. **Also detect threshold on the B06–B12 file**: run the classifier on the saved
   BXX file as a SECOND, independent estimate.
4. **Compare the three**: agent-on-B05 vs. operator-implied vs. agent-on-BXX.
   - FLAG large differences (define "large" as > ~1 µm, i.e., more than one step
     off) between the agent's detector and the operator's implied decision.
   - A mismatch may indicate a weak classifier OR a genuine judgment call — report
     it, don't silently override.
5. **AUTHORITY RULE**: for the reported X-THRESHOLD, ALWAYS TRUST THE B05 FILE over
   the B06–B12 file. B06–B12 is a SECOND recording and mechanics may drift over time
   (probe adhesion, cell relaxation, run-up/run-down), so its threshold is less
   reliable than the dedicated B05 threshold protocol.
   - Use the agent-on-BXX estimate only as a consistency check, never as the
     reported Xthresh.

## Holding / command voltage groups
| Block     | Voltage       | Purpose                           |
|-----------|---------------|-----------------------------------|
| B06–B12   | −70 mV holding| IX plot; Analyses 2, 3, 4, 5      |
| B13–B19   | −10 mV holding| Analysis 5 (tau vs voltage)       |
| B20–B26   | +40 mV command| Analysis 5 (tau vs voltage)       |

⚠️ PRE-FIX CAVEAT (traces before 11/19/26; see AGENTS.md KNOWN ISSUE #6):
- Pre-fix command voltages did NOT take effect — cells sat at the −80 mV
  between-protocol hold regardless of the intended protocol voltage.
- So pre-fix B13–B19 are NOT −10 mV and pre-fix B20–B26 are NOT +40 mV; all pre-fix
  BXX were effectively at ≈ −80 mV. Treat/flag accordingly.

## Post-stimulation seal-check test pulse (every BXX recording)
Each BXX recording has an episode AFTER stimulation stops containing a test pulse
that steps FROM the protocol's command voltage DOWN by 10 mV for 50 ms. Use it to
assess seal integrity after stimulation.

| Protocol block | Command/holding V | Test pulse target | Duration |
|----------------|-------------------|-------------------|----------|
| B06–B12        | −70 mV            | −80 mV            | 50 ms    |
| B13–B19        | −10 mV            | −20 mV            | 50 ms    |
| B20–B26        | +40 mV            | +30 mV            | 50 ms    |

- The test pulse is a −10 mV step from the command voltage (pattern above).
- (⚠️ CONFIRM: B13–B19 target −20 mV was inferred from the −10 mV-step pattern;
  verify against the data / protocol table.)
- Pre-fix caveat: this test pulse is ABSENT in pre-fix traces (Issue #6).

## A01 voltage-step recording (dialysis tracking)
- Voltage steps −120 → 110 mV, 10 mV increments, 24 episodes, ~100 ms/step.
- Interleaved after every B-type recording.
- Track TIME from cell break-in (metadata of first recording) to each A01.
- Used to monitor internal-solution dialysis via IV / reversal-potential shifts
  over time (see docs/experiment1_dialysis.md).

## Per-recording seal/loss notes
- Record Rs, Cm, Ileak at break-in; only use cells with Ileak < 0.05 nA.
- Whole-cell parameters (Cm, Rs) matched/compensated on the 200A.
- If seal is lost mid-sequence, note the step/recording and flag the dataset as
  partial; include only the analyses for which complete data exist.
