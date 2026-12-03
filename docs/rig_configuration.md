# Rig Configuration — jClamp Mechanical Stimulation Rig (N2a cells)

## Overview
Rig for whole-cell patch-clamp + mechanical (stiff-probe) stimulation of N2a
cells to study PIEZO1 (and PIEZO1+TMEM16F) currents.

## Amplifier — AxoPatch 200A (headstage)
- Gain: 2X
- Low-pass filter: 10 kHz
- Command sensitivity: 20 mV/V  →  D/A Vclamp Ch0 scaling = 0.05 (= 1/20)
- Scaled output: current, α·β mV/pA; whole-cell typically β = 1
- Whole-cell parameters (Cm, Rs) matched/compensated during recording

## Piezo command filter — Cygnus FLA-01 ("Bandle Pusher")
- Filters the piezo command voltage (low-pass; suppresses stack ringing)
- Bypass/filter setting: 1K (1 kHz)
- Receives software piezo command from AD board (AO1 → Port A)
- Sends FILTERED command to two places:
    1. back to AD board (monitor) → AI H2
    2. onward to Crawford amplifier (drive)

## AD/DA board — IoTech PersonalDaq/3000
System clock: 10 µs; 30 µs per channel when 3 channels recorded (jClamp).

### Analog In (recording)
| Channel | Signal | Source |
|---------|--------|--------|
| **H0** | Scaled Output (current, α·β mV/pA) | 200A |
| **H1** | 10×Vm (membrane voltage ×10) | 200A |
| **H2** | Filtered piezo command (monitor) | Cygnus |

- NOTE: 10×Vm is CURRENTLY on **H1** (an earlier H3 move was reverted).
- 10×Vm outputs 10× true Vm → divide recorded value by 10 for true Vm.

### Analog Out (command)
| Channel | Signal | Destination |
|---------|--------|-------------|
| **AO0** | Membrane voltage command | 200A Ext Command Input |
| **AO1** | Software piezo command | Cygnus Port A |

## Power amplifier — Crawford
- Receives filtered command voltage from Cygnus
- Sends high-voltage drive to the piezo stack
- Bias set to 3 (prevents the piezo from over-compressing / crushing itself)

## Piezo actuator stacks
Two large stacks (up to 10 µm expansion each):
1. **3D-printed case, aluminum-wrapped** (CURRENTLY IN USE)
   - Large capacitive transient.
   - ALL protocols are calibrated for this stack.
   - Label: "3D-printed large stack" / "3Dprint_large".
2. **Steel-milled case** (NOT YET CALIBRATED)
   - Expected smaller capacitive current (goal).
   - Do NOT apply the current calibration to this stack.

## Displacement calibration (3D-printed large stack)
- Command voltage → displacement is PROPORTIONAL (no y-intercept used):
      y = 0.799 · x
    where y = command voltage in **V**, x = displacement in **µm**.
- Convert command voltage → displacement:  x = y / 0.799
- Reference points:
    - 1 µm  → 0.799 V  (799 mV)
    - 9 µm  → 7.191 V  (7191 mV)
    - 0.5 µm increment → 0.3995 V (399.5 mV) per episode
- (The previously noted −0.0219 offset is NOT used in conversion.)

## jClamp software
- 10 µs system clock; 30 µs/channel with 3 channels recorded.
- Files: .abf, episodic. See AGENTS.md for reader (AxonRawIO) and known issues.

## Stiff-probe handling
- Probes coated with Sigmacoat, oven-dried 1-2 hr before mounting.
- Mount: clear 3D-printed holder, previously press-fit; trialing crystal hot
  glue to secure and reduce drift (and mechanical compliance / bumps).
- Probe diameter and angle recorded under 100X objective before recordings.
- Probe ANGLE calibration: command 9 µm (7191 mV on 3D-printed large stack),
  measure Δxy of tip, angle = arcsin(Δxy / 9). Adjust to 80-90°.

## Known crosstalk / signal notes
- 10×Vm was briefly moved to H3 to reduce current/voltage crosstalk, then
  REVERTED to H1. Current config = H1.
- Pre-fix traces have a 10×Vm acquisition misconfiguration (see AGENTS.md
  KNOWN ISSUES #1): recorded as 'nA'/gain=1; multiply by 100 to recover mV.
