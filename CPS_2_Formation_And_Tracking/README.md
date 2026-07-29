# Formation Control of Nonlinear Planar Mobile Robots

Distributed formation control of a team of three heterogeneous nonlinear planar robots, combining **local feedback linearization** with two complementary **distributed control paradigms** — an ARE-based state-feedback protocol (with an optional distributed Luenberger observer) and a frequency-domain loop-shaping (PID) protocol — evaluated across nominal tracking, sensor noise, external disturbances, actuator saturation, and parametric model-mismatch scenarios.

Full theoretical derivation, proofs, and experimental results are in [`paper/`](./paper) (IEEE-style report). This README summarizes the architecture and explains how to run the MATLAB simulator.

## Overview

The project is built in two layers:

1. **Local feedback linearization** — each of the three (heterogeneous, nonlinear) agents is exactly linearized via input-output feedback linearization, reducing every agent to an identical double-integrator model $\ddot y_i = \nu_i$. A closed-form robustness bound is derived and validated for the case where the linearizing law uses imperfect (mismatched) model parameters.
2. **Distributed formation control**, designed and tested under two paradigms, each paired with the communication topology that exposes its structural requirements:
   - **State-feedback (ARE)** on a **unidirectional chain** graph ($1\to2\to3$), optionally extended with a **local Luenberger observer** (dual ARE) when only position is measured. Controller and observer are shown to be exactly separable (block-triangular closed-loop dynamics).
   - **Loop-shaping (PID)** on a **fully bidirectional chain** graph ($1\leftrightarrow2\leftrightarrow3$) — graph symmetry is required so the pinned Laplacian is symmetric and orthogonally diagonalizable, which the frequency-domain modal design relies on.

## Repository structure

```
.
├── agents.m                          % Symbolic derivation of phi_i, B_i for all 3 agents
│                                      %   (Symbolic Math Toolbox); generates control_law_agentX.m
├── io_fl_mimo.m                      % Generic MIMO input-output feedback-linearization routine
├── control_law_agent1.m              % Auto-generated FL control laws (do not edit by hand)
├── control_law_agent2.m
├── control_law_agent3.m
├── agent_model.m                     % Closed-form phi_i(x), B_i(x) with optional relative
│                                      %   parametric mismatch delta (true model if delta = 0)
├── multi_agent_dynamics.m            % Nominal / disturbed closed-loop dynamics (SF or PID,
│                                      %   noise + actuator-bound support)
├── multi_agent_dynamics_mismatch.m   % True nonlinear dynamics with a mismatched ("hat")
│                                      %   feedback-linearizing law — model-mismatch scenario
├── multi_agent_dynamics_observer.m   % Augmented dynamics [true state; observer estimate]
├── PID_wrapper.m                     % Leader integral action + actuator-bound anti-windup
├── animation.m                       % Optional 2D animation of a completed simulation
├── multiagents_cond.m                % MAIN SCRIPT — control panel, simulation, plots, autosave
└── paper/                            % IEEE-style report (LaTeX + compiled PDF)
```

## Requirements

- MATLAB with the **Control System Toolbox** (`care`, used for both the primal and the dual Riccati equation).
- Symbolic Math Toolbox is only needed to *regenerate* `control_law_agentX.m` from `agents.m`; it is not required to run simulations, since the generated files are already included.

## How to run

Everything is driven by the **control panel** at the top of `multiagents_cond.m`:

```matlab
STRATEGIA_CONTROLLO   = 2;      % 1 = Loop-Shaping (PID)  | 2 = State-Feedback (ARE)
SCENARIO_SIMULAZIONE  = 1;      % 1 = nominal | 2 = constant disturbance
                                 % 3 = harmonic disturbance | 4 = model mismatch
USE_NOISE             = false;  % Gaussian sensor noise (std = 2 cm)
ACTIVATE_BOUNDS       = false;  % actuator saturation |nu| <= NU_MAX
USE_OBSERVER          = false;  % distributed Luenberger observer (State-Feedback only)
MISMATCH_DELTA        = 0.15;   % relative model error, used only if SCENARIO = 4
output_dir            = 'Foto'; % must exist: mkdir('Foto') once
```

The communication graph is **not** chosen manually: it is derived automatically from `STRATEGIA_CONTROLLO`, and figure filenames are derived automatically from the whole panel, matching the names referenced in the paper — just set the panel and run.

### Full experiment matrix

| # | `STRATEGIA_CONTROLLO` | `SCENARIO_SIMULAZIONE` | Other flags | Scenario |
|---|---|---|---|---|
| 1 | 2 | 1 | — | State-feedback, nominal |
| 2 | 2 | 1 | `USE_OBSERVER=true` | State-feedback + observer |
| 3 | 2 | 1 | `USE_NOISE=true` | State-feedback, sensor noise |
| 4 | 2 | 3 | `USE_NOISE=true` | State-feedback, noise + harmonic disturbance |
| 5 | 2 | 4 | — | State-feedback, model mismatch |
| 6 | 1 | 1 | — | Loop-shaping, nominal |
| 7 | 1 | 1 | `USE_NOISE=true` | Loop-shaping, sensor noise |
| 8 | 1 | 1 | `ACTIVATE_BOUNDS=true` | Loop-shaping, actuator saturation |
| 9 | 1 | 2 | — | Loop-shaping, constant disturbance |
| 10 | 1 | 4 | — | Loop-shaping, model mismatch |

Run each row in turn (edit the panel, execute the script); the console prints exactly which `.png` files are about to be saved, so a mismatched panel is caught before the run finishes.

## Results (steady-state errors)

| Scenario | Protocol | Leader | $R_2$ | $R_3$ |
|---|---|---|---|---|
| Nominal | SF | $\to0$ | $\to0$ | $\to0$ |
| Sensor noise | SF | 0.0118 m | 0.0185 m | 0.0150 m |
| Constant disturbance | SF | 0.0770 m | — | — |
| Harmonic disturbance | SF | 0.2883 m | — | $>0.5$ m |
| Model mismatch | SF | nonzero offset | nonzero offset | nonzero offset |
| Nominal | LS | $\to0$ | $\to0$ | $\to0$ |
| Constant disturbance | LS | $\to0$ | $\to0$ | $\to0$ |
| Model mismatch | LS | $\to0$ | $\to0$ | $\to0$ |

The state-feedback protocol has no internal model of a disturbance and settles at a nonzero offset; the loop-shaping protocol's leader-anchored integral action rejects both external disturbances and feedback-linearization model mismatch asymptotically. Full figures and derivations are in the paper.

## Known limitations

- Three agents, static formation shape, fixed topologies (see *Limitations and Future Work* in the paper for extensions).
- The observer is purely local (no inter-agent estimate sharing).
- `USE_NOISE=true` re-seeds the RNG every simulated millisecond, which can make `ode45` take a very large number of steps (slow, not unstable) — this is most noticeable combined with the loop-shaping protocol's higher gains.

## Reference

If you use this code, please cite the accompanying report:

> C. F. Abramo, *Modeling and Control of Cyber-Physical Systems: Formation Control of Nonlinear Planar Mobile Robots*, Politecnico di Torino, 2026.
