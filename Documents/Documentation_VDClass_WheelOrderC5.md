# VDClass: dt7dof's wheels in the README C5 order (W018, card #4)

*Words: the **C5 order** is README guideline C5's: wherever wheels are listed, FL RL RR FR (1 front left, 2 rear left, 3 rear right, 4 front right). Until 2026-12-19, dt7dof listed its wheels [FL FR RL RR] (the **old order**). A **wrong-wheel bug** is a value meant for one wheel used for another.*

## Review now
- **(Claude to Sean, 2026-12-20 2:15 AM)** The full reorder is done (sections 1, 5 and 6), on branch `claude/2026-12-19-W018-reorder`: dt7dof is in the C5 order everywhere, MATLAB and Simulink, and the Simulink models share six Subsystem Reference files. The 53-test suite passes. Section 6.3 has the one difference left from the old models, explained as round-off. The note for callers is in `script_demo_VD.m`'s revision history (release in progress, D135).

## 1. Where the order is now (since 2026-12-20)
- dt7dof, MATLAB and Simulink: [FL; RL; RR; FR] everywhere: the states (omegaFL omegaRL omegaRR omegaFR), the 6-column `inputsVsTime` of `fcn_VD_dt7dofRK4` (steering, then torque FL RL RR FR), `FrictionCoefficient` per wheel, `inputsUsed`, `results.TireForcesLongitudinal/Lateral`, `FrictionAtWheels`, `CorneringStiffnessAtWheels`, the vehicle structure's per-wheel `Ca`, `Cx`, `Iw`, `Re`, contact patch (`fcn_VD_brushModelParameters`, `perWheel = [1;2;2;1]`), the plots' columns, and the Simulink models' wiring.
- **For old code:** new = old(`[1 3 4 2]`); old = new(`[1 4 2 3]`). Front wheels are slots 1 and 4, rear 2 and 3, left 1 and 2. Rear-wheel drive is `[0 T T 0]`.
- Already in C5 before: the stick figures (`fcn_VD_plotVehicleStickFigure`), README text, `Images/ModelLadder_wheelOrders.svg`.

## 2. The wrong-wheel test (built 2026-12-19, D219, D220)
Sean's inject/measure test: brake one wheel, then steer it a little, all others doing nothing; the signs of the net lateral force, longitudinal force and yaw moment name the wheel.

| Wheel | B (braked) | S (steered +) |
|---|---|---|
| front left | (0, -, +) | (+, 0, +) |
| rear left | (0, -, +) | (+, 0, -) |
| rear right | (0, -, -) | (+, 0, -) |
| front right | (0, -, -) | (+, 0, +) |

- `Functions/VD_Utilities/fcn_VD_wheelLabelsFromForces.m`: the table, for any model (braking alone gives the side).
- `Functions/dt7dof_MATLAB/fcn_VD_dt7dofCheckWheelOrder.m`: runs it on dt7dof. MATLAB: braking and steering at one instant, from `fcn_VD_dt7dofDerivatives` (which now takes a steering angle per wheel, 8-value inputs, D220), and "a brake torque slows that wheel's own spin". Simulink: braking only (`mdl_VD_dt7dofModel` steers the two front wheels by one angle), over 0.03 s (over 0.1 s the yaw it starts already gives a lateral force 8% of the braking force), and the spin check.
- **Before the reorder (2026-12-19 2:42 AM):** both found every wheel where the header said, [FL; FR; RL; RR]. Measured (MATLAB, 20 m/s, slip -0.02 or 0.01 rad): braking a front wheel 1267 N back and 964 N-m of yaw; steering a front wheel 315 N left and 337 N-m, a rear one 281 N and -459 N-m.
- **Since stage 1 (D224):** the test also probes the public entry points, `fcn_VD_dt7dofRK4` and `fcn_VD_dt7dofSimulink` (brake one wheel through the inputs, read the forces, torques and spin back; a soft tire or low friction in one wheel's slot weakens only that wheel). Its expected order is one `EDIT HERE` line, `modelOrder`.
- **Now:** it finds FL RL RR FR in slots 1 to 4, in the derivatives, the RK4 solver and Simulink (`script_test_fcn_VD_dt7dofCheckWheelOrder`, PASS in the 53-test suite, 2026-12-20 1:42 AM).

## 3. What a reorder touches (measured 2026-12-19)
- **553 references in 106 files** name a dt7dof function, model or state set (`Grep`, all `.m`); 158 in 33 files (old code left out) call the public entry points: `fcn_VD_dt7dofRK4` (67 in its own test), `fcn_VD_dt7dofSimulink`, `fcn_VD_simulateModel(... 'dt7dof')`, `fcn_VD_statesToStruct(... 'dt7dof')`.
- Callers that read or give per-wheel values: demos (brake and swerve, low-friction patch, plotting, RK4 vs Simulink, track one setting, tune look-ahead, work zone, OSM route drive), the speed controllers (they give one total torque: order-free), `fcn_VD_simulateModel`, the comparison scripts, and the tests.
- **10 Simulink models** in `Functions/dt7dof_Simulink/` (5 whole models, 5 part models) carry the order in their muxes, selectors and buses.
- **Outside this repo:** any caller of `fcn_VD_dt7dofRK4` with 6-column inputs, per-wheel friction or per-wheel outputs (VDCore's class work may be one; not checked: VDCore is not an approved folder to read).

## 4. Two ways to do it
1. **Full reorder:** every dt7dof array, MATLAB and Simulink, in C5. One order everywhere; the most work (every file of section 3, and the 10 models' wiring), and every caller changes.
2. **At the edges only:** the public entry points (`fcn_VD_dt7dofRK4`, `fcn_VD_dt7dofSimulink`, `fcn_VD_simulateModel`, the dt7dof state names) take and give C5; inside, the model keeps its own order and permutes once on the way in and out ([FL FR RL RR] to [FL RL RR FR] is the index [1 3 4 2]). README C5 allows the inside order as it is. About 30 files, no Simulink wiring (`fcn_VD_dt7dofSimulink` permutes in MATLAB). Callers still change.

Either way, a caller's code breaks quietly (a wrong wheel, not an error) unless it is found: so the change needs one release with a note, and the wrong-wheel test on the public entry points, not only on the derivatives.

## 5. How it was done (way 1, the full reorder; D223, stages D224)
1. **Stage 1** (a8467a6): the wrong-wheel test probes the public entry points (section 2).
2. **Stages 2 and 3, merged** (9960118, D226): the vehicle's per-wheel fields and the MATLAB core. Merged because the per-wheel fields alone would have given the front-right wheel the rear tire's values. A TEMPORARY reorder around the Simulink runs kept MATLAB = Simulink asserted until stage 5.
3. **Stage 4** (7f91ea4): the callers: the nine `fcn_VD_plotTime*` functions (labels FL RL RR FR, each wheel keeps its line style), the demos (brake and swerve, low-friction patch, plotting, RK4 vs Simulink), the solver comparison. A new demo-runner case runs the two split-friction demos and checks they turn the way their narration says.
4. **Stage 5** (df5de6f, 7003d75, 60d456f): the Simulink models (section 6). Sean rewired the first three part models by hand (D225); then the shared subsystems became Subsystem References (D229 to D231), swapped in by script (D230), and both TEMPORARY reorders were removed.
5. **Stage 6** (this commit): this file, the note for callers in `script_demo_VD.m` (D135), and a note to VDCore, whose class work may call dt7dof (section 3).

## 6. Simulink: shared Subsystem References (D229 to D235)
### 6.1 Why
The 10 models copied the same subsystems into each other, and a survey of every copy (`Project_VDClass\scratch\W018_subsystem_survey.md`) found the copies had drifted apart, in their math as well as their ports. Sean (2026-12-19 11:57 PM): "Sean would rather make sure the library is correct one time rather than copy a change 10 times."
### 6.2 What
- Six files in `Functions/dt7dof_Simulink/`: `sub_VD_dt7dofNormalForces`, `sub_VD_dt7dofSlipAngles`, `sub_VD_dt7dofWheelSlips`, `sub_VD_dt7dofTireForcesBrush`, `sub_VD_dt7dofAligningMomentsBrush`, `sub_VD_dt7dofBodyDynamics` (`.slx`). Each holds the wheel order once; the 10 models reference them, 40 copies in all. A fix is made in the file, never in a copy (`CLAUDE.md`, L032).
- Where the copies disagreed, the shared file follows the MATLAB functions (L032): the 1-step Delay on acceleration before load transfer (D233, as `fcn_VD_dt7dofDerivatives`), the Abs in the brush tire slip (D234, as `fcn_VD_dt7dofTireForcesBrush`), the contact patch from `vehicle.contact_patch_length` (D235, as `fcn_VD_dt7dofAligningMomentsBrush`).
- Not shared, rewired in each model: the steering Muxes, the full-control model's torque Mux, the Vehicle Parameters mask's `Ca`. The three friction estimators' Normal Force takes the whole road bus, like the vehicle's own.
- Left as copies: the "Slips" and "Brush Model" wrappers (bus routing and recording only), the test-input blocks (`State Input`, `Steering Input`; since 2026-12-23 each model can take a table of inputs from the call in their place, off by default, W135) and the two friction estimators (SV4, a later item).
### 6.3 Checked (`Project_VDClass\scratch\claudeRun_W018_allCheck.m`, against baselines recorded before the change)
- Part models 2 and 3: every result equals the old model's in the C5 order, to the last bit.
- Whole models `Model`, `ModelFriction`, `ModelPathFollowing`, `ModelWithFullControl`: equal within round-off (largest 1.2e-12 of a signal's largest value), most likely from summing the four wheels in a new order.
- Part models 1, 4, 5: Fz changes by 0.09% (the Delay, D233); their checks against `fcn_VD_dt7dofNormalForces` with the previous step's acceleration pass.
- `ModelWithSteeringControl`'s friction estimate: up to 3.2e-5 in 15 of 801 steps (0.24 to 0.45 s). Logged signal by signal (D236): round-off of 1e-15 to 1e-11 in its inputs from step 6, amplified while the estimator starts up. Not a wiring error.
- The 53-test suite (the wrong-wheel test, the three MATLAB vs Simulink comparisons, every dt7dof test, the plots, the demo runner) passes from the repo.

## Tests for the user
(none: the order is checked by code, section 2)

## Open questions
(none)

## Change log
- 2026-12-19 2:44 AM (Claude, unattended batch, W018, D219, D220): first write; the wrong-wheel test built and passing; the reorder held for Q268 (scope measured in section 3).
- 2026-12-19 12:50 PM (Claude): Q268 closed. Asked: (A) way 2, C5 at the public entry points only (about 4 h); (B) way 1, the full reorder, MATLAB and Simulink (a day or more, in stages); (C) leave the order, keep the wrong-wheel test as the guard. Claude recommended A and explained "public" at 12:24 PM (the functions outside code calls: `fcn_VD_dt7dofRK4`, `fcn_VD_dt7dofSimulink`, `fcn_VD_simulateModel(...,'dt7dof')`, the state names). Sean's answer, 12:48 PM: B (D223).
- 2026-12-20 2:15 AM (Claude, W018 stage 6): the reorder is done; sections 1 and 2 describe the C5 order as it is now, section 5 the stages as they were done, section 6 (new) the shared Subsystem References. The "Review now" of 2026-12-19 12:50 PM (the stages to agree, the Simulink recount) was settled by D224 (six stages) and the recount (10 models, 2026-12-19 3:06 PM).
- 2026-12-23 (Claude, W135): section 6.2, the models take inputs from outside.
