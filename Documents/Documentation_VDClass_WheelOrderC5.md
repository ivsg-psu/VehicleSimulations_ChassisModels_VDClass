# VDClass: dt7dof's wheels in the README C5 order (W018, card #4)

*Words: the **C5 order** is README guideline C5's: wherever wheels are listed, FL RL RR FR (1 front left, 2 rear left, 3 rear right, 4 front right). dt7dof lists its wheels [FL FR RL RR] (its **own order**). A **wrong-wheel bug** is a value meant for one wheel used for another.*

## Review now
- **(Claude to Sean, 2026-12-19, written unattended)** Sean chose (Q264 C, D219) to make the reorder tonight, with a wrong-wheel test first. The test is built and passes (section 2). The reorder itself is **not** made: measured, it touches 553 places in 106 files and 8 Simulink models, and it changes dt7dof's inputs and outputs for every caller, in this repo and outside it (section 3). That is more than an unattended night can prove, which was the stop rule set before the batch started. Q268 (section 6) asks which way to go; the plan (section 5) is ready for either answer.

## 1. Where the order is today
- README C5 (line 322): "Code whose own variables use another order still names each wheel by its letters; reordering such code to match is a cleanup, not a requirement."
- dt7dof, MATLAB and Simulink: [FL; FR; RL; RR] everywhere: the states (omegaFL omegaFR omegaRL omegaRR), the 6-column `inputsVsTime` of `fcn_VD_dt7dofRK4` (steering, then torque FL FR RL RR), `FrictionCoefficient` per wheel, `inputsUsed`, `results.TireForcesLongitudinal/Lateral`, `FrictionAtWheels`, `CorneringStiffnessAtWheels`, the vehicle structure's per-wheel `Ca`, `Cx`, `Iw`, `Re` (`fcn_VD_brushModelParameters`, `perWheel = [1;1;2;2]`), and the Simulink buses.
- Already in C5: the stick figures (`fcn_VD_plotVehicleStickFigure`), README text, `Images/ModelLadder_wheelOrders.svg`.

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
- **Today's result:** both find every wheel where the header says, [FL; FR; RL; RR] (`script_test_fcn_VD_dt7dofCheckWheelOrder`, PASS 2:42 AM). Measured (MATLAB, 20 m/s, slip -0.02 or 0.01 rad): braking a front wheel 1267 N back and 964 N-m of yaw; steering a front wheel 315 N left and 337 N-m, a rear one 281 N and -459 N-m.

After any reorder, the same test must find FL RL RR FR in slots 1 to 4.

## 3. What a reorder touches (measured 2026-12-19)
- **553 references in 106 files** name a dt7dof function, model or state set (`Grep`, all `.m`); 158 in 33 files (old code left out) call the public entry points: `fcn_VD_dt7dofRK4` (67 in its own test), `fcn_VD_dt7dofSimulink`, `fcn_VD_simulateModel(... 'dt7dof')`, `fcn_VD_statesToStruct(... 'dt7dof')`.
- Callers that read or give per-wheel values: demos (brake and swerve, low-friction patch, plotting, RK4 vs Simulink, track one setting, tune look-ahead, work zone, OSM route drive), the speed controllers (they give one total torque: order-free), `fcn_VD_simulateModel`, the comparison scripts, and the tests.
- **10 Simulink models** in `Functions/dt7dof_Simulink/` (5 whole models, 5 part models) carry the order in their muxes, selectors and buses.
- **Outside this repo:** any caller of `fcn_VD_dt7dofRK4` with 6-column inputs, per-wheel friction or per-wheel outputs (VDCore's class work may be one; not checked: VDCore is not an approved folder to read).

## 4. Two ways to do it
1. **Full reorder:** every dt7dof array, MATLAB and Simulink, in C5. One order everywhere; the most work (every file of section 3, and the 10 models' wiring), and every caller changes.
2. **At the edges only:** the public entry points (`fcn_VD_dt7dofRK4`, `fcn_VD_dt7dofSimulink`, `fcn_VD_simulateModel`, the dt7dof state names) take and give C5; inside, the model keeps its own order and permutes once on the way in and out ([FL FR RL RR] to [FL RL RR FR] is the index [1 3 4 2]). README C5 allows the inside order as it is. About 30 files, no Simulink wiring (`fcn_VD_dt7dofSimulink` permutes in MATLAB). Callers still change.

Either way, a caller's code breaks quietly (a wrong wheel, not an error) unless it is found: so the change needs one release with a note, and the wrong-wheel test on the public entry points, not only on the derivatives.

## 5. Plan (after Sean's answer to Q268)
1. Extend `fcn_VD_dt7dofCheckWheelOrder` to probe the public entry points (inject through `fcn_VD_dt7dofRK4`'s inputs and read its outputs), and record that the public order is [FL FR RL RR] today.
2. Make the change (way 1 or 2), file by file in the order of section 3, each with its test run hidden.
3. The test must then find FL RL RR FR at the public entry points (and, for way 1, inside); every MATLAB = Simulink comparison asserted as before.
4. A release note for callers: the old column order, the new one, the index [1 3 4 2].
5. Estimate: way 2 about 4 h, way 1 a day or more (the Simulink models).

## Tests for the user
(none: the order is checked by code, section 2)

## Open questions
- **Q268** (2026-12-19): dt7dof's wheel order: (A) way 2, C5 at the public entry points only (about 4 h, unattended, then Sean's review); (B) way 1, the full reorder, MATLAB and Simulink (a day or more, in stages); (C) leave the order as it is (README C5 allows it) and keep the wrong-wheel test as the guard. Claude recommends A.

## Change log
- 2026-12-19 2:44 AM (Claude, unattended batch, W018, D219, D220): first write; the wrong-wheel test built and passing; the reorder held for Q268 (scope measured in section 3).
