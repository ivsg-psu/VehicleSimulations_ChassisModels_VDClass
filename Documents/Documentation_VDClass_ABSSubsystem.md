# Design: the ABS subsystem (a slip-threshold anti-lock brake controller)

*Card "Subsystems", stage 3 of 3 (D241): W138. Stages 1 (steering lag) and 2 (tire relaxation length) are done.*

*Words: **wheel slip** here is a size, 0 for a freely rolling wheel, 1 for a locked one; the **brake command** is the torque the driver asks for at a wheel; the **brake torque** is what the ABS lets through.*

**Status:** PLAN, 2026-12-22, Claude; waiting for Sean's answers to Q341 and Q342. No code changed yet.

## Review now
- **(Claude to user)** Q341 and Q342, under "Open questions". Section 3 has the numbers behind them.

## 1. What it is for
Braking hard locks the wheels, and a locked wheel cannot steer. ABS cuts the brake torque of a wheel about to lock and restores it when the wheel spins up again.

Decided:
- **D242 (Sean):** the slip-threshold form, "more of industry standard and representative of early-generation ABS systems". A PI controller on estimated slip is a later card (W139), after simulated sensors (W140).
- **D082, D083:** a subsystem controller in `Functions/ControllersSubsystem/`, one solver option per input channel. `README.md` reserves the name `fcn_VD_controllerSubsystemABS...`.

## 2. The rule, and how it plugs in
For each wheel on its own, at the controller's sample time:
1. slip above `CutSlip`: lower the brake torque at `CutRate`;
2. slip below `RestoreSlip`: raise it at `RestoreRate`, up to the brake command;
3. between: hold it.

- **Function:** `fcn_VD_controllerSubsystemABSSlipThreshold`, with `"defaults"`, and its memory (mode and torque per wheel) as states, as the steering actuators have.
- **Option:** `BrakeSubsystem=[]` in `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4` (st2dof has no wheels), a structure with `Function`, `Parameters` and `InitialStates`, as `SteeringSubsystem`. Off by default, bit for bit as before. Drive torque passes untouched.
- **Sample time:** its own, 1 ms by default, inside the solver's substeps. Once per 0.01 s step is too slow (section 3).
- **The slip is the true one,** from the simulation. A real ABS must estimate it from wheel speeds; that is W139 and W140.
- **Starting values (E, estimated):** cut above 0.15, restore below 0.08; rates 20000 and 10000 N-m/s.

**Weakest point of this design:** one pair of thresholds must serve every road. On a dry road the tire reaches its limit at a slip of about 0.10, on a wet one (friction 0.4) at about 0.06. What would show it wrong: a wet stop with ABS longer than a locked one, on a tire that has a friction peak.

## 3. Numbers behind the choices (2026-12-22; one front wheel, 20 to 2 m/s; `scratch\claudeRun_W138_planNumbers.m`)
Thresholds 0.15 and 0.08. Change in stopping distance against locked wheels:

| Tire | dry (0.75), 1 / 5 / 10 ms | wet (0.40), 1 / 5 / 10 ms |
|---|---|---|
| vehicle models' brush: one constant friction | +5 / +5 / +10 % | +2 / +8 / +20 % |
| tire library's brush: peak 1.15 x sliding | -4 / -6 / -4 % | -9 / -5 / +3 % |

- **With the tire st5dof and dt7dof have now, ABS never shortens a stop.** Its friction has no peak: a locked wheel brakes with the full mu Fz, and ABS can only do worse. The library's tire (D250, D256) has the peak, and ABS then uses it.
- **What ABS gives with either tire is steering:** at a slip angle of 0.05 rad the lateral force left on a dry road is 71 to 79% at a slip of 0.15, and 11% with the wheel locked.
- **Too low a cut never reaches the limit:** cutting above 0.10 on a dry road holds the wheel at a slip of 0.06 and stops 14 to 20% longer.
- The peak of 1.15 and its fall are the anchors' estimates (D250), not tire data, so the 4 to 9% is not a prediction for a real car.

## 4. The demo (Q342)
`script_demo_VD_ABS`, the menu's last item, two panels on dt7dof:
1. **What ABS does to one wheel:** brake torque, wheel speed against car speed, and slip against time, locked and with ABS.
2. **Why it matters:** braking hard while steering around something on a wet road: with locked wheels the car goes straight on; with ABS it turns.

**W114, explained (Sean, D241: "lacks context"):** the model-ladder demo draws a road scene (lanes, shading, trees, colored zones) with code inside that demo. W114 would move that drawing into one shared function, then use it for a longer animated film of a wet-road stop. It makes the demo prettier, not more correct; panel 2 shows the same lesson without it.

## 5. Plan (the work follows this list; results written in as each step ends)
1. List the callers of both solvers; save the fingerprint of their outputs; run the MATLAB-vs-Simulink comparisons.
2. If Q341 is A: an option for the tire's friction peak in both derivative functions and solvers, off by default; tested against `fcn_VD_tireBrush`.
3. The controller and its test: each rule, the rates, the command never passed, drive torque untouched.
4. The option in both solvers. Tests: off is `isequal`; no wheel locks with ABS on; the stopping distances have section 3's signs; the car steers while braking.
5. The fingerprint and the comparisons again.
6. The demo, its menu entry, test and explanation; hidden panel check.
7. The full suite once. Commit, push, Sean's review.

## 6. Left for later (not in this stage)
- Slip estimated from sensors (W140, W139); Simulink (with SUB-Q003); a brake actuator's own lag; the animated wet-road film (W114).

## Tests for the user
(none yet: the demo's look, at the end of the stage)

## Open questions

### Question list
**Q341.** Which tire should ABS work on in st5dof and dt7dof?
- (A) Add the library brush's friction peak as an option, off by default, and use it in the ABS demo. *Recommended:* only then does ABS shorten a stop, as it is known to on ordinary roads.
- (B) Keep the constant friction. Less work; the demo then shows steering only, and says that the stop gets a little longer because this tire has no peak.

**Q342.** The demo: the two plain panels of section 4?
- (A) Yes; W114's animated scene goes to Someday. *Recommended.*
- (B) The animated wet-road scene as well, now.

## Change log
- 2026-12-22, Claude: first write, the plan (W138).

## Sources
- Decisions D082, D083, D241, D242, D250, D256; `README.md`, the controllers' table.
