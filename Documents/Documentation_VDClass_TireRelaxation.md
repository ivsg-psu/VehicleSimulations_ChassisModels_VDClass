# Design: the tire relaxation length (a tire force that lags over a rolling distance, in the solvers)

*Card "Subsystems", stage 2 of 3 (D241): W131. Stage 1, the steering lag, is done (`Documentation_VDClass_SteeringSubsystem.md`; accepted, D258). Stage 3 (the ABS controller, W138) starts only after Sean has reviewed this stage.*

*Words: the **steady force** is what a tire model gives for the slip of this instant; the **ground force** is what the road actually pushes with, after the lag; the **relaxation length** sigma [m] is how far the tire must roll to cover 63% of a change in force.*

**Status:** PLAN, 2026-12-22, Claude; waiting for Sean's answers to Q334 to Q336. No code changed yet.

## Review now
- **(Claude to user)** Q334 to Q336, under "Open questions". Section 3 has the numbers behind them.

## 1. What it is for
A tire does not make its force the instant the slip changes: its carcass must first deflect, which takes some rolling. All VDClass vehicle models leave this out. This stage adds it as a switch, off by default.

Decided:
- **D200 (Sean):** the relaxation length is a "subsystem": "something the ideal tire force has to pass through, like an actuator, before it gets to the ground. The nice thing about this viewpoint is that it's a simple on/off switch on whether or not to include it, and all models automatically get it".
- **D241:** built, given a demo, then reviewed by Sean.
- **L032:** Simulink follows MATLAB. This stage changes no Simulink model (section 6).

## 2. The equation, and how it plugs in
For each tire, with V its rolling speed:

      dF/dt = (|V|/sigma) (F_steady - F)

`fcn_VD_tireRelaxation` (2026-12-17, tested, unused) applies this to a force history that is already known. In a vehicle the force changes the motion, and the motion changes the slip, so the lag must be solved together with the vehicle:
1. **New option `TireRelaxationLength=[]`** in `fcn_VD_st2dofClosedLoopRK4`, `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4`: empty (default) is off; a number [m], or one per axle or wheel, is on. A plain number, not a function and parameters as `SteeringSubsystem` has: there is one equation, and no choice of actuator.
2. **The ground forces become extra states**, one per lagged force, integrated by the same Runge-Kutta steps. They start at the steady forces of the first instant.
3. **The derivative functions** take the ground forces as an optional input: the motion uses them, and the steady forces are still returned, for the lag's equation. Without that input, nothing they compute changes.
4. **The substeps** also keep below the lag's time constant sigma/|V|, as they do for the wheel slip.
5. **What the solvers report:** `results.TireForcesLateral` becomes the ground force; a new field, `results.TireForcesLateralSteady`, the tire model's.

**Weakest point of this design:** only the lateral force lags (Q334 A), so in hard braking while turning, the old lateral force can briefly add to the full braking force and leave the friction circle. What would show it matters: the largest total force over mu Fz in a brake-and-turn run. The test measures it; if it passes 1.05 for longer than one relaxation length of rolling, the design comes back to Sean.

## 3. Numbers behind the choices (2026-12-22, linear tires, Prius; `scratch\claudeRun_W131_planNumbers.m`)
**If the braking force also lagged,** the wheel's spin would ring. A wheel's inertia is small and the tire's longitudinal stiffness is large, and today the slip itself damps the spin:

| sigma | ringing | damping ratio at 5 / 10 / 20 / 30 m/s |
|---|---|---|
| 0.1 m | 47 Hz | 0.08 / 0.17 / 0.34 / 0.51 |
| 0.3 m | 27 Hz | 0.05 / 0.10 / 0.19 / 0.29 |
| 0.5 m | 21 Hz | 0.04 / 0.08 / 0.15 / 0.23 |

Whether a real wheel rings this much is not known here (no tire data). It would sit under stage 3's ABS controller, which acts on wheel slip.

**What the lateral lag does to a steering step** (yaw rate, bicycle model with lagged axle forces):

| Speed | sigma/V, 0.3 / 0.6 m | extra delay, 0.3 / 0.6 m | overshoot: none / 0.3 / 0.6 m |
|---|---|---|---|
| 5 m/s | 60 / 120 ms | 34 / 56 ms | 0 / 19 / 32 % |
| 10 m/s | 30 / 60 ms | 20 / 39 ms | 0 / 2 / 10 % |
| 20 m/s | 15 / 30 ms | 10 / 22 ms | 6 / 7 / 9 % |
| 30 m/s | 10 / 20 ms | 7 / 16 ms | 23 / 24 / 26 % |

So the lag matters most at **low** speed, since it is over a distance, and is small beside the 0.10 s steering actuator at 20 m/s. This is the demo's message.

## 4. The demo (Q336)
`script_demo_VD_tireRelaxation`, after the steering-lag demo in the menu, in its style.
1. **What it is:** one tire, the slip angle steps. The force against distance rolled at two speeds (the curves coincide), then against time (the slow one takes longer).
2. **What it does to the car:** the same steering step into st2dof at 5 m/s, then 20 m/s, with the lag off and on: a visible delay and overshoot, then almost none.

## 5. Plan (the work follows this list; results written in as each step ends)
1. List the callers of the three solvers (listed 2026-12-21 in `Documentation_VDClass_SteeringSubsystem.md` 3.5; check for new ones) and of the three derivative functions.
2. Save a fingerprint of the solvers' outputs before any change (`scratch\claudeRun_W010_beforeAfter.m` does this), and run the MATLAB-vs-Simulink comparisons.
3. Wire st2dof, then st5dof, then dt7dof. Tests in each solver's test script:
   - off is `isequal` to a call without the option;
   - st2dof with the lag matches the exact linear solution (section 3's equations), a second source;
   - a very short sigma approaches the run with no lag;
   - the ground force in a run matches `fcn_VD_tireRelaxation` applied to that run's steady forces and speeds;
   - st5dof and dt7dof: the friction-circle measure of section 2.
4. The same fingerprint after: every call identical with the option off; the comparisons unchanged.
5. The demo, its menu entry, its test, its explanation document; hidden panel check.
6. The full test suite once, in parallel parts. Commit, push, Sean's review.

## 6. Left for later (not in this stage)
- **Simulink:** no Simulink model gets the lag; it would join the steering actuator there (SUB-Q003).
- **The aligning moment's lag:** the moment is an output only (D254); it stays the steady one.
- **A measured relaxation length** for the 2013 Prius.

## Tests for the user
(none yet: the demo's look, at the end of the stage)

## Open questions

### Question list
**Q334.** Which tire forces lag?
- (A) The lateral force only. *Recommended:* it is the usual use of a relaxation length, and the wheel spin and the ABS stage stay as they are.
- (B) Both forces: the friction circle holds better, but the wheels ring at 20 to 50 Hz (section 3).

**Q335.** How is the relaxation length set?
- (A) A number the user gives, 0.5 m suggested in the header and the demo, marked as an estimate (E). *Recommended:* one plain switch.
- (B) From the tire: cornering stiffness over a carcass stiffness, so it grows with the load. Closer to the physics, but the carcass stiffness is also an estimate, one more parameter.

**Q336.** The demo: the two panels of section 4?
- (A) Yes, as described. *Recommended.*
- (B) Yes, plus a third panel: a driver following a path, with the lag off and on.

## Change log
- 2026-12-22 10:36 AM, Claude: first write, the plan (W131).

## Sources
- H. B. Pacejka, *Tire and Vehicle Dynamics*, 3rd ed., 2012, chapter 5 (as cited in `fcn_VD_tireRelaxation`; not re-read for this plan).
- `Functions/TireModels/fcn_VD_tireRelaxation.m` and its test (2026-12-17); decisions D200 to D203, D241.
