# Design: the tire relaxation length (a tire force that builds up over a rolling distance, in the solvers)

*Card "Subsystems", stage 2 of 3 (D241): W131. Stage 1, the steering actuator dynamics, is done (`Documentation_VDClass_SteeringSubsystem.md`; accepted, D258). Stage 3 (the ABS controller, W138) starts only after Sean has reviewed this stage.*

*Words: the **steady force** is what a tire model gives for the slip of this instant; the **ground force** is what the road actually pushes with, after relaxation; the **relaxation length** sigma [m] is how far the tire must roll to cover 63% of a change in force.*

**Status:** BUILT, 2026-12-22, Claude; its demo accepted by Sean (Q340 A, D264); merged as e98bdf2.

## Review now
(none)

## 1. What it is for
A tire does not make its force the instant the slip changes: its carcass must first deflect, which takes some rolling. All VDClass vehicle models leave this out. This stage adds it as a switch, off by default.

Decided:
- **D200 (Sean):** the relaxation length is a "subsystem": "something the ideal tire force has to pass through, like an actuator, before it gets to the ground. The nice thing about this viewpoint is that it's a simple on/off switch on whether or not to include it, and all models automatically get it".
- **D241:** built, given a demo, then reviewed by Sean.
- **L032:** Simulink follows MATLAB. This stage changes no Simulink model (section 6).

## 2. The equation, and how it plugs in
For each tire, with V its rolling speed:

      dF/dt = (|V|/sigma) (F_steady - F)

`fcn_VD_tireRelaxation` (2026-12-17, tested, unused) applies this to a force history that is already known. In a vehicle the force changes the motion, and the motion changes the slip, so the relaxation must be solved together with the vehicle:
1. **New option `TireRelaxationLength=[]`** in `fcn_VD_st2dofClosedLoopRK4`, `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4`: empty (default) is off; `"rollingRadius"`, the tire's rolling radius (0.32 m for the Prius, Q339; first one circumference, Q335), or a number [m], one or one per axle or wheel, is on (`fcn_VD_tireRelaxationLength`). No function and parameters as `SteeringSubsystem` has: there is one equation, and no choice of actuator.
2. **The ground forces become extra states**, one per relaxed force, integrated by the same Runge-Kutta steps. They start at the steady forces of the first instant.
3. **The derivative functions** take the ground forces as those extra states (st2dof 7 instead of 5, st5dof 10 instead of 8, dt7dof 14 instead of 10): the motion uses them, and st5dof and dt7dof also return the steady ones. Without them, nothing they compute changes.
4. **The substeps** also keep below the relaxation's time constant sigma/|V|, as they do for the wheel slip.
5. **What the solvers report:** `results.TireForcesLateral` becomes the ground force; a new field, `results.TireForcesLateralSteady`, the tire model's.
6. **The cap (Q337 A):** in st5dof and dt7dof each relaxed force is kept within what the friction circle leaves after the longitudinal force, sqrt((mu Fz)^2 - Fx^2). It is not part of the relaxation equation; it acts only at the limit. A force that was cut does not come back when the brakes let go.

**The weakest point, measured:** only the lateral force relaxes, so when hard braking starts in a turn the old lateral force would add to the full braking force. Without the cap the total reached 1.43 mu Fz in dt7dof and 1.22 in st5dof, above 1.05 for 2.3 m of rolling (one circumference, 20 m/s, 0.04 rad, then 6000 N-m of braking). With the cap it is at most 1.00.

## 3. Numbers behind the choices (2026-12-22, linear tires, Prius; `scratch\claudeRun_W131_planNumbers.m`)
**If the braking force also relaxed,** the wheel's spin would ring. A wheel's inertia is small and the tire's longitudinal stiffness is large, and today the slip itself damps the spin:

| sigma | ringing | damping ratio at 5 / 10 / 20 / 30 m/s |
|---|---|---|
| 0.1 m | 47 Hz | 0.08 / 0.17 / 0.34 / 0.51 |
| 0.3 m | 27 Hz | 0.05 / 0.10 / 0.19 / 0.29 |
| 0.5 m | 21 Hz | 0.04 / 0.08 / 0.15 / 0.23 |

Whether a real wheel rings this much is not known here (no tire data). It would sit under stage 3's ABS controller, which acts on wheel slip.

**What the lateral relaxation does to a steering step** (yaw rate, bicycle model with relaxed axle forces):

| Speed | sigma/V, 0.3 / 0.6 m | extra delay, 0.3 / 0.6 m | overshoot: none / 0.3 / 0.6 m |
|---|---|---|---|
| 5 m/s | 60 / 120 ms | 34 / 56 ms | 0 / 19 / 32 % |
| 10 m/s | 30 / 60 ms | 20 / 39 ms | 0 / 2 / 10 % |
| 20 m/s | 15 / 30 ms | 10 / 22 ms | 6 / 7 / 9 % |
| 30 m/s | 10 / 20 ms | 7 / 16 ms | 23 / 24 / 26 % |

**At one tire circumference, 1.99 m** (after Sean's Q335; `scratch\claudeRun_W131_circumference.m`), the car is stable at every speed tried, 2 to 40 m/s, but lightly damped when slow:

| Speed | sigma/V | overshoot: none / 1.99 m | least damping ratio |
|---|---|---|---|
| 5 m/s | 0.40 s | 0 / 50 % | 0.07 |
| 10 m/s | 0.20 s | 0 / 30 % | 0.16 |
| 20 m/s | 0.10 s | 6 / 23 % | 0.35 |
| 30 m/s | 0.07 s | 23 / 36 % | 0.47 |

**This is wrong for a real car (Sean, B016):** "Low speed behavior, in particular, would never oscillate this way." The equation is solved exactly; the length was wrong. The relaxed force moves the car, the car's motion sets the slip, and at 2 m this loop makes each axle a side spring of only about 33 kN/m, which slow rolling hardly damps. With one rolling radius (0.32 m) and the 3.5 Hz steering actuator (`scratch\claudeRun_B016_fixes.m`):

| Speed | overshoot: no relaxation / 0.32 m / 2.0 m | settled within 5% after |
|---|---|---|
| 5 m/s | 0 / 7 / 43 % | 0.29 / 0.33 / 3.19 s |
| 20 m/s | 6 / 6 / 20 % | 0.63 / 0.63 / 1.05 s |

So the relaxation matters most at **low** speed, since it is over a distance, and little even there. This is the demo's message.

## 4. The demo (Q336)
`script_demo_VD_tireRelaxation`, after the steering-actuator demo in the menu, in its style.
1. **What it is:** one tire, the slip angle steps. The force against distance rolled at two speeds (the curves coincide), then against time (the slow one takes longer).
2. **What it does to the car:** the same steering step into st2dof at 5 m/s, then 20 m/s, through the steering actuator, with the relaxation off and on: a small, short overshoot at 5 m/s, nearly nothing at 20 m/s.

## 5. Plan (the work follows this list; results written in as each step ends)
1. List the callers of the three solvers (listed 2026-12-21 in `Documentation_VDClass_SteeringSubsystem.md` 3.5; check for new ones) and of the three derivative functions.
2. Save a fingerprint of the solvers' outputs before any change (`scratch\claudeRun_W010_beforeAfter.m` does this), and run the MATLAB-vs-Simulink comparisons. *Done 2026-12-22 10:46 AM: 13 calls saved, 5 comparisons PASS.*
3. Wire st2dof, then st5dof, then dt7dof. Tests in each solver's test script:
   - off is `isequal` to a call without the option;
   - st2dof with relaxation matches the exact linear solution (section 3's equations), a second source;
   - a very short sigma approaches the run with no relaxation;
   - the ground force in a run matches `fcn_VD_tireRelaxation` applied to that run's steady forces and speeds;
   - st5dof and dt7dof: the friction-circle measure of section 2.

   *Done 2026-12-22: TEST cases 20010 (st2dof; exact solution matched to 1E-5), 20014 (st5dof), 20016 (dt7dof). The friction-circle measure brought Q337.*
4. The same fingerprint after: every call identical with the option off; the comparisons unchanged. *Done 11:28 AM: 13 of 13 identical; the 5 comparisons print the same text.*
5. The demo, its menu entry, its test, its explanation document; hidden panel check. *Done: TEST case 20021; panel check PASS.*
6. The full test suite once, in parallel parts. Commit, push, Sean's review. *Suite done 2026-12-22 11:33 to 11:39 AM: 204 of 209 ordinary tests PASS, the 5 failures the same old ones as on 2026-12-21; all 20 menu cases PASS (cases 13 and 14 run together).*

## 6. Left for later (not in this stage)
- **Simulink:** no Simulink model gets the relaxation; it would join the steering actuator there (SUB-Q003).
- **The aligning moment's relaxation:** the moment is an output only (D254); it stays the steady one.
- **A measured relaxation length** for the 2013 Prius.

## Tests for the user
(none yet: the demo's look, at the end of the stage)

## Open questions
(none; Q334 to Q337 are answered: Change log)


## Change log
- 2026-12-22 10:36 AM, Claude: first write, the plan (W131).
- 2026-12-22, answers by Sean: Q334 (which forces lag; A, the lateral only, against both), Q335 (the length; A, a number, "but default should be the circumference of the tire", against cornering stiffness over carcass stiffness, now W144), Q336 (the demo; A, two panels, against a third with a driver), Q337 (the total force past the friction limit; A, a cap, against leaving it). D261, D262.
- 2026-12-22, Claude: built (sections 2 to 5 brought up to date).
- 2026-12-22, Sean (Q338, B016; Q339 A): the slow car's swing looks wrong; the length becomes one rolling radius, against lagging only the slip made by the steering, or taking the option out. Test: BUG case 90001 of `script_test_fcn_VD_st2dofClosedLoopRK4`. The full suite was not rerun after this change; the changed files' tests, the demo's test and the 13-call fingerprint were, all PASS. D263.
- 2026-12-23, Claude (W148): "relaxation" in place of "lag", which is kept for a pure delay.

## Sources
- H. B. Pacejka, *Tire and Vehicle Dynamics*, 3rd ed., 2012, chapter 5 (as cited in `fcn_VD_tireRelaxation`; not re-read for this plan).
- `Functions/TireModels/fcn_VD_tireRelaxation.m` and its test (2026-12-17); decisions D200 to D203, D241.
