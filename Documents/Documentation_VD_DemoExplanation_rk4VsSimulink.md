# Demo: every model run by RK4 in MATLAB and by Simulink

*`DemoScripts/script_demo_VD_rk4VsSimulink.m` (menu: "Every model run by RK4 in MATLAB and by Simulink, and their difference"); it shows each model's RK4 solver beside its Simulink twin: `fcn_VD_kinematicPointMassRK4` / `...Simulink`, `fcn_VD_kinematicBicycleRK4` / `...Simulink`, `fcn_VD_st2dofRK4` / `fcn_VD_st2dofSimulink`, and for st5dof and dt7dof their derivative functions and public solvers against `fcn_VD_st5dofSimulink` / `fcn_VD_dt7dofSimulink`; and `fcn_VD_dt14dofRK4` / `fcn_VD_dt14dofSimulink`. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The technical comparison is `Documents/Documentation_VDClass_RK4vsSimulink.md` (W066); the solver is `fcn_VD_simulateRungeKutta` (D039, D040). Needs Simulink.*

**Status:** 2026-12-22, Sean Brennan (drafted with Claude, W069). All five models since 2026-12-17; new panel 7, the steering actuator (W150, D272): approved by Sean (Q352 A, D274). Panel 7, step 2 is new on 2026-12-23 (W146, Q366 A); it changed with the car's new tires the same night (W154), and Sean approved it again (Q369, D286). Panel 8 is new on 2026-12-23 (W135, W160), approved by Sean (Q373, D292). dt14dof, the sixth model, is new on 2026-12-30 (W156): panel 7, and a bar in the summary; approved by Sean on 2026-12-31 (T035, D354). The summary's sentence about RK4 as plain code came out the same day, since no panel shows it (Q437 A). Panel 8, the swing arms, is new on 2027-01-01 (W157, Q447 A), approved by Sean the same day (T041, D369); its step 2, the roll axis (W197), approved the same day (T042b, D372). Later panels' numbers went up by one each time; earlier notes use the old numbers.

## Review now
- **(Claude to user)** For st5dof and dt7dof, the line that matches Simulink to round-off steps the models' own equations with the steering taken at each Runge-Kutta stage, as Simulink does; the public solvers hold each input for a step and differ by about 3 cm (green). The demo says so in its narration. Is that the story to tell students here?

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_rk4VsSimulink
```
To open it at a panel, for example the summary:
```matlab
demoStartPanel = 11; script_demo_VD_rk4VsSimulink
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
Each model panel has the two paths on top (the Y axis is stretched) and, below on a log scale, the largest difference of any state between the two tools at each time, with the tolerance (1E-6, `fcn_VD_getTestTolerances('MATLABvsSimulink')`) as a red line. Units: speeds in m/s, distances in m, steering in rad; a difference of any state is in that state's own SI unit.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 11 | The goal and the maneuver: the steering against time | The first three models get a 3° sine steer at 20 m/s on the Prius; st5dof and dt7dof get the settings their Simulink models were built with (a 1600 kg car, 2° at 25 m/s), drag and rolling resistance off. |
| 2 of 11 | The point mass | Given the yaw rate the bicycle's steering makes; the two tools agree to round-off. |
| 3 of 11 | The kinematic bicycle | The same. |
| 4 of 11 | st2dof, with a coarse 0.1 s step (green) | The tools agree near 1E-15; the coarse step changes Y by about 0.2 m. |
| 5 of 11 | st5dof | Agree near 1E-14; the public solver, holding the steering for each step, differs by about 0.02 (SI units, green). |
| 6 of 11 | dt7dof | The same. |
| 7 of 11 | dt14dof, the car on its suspension: the first three models' 3° sine steer at 20 m/s, over a 5 cm bump under the right wheels (setting `bumpHeight`) | The path is the same in both tools; the largest difference of any of its 24 states is 2E-14. |
| 8 of 11 | dt14dof braking at 0.5 g, without and with its swing arms (settings `armPivots`, `brakingInG`) | The arms take most of the pitch: 0.15 degrees instead of 1.27. Both tools give the same curve both times; the largest difference of any state is 1E-14. What the arms do is explained by `script_demo_VD_swingArmPitch`. |
| 8 of 11, step 2 | dt14dof in a turn at 20 m/s, with its roll axis on the road and 0.2 m up (setting `rollAxisHeight`) | The body leans 1.89 degrees instead of 2.79, the same in both tools; the largest difference is 7E-15. Explained by `script_demo_VD_rollAxis`. |
| 9 of 11 | With a steering actuator (3 Hz, critically damped): st2dof with a driver, st5dof and dt7dof, each through the option `SteeringSubsystem` in both tools | The steering reached is the same in both; the largest difference of any state is 3E-13 (st2dof: exactly 0). Both tools call the same actuator function, so this checks its wiring and timing, not its equation, which has its own test. |
| 9 of 11, step 2 | A driver steers dt7dof along a path at 25 m/s, without the actuator (purple) and with it (black) | With the actuator the wheels turn a little later and a little more, and the drive still settles. MATLAB and Simulink agree both times (2E-12). The driver's gain was chosen with an actuator in the loop; how that is done is shown by `script_demo_VD_steeringControllerWithDynamics`. |
| 10 of 11, step 1 | Any inputs: a steering that is not a sine, given as one table (option `InputsVsTime`) to both tools | The same steering and the same path; the largest difference of any state is 2E-13. |
| 10 of 11, step 2 | The same drive with time steps of 0.005, 0.01 and 0.02 s | The time step matters, the tool does not: 0.01 s moves the car by 0.012 m, 0.02 s by 1.1 m, because the wheels' spin is too fast for it (halving the step inside the MATLAB solver, `Substeps=2`, brings it down to 0.037 m). Changing the tool moves it by 2E-14 m. |
| 10 of 11, step 3 | The path-following driver with the steering limit at 30° and at 0.025 rad (setting `MaxSteeringAngle`) | The driver needs 0.038 rad; held to 0.025, the car runs 2.3 m past the path. Both tools stop at the same angle. |
| 11 of 11 | Summary: each model's largest difference, as bars on a log scale | All six far below the tolerance. Each point names the panels that show it. |

## The idea
A model solved with the same fixed step and the same inputs gives the same answer in either tool; what changes the answer is the step size, and how an input that changes within a step is sampled. One pair, as a student would type it:
```matlab
testCase = fcn_VD_fillStandardTestCase('singleSine', AmplitudeDegrees=3, FigNum=-1);
[statesRK4, timeRK4] = fcn_VD_st2dofRK4([0 0 0 0 0], testCase.DeltaT, testCase.TimeInterval, ...
    testCase.SteeringInputsVsTime, testCase.VehicleParameters, testCase.U, -1);
[statesSimulink, timeSimulink] = fcn_VD_st2dofSimulink([0 0 0 0 0], testCase.DeltaT, testCase.TimeInterval, ...
    testCase.SteeringInputsVsTime, testCase.VehicleParameters, testCase.U, -1);
```

## The last panel
![The RK4-vs-Simulink demo's last panel: the largest difference between MATLAB and Simulink for each of the six models, as bars on a log scale, all near 1E-14, far below the 1E-6 tolerance line](../Images/DemoExplanation_rk4VsSimulink_lastPanel.png)

**What to take away:** a difference of 1E-14 means the two are the same calculation. RK4 in MATLAB is plain code that can be read, changed, and run for many vehicles at once (`fcn_VD_simulateRungeKutta`).

## Design questions and choices
1. **Why a log scale for the differences?** They span 13 orders of magnitude; on a linear scale the round-off would be a flat line at zero, and the reader could not tell "zero" from "small".
2. **Why do st5dof and dt7dof use other settings?** Their Simulink models take a sine steer and fixed torques built in; the settings are those the models were built with (sections 2 and 3 of the technical doc).
3. **Why show the public solvers' 3 cm too?** It is a real difference a student meets: the public solvers hold an input for each step. Showing it beside the round-off match says where it comes from, not the tool. Since W129 (2026-12-19) a student can close it with the solvers' option `InputSampling="stage"` (matches Simulink to 3E-13, `Documentation_VDClass_RK4vsSimulink.md` section 6, case 4); the demo still shows the default, held inputs, on purpose: that is the difference to explain.
4. **Why one maneuver per model, not one for all?** Each Simulink model takes its inputs its own way; the point is the agreement of each pair, not a comparison between models (that is the animated model ladder).

**Left out on purpose:**
- **Closed loops** in Simulink: the dt7dof path-following loop is compared in the technical doc, section 5.
- **Variable-step solvers:** both tools use a fixed step, so the comparison is exact.

## Try this
- Set `coarseDeltaT = 0.02;`: the coarse step's difference drops sharply (RK4's error falls fast as the step shrinks).
- Set `steeringAmplitudeDegrees = 6;`: the tools still agree to round-off.

## Where it is tested
The pairs: `script_compare_st5dofOpenLoop_MATvsSIM`, `script_compare_dt7dofOpenLoop_MATvsSIM`, `script_compare_brushModelSolvers_MATvsSIM`, `script_compare_dt14dof_MATvsSIM`, and each function's own test script. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Plan
1. ~~The demo (st2dof).~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Panel form (W109).~~ 2026-12-17.
4. ~~All five models (W069).~~ 2026-12-17.
5. Sean judges it.

## Tests for the user
(none: the look is judged when Sean runs the menu)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number as the figure counts it, every number has a unit, and the summary names the panels. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form.
- 2026-12-17, Claude (W069, D176): all five models; st5dof and dt7dof per W066 part b (D175); new last panel.

## Sources
- `DemoScripts/script_demo_VD_rk4VsSimulink.m` and its panels (hidden run, 2026-12-17).
- `Documents/Documentation_VDClass_RK4vsSimulink.md` (the technical comparison).
- 2026-12-22, Claude (W150, D272): new panel 7, three models with a steering actuator; solid lines only (L037).
- 2026-12-23, Claude (L041): the demo opens at once, from runs kept in `Data/demoData_rk4VsSimulink.mat`; `demoRecompute = true` before it runs every model again.
- 2026-12-23, Claude (W135, W160, D287): new panel 8, what changes the answer: other inputs, time steps and a steering limit; the summary is panel 9.
- 2026-12-23, Claude (W154, D285): the car has normal tires (`fcn_VD_fillTestCar2021`), so panels 5 to 7 are redrawn.
- 2027-01-01 03:06, Claude (W197): panel 8 has a second step, a turn without and with a higher roll axis.
- 2027-01-01 01:58, Claude (W157, Q447 A): new panel 8, dt14dof braking without and with swing arms; the actuator, the other settings and the summary are panels 9 to 11 now.
- 2026-12-31 07:46, Claude: the summary says only what the panels show (Q437 A, L042); approved (T035, D354).
- 2026-12-30, Claude (W156): new panel 7, dt14dof; the actuator, the other settings and the summary are panels 8 to 10 now.
- 2026-12-23, Claude (W146, Q364 A): panel 7 has a second step, a driver following a path, actuator off and on.
