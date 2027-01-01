# VDClass: MATLAB Runge-Kutta vs Simulink (W066), and the aligning-moment sign (W067)

## Review now
- **(Claude to user)** The open loops of st5dof (section 2) and dt7dof (section 3) match Simulink to about 1E-10, now including the aligning moment Mz. W067 (section 4.1): the B007 fix is applied to all 8 Simulink models that have the brush aligning-moment block, with the estimator changed to match (D106 ← Q114 A). Sean approved four models; the scan found three more with the same block (the dt7dof path-following, full-control and steering-control models), and they got the same fix. Those three have only placeholder tests, so their fix is checked by wiring only; they will run for real in W066 step 3.

Goal (Sean, 2026-12-08 7:44 PM): "the goal of the comparison is to ensure that the simulink and Runge Kutta implementations match."

Each Simulink model runs from inside a function, through a wrapper `fcn_VD_<model>Simulink`. The wrapper stages the model with `Simulink.SimulationInput` and passes each variable with `setVariable`, as `fcn_VD_st2dofSimulink` does (Sean, 7:48 PM). Nothing is read from the base workspace, so the comparisons run under `matlab -batch` and in the release test. The tolerance is `fcn_VD_getTestTolerances('MATLABvsSimulink')` = 1E-6, on every signal at every time step.

## 1. Status

*Since 2026-12-23 every run here uses the 2021 test car with normal tires, `fcn_VD_fillTestCar2021` (W154, D285); the numbers and figures below are from that day. Until then its cornering stiffness was about three times too high.*

| Pair | Script | Result |
|---|---|---|
| st5dof, open loop (sine steer) | `Functions/ComparisonScripts/script_compare_st5dofOpenLoop_MATvsSIM.m` | PASS, 2026-12-23, 2 load-transfer cases: largest difference 6.0E-11 (states 6.6E-14, pose 1.3E-12 m, forces 6.0E-11 N). Mz 1.2E-12 N-m for both slip signs since the B007 fix (9:40 PM) |
| dt7dof, open loop (sine steer) | `Functions/ComparisonScripts/script_compare_dt7dofOpenLoop_MATvsSIM.m` | PASS, 2026-12-23, 3 load-transfer cases: largest difference 4.0E-11 (states 6.7E-14, pose 1.4E-12 m, forces 4.0E-11 N). This model records no Mz |
| dt7dof, closed loop (path following, look-ahead steering) | `Functions/ComparisonScripts/script_compare_dt7dofPathFollowing_MATvsSIM.m` | PASS, 2026-12-23, steering actuator off and on: largest difference 1.8E-10 (pose 2.3E-12 m, states 3.6E-13, forces 1.8E-10 N); section 5 |
| dt7dof, closed loop with friction estimation (steering control; steering and speed control) | `Functions/ComparisonScripts/script_compare_dt7dofWithControl_MATvsSIM.m` | PASS, 2026-12-23 (W158), friction estimate included, with the estimator's noise off in both tools. The models run (since 2026-12-17) and their tests check the friction estimate against the true friction, braking included (2026-12-22, W142) |
| st5dof (free and constant speed) and dt7dof, open loop, with friction estimation | `script_compare_st5dofFriction_MATvsSIM.m`, `script_compare_dt7dofFriction_MATvsSIM.m` | PASS, 2026-12-23 (W158) |
| dt14dof, the four-wheel car on its suspension | `Functions/ComparisonScripts/script_compare_dt14dof_MATvsSIM.m` | PASS, 2026-12-30 (W156), 8 drives: largest difference 1E-10 N (states 2E-13). What the two versions share is in `Documentation_VDClass_FourWheelSuspension.md`, section 3.4 |
| st5dof, closed loop | | no closed-loop st5dof Simulink model in the repo |
| `fcn_VD_dt7dofRK4`, `fcn_VD_st5dofRK4` (the public solvers) | `Functions/ComparisonScripts/script_compare_brushModelSolvers_MATvsSIM.m` | PASS, 2026-12-17 (D175, Q197 A: drag and rolling resistance off, torque per axle or wheel), again 2026-12-23: their equations match Simulink to 3E-14 in all 5 load-transfer cases; with the steering held for each step, as the public solvers hold it, they differ by about 0.02 m; section 6 |

Wrappers, each with its test script beside it (all PASS): `Functions/st5dof_Simulink/fcn_VD_st5dofSimulink.m`, `Functions/dt7dof_Simulink/fcn_VD_dt7dofSimulink.m`, `Functions/dt14dof_Simulink/fcn_VD_dt14dofSimulink.m`.

## 2. st5dof, open loop

A 1600 kg car at 25 m/s gets one period (3 s) of 2-degree sine steering, then 1.5 s straight. The case runs once without and once with longitudinal load transfer. MATLAB steps `fcn_VD_st5dofModel` with `fcn_VD_simulateRungeKutta`, one step per call in a for loop (D103). Simulink runs `mdl_VD_st5dofModel` with ode4 at the same 0.01 s step. (Other inputs and other steps: section 7.)

![st5dof open loop: the two paths lie on top of each other (left); the largest difference of any state, slip or force stays near 1E-10, far below the 1E-6 tolerance line (right)](../Images/RK4vsSimulink_st5dofOpenLoop.png)

**B007, the aligning moment Mz (fixed 9:38 PM, section 4.1):**
- Before the fix, Simulink's Mz matched MATLAB's to 4E-12 where the slip angle was 0 or more. For negative slip it was too large: for example -1231 N-m against -88.7 N-m at t = 0.99 s. Mz does not feed back into the motion, so every state matched even then.
- Since the fix, Mz is asserted like every other signal: 1.5E-12 N-m without load transfer, 4.3E-12 N-m with it. The script also asserts that both slip signs occur in the run.

## 3. dt7dof, open loop

This is the same maneuver on the four-wheel model, with 3 N-m on each rear wheel. It runs three times: without load transfer, with longitudinal load transfer only, and with both longitudinal and lateral.

![dt7dof open loop, three load-transfer cases: the paths overlap (left); the largest difference of any signal stays between 1E-12 and 1E-10, below the 1E-6 tolerance (right)](../Images/RK4vsSimulink_dt7dofOpenLoop.png)

## 4. W067: the aligning-moment sign in Simulink

The convention is D105 (Sean, 8:34 PM): ISO. A positive slip angle gives a positive Mz near the origin. The fixed MATLAB functions follow it. In MATLAB and Simulink alike, cornering stiffnesses are positive and Fy = -C_alpha * slip near the origin.

Checked 2026-12-08 around 8:40 PM, in hidden batch runs (`scratch\claudeRun_W067_blocks.m`, `scratch\claudeRun_W067_runs.m`):

1. **Every Simulink aligning-moment block has B007.** This covers the st5dof model, the dt7dof aligning-moment model, and both friction models. All have the same 57- or 58-block subsystem, with one Abs block, two Trigonometry blocks and no Sign block.
   - When run, the dt7dof aligning-moment model matches `fcn_VD_tireBrushAligningMoments` to 9E-13 where the slip is 0 or more, and is off by up to 4.2E3 where the slip is negative.
   - Each block computes the 2021 formula with tan(slip) instead of tan(|slip|). That formula is not odd in the slip angle.
2. **The Simulink friction estimator is matched to that formula.**
   - `sfcn_estimateFrictionForce_Bicycle` (st5dof), and the MATLAB Function block in the dt7dof friction model, invert the formula directly.
   - Their inputs come from a "fric est Calculate Xis" subsystem, built with tan(slip) and with no Abs or Sign block.
   - So the estimator recovers the true friction for both slip signs: in the st5dof friction model, the median estimate is 0.900 for positive slip and 0.900 for negative slip, against a true 0.9, with noise models on.
3. **The MATLAB estimators** (`fcn_VD_tireBrushFrictionFromMoment`) take the fixed, odd Mz. At line 99 they form `sign(slip).*Mz` and then use tan(|slip|).

**What this means for the fix (Sean's to decide).** The local sign difference in Simulink is real, but its cause is not an SAE sign flip. It is the 2021 formula, used in the same way by the Mz blocks and by the estimator built on them. Correcting only the Mz blocks would break the Simulink estimator for negative slip. A consistent fix would change both:
- in the Mz blocks: tan(|slip|), with the result multiplied by sign(slip);
- in the "Calculate Xis" blocks: tan(|slip|), with the estimator fed sign(slip)*Mz, as the MATLAB estimators already do.

### 4.1 The fix, as applied (D106 ← Q114 A, Sean 9:30 PM)

A script edited the blocks and saved each model in the release it was saved in before: `scratch\claudeRun_W067_fix.m`. It ran as a dry run first, on temporary copies. The models before the fix are in `C:\Users\snb10\Desktop\Claude\Project_VDClass\backups\2026_12_08_W067_models_before_fix\`, and in git.

Three blocks, each with "W067" in its name, went into each subsystem:
- **"Aligning Moment_Brush Model":** "Abs of slip W067" before the tan block; "Sign of slip W067" from the slip angle; "Mz times sign of slip W067" multiplies the old output by sign(slip) and now feeds everything the old output fed.
- **"friction estimation" / "Friction Estimation":** in "fric est Calculate Xis", Abs before the tan block; then sign("Slip Angle") times the incoming aligning moment, fed to "Friction Coefficients Estimate" in place of the direct line.

| Model | Saved in | Fixed |
|---|---|---|
| `mdl_VD_st5dofModel` | R2019b | Mz |
| `mdl_VD_st5dofModelFriction` | R2019b | Mz and estimator |
| `mdl_VD_st5dofModelFriction_ConstantSpeed` | R2019b | Mz and estimator |
| `mdl_VD_dt7dofAligningMomentsBrush` | R2020b | Mz |
| `mdl_VD_dt7dofModelFriction` | R2025b | Mz and estimator |
| `mdl_VD_dt7dofModelPathFollowing` | R2023b | Mz (its Mz goes to a Terminator) |
| `mdl_VD_dt7dofModelWithFullControl` | R2019b | Mz and estimator |
| `mdl_VD_dt7dofModelWithSteeringControl` | R2019b | Mz and estimator |

The last three were not among the four Sean approved. Each has the same aligning-moment block, and in the two control models it feeds a "Friction Estimation" subsystem with the same Xi blocks. Fixing only some of the models would have left two sign rules in one library.

**Checks, before and after the fix** (`scratch\claudeRun_W067_verify.m`; output in `scratch\W067_verify_2026_12_08_2136.txt` before, `..._2138.txt` after). Each model's old test script ran in a batch MATLAB's base workspace, then:

| Model | Mz vs MATLAB, slip < 0: before → after | Friction estimate (true 0.9), median for slip > 0 / < 0, after |
|---|---|---|
| st5dofModel | 2.6E3 → 4.6E-13 N-m | (no estimator) |
| st5dofModelFriction | 488 → 7.1E-14 N-m | 0.9000 / 0.9000, both wheels |
| st5dofModelFriction_ConstantSpeed | (no Mz logged) | 0.9000 / 0.9000, both wheels |
| dt7dofAligningMomentsBrush | 4.2E3 → 6.8E-13 N-m | (no estimator) |
| dt7dofModelFriction | (no Mz logged) | 0.9000 / 0.9000, all four wheels |

- Where the slip is 0 or more, nothing changed (differences of 1E-13 before and after).
- The estimate was 0.900 before the fix as well: the old estimator matched the old Mz. After the fix, it still recovers the true value for both slip signs, now from the ISO Mz.
- All 8 old test scripts pass. For the three closed-loop models these scripts are placeholders that run no simulation, so for them the check is the wiring: `scratch\claudeRun_W067_ports.m` finds the 3 or 6 W067 blocks in each model and no unconnected port in any edited subsystem. These three models run for real in W066 step 3.
- `script_compare_st5dofOpenLoop_MATvsSIM` asserts Mz again (section 2); `script_compare_dt7dofOpenLoop_MATvsSIM` still passes (`mdl_VD_dt7dofModel` records no Mz).

## 5. dt7dof, closed loop (W066 step 3)

A look-ahead steering controller (20 m ahead, gain 0.05 rad/m) drives the 1600 kg four-wheel car along a saved reference path (`Data/reference_traversal.mat`, an 11 m sideways move) at 25 m/s, with 5 N-m on each rear wheel and both kinds of load transfer, for 6 s. These are the 2021 settings, with the tires and the gain of 2026-12-23 (W154), of `script_test_mdl_VD_dt7dofModelPathFollowing` (Simulink) and `script_test_fcn_VD_dt7dofModelForController` (MATLAB), without the friction estimation, which adds random noise.
- **MATLAB:** a for loop over time; at each step the controller (`fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal`, `fcn_VD_dt7dofLookAheadLatController`) sets the steering, then `fcn_VD_simulateRungeKutta` takes one step of `fcn_VD_dt7dofModelForController`.
- **Simulink:** `mdl_VD_dt7dofModelPathFollowing`, ode4 at the same 0.01 s step, staged with `Simulink.SimulationInput` so nothing is read from the base workspace (the script passes when run inside a function).

![dt7dof closed loop: the reference path and the two driven paths, which overlap (left); the largest difference of any signal stays between 1E-12 and 1E-10, far below the 1E-6 tolerance (right)](../Images/RK4vsSimulink_dt7dofPathFollowing.png)

Since 2026-12-23 (W146) neither version has a steering filter of its own, and the script compares them twice. Largest differences with the shared steering actuator off, then on (first order, 0.1 s): steering 2.6E-15 and 1.8E-15 rad, pose 2.3E-12 and 2.0E-12 m, states 3.1E-13 and 3.6E-13, normal forces 7.0E-11 and 8.5E-11 N, lateral forces 1.4E-10 and 1.8E-10 N. The controller closes the loop the same way in both, so the closed loop matches as well as the open loop does. The figure shows the run without the actuator.

**The two friction-estimation models did not run on 2026-12-11** (they do since 2026-12-17, D207; the estimator is `sfcn_VD_frictionFromMoment` since 2026-12-22, W142). `mdl_VD_dt7dofModelWithSteeringControl` and `mdl_VD_dt7dofModelWithFullControl` stop with "Level-2 MATLAB S-function 'sfcn_estimateFrictionForce' does not exist" (2026-12-11, `scratch\claudeRun_W066_probe2.m`). `git log --all` finds no file of that name ever in this repo; only the st5dof version, `sfcn_estimateFrictionForce_Bicycle`, exists. Their 2021 test scripts are placeholders that run no simulation, which is why this was not seen before. Routes for Sean (W066): find the missing S-function (from the 2021 friction-estimation project), or remove the estimation from these two models, or move them to old code.

## 6. The public solvers, `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4` (W066 part b)

The route (D175, Q197 A): compare them with drag and rolling resistance off and the brake split matched, so the core equations can match to 1E-10; the extras stay MATLAB-only. Done so: the vehicle structure has no `AeroDragFactor` or `RollingResistanceCoefficient` field (both then off), the torque is given per axle (st5dof, [0 5] N-m) or per wheel (dt7dof, [0 0 3 3] N-m), as the Simulink models take it, so no split is made, and `Substeps=1` gives one Runge-Kutta step per 0.01 s, as ode4. Same vehicle and sine steer as sections 2 and 3.

![The largest state difference from Simulink against time, for st5dof and dt7dof: the public solver with its inputs held for each step (black, about 1E-2), and the same equations with the inputs taken at each Runge-Kutta stage (orange, about 1E-14), below the 1E-6 tolerance](../Images/RK4vsSimulink_brushModelSolvers.png)

What `script_compare_brushModelSolvers_MATvsSIM` finds, for every load-transfer case:
1. **No steering** (rear torque only): the public solvers match Simulink to 1.3E-13 (st5dof) and 9E-14 (dt7dof).
2. **The sine steer:** they differ by about 0.024 m in position. The public solvers take each input at the start of a step and **hold it for the whole step**; Simulink's sine block gives the steering at each Runge-Kutta stage's time (t, t + dt/2, t + dt).
3. **The same equations, inputs at each stage:** stepping the public solvers' own derivatives (`fcn_VD_st5dofDerivatives`, `fcn_VD_dt7dofDerivatives`) in the same loop, but with the steering taken at each stage's time, matches Simulink to 3E-14 or better.

So the equations of the public solvers are the Simulink models' equations; the whole difference is how an input that changes within a step is sampled. With the step of 0.01 s, holding the steering delays it by about half a step on average, which over the 3 s maneuver moves the car about 2 cm. The script asserts 1 and 3 within the tolerance, and that 2 stays below 0.1 m. The menu demo `script_demo_VD_rk4VsSimulink` shows both (W069).

4. **The public solvers with `InputSampling="stage"`** (W129, built 2026-12-19 on Sean's Q228 A): the option takes the open-loop inputs at each stage's time inside the public solvers themselves (a steering or speed controller is still called once per step). With it the public solvers match Simulink to 2E-13 or better on the sine steer, every load-transfer case; the script asserts it, and that they equal the written-out loop of case 3 fed the same input table. The default stays `"held"`, so every existing run is unchanged bit for bit (`script_test_fcn_VD_st5dofRK4` TEST 20012, `script_test_fcn_VD_dt7dofRK4` TEST 20014).

## 7. Other inputs, time steps and limits (W135, W160, 2026-12-23)

Until then the Simulink models could take only the inputs, the time step and the limits typed into them. Now each comes from the call, the same way in both tools:
1. **Any inputs:** `fcn_VD_st5dofSimulink` and `fcn_VD_dt7dofSimulink` take `InputsVsTime`, the same table as `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4`: one row per time, [time, front steering, torques], with 2 axle torques for st5dof and 4 wheel torques [FL RL RR FR] for dt7dof. Each step uses the value at its start, as the public solvers do by default. Without the table, the models' own sine steering is used, as before.
2. **Any time step:** the st2dof models and the three path-following dt7dof models stopped with an error at any step but 0.01 s, because it was typed into one of their blocks. They now take `deltaT`; the tests compare the tools at 0.005 and 0.02 s.
3. **Limits as settings:** the path-following controllers take `MaxSteeringAngle` (30 degrees when not given), `MaxDriveTorque` and `MaxBrakeTorque` (200 and 400 N-m for one wheel) from the controller structure. MATLAB and Simulink read them through one function, `fcn_VD_dt7dofControllerLimit`. In `fcn_VD_dt7dofPathFollowing`, which steers only, `MaxSteeringAngle` is a field of the option `Controller`.
4. **No memory between runs:** `fcn_VD_dt7dofModel`, `fcn_VD_dt7dofModelForController` and `fcn_VD_st5dofModel` take the last step's acceleration as an input and give the new one back as a second output. Before, they kept it in persistent and global variables, so one run could change the next. A call in the old form still works, and warns once.

The defaults change nothing: 22 runs from before are identical bit for bit. The largest differences between the tools, in panel 8 of the menu demo `script_demo_VD_rk4VsSimulink`, which shows items 1 to 3, are 2E-13 for the table of inputs and 2E-14 m for the time steps. The time step itself matters far more than the tool: 0.02 s in place of 0.005 s moves the car by 1.1 m.

## Change log
- 2026-12-23, Claude (W135, W160): section 7, other inputs, time steps and limits; the figures redrawn with solid lines (L037).
- 2026-12-23 02:37, Claude (W154, W158, D285): numbers and the four figures redone with the test car's new tires; three new comparisons in the status table.
- 2026-12-23: section 5, compared with the shared steering actuator off and on, after the models' own filter was removed (W146, Claude).
- 2026-12-19 2:34 AM: section 6, case 4: the public solvers' `InputSampling="stage"` option (W129) matches Simulink to 3E-13 with steering; the open question about it closed (Claude, unattended batch).
- 2026-12-17: section 6, the public solvers (W066 part b): equations match to 7E-14; the held inputs alone make a 3 cm difference (Claude, D176 batch).
- 2026-12-11 3:08 AM: section 5, the dt7dof closed loop (path following) matches to 1E-10; the two friction-estimation models found unable to run (missing S-function) (Claude).
- 2026-12-08 7:57 PM: first write, with the st5dof open-loop result and B007 (Claude).
- 2026-12-08 8:00 PM: Q112 (who fixes B007) withdrawn; Sean: "Let's leave this as a B item choice. But let's assign it a different W number because it's a no longer a question of model agreement. It's now a question of sign convention." Now W067.
- 2026-12-08 8:34 PM: convention settled as ISO (D105).
- 2026-12-08 8:42 PM: dt7dof open loop added (section 3); W067 findings added (section 4) (Claude).
- 2026-12-08 9:30 PM: Q114 answered A (Sean: "Q114 (A)"): Claude fixes the Mz and Xi blocks by script, saving each model in its own release (D106).
- 2026-12-08 9:41 PM: B007 fix applied to 8 models and checked (section 4.1); Mz asserted again in the st5dof comparison (Claude).
- 2026-12-22, Claude (W145, SUB-Q003): the steering actuator in the three wrapped Simulink models, against the MATLAB solvers (test cases 20004 of `script_test_fcn_VD_st5dofSimulink` and `script_test_fcn_VD_dt7dofSimulink`, 20002 of `script_test_fcn_VD_st2dofClosedLoopSimulink`): largest difference of any state 3E-13. Section 1's friction row brought up to date (W142).
