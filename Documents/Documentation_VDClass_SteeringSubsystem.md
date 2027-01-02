# Design: the steering subsystem (steering actuator dynamics in the closed-loop solvers)

*Card #3 "Subsystems", stage 1 of 3 (D241): W010, steering actuator dynamics (called "steering lag" until 2026-12-22). Stage 2 (tire relaxation length, W131) and stage 3 (the slip-threshold ABS controller, W138, D242) start only after Sean has reviewed this stage.*

*Words: the **steering command** is the road-wheel angle a driver (or a driver controller, or an open-loop table) asks for; the **steering angle** is the road-wheel angle the actuator actually reaches, which is what the tires see. With no subsystem the two are the same.*

**Status:** BUILT, 2026-12-21; second-order actuator and rebuilt demo 2026-12-22; accepted by Sean 2026-12-22 (Q332 A). The driver solver, the tuner and Simulink have it too since 2026-12-22 (section 6; W145).

## Review now

One change per item, to look at one at a time (Sean, 2026-12-21):
1. **The option, in one solver:** `SteeringSubsystem` in `Functions/dt7dof_MATLAB/fcn_VD_dt7dofRK4.m` (its header, and the block "The steering actuator (optional)" in the step loop). st5dof is the same; st2dof differs only in its fifth output (section 3.3).
2. **Off means unchanged:** the before/after proof (section 5, steps 3 and 5).
3. **What a slower actuator does, and a surprise:** section 3.6; the long-look-ahead driver's peak error first falls (SUB-Q002).
4. **The demo:** menu's last item, `script_demo_VD_steeringActuatorDynamics`, rebuilt 2026-12-22 on Sean's three panels; its explanation file, `Documentation_VD_DemoExplanation_steeringActuatorDynamics.md`.
5. SUB-Q002 is answered (Sean, 2026-12-23: C, a later demo, W161).

## 1. What it is for

Real steering does not jump to the angle asked for: an electric power-steering motor, the rack and the tires' own twist take time, so the wheels follow the command with dynamics of their own. A path-following controller tuned on a model without them looks better than it will on a car. This stage lets any closed-loop run put a steering actuator between the driver and the vehicle, so a student (or a research run) can see how slow an actuator a controller tolerates.

Decided:
- **D175 (Q198 A):** the first-order actuator plugs into the st2dof, st5dof and dt7dof closed-loop solvers as a new option `SteeringSubsystem=`, beside `SteeringController=`, **off by default**.
- **D082, D083:** subsystem controllers live in `Functions/ControllersSubsystem/`, named `fcn_VD_controllerSubsystem<Topic><Variant>`; each model's solver takes one option per input channel, whatever fills it.
- **L032:** Simulink follows MATLAB. This stage changes no Simulink model; section 6 names what a Simulink version would need.

## 2. The actuator (already built, 2026-12-11)

`Functions/ControllersSubsystem/fcn_VD_controllerSubsystemSteeringFirstOrder.m`, with its test (PASS on 2026-12-11):

      TimeConstant * d(angle)/dt = steeringCommand - angle

- Called once per time step deltaT with the command held over the step; it uses the exact solution of the equation, so its answer does not depend on deltaT.
- It returns the **mean** angle over the step (what the tires see on average during the step) and keeps the angle at the step's **end** in its own `controllerStates` for the next call.
- Optional limits: `MaxSteeringRate` (rad/s) and `MaxSteeringAngle` (rad). `"defaults"` gives TimeConstant 0.1 s (E: an estimate for electric power steering), no limits, starting angle 0.

**The second-order actuator (2026-12-22),** `fcn_VD_controllerSubsystemSteeringSecondOrder.m`, has the same inputs and outputs, so either one fills the option:

      angle'' = wn^2 (steeringCommand - angle) - 2 zeta wn angle'

- Set by the user: `NaturalFrequency` (Hz), `DampingRatio`, `MaxSteeringRate` (the slew rate, rad/s), `MaxSteeringAngle` (rad). `"defaults"` gives 3.5 Hz, critically damped, no limits (Sean's experience, 2026-12-22).
- Exact over each step when no limit acts. With a slew rate, the step is cut into short pieces and the rate is held at its limit.

## 3. How it plugs into the solvers

### 3.1 The option

`SteeringSubsystem=[]` (default: none, the steering command goes straight to the tires, as before) or a structure:

| Field | Meaning |
|---|---|
| `Function` | a function handle or name, called once per deltaT as `[steeringAngle, states, outputs] = Function(steeringCommand, states, Parameters, deltaT, 'FigNum', -1)`; for now `@fcn_VD_controllerSubsystemSteeringFirstOrder`. The third output is optional: st5dof and dt7dof record it when the function has one (`nargout`); st2dof asks for two outputs only |
| `Parameters` | the actuator's parameters (for the first-order actuator: `fcn_VD_controllerSubsystemSteeringFirstOrder("defaults")`, edited) |
| `InitialStates` | optional; `[]` (the default) lets the actuator start from its `Parameters.InitialSteeringAngle` |

The same structure, with the same fields, in all three solvers; it mirrors `TorqueController` (`Function`, `Parameters`, `InitialStates`), so a pure delay or a second-order actuator (D083's `...SteeringLag`, `...SteeringSecondOrder`) can be swapped in later without changing any solver.

### 3.2 Where it sits in each step

Once per deltaT, in this order:
1. The steering command is found as now: from `inputsVsTime` (open loop), or from the driver controller (`SteeringController` in st5dof and dt7dof; the `controllerFunction` input in st2dof).
2. **New:** if `SteeringSubsystem` is given, the actuator turns that command into the steering angle for this step.
3. The angle is held through the step's Runge-Kutta stages, as a controller's output is (zero-order hold).

The actuator works on open-loop steering too (st5dof, dt7dof): it sits between whatever makes the command and the tires. With `InputSampling="stage"`, an open-loop steering column is then no longer sampled at each stage: the actuator's angle for the step is held, as a controller's is. The torque columns are sampled as before.

**Weakest point of this design:** holding the actuator's *mean* angle over the step is a zero-order-hold approximation of a continuously moving wheel. It is exact as deltaT → 0 and, for deltaT = 0.01 s against a 0.1 s time constant, the error in the tire's angle within a step is at most about 5 % of that step's change. What would show it wrong: a run at deltaT 0.01 s and at 0.001 s giving visibly different paths. **Measured 2026-12-21** (st2dof test 20009, 25 m/s, a lane change whose path peaks at 6.2 m): the two steps differ by at most 3.0 cm with a 0.2 s actuator, against 1.6 cm with no actuator (a finer step also samples the driver more often). Under 1 % of the peak: not visible, so the approximation stands.

### 3.3 What the solvers report

- **st5dof, dt7dof:** `inputsUsed(:,1)` stays "the steering used in each step", which is now the actuator's angle (what the tires saw). New fields in `results`, only when the subsystem is on: `SteeringCommand` (N x 1, the command before the actuator, rad) and `SteeringSubsystemOutputs` (N x 1 structure array, the actuator's third output at each step: its start and end angles and whether a limit acted).
- **st2dof** (`fcn_VD_st2dofClosedLoopRK4`): `steeringUsed` stays the steering the vehicle used (the actuator's angle); a new, optional **fifth output** `steeringCommanded` gives the controller's command (equal to `steeringUsed` with the subsystem off). Callers that ask for four outputs are unchanged.

### 3.4 Off means unchanged

With `SteeringSubsystem=[]`, no line that runs today changes what it computes: the new code is inside `if flagSteeringSubsystem` blocks. Proof (section 5 step 3): a fingerprint of every solver's outputs over a set of calls, saved before the change and compared with `isequal` after it, plus each solver's test script and the MATLAB-vs-Simulink comparison scripts, before and after.

### 3.5 Callers (listed 2026-12-21, before any change)

The change adds one optional Name=Value input (and, for st2dof, one optional trailing output), so no existing call can break. Callers found by a search of every `.m` file in this repo (`LargeData/` is not searched; VDCore has no dt7dof callers, W136):
- `fcn_VD_st2dofClosedLoopRK4`: its test; `fcn_VD_st2dofClosedLoopControllerRK4` and its test; `script_compare_st2dofClosedLoop_MATvsSIM`; the st2dof Simulink wrapper and its two tests; demos `tuneLookAhead`, `trackOneSetting`, `rk4VsSimulink`, `osmRouteDrive`, `plotting`.
- `fcn_VD_st5dofRK4`: its test; `script_test_fcn_VD_st5dofModel`; `script_compare_brushModelSolvers_MATvsSIM`, `script_compare_st5dofOpenLoop_MATvsSIM`; the driver speed controllers and their tests; `fcn_VD_simulateModel` and its test; demos `brakeAndSwerve`, `lowFrictionPatch`, `workZoneGravel`.
- `fcn_VD_dt7dofRK4`: its test; `fcn_VD_dt7dofCheckWheelOrder` and its test; `script_test_fcn_VD_dt7dofModelForController`; `script_compare_dt7dof..._MATvsSIM`; `fcn_VD_simulateModel`; demos `brakeAndSwerve`, `lowFrictionPatch`, `workZoneGravel`, `rk4VsSimulink`.

Not in scope: `fcn_VD_st2dofClosedLoopControllerRK4` (the st2dof solver that picks its controller by name) does not get the option in this stage; see "Open questions".

### 3.6 What a slower actuator does (measured 2026-12-21)

The same lane change (60 m at 25 m/s, mu 0.75), drivers never retuned:

| Model and driver (columns: the actuator's time constant) | no actuator | 0.1 s | 0.2 s | 0.3 s | 0.4 s |
|---|---|---|---|---|---|
| dt7dof, `stateFeedback`, 5 m look-ahead: peak offset | 0.53 m | 0.66 m | 0.99 m | 2.0 m, does not settle | 4.8 m |
| dt7dof, `stateFeedback`, 10 m look-ahead | 0.25 m | 0.20 m | 0.22 m | 0.35 m | 1.2 m, does not settle |
| st2dof, `fcn_VD_controllerDriverPathLookAhead`, 18.8 m look-ahead (as long as steering controller example 3's; its gain, controller and model differ), gain 0.05 rad/m | 0.29 m | 0.22 m | 0.12 m | 0.10 m | 0.36 m (diverges by 0.6 s) |

Every actuator tried makes the car reach the middle of the two lanes later (all three test scripts check it), but **the peak offset does not always grow**: a driver with a long look-ahead cuts the corner, and a slightly slow actuator delays the cut, so its peak first falls. Only the short-look-ahead driver shows "slower actuator, more error" plainly; the tests that check the peak use it (st5dof 20013, dt7dof 20015). This is SUB-Q002.

## 4. The demo

`DemoScripts/script_demo_VD_steeringActuatorDynamics.m`, 3 panels since 2026-12-22 (Q344, D270, D271): the step, open loop on dt7dof, and a driver tuned without the actuator. Its explanation has the choices and numbers: `Documents/Documentation_VD_DemoExplanation_steeringActuatorDynamics.md`.

## 5. Plan (the work follows this list; results written in as each step ends)

1. Read the records (handoff, W010 in the queue, D082, D083, D175) and the actuator with its test. *Done 2026-12-21 2:39 PM.*
2. This design doc. *Done 2026-12-21 2:39 PM.*
3. Before any code change: list the callers (section 3.5, done), save the fingerprint of the three solvers' outputs, and run each solver's test script and the MATLAB-vs-Simulink comparison scripts, recording their results. *Done 2026-12-21 2:42 PM: 13 solver calls saved (`scratch\W010_fingerprint_before.mat`); 3 solver tests and 5 comparison scripts PASS (`scratch\W010_before_scripts.txt`). Script: `scratch\claudeRun_W010_beforeAfter.m`.*
4. Wire the option into `fcn_VD_st2dofClosedLoopRK4`, `fcn_VD_st5dofRK4`, `fcn_VD_dt7dofRK4` (sections 3.1 to 3.3). Tests in each solver's test script:
   - off equals the old result (a call with `SteeringSubsystem=[]` is `isequal` to a call without it);
   - an actuator changes the path: a larger time constant gives a larger peak lateral error, reached later;
   - the rate and angle limits act (the steering never moves faster, or farther, than they allow);
   - the step-size check of section 3.2 (deltaT 0.01 vs 0.001 s).

   *Done 2026-12-21 3:00 PM: st2dof tests 20006 to 20009, st5dof 20013, dt7dof 20015, and a bad call in each; all four test scripts (with the actuator's own) PASS. Changed from the plan, after measuring (section 3.6): "reached later" is tested as the time the car reaches the middle of the two lanes (later with every actuator, in all three); "a larger peak error" is tested only with the short-look-ahead driver (st5dof, dt7dof), since a long-look-ahead driver's peak first falls as the actuator gets slower. In st5dof the step response is checked exactly (63 % at one time constant); in dt7dof, that with an actuator InputSampling="stage" holds the steering (bit for bit the same as "held").*
5. After the change: the same fingerprint (must be `isequal`) and the same scripts (same results). *Done 2026-12-21 2:49 PM: 13 of 13 calls `isequaln` to the baseline (SAME); the 8 scripts' printed output, the MATLAB-vs-Simulink differences included, is identical line for line (`scratch\W010_after_fingerprint.txt`, `W010_after_scripts.txt`).*
6. The demo (section 4), its menu entry in `fcn_VD_demoRunExample` and the menu's test, its DemoExplanation doc; hidden panel check PASS; pictures for review in `Project_VDClass\scratch\`, only the doc's last-panel picture in `Images/` (L024). *Done 2026-12-21 3:15 PM: panel check C1 to C8 PASS (`scratch\claudeRun_W010_panelCheck.m`; pictures of every step in `scratch\W010_demo\`); menu test 20020 checks the demo's numbers against its narration; the four runs take 0.7 s, so the demo prints nothing.*
7. The full test suite once, under `matlab -batch -noFigureWindows`, from the repo root. *Done 2026-12-21 3:13 to 3:31 PM: 206 test scripts, 201 PASS, 5 FAIL, all 5 failing the same way in the run of 2026-12-18 (before this branch) and none calling a changed file: `script_test_fcn_VD_2DOFBicycleModelRK4`, `..._bicycle2dofModel`, `..._derivatives2DOFBicycleModelStateSpace`, `..._rotateReachabilityTree`, `..._wheelVelocitiesBicycleModel` (`scratch\allTests_W010.txt`, `allTests_D209.txt`). No new failure.*
8. Commit to `claude/2026-12-21-subsystems-0fd909` with `git commit -F` (L021), push the branch only; then stop for Sean's review.

## 6. Added after the stage (W145, 2026-12-22), and left for later

- **The driver solver** `fcn_VD_st2dofClosedLoopControllerRK4` takes `SteeringSubsystem` (SUB-Q001 A), and so do `fcn_VD_controllerDriverPathEvaluate` and `...Tune`, which run on it. It matters: on the lane change at 20 m/s with a 10 m look-ahead, an actuator with a 0.2 s time constant moves the best gain from 0.178 to 0.1, and 0.178 no longer passes.
- **Simulink** (SUB-Q003: "Fix it now"). `fcn_VD_st2dofClosedLoopSimulink`, `fcn_VD_st5dofSimulink` and `fcn_VD_dt7dofSimulink` take the same `SteeringSubsystem` structure as their MATLAB twins. One shared part, `Functions/ControllersSubsystem/sub_VD_steeringActuator.slx`, sits between the steering command and the tires: it calls the actuator's MATLAB function once per deltaT and holds the mean angle it returns, as MATLAB does. So the comparison tests the wiring and the timing, not the actuator's own equation, which has its own tests. Off, a switch passes the command through, and the three models' outputs are the same as before, bit for bit. On, MATLAB and Simulink differ by 3E-13 at most, rate and angle limits included.
- **One steering actuator in every dt7dof model** (W146, 2026-12-23). The three path-following models (`...PathFollowing`, `...WithSteeringControl`, `...WithFullControl`) and the MATLAB controller `fcn_VD_dt7dofLookAheadLatController` had a filter of their own that moved halfway to the command each step: a time constant of 14 ms at a 0.01 s step, 7 ms at 0.005 s. It is gone. The models now hold the shared `sub_VD_steeringActuator.slx`, after the driver's steering limit (`controller.MaxSteeringAngle`, 30 degrees when not given; W135), off by default; a plain hold keeps the driver's one decision per step. On the saved path at 25 m/s, the peak offset goes from 0.9837 to 0.9834 m and the peak steering from 1.317 to 1.313 deg with the actuator off; with the first-order actuator (0.1 s) they are 0.9880 m and 1.387 deg. (Measured with the car's old tires and a gain of 0.1. With the tires and gain of 2026-12-23, W154, the peak steering is 2.15 deg off and 2.45 deg on.)
- The pure delay (`...SteeringLag`) and the fine-scale actuator (`...Steering`), D083.
- A measured time constant for the 2013 Prius (the 0.1 s default is an estimate, E).

## Tests for the user

(none yet: the demo's look is judged in "Review now" at the end of the stage)

## Open questions

### Question list

(none open)

## Change log
- 2026-12-23 1:14 AM, Sean: C, a later demo of its own (W161, in `Documents/Claude/work_queue.md`, "Parked / Someday"). The question was: **SUB-Q002.** With a long-look-ahead driver, a slightly slow steering actuator *lowers* the peak error before raising it (section 3.6: 0.29 m with none, 0.10 m at 0.3 s, then divergence by 0.6 s). The demo avoids it by using the short-look-ahead driver. What to do with the finding? (A) Leave it in the docs (section 3.6 and the demo explanation's design question 2) for now. *Recommended:* it is one finding on one model, not yet understood beyond "the lag delays the corner cut". (B) Add panels to this demo that show the long-look-ahead driver gaining from a small lag. (C) Make it a later demo of its own (card #7, menu ideas), with steering controller example 4's tuning rerun with a lag.
- 2026-12-23, Claude (W135): section 6, the steering limit is a setting.
- 2026-12-23, Claude (W148): "actuator dynamics" in place of "lag", which is kept for a pure delay; the question SUB-Q002 keeps the words it was asked in.
- 2026-12-23: section 6, the private steering filter of the dt7dof path-following models replaced by the shared actuator (W146, Claude).

- 2026-12-21 2:39 PM, Claude (VDClass·Subsystems session): first write, from the template; plan for stage 1 (W010).
- 2026-12-21 3:20 PM, Claude: steps 3 to 6 done (results in section 5). Changed from the plan, after measuring: the demo uses dt7dof and the `stateFeedback` driver (section 4), and the peak-error test uses that driver only (section 3.6). Corrected an early reading: the deltaT check differs by 3.0 cm over the whole run, not "3 mm" (that was at one moment). Questions SUB-Q001 to SUB-Q003 added.
- 2026-12-22, Claude: the second-order actuator (section 2) and the demo rebuilt on Sean's two panels (section 4).
- 2026-12-22, Claude (W145): SUB-Q001 answered A and SUB-Q003 "Fix it now" (D268); both built (section 6).

## Sources

- `Functions/ControllersSubsystem/fcn_VD_controllerSubsystemSteeringFirstOrder.m` and its test (2026-12-11).
- Decisions D082, D083, D175, D241 in `Documents/Claude/decisions.md`.
