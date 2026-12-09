# Design: the dt7dof driver controllers, a one-page map (MATLAB and Simulink)

*Laid out from `Documentation_VDClass_template.md`. A reference map, not a design to build: what exists today and how the generations relate.*

*Words: "driver controller" and "subsystem controller" as in D082/D083; "old MATLAB" = Satya Prasad's 2021 functions; "current" = the 2026 library.*

**Status:** DESIGN (a survey; nothing changed), 2026-12-08, drafted by Claude for Sean (W008).

## Review now

- Section 6 (gaps) feeds Sean's walkthrough (W009). Nothing else waits.

## 1. What it is for

W008 (from VDCore's W029): one page that shows where the dt7dof driver controllers live in MATLAB and in Simulink, which laws they use, and how the old and new versions match, before Sean's walkthrough of dt7dof/st5dof (W009). Read-only: no code or model was changed.

## 2. Three generations side by side

| | Old MATLAB (Satya Prasad, 2021) | Simulink (same laws, 2021; files saved 2026-01-05) | Current MATLAB (2026, D016, D063, D082) |
|---|---|---|---|
| Vehicle | `fcn_VD_dt7dofModelForController` (global `flag_update`, `global_acceleration`; persistent `delayed_acceleration`) | `mdl_VD_dt7dofModelPathFollowing`, `...WithSteeringControl`, `...WithFullControl` (subsystem "Vehicle Model": Brush, Normal Force, Slips, Body dynamics) | `fcn_VD_dt7dofRK4` (no globals; the previous step's acceleration is passed in) |
| Steering | `fcn_VD_dt7dofLookAheadLatController` (persistent `delta_f`) | "Vehicle Controller/Driver Model/Steering Control" (plain blocks) | option `SteeringController`, filled by `fcn_VD_controllerDriverPath` (types `lookAheadP`, `lookAheadPID`, `lookAheadPD`, `stateFeedback`; states passed in and out) |
| Speed | `fcn_VD_dt7dofVelocityController` | "Driver Model/Velocity Control" (Discrete PID block), only in `...WithFullControl` | option `TorqueController`, filled by `fcn_VD_controllerDriverSpeed{PlannedTorque, Proportional, ProportionalIntegral}` |
| Path query | in the test scripts | "ST Trajectory Query": `sfcn_VD_snapPointOntoNearestTrajectory` on `inputTrajectory` | `fcn_VD_pathLateralOffset` inside the steering controller |
| Run by | `script_test_dt7dofModelWithSteeringControl.m`, `...WithVelocityControl.m` (`Functions/dt7dof_MATLAB/`) | `script_test_mdl_VD_dt7dofModel{PathFollowing, WithSteeringControl, WithFullControl}.m`: placeholders (only check the model is found; W038) | the demos (`script_demo_VD_trackOneSetting`, `_tuneLookAhead`, `_plotting`, ...) and the RK4 tests |

## 3. The laws (the generations agree where they overlap)

**Steering, look-ahead P with a lag.** The point L ahead of the CG along the vehicle's heading is compared with the target pose: e = (Y_t − Y_L) cos ψ_t − (X_t − X_L) sin ψ_t (the look-ahead point's offset from the path). Old MATLAB: δ_k = 0.5 (δ_{k−1} + Kp e_k), first call δ = 0. Simulink: gain `controller.steering_Pgain`, then the discrete filter "Steering Lag", numerator [0.5], denominator [1 −0.5], sample time `deltaT`: the same law, y_k = 0.5 y_{k−1} + 0.5 u_k. Front wheels only (rear steering constant 0). Limit ±30 deg ("Stabilization/steering angle limitation").
*Current:* `lookAheadP` is δ = −Kp e with NO lag (e positive left of the path, C9), limit `MaxSteeringAngle`. The half-old-half-new lag belongs to the steering actuator, a subsystem model (W010, D083: `fcn_VD_controllerSubsystemSteeringLag`).

**Speed, P on the rear wheels.** Old MATLAB: torque = `velocity_Pgain` × (U_target − U) on each rear wheel, [0; 0; 1; 1]. Simulink `...WithFullControl`: Discrete PID block, parallel form, P = `controller.velocity_Pgain`, **I = 0, D = 0** (N = 100 unused), no output limit and no anti-windup inside the block; target from the constant `desired_U`; front wheel torque constant 0. Both limit each wheel to +200 / −400 N·m ("Stabilization/torque limitation"; low on purpose for an icy-highway project, D082).
*Current:* `fcn_VD_controllerDriverSpeedProportional` (same P law, one TOTAL torque, gain m·Re/(2 s), limits from the vehicle: drive power, 1 g braking) and `...ProportionalIntegral` (W063: integral with anti-windup; removes P's 0.52 m/s steady error at 25 m/s).

## 4. What the Simulink models need in the workspace

`vehicle` (fields `m, Izz, Re, h_cg, L, d, a, b, Ca, Cx, Iw`: the OLD brush-model names, not the standard `vehicleParameters` names), `road_properties.grade`, `road_properties.bank_angle`, `friction_coefficient`, `controller.steering_Pgain`, `controller.look_ahead_distance`, `inputTrajectory`, `deltaT`, `wheel_torque` (PathFollowing and WithSteeringControl: a constant open-loop torque), `desired_U` and `controller.velocity_Pgain` (WithFullControl). Solver ode4, fixed step `deltaT`, stop time 50 s. Outputs to the workspace: `simulink_pose`, `time`, `States`, `delta`, `out_wheel_torque`, `alpha`, `kappa`, `Fx`, `Fy`, `Fz`, `Fx_Body`, `Fy_Body` (PathFollowing also `wheel_torque`).

## 5. How the Simulink models differ

- `...PathFollowing`: vehicle + steering control + trajectory query; constant wheel torque.
- `...WithSteeringControl`: the same, plus a "Friction Estimation" subsystem (normal force, slip angle, noise models for GPS and IMU as MATLAB Function blocks, estimates `Xi1_est`–`Xi4_est`, `friction_coefficients_estimate`).
- `...WithFullControl`: `...WithSteeringControl` plus "Velocity Control" (the PID block in section 3).
- `mdl_VD_dt7dofModel` (no controller): its "Driving Input" subsystem gives steering and torque open loop.

## 6. Gaps found (for W009 and later items; not changed here)

1. The three controller models have no real tests (placeholders, W038), so nothing checks that they still match `fcn_VD_dt7dofRK4` with `SteeringController`/`TorqueController`. A comparison like `script_compare_st2dofClosedLoop_MATvsSIM` would close this.
2. They read the old `vehicle` structure, not the standard `vehicleParameters` (the RK4 path builds `vehicle` with `fcn_VD_brushModelParameters`).
3. Fixed limits 200/−400 N·m per wheel and ±30 deg live inside the models; the library now takes limits from the vehicle (D082).
4. The steering lag is inside the driver model; D083 moves lags into subsystem models (W010).
5. `script_simulateFrictionUtilization.m` (W052) is the only caller that sets these models up end to end, and it does not run today.

## 7. Plan

1. Sean's walkthrough (W009) uses this page.
2. Gaps 1–4 become work items only if Sean chooses to keep the Simulink controller models current (they are not queued yet).

## Tests for the user

Nothing to judge: this page describes existing code. Its facts come from the read-only scans named under Sources; rerunning them regenerates every model fact in sections 3–5.

## Open questions

### Question list

(none)

## Change log

- 2026-12-08 04:50, Claude: first write (W008), from the function headers and three read-only model scans.

## Sources

- Code: `Functions/dt7dof_MATLAB/fcn_VD_dt7dofLookAheadLatController.m`, `fcn_VD_dt7dofVelocityController.m`, `fcn_VD_dt7dofModelForController.m`, `fcn_VD_dt7dofRK4.m`; `Functions/ControllersDriver/fcn_VD_controllerDriverPath.m`; `Functions/ControllersDriver/`; `Functions/dt7dof_Simulink/sfcn_VD_snapPointOntoNearestTrajectory.m`.
- Models (scanned with `load_system`/`find_system`, closed without saving): `Functions/dt7dof_Simulink/mdl_VD_dt7dofModel.slx`, `mdl_VD_dt7dofModelPathFollowing.slx`, `mdl_VD_dt7dofModelWithSteeringControl.slx`, `mdl_VD_dt7dofModelWithFullControl.slx`.
- Scan scripts (Claude's work folder, not in the repo): `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\claudeRun_W008_mapModels.m`, `claudeRun_W008_mapControllers.m`, `claudeRun_W008_mapGains.m`.
- Decisions: D016, D063, D082, D083 (`Documents/Claude/decisions.md`).
