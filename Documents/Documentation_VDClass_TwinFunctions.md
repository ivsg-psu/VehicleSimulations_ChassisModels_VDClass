# Design: one function for each single-track and double-track twin (W017)

*Words: **twins** are two functions that do the same job, one for the single-track model st5dof (2 wheels: front, rear) and one for the double-track model dt7dof (4 wheels: FL RL RR FR, README C5). A **front door** is a short function that keeps a known name and only calls the shared one. **Identical** means equal to the last bit (`isequaln`).*

**Status:** BUILT by Claude, 2026-12-23, on branch `claude/card2-cleanups-3db36b` (Sean, 8:24 PM: "Q391: B, do all and RK4 also"). Not merged: it waits for its demo item.

## Review now

- **(Claude to user)** Section 3.1, what was built and how it compares; then T020 under "Tests for the user": the demo item.

## 1. What it is for

- Goal G4: less code to keep consistent. 13 jobs exist twice, in `Functions/st5dof_MATLAB/` and `Functions/dt7dof_MATLAB/`. A fix to one must be repeated in the other by hand.
- README guideline A2b: the same logic in two places becomes one shared, tested function.
- **The same physics is in up to four places, not two.** The solvers in use (`...RK4`, through `...Derivatives`) do not call the small functions. For speed they hold their own copies of the slip, load and brush formulas. The small functions serve the older `...Model` functions, `fcn_VD_simulateModel`, `fcn_VD_dt7dofPathFollowing`, `fcn_VD_tireBrush`, three demos, the comparison scripts and the tests. So merging only the small twins leaves two copies of each formula: the shared function and the one in the derivatives.
- Not twins, left alone: `fcn_VD_st5dofLateralDynamics` (its counterpart is st2dof's), and dt7dof's controllers, `ModelForController` and `CheckWheelOrder` (dt7dof only).

## 2. The 13 pairs, and how each differs

Code lines leave out comments and blank lines. "Differing" counts lines that still differ after the model names are made the same, st5dof / dt7dof.

| No. | Job | Code lines | Differing | What really differs |
|---|---|---|---|---|
| 1 | `SlipAngles` | 29 / 28 | 5 / 4 | where the wheels are: st5dof borrows `fcn_VD_st2dofWheelVelocities`, dt7dof has `fcn_VD_dt7dofWheelVelocities` |
| 2 | `WheelSlips` | 41 / 40 | 6 / 5 | the same wheel positions; nothing else |
| 3 | `NormalForces` | 35 / 41 | 5 / 11 | dt7dof halves each axle's load and adds the sideways transfer (bank angle, lateral acceleration) |
| 4 | `Wheel2BodyCoordinates` | 30 / 30 | 3 / 3 | only the number 2 or 4 |
| 5 | `ForceEquation` | 33 / 34 | 4 / 5 | dt7dof's yaw moment also has the left-right difference of the forward forces |
| 6 | `StateEquation` | 50 / 29 | 29 / 8 | only the number 2 or 4; st5dof's has an extra figure input |
| 7 | `CombinedSlips` | 29 / 29 | 3 / 3 | only the number 2 or 4 |
| 8 | `TireForcesBrush` | 46 / 46 | 4 / 4 | only the number 2 or 4 |
| 9 | `AligningMomentsBrush` | 54 / 54 | 4 / 4 | only the number 2 or 4 |
| 10 | `EstimateFrictionCoefficient` | 69 / 69 | 5 / 5 | only the number 2 or 4; with wheel slip given, both already call `fcn_VD_tireBrushFrictionFromMoment` |
| 11 | `Derivatives` | 113 / 132 | 26 / 45 | wheel positions, loads and yaw moment as above; dt7dof also takes one steering angle per wheel, and holds each wheel load at zero or more |
| 12 | `RK4` | 433 / 463 | 36 / 66 | column numbers, the torque split, plots; dt7dof also has `StiffnessReferenceFriction` |
| 13 | `Model` | 105 / 74 | 45 / 14 | the older entry point; st5dof's has a figure input **before** `previous_acceleration`, dt7dof's has none, so the tenth input means different things |

Three differences change answers, so they need a decision or a rule rather than a copy:

1. **`"both"` in st5dof (B021, new).** `fcn_VD_st5dofRK4(..., LoadTransfer="both")` runs without a word and gives exactly the result of `"none"`: no load transfer at all. Its help lists only `"longitudinal"` and `"none"`, but nothing refuses other text. The shared function would refuse unknown names, and refuse `"both"` for a single-track car.
2. **Wheel load below zero.** dt7dof stops at zero; st5dof does not. For the Prius an axle lifts at 19.4 m/s² of braking or 29.6 m/s² of speeding up on flat ground, about 2 g and 3 g, more than its tires can give. The shared function keeps dt7dof's rule.
3. **Slip limit.** The derivatives stop wheel slip at -0.99, `...WheelSlips` at -1. Both twins agree with each other in each case. The shared functions keep both limits as they are.

## 3. What was tested before writing this plan

Prototypes in `Project_VDClass\scratch\card2\` against today's functions, on random inputs with the Prius (2026-12-23, `claudeRun_card2_twins`, `claudeRun_card2_derivatives`, `claudeRun_card2_floor`):

| Pair | Result |
|---|---|
| 1, 2, 4, 6, 7 | one N-wheel form is identical to both twins, 300 of 300 cases each |
| 3 `NormalForces` | identical for every load transfer each twin supports (600 and 900 of 900) |
| 5 `ForceEquation` | st5dof identical. dt7dof's yaw moment differs in the last bit (relative 2e-18) when the terms are added in another order. Item 11 shows that an order with no difference exists |
| 8, 9, 10 | the two twins give identical answers on the same tires, 300 of 300 each |
| 11 `Derivatives` | dt7dof: identical, 2000 of 2000. st5dof: identical in all 3984 cases with positive loads; differs in all 16 cases with a load below zero (section 2, difference 2) |

Time per call of the derivatives: st5dof 16.0 µs today, 17.6 µs in the prototype; dt7dof 22.5 and 20.7 µs. The prototype has no input checks, so the finished function may be a little slower.

**Not tested:** pairs 12 and 13 have no prototype. Pair 12 is judged from a line-by-line comparison only.

### 3.1 What was built, and how it compares (2026-12-23)

Old functions, frozen before the work (`Project_VDClass\scratch\card2\old\`), against the new ones:

| What | Result |
|---|---|
| Pairs 1 to 10 and `fcn_VD_tireBrush`, random inputs, 2 and 4 wheels, positive loads | identical, all 400 to 1200 cases each |
| Pair 11, `Derivatives` | identical, 3000 of 3000 for each model |
| Pair 12, `RK4`, every option (steering and speed controllers, actuator, ABS, friction peak, relaxation length, ice, split friction, grade, bank, stage inputs, substeps, stopping, spinning out) | identical in all 49 runs, every output |
| Speed of the solvers | st5dof 3 to 7 % slower, dt7dof 2 to 3 % slower (100 pairs of runs, twice; single runs scatter by 10 to 20 %, since other work shared the computer) |
| Full test suite and the MATLAB against Simulink comparisons | all 207 unit tests, all menu demo cases and all 14 comparisons pass. Menu case 14 needs case 13's values, as before, so those two were run together. After the last edit, which only made the derivatives faster, the exact comparisons and the 18 tests and comparisons nearest to the solver were run again, all passing |

**What changed on purpose**
1. B021: both solvers, the derivatives and `fcn_VD_wheelsNormalForces` refuse an unknown load-transfer name, and refuse `"both"` for a single-track car. The solvers and the normal forces do so in fast mode too.
2. st5dof holds an axle's load at zero or more (section 2, difference 2).
3. The debug plot of `fcn_VD_st5dofRK4` now has solid lines, as dt7dof's (L037).
4. Errors of the two `...Derivatives` carry the shared function's name.

**Where the plan changed while building**
1. The shared functions keep today's input order and take the number of wheels from the rows they are given; the callers do not pass a `wheelLayout`. So a caller changes only a name.
2. `fcn_VD_wheelsLayout(numberOfWheels, vehicle)` also keeps a few ready-made columns (`Front`, `Rear`, `FrontToRear`). A first version without them was up to 30 % slower than the old solvers, past the limit of section 6.
3. Pair 13, `Model`: not merged, as section 4.4 proposed; both call the shared functions.
4. `...EstimateFrictionCoefficient` without wheel slip keeps its closed formula, inside `fcn_VD_tireBrushFrictionFromMoment`. The friction demo shows what that formula gets wrong.

## 4. The functions, as planned

### 4.1 One small description of the wheels
`wheelLayout = fcn_VD_wheelsLayout(vehicle)` gives, one row per wheel: `IsFront`, `Side` (+1 left, 0 center, -1 right), `X` and `Y` from the CG (m), and `LoadShare` of its axle (1 or 0.5). It reads `vehicle.Model`, which `fcn_VD_brushModelParameters` already writes ("st5dof" or "dt7dof"). It is the only place that knows how many wheels a model has.

### 4.2 The functions

| Pairs | New function | Folder | Main inputs |
|---|---|---|---|
| 1 | `fcn_VD_wheelsSlipAngles` | `Functions/Wheels/` (new) | U, V, r, steeringAngles, wheelLayout |
| 2 | `fcn_VD_wheelsSlipRatios` | same | U, V, r, wheelSpeeds, steeringAngles, rollingRadii, wheelLayout |
| 3 | `fcn_VD_wheelsNormalForces` | same | acceleration, vehicle, roadProperties, wheelLayout, `LoadTransfer=` |
| 4 | `fcn_VD_wheelsForcesToBody` | same | wheelForces, steeringAngles |
| 5 | `fcn_VD_wheelsBodyAcceleration` | same | wheelForces, wheelTorques, steeringAngles, vehicle, roadProperties, wheelLayout |
| 6 | `fcn_VD_wheelsStateEquation` | same | states, acceleration |
| 7 | `fcn_VD_tireBrushCombinedSlips` | `Functions/TireModels/` | slipAngles, slipRatios |
| 8 | `fcn_VD_tireBrushForces` | same | slipAngles, slipRatios, normalForces, frictionCoefficients, vehicle |
| 9 | `fcn_VD_tireBrushAligningMoments` | same | as 8, slipRatios optional |
| 10 | `fcn_VD_tireBrushFrictionFromMoment` (exists) | same | gains the form without wheel slip |
| 11 | `fcn_VD_brushVehicleDerivatives` | `Functions/BrushVehicle_MATLAB/` (new) | as today's `...Derivatives` |
| 12 | `fcn_VD_brushVehicleRK4` | same | as today's `...RK4` |
| 13 | none: see section 4.4 | | |

- A helper, `fcn_VD_wheelsVelocities`, replaces `fcn_VD_dt7dofWheelVelocities` and serves 1 and 2.
- Every function takes N rows and refuses inputs whose row counts disagree. Options are Name=Value, `FigNum=-1` is fast mode, and input checks use MATLAB's own functions (template rule).
- **Side benefit:** `fcn_VD_tireBrush` today sends its tires two at a time through `fcn_VD_st5dofTireForcesBrush`, because that function accepts only 2 rows. With pair 8 merged, it makes one call.
- `fcn_VD_tireBrush` has its own aligning-moment code. It agrees with pair 9 to rounding (6e-12 relative), not to the last bit, so the two stay apart in this work.

### 4.3 What happens to today's names
- **`fcn_VD_st5dofRK4`, `fcn_VD_dt7dofRK4` and the two `...Derivatives` stay for good, as front doors.** They are the models' names in the README, in 13 demos and probably in other repos. No caller changes and no warning appears.
- **The names of pairs 1 to 10** become warning wrappers in `Functions/DEPRECATED/` (rule D066), listed in `Documentation_VDClass_Renames.md`. The 18 older wrappers that point at them today (such as `fcn_VD_stSlipAngle`) are pointed at the new names.

### 4.4 Pair 13, `Model`: not merged
Only their own tests, the tests of `...Derivatives` and four comparison scripts call `fcn_VD_st5dofModel` and `fcn_VD_dt7dofModel`. They need global variables when called the old way, and the solvers do the same job without them. Merging them would polish code that is on its way out. Proposal: they stay as they are and call the shared small functions inside. Retiring them is a separate question for later, after the comparison scripts use `...Derivatives`.

## 5. All callers before the work

Counted 2026-12-23 in `Functions/`, `DemoScripts/`, `Data/` and `script_demo_VD.m`, comments left out; the function itself and its own test are not listed. "Tests" is the number of other test scripts. "Old name" is the wrapper in `Functions/DEPRECATED/`. Documents leave out the release notes, the list of renames and the project records.

| Function | Functions | Demos | Comparisons (`..._MATvsSIM`) | Tests | Old name | Documents |
|---|---|---|---|---|---|---|
| `st5dofSlipAngles` | simulateModel, st5dofModel | none | st5dofFriction, st5dofOpenLoop | 3 | stSlipAngle | none |
| `dt7dofSlipAngles` | dt7dofModel, dt7dofModelForController, dt7dofPathFollowing, simulateModel | frictionFromMoment, plotting | dt7dofFriction, dt7dofOpenLoop, dt7dofWithControl | 6 | dtSlipAngle | none |
| `st5dofWheelSlips` | st5dofModel | none | st5dofFriction, st5dofOpenLoop | 2 | stWheelSlip | TireCurves |
| `dt7dofWheelSlips` | dt7dofModel, dt7dofModelForController, dt7dofPathFollowing | frictionFromMoment, plotting | dt7dofFriction, dt7dofOpenLoop, dt7dofWithControl | 5 | dtWheelSlip | none |
| `st5dofNormalForces` | st5dofModel | none | st5dofFriction, st5dofOpenLoop | 3 | stNormalForce | none |
| `dt7dofNormalForces` | dt7dofModel, dt7dofModelForController, dt7dofPathFollowing | frictionFromMoment, plotting | dt7dofFriction, dt7dofOpenLoop, dt7dofWithControl | 6 | dtNormalForce | WheelOrderC5 |
| `st5dofWheel2BodyCoordinates` | st5dofForceEquation | none | none | 2 | stWheel2BodyCoordinates | none |
| `dt7dofWheel2BodyCoordinates` | dt7dofForceEquation | none | none | 1 | dtWheel2BodyCoordinates | none |
| `st5dofForceEquation` | st5dofModel | none | st5dofFriction | 1 | none | none |
| `dt7dofForceEquation` | dt7dofModel, dt7dofModelForController | none | none | 2 | none | none |
| `st5dofStateEquation` | st5dofModel | none | st5dofFriction | 0 | 5dofStateEquation | none |
| `dt7dofStateEquation` | dt7dofModel, dt7dofModelForController | none | none | 1 | 7dofStateEquation | none |
| `st5dofCombinedSlips` | st5dofTireForcesBrush | none | none | 1 | stCombinedSlip | none |
| `dt7dofCombinedSlips` | dt7dofTireForcesBrush | none | none | 0 | dtCombinedSlip | none |
| `st5dofTireForcesBrush` | st5dofModel, tireBrush | ABS | st5dofFriction, st5dofOpenLoop | 6 | stTireForceBrush | ModelLadder, TireAnchors, TireCurves |
| `dt7dofTireForcesBrush` | dt7dofModel, dt7dofModelForController, dt7dofPathFollowing | plotting | dt7dofFriction, dt7dofOpenLoop, dt7dofWithControl | 4 | dtTireForceBrush | WheelOrderC5 |
| `st5dofAligningMomentsBrush` | none | frictionFromMoment | st5dofFriction, st5dofOpenLoop | 4 | stAligningMomentBrush | TireCurves |
| `dt7dofAligningMomentsBrush` | none | frictionFromMoment, plotting | dt7dofFriction, dt7dofWithControl | 7 | dtAligningMomentBrush | RK4vsSimulink, TireAnchors, TireCurves, WheelOrderC5 |
| `st5dofEstimateFrictionCoefficient` | none | none | none | 1 | stEstimateFrictionCoefficient | RK4vsSimulink, TireAnchors |
| `dt7dofEstimateFrictionCoefficient` | none | frictionFromMoment | none | 1 | estimateFrictionCoefficient | DemoExplanation_FrictionFromMoment, RK4vsSimulink, TireAnchors |
| `st5dofDerivatives` | maneuverEnvelopesSteadyTurn, st5dofRK4 | rk4VsSimulink | brushModelSolvers | 1 | none | README, RK4vsSimulink |
| `dt7dofDerivatives` | dt7dofCheckWheelOrder, dt7dofRK4 | rk4VsSimulink | brushModelSolvers | 2 | none | README, RK4vsSimulink, WheelOrderC5 |
| `st5dofRK4` | maneuverEnvelopesSwerveTable, maneuverEnvelopesTurnTable, simulateModel | brakeAndSwerve, lastMomentSwerve, lowFrictionPatch, rk4VsSimulink | brushModelSolvers | 8 | none | ABSSubsystem, DemoBrakeAndSwerve, DemoExplanation_BrakeAndSwerve, DemoExplanation_LowFrictionPatch, DemoLowFrictionPatch, ModelLadder, PathTrees, README, RK4vsSimulink, RoadSurface, SteeringSubsystem, TireRelaxation |
| `dt7dofRK4` | dt7dofCheckWheelOrder, simulateModel | ABS, brakeAndSwerve, frictionFromMoment, lowFrictionPatch, osmRouteDrive, plotting, rk4VsSimulink, steeringActuatorDynamics, steeringControllerWithDynamics, trackOneSetting, tuneLookAhead, workZoneGravel | brushModelSolvers | 9 | none | ABSSubsystem, DemoBrakeAndSwerve, DemoExplanation_ABS, DemoExplanation_BrakeAndSwerve, DemoExplanation_LowFrictionPatch, DemoExplanation_OSMRouteDrive, DemoExplanation_SteeringActuatorDynamics, DemoExplanation_SteeringControllerWithDynamics, DemoExplanation_TireRelaxation, DemoExplanation_TrackOneSetting, DemoExplanation_TuneLookAhead, DemoExplanation_WorkZoneGravel, DemoLowFrictionPatch, DemoWorkZoneGravel, ModelLadder, README, RK4vsSimulink, RoadSurface, SteeringSubsystem, TireRelaxation, WheelOrderC5, dt7dofControllerMap |
| `st5dofModel` | none | none | st5dofFriction, st5dofOpenLoop | 1 | none | RK4vsSimulink |
| `dt7dofModel` | none | none | dt7dofFriction, dt7dofOpenLoop | 1 | none | README, RK4vsSimulink, RoadSurface |

**Simulink models:** all 83 `.slx` files under `Functions/` were unpacked and searched. **None calls a twin function.** The names appear only as notes: `fcn_VD_dt7dofAligningMomentsBrush` in an annotation of the three `mdl_VD_st5dof...` models and of `sub_VD_dt7dofAligningMomentsBrush`, and the two `...RK4` names in a comment of the `fcn_gradeAlongRoad` block of `mdl_VD_st5dofModel` and `mdl_VD_dt7dofModel`. The models hold their own blocks for this physics, so this work changes no model, and the MATLAB against Simulink comparisons keep testing both sides.

**Names in quoted text and handles:**
- `exist('fcn_VD_dt7dofRK4','file')` in four demos (brakeAndSwerve, trackOneSetting, tuneLookAhead, workZoneGravel): that name stays.
- `@fcn_VD_st5dofDerivatives` and `@fcn_VD_dt7dofDerivatives` in the rk4VsSimulink demo and `script_compare_brushModelSolvers_MATvsSIM`: those names stay.
- Error identifiers (`'fcn_VD_dt7dofRK4:deltaT'` and so on), plot titles and the warnings of the two `...Model` functions. Tests that check an error identifier must be found before pairs 11 and 12.
- No code was found that builds one of these names from pieces (`str2func`, `feval`, `sprintf`).

**Python:** `Functions/st2dof_Python/bicycle.py` has methods of its own named `fcn_VD_st5dofForceEquation` and `fcn_VD_st5dofModel`. They are not calls to the MATLAB code and stay.

**Not checked:** other repos and student code. VDCore is the likely one.

## 6. How old and new are compared

1. **Before each step,** save the old answers: random inputs for the functions of that step, and the 13 solver runs of `claudeRun_W131_fingerprint` (open loop, closed loop, speed control, braking, ice).
2. **After it,** the new function must be identical to both old twins for every case with positive wheel loads. A difference is a stop, not a tolerance to raise.
3. **The solver runs** must be identical. The demos' stored results (`Data/demoData_*.mat`) then stay valid, and the menu test checks them against the code.
4. **MATLAB against Simulink:** the comparison scripts pass at their present tolerance (1E-6).
5. **Speed** (pairs 11 and 12): a st5dof and a dt7dof solver run may take at most 10 % longer than before.
6. The old twins' tests become cases of the new function's test, for 2 and for 4 wheels.

## 7. Plan

Each step is one commit or more on a `claude/` branch, with its tests passing, and can be the last one.

| Step | Work | Why in this order |
|---|---|---|
| 1 | W170: B021, unknown `LoadTransfer` names are refused in both solvers | a present fault, small, and independent of the rest |
| 2 | W171: pairs 7, 8, 9, 10 (brush tire), and `fcn_VD_tireBrush` in one call | the twins are already identical; the folder and its name pattern exist |
| 3 | W172: `fcn_VD_wheelsLayout`, then pairs 1 to 6 | the layout is the one new idea; it is tried on small functions first |
| 4 | W173: pair 11, `Derivatives` | uses the layout; every demo runs through it |
| 5 | W174: pair 12, `RK4` | the most lines saved, and the most to go wrong |

**Weakest point of this plan:** step 5. The two RK4 files are long but plain: a reader follows one model from top to bottom, and the README calls the "plainly exposed" solver the core of this library. One file for both models has more indirection (`wheelLayout.X` in place of `vehicle.a`). It is the wrong choice if a reader of the shared file cannot say which line gives the front-left wheel's load, or if the speed limit of section 6 is not met. So step 5 starts only after Sean has read the result of step 4.

**Demo item (D269):** Q394 A: the RK4 against Simulink demo, T020 below.

## Tests for the user

Key: see `Documentation_VDClass_template.md`.

**T020.** The demo item for the merged twins (Q394 A). Setup, in a freshly started MATLAB (it resets that MATLAB's path for this session only; about a minute of computing first):

```matlab
close all; clear functions; clc
run('C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\card2\card2_openDemo.m')
```

Look at panels 5 (st5dof), 6 (dt7dof), 7 and 8 (actuator, driver, other inputs), and 9 (summary).
- (A) The demo looks as it did before the merge, and st5dof and dt7dof drive as they should.
- (B) Something looks different or wrong: which panel?

Code tests cover the rest: every number in the demo is identical to the old code's, bit for bit (checked 2026-12-23 9:17 PM). The script works in an empty folder of its own, because in the repo this demo draws the stored results of the old code, even with `demoRecompute = true` when the new ones agree to 1E-9.

The second half of the item, B021, needs only a look at the two messages:

| Call | Message |
|---|---|
| `fcn_VD_st5dofRK4(..., LoadTransfer="both")` | A single-track car has no left and right, so LoadTransfer cannot be "both": use "longitudinal" or "none". |
| `fcn_VD_dt7dofRK4(..., LoadTransfer="sideways")` | LoadTransfer must be "both" (dt7dof only), "longitudinal" or "none". |

## Open questions

Key: see `Documentation_VDClass_template.md`.

### Question list

(none)

## Change log

- 2026-12-23, Claude: first draft, for card #2 of the work queue.
- 2026-12-23, Claude: Q391 answered by Sean at 8:24 PM: "Q391: B, do all and RK4 also". The question: how far should the twins be merged? A: steps 1 to 4, then Sean decides on RK4; B: all five steps without a stop; C: the small functions only; D: only B021. All five steps built the same evening; section 3.1.
- 2026-12-23, Claude: Q394 answered by Sean at 9:10 PM: "A, the RK4 demo". The question: which demo shows the merged functions, before any merge? A: the existing RK4 against Simulink demo, with B021's errors as two calls; B: that demo with a new panel, old and new on top of each other; C: none. T020 written.

## Sources

- README guidelines A2b, B1, B4, C5; D066 (old names keep working with a warning); D269 (demo before merge); L032 (Simulink follows MATLAB).
- Request `Documents/Claude/requests/from_VDCore_2026-12-03.md`, item VDC-W061, where this work began.
- `Documentation_VDClass_Renames.md`, `Documentation_VDClass_TireModels.md` section 7.
