# Renames: function names that point to their folder (W043)

*Every function renamed or moved so that its name points to its folder, the old names kept as warning wrappers, and why. Layout from `Documents/Documentation_VDClass_template.md`.*

**Status:** BUILT 2026-12-05 11:53, not committed (approved 11:20 by Sean, D066). Claude.

## Review now

(Claude to user) The pass is done; see the Change log entry of 11:53 for what was run and the test results. Nothing needs a person's judgment; the commit is Sean's.

## 1. What it is for

**(User to Claude)** Sean, 2026-12-04 20:59: "several of the functions in previous push violate the rule that name should point to location (estimateFrictionCoefficient --> dt7dofEstimateFrictionCoefficient, etc.) ... OR, change filenames to match. But no mixing."

A reader who sees `fcn_VD_dt7dofNormalForces` knows to look in `Functions/dt7dof_MATLAB/`. This file is the record of every name that changes, so a caller anywhere (VDClass, VDCore, student code, theses) can look up what an old name became.

## 2. The rules (decisions)

1. **A function in a model folder starts with that model's stem** (Sean 20:59): `st5dof_MATLAB/` → `fcn_VD_st5dof…`, `KinematicBicycle_MATLAB/` → `fcn_VD_kinematicBicycle…`, and so on. A test script follows its function: `script_test_fcn_VD_<new name>`.
2. **ManeuverEnvelopes files start with `fcn_VD_maneuverEnvelopes`** (D061 ← Q061 B).
3. **One stub for one job in every model** (Sean 2026-12-05 10:51: "make sure the suffix stubs are consistent across the models"); a quantity given once per wheel is plural (D064 ← Q064 A). Section 3.
4. **Topic folders keep their file names** (Controllers, Parameters, SpeedPlannerCodes, VD_Utilities); files that belong to one model move to that model's folder, names unchanged (D065 ← Q065 A).
5. **All in one pass** (Sean 10:51: "My thoughts are to do all the renaming at once").
6. **Old names keep working, with a warning** (D066, Sean 11:20: "we would keep the old functions only as bare bone rappers to point to the new functions and within the wrapper throw a warning at the user"). Section 7.

## 3. Stubs across the vehicle models

The stub is what follows the model stem. After the renames:

| Stub | st2dof | st5dof | dt7dof | Notes |
|---|---|---|---|---|
| Derivatives | ✓ | ✓ | ✓ | the derivative the RK4 solvers use |
| RK4 | ✓ | ✓ | ✓ | |
| Simulink | ✓ | – | – | |
| StateSpace | ✓ | – | – | linear model only |
| LateralDynamics | ✓ | ✓ | – | |
| SlipAngles | ✓ | ✓ | ✓ | plural |
| WheelVelocities | ✓ | – | ✓ | plural |
| TireForces + tire model | TireForcesLinear | TireForcesBrush | TireForcesBrush | plural; tire model last |
| NormalForces | – | ✓ | ✓ | plural |
| WheelSlips | – | ✓ | ✓ | plural |
| CombinedSlips | – | ✓ | ✓ | plural |
| AligningMomentsBrush | – | ✓ | ✓ | plural |
| Wheel2BodyCoordinates | – | ✓ | ✓ | |
| EstimateFrictionCoefficient | – | ✓ | ✓ | one coefficient out |
| StateEquation, ForceEquation, Model | – | ✓ | ✓ | the older models' pieces |
| ModelForController | – | – | ✓ | |

The other model families use the same stubs where they have them: Derivatives, RK4, Simulink (section 4.5 to 4.8).
Why plural: st2dof already used plurals (SlipAngles, WheelVelocities, TireForcesLinear), and each returns one value per wheel. So no st2dof name changes, and st2dof is what VDCore's HW1 calls.

## 4. Renames, by folder

Each row's test script is renamed the same way. Error identifiers (`'fcn_VD_old:…'`) and header lines follow the new name. Two headers that named the wrong function are fixed in the same pass: `fcn_VD_dtWheelSlip.m` (said `fcn_VD_longitudinalSlipDualTrack`) and `fcn_VD_st2dofLateralDynamics.m` (said `fcn_VD_stLateralDynamics`).

### 4.1 ManeuverEnvelopes/
| Before | After |
|---|---|
| fcn_VD_maneuverCapability | fcn_VD_maneuverEnvelopesCapability |
| fcn_VD_maneuverPrimitives | fcn_VD_maneuverEnvelopesPrimitives |
| fcn_VD_maneuverEnvelope | fcn_VD_maneuverEnvelopesSimulate |
| fcn_VD_maneuverTransform | fcn_VD_maneuverEnvelopesTransform |
| fcn_VD_maneuverEnvelopePlace | fcn_VD_maneuverEnvelopesPlace |
| fcn_VD_maneuverGrowObstacle | fcn_VD_maneuverEnvelopesGrowObstacle |
| fcn_VD_maneuverBlocked | fcn_VD_maneuverEnvelopesBlocked |
| fcn_VD_maneuverPointOfNoReturn | fcn_VD_maneuverEnvelopesPointOfNoReturn |

### 4.2 st5dof_MATLAB/
| Before | After |
|---|---|
| fcn_VD_5dofStateEquation | fcn_VD_st5dofStateEquation |
| fcn_VD_stAligningMomentBrush | fcn_VD_st5dofAligningMomentsBrush |
| fcn_VD_stCombinedSlip | fcn_VD_st5dofCombinedSlips |
| fcn_VD_stEstimateFrictionCoefficient | fcn_VD_st5dofEstimateFrictionCoefficient |
| fcn_VD_stLateralDynamics | fcn_VD_st5dofLateralDynamics |
| fcn_VD_stNormalForce | fcn_VD_st5dofNormalForces |
| fcn_VD_stSlipAngle | fcn_VD_st5dofSlipAngles |
| fcn_VD_stTireForceBrush | fcn_VD_st5dofTireForcesBrush |
| fcn_VD_stWheel2BodyCoordinates | fcn_VD_st5dofWheel2BodyCoordinates |
| fcn_VD_stWheelSlip | fcn_VD_st5dofWheelSlips |

Unchanged: st5dofDerivatives, st5dofForceEquation, st5dofModel, st5dofRK4.

### 4.3 dt7dof_MATLAB/
| Before | After |
|---|---|
| fcn_VD_7dofStateEquation | fcn_VD_dt7dofStateEquation |
| fcn_VD_dtAligningMomentBrush | fcn_VD_dt7dofAligningMomentsBrush |
| fcn_VD_dtCombinedSlip | fcn_VD_dt7dofCombinedSlips |
| fcn_VD_dtNormalForce | fcn_VD_dt7dofNormalForces |
| fcn_VD_dtSlipAngle | fcn_VD_dt7dofSlipAngles |
| fcn_VD_dtTireForceBrush | fcn_VD_dt7dofTireForcesBrush |
| fcn_VD_dtWheel2BodyCoordinates | fcn_VD_dt7dofWheel2BodyCoordinates |
| fcn_VD_dtWheelSlip | fcn_VD_dt7dofWheelSlips |
| fcn_VD_dtWheelVelocity | fcn_VD_dt7dofWheelVelocities |
| fcn_VD_estimateFrictionCoefficient | fcn_VD_dt7dofEstimateFrictionCoefficient |
| fcn_VD_lookAheadLatController | fcn_VD_dt7dofLookAheadLatController |
| fcn_VD_snapLookAheadPoseOnToTraversal | fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal |
| fcn_VD_velocityController | fcn_VD_dt7dofVelocityController |

Unchanged: dt7dofDerivatives, dt7dofForceEquation, dt7dofModel, dt7dofModelForController, dt7dofRK4; the three `script_test_dt7dofModel…` scripts. The three controllers stay here: they are the older dt7dof models' own controllers, not the library's.

### 4.4 dt7dof_Simulink/ (a model's name is its file name; done after the Simulink survey, section 9)
| Before | After |
|---|---|
| mdl_VD_dtAligningMomentBrush.slx | mdl_VD_dt7dofAligningMomentsBrush.slx |
| mdl_VD_dtNormalForce.slx | mdl_VD_dt7dofNormalForces.slx |
| mdl_VD_dtSlipAngle.slx | mdl_VD_dt7dofSlipAngles.slx |
| mdl_VD_dtTireForceBrush.slx | mdl_VD_dt7dofTireForcesBrush.slx |
| mdl_VD_dtWheelSlip.slx | mdl_VD_dt7dofWheelSlips.slx |

Each with its `script_test_mdl_` script. Unchanged: the five `mdl_VD_dt7dofModel…` models.

### 4.5 KinematicBicycle_MATLAB/, KinematicBicycle_Simulink/
| Before | After |
|---|---|
| fcn_VD_derivativesKinematicBicycleModel | fcn_VD_kinematicBicycleDerivatives |
| fcn_VD_kinematicBicycleModelRK4 | fcn_VD_kinematicBicycleRK4 |
| fcn_VD_kinematicBicycleModelSimulink | fcn_VD_kinematicBicycleSimulink |
| script_test_fcn_VD_kinematicBicycleModel_manyVehiclesRK4 | script_test_fcn_VD_kinematicBicycleRK4_manyVehicles |

### 4.6 KinematicPointMass_MATLAB/, KinematicPointMass_Simulink/
| Before | After |
|---|---|
| fcn_VD_derivativesKinematicPointMassModel | fcn_VD_kinematicPointMassDerivatives |
| fcn_VD_kinematicPointMassModelRK4 | fcn_VD_kinematicPointMassRK4 |
| fcn_VD_kinematicPointMassModelSimulink | fcn_VD_kinematicPointMassSimulink |
| script_test_fcn_VD_kinematicPointMassModel_manyVehiclesRK4 | script_test_fcn_VD_kinematicPointMassRK4_manyVehicles |

### 4.7 FirstOrderEngineModel_MATLAB/ (stem `FirstOrderEngineModel`, exactly its folder's name)
| Before | After |
|---|---|
| fcn_VD_derivativesFirstOrderEngineModel | fcn_VD_FirstOrderEngineModelDerivatives |

Unchanged: `fcn_VD_FirstOrderEngineModelRK4`, `fcn_VD_FirstOrderEngineModelSimulink`. They already match their folders. The lower-case first letter planned at 11:06 was dropped on 2026-12-05 at 11:40, during the dry run: Windows file names, and git on Windows (`core.ignorecase`), ignore case. So GitHub Desktop would not see a rename that only changes case, and an old-name wrapper would clash with the new file.

### 4.8 Body2GlobalCoordinates_MATLAB/
| Before | After |
|---|---|
| fcn_VD_body2GlobalCoordinateRK4 | fcn_VD_body2GlobalCoordinatesRK4 |

### 4.9 Controllers/ → ControllersDriver/ (W064, 2026-12-08; names per D083 and D087)
Path following joins speed keeping under the stem `fcn_VD_controllerDriver...`. Unlike the rest of section 4, **these have no wrappers** (D102, Sean 2026-12-08 6:02 PM: "Homework is not posted, but we'll post very soon. So no need to worry about the wrappers."): the old names stop working. `Functions/Controllers/` is now empty and gone.

| Before (Controllers/) | After (ControllersDriver/) |
|---|---|
| fcn_VD_steeringController | fcn_VD_controllerDriverPath |
| fcn_VD_steeringLookAheadController | fcn_VD_controllerDriverPathLookAhead |
| fcn_VD_evaluateSteeringController | fcn_VD_controllerDriverPathEvaluate |
| fcn_VD_tuneSteeringController | fcn_VD_controllerDriverPathTune |
| fcn_VD_pathLateralOffset | fcn_VD_pathLateralOffset (moved, name kept) |

The st2dof closed-loop Simulink model takes the controller's name as an input (character codes); only a comment in its MATLAB Function block named the old name, and that was updated (scratch `claudeRun_W064_rename.m`; the saved model holds no old name).

### 4.10 One function for each single-track and double-track twin (W017, 2026-12-23)
The st5dof and dt7dof versions of each job became one function (`Documentation_VDClass_TwinFunctions.md`; Q391 B). Both old names are warning wrappers. The input order is unchanged except where noted.

| Before (`fcn_VD_st5dof...` and `fcn_VD_dt7dof...`) | After | Folder |
|---|---|---|
| `...WheelVelocities` (dt7dof only) | `fcn_VD_wheelsVelocities`: the number of wheels comes before `vehicle` | `Wheels/` (new) |
| `...SlipAngles` | `fcn_VD_wheelsSlipAngles` | `Wheels/` |
| `...WheelSlips` | `fcn_VD_wheelsSlipRatios` | `Wheels/` |
| `...NormalForces` | `fcn_VD_wheelsNormalForces`: option `NumberOfWheels`; unknown transfer names are refused (B021) | `Wheels/` |
| `...Wheel2BodyCoordinates` | `fcn_VD_wheelsForcesToBody` | `Wheels/` |
| `...ForceEquation` | `fcn_VD_wheelsBodyAcceleration` | `Wheels/` |
| `...StateEquation` | `fcn_VD_wheelsStateEquation` | `Wheels/` |
| `...CombinedSlips` | `fcn_VD_tireBrushCombinedSlips` | `TireModels/` |
| `...TireForcesBrush` | `fcn_VD_tireBrushForces` | `TireModels/` |
| `...AligningMomentsBrush` | `fcn_VD_tireBrushAligningMoments` | `TireModels/` |
| `...EstimateFrictionCoefficient` | `fcn_VD_tireBrushFrictionFromMoment`: wheel slip comes before `vehicle`; `[]` when it is not known | `TireModels/` |

Unchanged names: `fcn_VD_st5dofRK4`, `fcn_VD_dt7dofRK4` and the two `...Derivatives`. They are front doors to `fcn_VD_brushVehicleRK4` and `fcn_VD_brushVehicleDerivatives` (`BrushVehicle_MATLAB/`, new). With these there are 60 old names in `Functions/DEPRECATED/`.

### 4.11 Names that did not fit the IVSG template (W189, 2027-01-01; D374, D375)

| Old name | New name |
|---|---|
| fcn_udpDB2V_receiveFriction | fcn_VD_udpReceiveFriction; both are in `Archive/` since 2027-01-01, off the MATLAB path (Q482) |
| script_loadPavementBoundaries | fcn_VD_loadPavementBoundaries, a function: `pavementBoundaries = fcn_VD_loadPavementBoundaries();` |
| script_test_fcn_VD_kinematicBicycleRK4_manyVehicles | a DEMO case in script_test_fcn_VD_kinematicBicycleRK4 |
| script_test_fcn_VD_kinematicPointMassRK4_manyVehicles | a DEMO case in script_test_fcn_VD_kinematicPointMassRK4 |
| script_test_dt7dofModelWithSteeringControl, ...WithVelocityControl | DEMO cases in script_test_fcn_VD_dt7dofModelForController |
| script_test_dt7dofModelPathFollowing | removed; the same drive is in script_test_mdl_VD_dt7dofModelPathFollowing |
| scriptTestParking, script_dynamicallyTestParking, script_showRotatedConfigIsSameAsUnrotated | removed; see the demo script_demo_VD_parking |
| script_demo_predictiveSafetySpeedPlanning, ..._basic | removed; see the demo script_demo_VD_speedPlanner |
| script_VD_reproduceGaoChapter5Figs | a TEST case (20004) in script_test_fcn_VD_computeSpeedProfile |

## 5. Moves (names unchanged)

| File | From | To |
|---|---|---|
| fcn_VD_st2dofClosedLoopRK4 (+ test) | Controllers/ | st2dof_MATLAB/ |
| fcn_VD_st2dofClosedLoopControllerRK4 (+ test) | Controllers/ | st2dof_MATLAB/ |
| fcn_VD_st2dofStatesToStruct (+ test) | Controllers/ | st2dof_MATLAB/ |
| fcn_VD_st2dofClosedLoopSimulink (+ test) | Controllers/ | st2dof_Simulink/ |
| mdl_VD_st2dofClosedLoop_R2025b_SLX.slx | Controllers/ | st2dof_Simulink/ |
| script_test_mdl_VD_st2dofClosedLoop.m | Controllers/ | st2dof_Simulink/ |

Checked before moving: whether the Simulink wrapper finds its model through a folder path (`fcn_VD_setSimulinkFileFolders`). Whether `fcn_VD_st2dofStatesToStruct` duplicates `fcn_VD_statesToStruct(…, 'st2dof')` is left for later (moved now, decided later).

Moved 2026-12-23, names unchanged (Q393 A, W016): `fcn_VD_roadFrictionCoefficient` (+ test) from `Parameters/` to `RoadSurfaces/`; `fcn_VD_tireGeometryFromSidewall` (+ test) from `Parameters/` to `TireModels/`; the two st2dof part models (+ tests) from subfolders of `st2dof_Simulink/` to that folder.

## 6. Folders

No folder is renamed: a folder name is in the path setup of `script_demo_VD.m` and in every `fullfile` that reaches it. `Functions/DEPRECATED/` (already there, on the path) gets the wrappers of section 7.

## 7. Old names: warning wrappers in Functions/DEPRECATED/ (D066)

Every renamed function in section 4 (39 functions: 8 + 10 + 13 + 3 + 3 + 1 + 1; not the test scripts) keeps its old name as a small file in `Functions/DEPRECATED/`. It does nothing but warn and pass the call on, so callers outside VDClass keep working until they move to the new name. Moved files (section 5) need none: their names do not change. Renamed Simulink models (4.4) get none: a model cannot forward to another model; their callers are VDClass's own test scripts, updated in the pass.

Pattern (each wrapper is this, with its two names):
```matlab
function varargout = fcn_VD_stSlipAngle(varargin)
% fcn_VD_stSlipAngle: OLD NAME, kept so old code still runs.
% Renamed to fcn_VD_st5dofSlipAngles on 2026-12-05 (W043, D066); see
% Documents/Documentation_VDClass_Renames.md. Change your code to the new
% name: this wrapper will be removed in a later release.
% To silence: warning('off', 'VDClass:deprecatedName')
persistent flagWarned
if isempty(flagWarned)
	warning('VDClass:deprecatedName', ...
		'fcn_VD_stSlipAngle was renamed fcn_VD_st5dofSlipAngles (Documents/Documentation_VDClass_Renames.md). Please change your code.');
	flagWarned = true;
end
[varargout{1:nargout}] = fcn_VD_st5dofSlipAngles(varargin{:});
end
```
- It warns once per MATLAB session (several of these are called inside every solver step, so a warning on every call would flood the command window); `clear functions` resets it.
- One warning ID for all, so a user can turn them all off.
- Inputs and outputs pass through unchanged, whatever their number.
- Style: these are DEPRECATED files (style skill section 4), so they carry this short header only, no revision history or test sections.

## 8. Left alone

- Old code: `DEPRECATED/` (the files already there), `VD_plot/OLD_*`, `*_OLD.m`, `DEPRECATED_*`, `ComparisonScripts/ToAddFromOld/`, `ComparisonScripts/OLD_*`.
- Per-release Simulink copies (`mdl_VD_KinematicBicycleModel_R20xx_SLX` and the like, SD022).
- Files from other projects, not VD-prefixed: `sfcn_udpDB2V_receiveWrapper`, `sfcn_udpV2DB_queryFriction`, `sfcn_VD_snapPointOntoNearestTrajectory`, `sfcn_estimateFrictionForce_Bicycle`.
- `VD_plot/fcn_VD_plotStickFigure2DOFBicycleModel` (its folder stem "plot" is met).
- Seen and not part of this pass (each could be its own W-item): `ComparisonScripts/script_compare_dt2dof*` (no dt2dof model; probably st2dof); `VD_plot/script_test_fcn_VD_plotLateralTireForce.m` and `…plotLongitudinalTireForce.m` test functions that do not exist; `Functions/script_test_rotations.m` and `Functions/script_VD_reproduceGaoChapter5Figs.m` loose in `Functions/` (the second also in `SpeedPlannerCodes/`); `Parking/scriptTestParking.m`; `VD_Utilities_Bicycle/` holds only `DEPRECATED_` files.

## 9. Plan

1. Survey, read only: every caller of every old name in sections 4 and 5 (code, tests, demos, README, design files, the Python port `st2dof_Python/bicycle.py`), and a hidden MATLAB run that searches the Simulink models' blocks for these names.
2. Rename and move (section 4, 5): files, headers, error identifiers, internal callers, README tables.
3. Wrappers (section 7), and one test script that checks every wrapper warns and gives the same answer as its new name.
4. Run every affected test script hidden; then the demos.
5. Commit note posted as one copy/paste block; then a release so VDCore can move to the new names (VDCore needs no change: D064, D065 keep its names; the wrappers cover the rest).

## Tests for the user

None: every check is a code test (step 3 and 4 of the Plan). Code tests: each renamed function's own test script; the wrapper test of Plan step 3.

## Open questions

### Question list

(none)

Answered and moved here: Q061 (B, D061), Q064 (A, D064), Q065 (A, D065); review rounds 1 (10:45) and 2 (11:06, MR1–MR3 at Claude's suggestions, approved 11:20 "The update table looks great").

## Change log

- 2026-12-08 6:06 PM, Claude: section 4.9 (W064). Files moved with `git mv`; 223 names replaced in 28 files, 17 left in revision histories (scratch `claudeRun_W064_rename.m`, report `W064_rename_done.txt`); README's folder names and a rename table fixed by hand. Design files still waiting for DONE EDITING (ManeuverEnvelopes, RoadSurface, ThinkReversedFlow, TireModels) were not touched.
- 2026-12-05 11:53, Claude: pass done (Plan steps 1–4).
  - Renames and moves: 100 file operations, names replaced in callers, README and demos (scratch `claudeRun_W043_rename.m`, list in `fcn_W043_renameList.m`).
  - Revision histories keep the old names: the rename pass had also rewritten them, so 221 history lines were put back from the last commit (`claudeRun_W043_restoreHistory.m`). A check (`claudeRun_W043_checkEntries.m`) confirms every new entry and `%%` header names its own file; a second (`claudeRun_W043_leftovers.m`) finds no old name in use outside histories and the old-code folders of section 8.
  - Simulink: `mdl_VD_dt7dofModelFriction` (one MATLAB Function block) now calls `fcn_VD_dt7dofEstimateFrictionCoefficient`; saving moved the model from R2020b to R2025b. Its test failed before the pass too, so the check is that the saved file holds no old name.
  - 39 wrappers written; `script_test_VD_deprecatedNames` passes.
  - Tests and demos, hidden `matlab -batch`: before 110 pass / 13 fail; after 111 pass / 13 fail, the same 13 (3 need `reference_traversal.mat`; 10 Simulink tests stop with "Error due to multiple causes"), the extra pass is the wrapper test. Files: scratch `W043_tests_before.tsv`, `W043_tests_after.tsv`.
  - Not changed: the Python port `Functions/st2dof_Python/bicycle.py` (its own names); design files that still use old names wait for Sean's DONE EDITING (ManeuverEnvelopes, RoadSurface, ThinkReversedFlow, TireModels).
- 2026-12-05 11:40, Claude: section 4.7. The engine functions keep their capital F, because a rename that only changes case is not seen by git on Windows. 39 wrappers, not 41.
- 2026-12-05 11:20, Claude: file written from the approved table (`C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W043_renameTable_2026_12_05.md`, version 2), with the wrapper design of section 7 (D066).

## Sources

- Sean in the chat: 2026-12-04 20:59 (the rule), 21:11 (Q061), 2026-12-05 10:45, 10:51, 11:06, 11:20.
- `git ls-files Functions` (2026-12-05 10:52): the full list scanned.
- Caller survey of part A and B: `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W043_callers_2026_12_04.md`.
