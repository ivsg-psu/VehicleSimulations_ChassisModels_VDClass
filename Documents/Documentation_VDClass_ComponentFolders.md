# Review: what is unfinished in the component folders (W016), and two old tire functions (W086)

*Words: a **component folder** holds one exchangeable part of a simulation (tire models, driver controllers, subsystem controllers, road surfaces). A name's **stem** is its first part, which should tell the folder: `fcn_VD_tire...` is in `Functions/TireModels/`. To **retire** a file is to move it to `Archive/`: it stays in the repo with its history, but MATLAB no longer finds it.*

**Status:** REVIEW. Written by Claude, 2026-12-23. One move is done (CF1), and W086's six files are retired (Q390 A).

## Review now

- **(Claude to user)** Section 3.1 (files to retire, Q392) and section 3.2 (two functions to move, Q393).

## 1. W086: the two load-stage Magic Formula functions

`fcn_VD_tireMagicFormulaCoefficients1989` and `fcn_VD_tireMagicFormulaCoefficientsMF52` compute the Magic Formula's coefficients from the wheel load. Each one's figure takes its sideways curve from one tire and its forward curve from another (B010, B011).

### 1.1 Every caller and mention (searched 2026-12-23, before the move)

| Where | Found |
|---|---|
| Functions and demos | **none**, apart from the two functions themselves (each names itself; the 1989 one names the other in a comment) |
| Tests | only their own two test scripts |
| Simulink models | **none** (83 `.slx` files unpacked and searched; the search was checked on a name known to be there) |
| Names in quoted text | only their own error identifiers |
| Documents | `Documentation_VDClass_TireCurves.md`: line 23 (table row) and section 5.1. `Documentation_VDClass_ReleaseNotes.md`, line 342 (history) |
| Project records | `Documents/Claude/work_queue.md`: card #2, B010, B011 |
| Images | `Images/TireCurves_magicFormulaLoad1989.png` and `Images/TireCurves_magicFormulaLoadMF52.png`, both used only in section 5.1 |
| Not checked | other repos and student code |

### 1.2 What moved (done 2026-12-23, Q390 A)
1. To `Archive/`: the two functions, their two tests, and the two images (6 files, `git mv`), with a row in `Archive/README.md`.
2. `Documentation_VDClass_TireCurves.md`: section 5.1 becomes a short note (what the functions were, why they left, where they are), and the row at line 23 goes. The release notes keep their history.
3. B010 and B011 close (in the work queue, by the session that writes it).
4. The TO-DO comments in `fcn_VD_tireMagicFormula` and its test that waited for the load stages are closed.

**What is lost:** the only code here that follows a published load form of the Magic Formula (MF 5.2). **What remains:** `fcn_VD_tireModel("magicFormula", ...)`, whose stiffness follows the load by `fcn_VD_tireLoadSensitivity`, with one tire in both directions. Pacejka's Appendix 3, the full published set, was never available here; if it is found, the archived functions are the place to start.

## 2. Where the component folders stand

| Folder | State | Left to do |
|---|---|---|
| `TireModels/` | one interface, `fcn_VD_tireModel`, five families | **no chassis model uses it**: st2dof has its own linear tire, st5dof and dt7dof their own brush. The brush copies are W017 (`Documentation_VDClass_TwinFunctions.md`). Letting a chassis model choose its tire family is new function, not a move: W175 |
| `ControllersDriver/` | done | nothing |
| `ControllersSubsystem/` | done for ABS and the steering actuator | nothing for this card |
| `RoadSurfaces/` | done, used by both brush solvers | CF6 below |
| `Assessment/`, `ManeuverEnvelopes/` | done | nothing |

## 3. The moves

**CF1, done:** the two st2dof part models and their tests were alone in subfolders, `st2dof_Simulink/SlipAngles/` and `st2dof_Simulink/TireModels/` (the second easy to mistake for `Functions/TireModels/`). They are now in `Functions/st2dof_Simulink/`, as README's "one level of subfolders" says. Their names already began with the model. Nothing refers to the old folders. Six scripts run after the move, all PASS: both tests, both MATLAB against Simulink comparisons, and the tests of `fcn_VD_exportSimulinkReleaseCopies` and `fcn_VD_reloadIfStale`.

### 3.1 Files to retire (Q392)

| No. | File | Why |
|---|---|---|
| CF2 | `Functions/script_VD_reproduceGaoChapter5Figs.m` | An older copy of the script of the same name in `SpeedPlannerCodes/`. **MATLAB runs this older one**, also when `script_test_fcn_VD_computePredictiveSafetySpeedProfile` calls the name. Both give the same 31 variables, identical, so nothing changes when it goes. An edit to the newer copy has no effect until then (B022, new) |
| CF3 | `Functions/script_test_rotations.m` | A sketch behind `fcn_VD_createTransformMatrix`: no checks in it, called by nothing. Its name makes the full suite run it. One sign in its pitch matrix is wrong (`sinP` where the function has `-sinP`), without effect there because its pitch is 0 |
| CF4 | `Functions/dt7dof_Simulink/sfcn_estimateFrictionForce.m`, `Functions/st5dof_Simulink/sfcn_estimateFrictionForce_Bicycle.m` | No st5dof or dt7dof Simulink model names them any more, only comments in two tests; `sfcn_VD_frictionFromMoment` replaced both on 2026-12-22 (W142) |
| CF5 | `Functions/VD_plot/script_test_fcn_VD_plotLateralTireForce.m`, `...plotLongitudinalTireForce.m` | Tests named after functions that do not exist. They call `fcn_VD_plotTimeLateralTireForce` and `fcn_VD_plotTimeLongitudinalTireForce`, which have their own tests, with more checks |

### 3.2 Two functions whose name points to another folder (Q393)

| No. | Function (with its test) | From | To |
|---|---|---|---|
| CF6 | `fcn_VD_roadFrictionCoefficient` | `Parameters/` | `RoadSurfaces/`, beside `fcn_VD_roadSurface` and `fcn_VD_roadFrictionColormap` |
| CF7 | `fcn_VD_tireGeometryFromSidewall` | `Parameters/` | `TireModels/` |

Callers use the names, not the folders, so no code changes. Not done without asking, because D065 says the topic folders keep their files, and because both do supply parameters.

### 3.3 Left where they are
- The road-database files (`fcn_udpDB2V_receiveFriction`, its test, `sfcn_udpDB2V_receiveWrapper`, `sfcn_udpV2DB_queryFriction`) in `dt7dof_Simulink/`: no model names them, but README keeps a place for road surfaces with an outside data source.
- `fcn_VD_dt7dofLookAheadLatController`, `...VelocityController`, `...SnapLookAheadPoseOnToTraversal`: the older dt7dof models' own controllers (`Documentation_VDClass_Renames.md`, section 4.3).
- `Parking/`: waits for the maneuver repo (W039).
- `BodyMotion/`, `Maps/`, `SpeedPlannerCodes/`: clear names, one subject each. They only need a line in README's list of topic folders.
- `script_compare_dt2dof...` (two scripts, really st2dof): a rename, not a move, for another day.

## 4. Lines in other files that this work makes out of date
Not edited here, because another session is using them:
- `README.md`, "How the simulation code is organized": `TireModels/` and `ControllersSubsystem/` are still marked "(planned)"; both exist.
- `README.md`, "Not yet following this rule": the two loose scripts (after Q392), and the folders `BodyMotion`, `Maps` and `SpeedPlannerCodes`.
- `Documentation_VDClass_TireModels.md` still says "Nothing built yet"; `fcn_VD_tireModel` is built.

## Plan

1. Sean answers Q392 and Q393 (Q390 is answered and done).
2. The approved moves, one commit per question, each with the tests of what it touches, then the full suite once.
3. A demo item is needed before any merge (D269). Retiring and moving files should show nothing new: Sean decides whether these need one.

## Tests for the user

Key: see `Documentation_VDClass_template.md`.

(none)

## Open questions

Key: see `Documentation_VDClass_template.md`.

### Question list

**Q392 (Claude to user, 2026-12-23).** Retire the six leftover files CF2 to CF5 (section 3.1)?
- A *(Recommended)*: yes, all six.
- B: only CF2, the older copy that hides the newer script.
- C: none.

**Q393 (Claude to user, 2026-12-23).** Move the road-friction and tire-size functions out of `Parameters/` (CF6, CF7, section 3.2)?
- A *(Recommended)*: move both, so each name tells its folder.
- B: leave both; they supply parameters.

## Change log

- 2026-12-23, Claude: first version, for card #2 of the work queue.
- 2026-12-23, Claude: Q390 answered by Sean at 8:19 PM: "Q390: A, retire". The question: retire the two load-stage Magic Formula functions, with their tests and two figures? A: yes, all six files to `Archive/`; B: keep them and repair the figures, which needs a full published set; C: leave them with the warning. Section 1.2 is done.

## Sources

- `Archive/README.md`, `Documentation_VDClass_Renames.md` (section 8 first noted CF2, CF3 and CF5), README "Where files go, and how they are named".
- D061, D064, D065, D066, D083 (names and folders); D269 (demo before merge); L024 (images).
