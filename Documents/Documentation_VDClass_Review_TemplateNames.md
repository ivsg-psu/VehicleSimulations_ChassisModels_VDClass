# Names and the IVSG template: three questions for Sean (W189)

The IVSG template check (v1.11) counted 911 failures on 2027-01-01 at 3:31 AM, and 196 at 4:01 AM. Most of the 196 wait for the three answers below, because they change names that people see or a rule VDClass set for itself. Nothing on this page has been done.

What was checked: every file named here was searched for in the repo's functions, scripts and documents. Not checked: names used inside Simulink models (`.slx`), in other repos, and in students' own files.

## Q448: 57 file names that do not have the template's form

**Answered: (A), Sean, 2027-01-01 4:25 AM (D374).** Done so far: the two UDP names, the pavement boundaries, both many-vehicle scripts, and the three `script_test_dt7dofModel...` scripts, which Sean agreed to drop (D375). Still to do: the three parking scripts, with the parking demo (W198), and the three speed planner demos.

The template allows `fcn_VD_<name>`, `script_test_fcn_VD_<name>` and `script_demo_VD_<topic>`. These do not fit:

| Kind | Files | Why they are named so | Claude's suggestion |
|---|---|---|---|
| `sfcn_...` | 6 | S-functions; Simulink models call them by name | keep |
| `script_test_mdl_...` | 21 | they test a Simulink model, not a function | keep |
| `script_compare_...` | 16 | they compare MATLAB with Simulink, or tire models with data | keep |
| others, listed below | 14 | no reason found | rename |

- **(A) Keep the first three kinds and rename the 14 (recommended).** Sean approves one written exception for each kind, in `Documents/Claude/style_exceptions.md`. Nothing that Simulink calls changes its name.
- **(B) Rename all 57.** No exceptions are needed, but every Simulink model with an S-function must be changed and tested again.
- **(C) Keep all 57,** with an exception for each of the 14 too.

The 14, with the names Claude would give them:

| Now | New name |
|---|---|
| `script_test_dt7dofModelPathFollowing` | removed: the same drive as `script_test_mdl_VD_dt7dofModelPathFollowing` |
| `script_test_dt7dofModelWithSteeringControl` | a case inside `script_test_fcn_VD_dt7dofModelForController` |
| `script_test_dt7dofModelWithVelocityControl` | a case inside `script_test_fcn_VD_dt7dofModelForController` |
| `fcn_udpDB2V_receiveFriction` | `fcn_VD_udpReceiveFriction` (called by one S-function) |
| `script_test_fcn_udpDB2V_receiveFriction` | `script_test_fcn_VD_udpReceiveFriction` |
| `script_dynamicallyTestParking` | part of the parking demo (W198) |
| `script_showRotatedConfigIsSameAsUnrotated` | part of the parking demo (W198) |
| `scriptTestParking` | part of the parking demo (W198) |
| `script_demo_predictiveSafetySpeedPlanning` | `script_demo_VD_predictiveSafetySpeed`, moved to `DemoScripts/`: see note 2 |
| `script_demo_predictiveSafetySpeedPlanning_basic` | `script_demo_VD_predictiveSafetySpeedBasic`: see note 2 |
| `script_loadPavementBoundaries` | `fcn_VD_loadPavementBoundaries`, a function with its own test |
| `script_VD_reproduceGaoChapter5Figs` | `script_demo_VD_gaoChapter5Figures`: see note 2 |
| `script_test_fcn_VD_kinematicBicycleRK4_manyVehicles` | a case inside `script_test_fcn_VD_kinematicBicycleRK4` |
| `script_test_fcn_VD_kinematicPointMassRK4_manyVehicles` | a case inside `script_test_fcn_VD_kinematicPointMassRK4` |

1. These three run a whole closed loop in MATLAB rather than test one function. They could become cases in the test of `fcn_VD_dt7dofRK4`, which now drives closed loops.
2. A script in `DemoScripts/` must also play as panels, be in the menu and have an explanation page, so these three are more than a new name.

## Q449: the names of the explanation pages and their pictures

**Answered: (A), Sean, 2027-01-01 10:09 AM (D376).** Done: 34 pages and 79 pictures, every link in the repo updated and checked.

Each demo has a page, but the template wants the page to have the repo's short name (`VD`) and the demo's exact name. This causes 34 failures. Another 32 are for pictures, which must carry the demo's exact name too; some of those may not exist yet.

- Now: `Documentation_VDClass_DemoExplanation_QuarterCar.md`
- Template: `Documentation_VD_DemoExplanation_quarterCar.md`

- **(A) Rename the pages and their pictures (recommended).** Claude does it with `git mv` and updates every link in the repo. Links from outside, such as a course page, would break. Every demo then has a page that can be found from its script's name.
- **(B) Keep the names,** with a written exception.

## Q450: where the list of demos is kept

**Answered: (A), Sean, 2027-01-01 10:09 AM (D377).** The template check has no place for this exception yet: it honors exceptions to MUST rules only, and this is one of its release checks. That needs a change in the kit.

The template keeps the list in `script_demo_VD.m`. VDClass keeps its one list in `fcn_VD_demoRunExample`, which also holds each demo's group and commands, and the main demo builds the menu from it. This causes 34 failures.

- **(A) Keep the list where it is, with a written exception (recommended).** There stays one list, and nothing changes for users.
- **(B) Write the list in `script_demo_VD.m` too.** The check then passes, but there are two lists; a test would compare them.
- **(C) Move the list.** `fcn_VD_demoRunExample` and its tests must be rewritten.

## What is left after these answers

- **The demo player.** The template's `fcn_Templates_demoPanels` is newer and faster than ours, and ours has two fields of its own (`InPlace`, `Name`). Joining them may change how every demo plays, so Sean looks at some demos afterward. Only then can the 34 demos and the main demo say they follow v1.11.
- **One demo that does not play as panels,** `script_demo_VD_vehicleParameters` (2 failures).
- **The main demo's new setup block** (template bootstrap v1.8) is in place, but nobody has run it: running it may download newer releases of the libraries.
- **The release notes** of the release in progress are moved out of the main demo just before the release, as always. That is the last failure.

## Change log

- 2027-01-01 10:12 AM, Claude: Q449 and Q450 answered (D376, D377); pages and pictures renamed

- 2027-01-01 4:28 AM, Claude: Q448 answered (D374, D375), and the first eight names done

- 2027-01-01 4:02 AM, Claude: first version (W189)
