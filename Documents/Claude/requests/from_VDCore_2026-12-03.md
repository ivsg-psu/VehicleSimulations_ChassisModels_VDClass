Taken: W001–W025 in VDClass `Documents/Claude/work_queue.md` (W019 = VDC-W050 ⏰; W024 parked = VDC-W052; W025 = §4 release and notice; VDC-W048 closed by the kit install) (2026-12-03 03:40)
# Change request / handoff: from VDCore to VDClass, 2026-12-03

Who asked and when: Sean Brennan (repo owner), VDCore chat 2026-12-03 02:57 ("I'd like to move that to its own named session and use handoffs to keep VDCore rulesets separate from VDClass") and 03:11 ("Please prep the handoff for VDClass so that's ready to go in another chat"). Drafted by Claude in the VDCore session, 2026-12-03 03:12; placed here 2026-12-03 03:38 on VDClass branch `sean-claude/2026-12-03-kit-and-handoff` (Sean, VDCore chat 03:37, "Q103 (A)", KIT-D049).

The VDClass session gives each item below its OWN VDClass ID (its own ledger) and writes one line at the top of this file: `Taken: W### … (date time)`. The VDCore IDs below (written `VDC-W050`, `VDC-D096`) are references only; VDCore's records keep the full history.
(`<vdclass-path>` = `C:\Users\snb10\Desktop\GitHubRepos\IVSG\VehicleSimulations\ChassisModels\VDClass`.)

## 1. State of VDClass at hand-off
- Work branch was `sean-claude/2026-12-02-W019-controllers` (VDC-D086). Last commit 0c2945a (Sean, 2026-12-03 03:07), pushed; `git status` clean (checked 03:08). Not merged into `main` when this was written. The kit install is on `sean-claude/2026-12-03-kit-and-handoff`.
- Before that: 7deb157 (2026-12-02 11:00): Controllers first commit, README guidelines, `answersSoFar_*.mat` untracked and `.gitignore`d.
- Tests at hand-off (2026-12-02 14:01–14:04, matlab -batch, hidden):
  - full sweep, every `script_test_*` under `Functions\` top to bottom (OLD, DEPRECATED, ToAddFromOld skipped): 124 of 124 PASS;
  - `fcn_DebugTools_testRepoForRelease('_VD_', -1)` with the subfolder fix (now released in DebugTools, PR #3, 2c47ef0): 96 of 96 test scripts pass every section alone; all root, demo and text checks PASS.
- Demo is `script_demo_VD.m` (renamed from `script_demo_VDClass.m`, VDC-D103), on IVSG bootstrap v1.2.
- VDClass is PUBLIC (Sean 2026-12-02 02:39). No student IDs found in what git ships (VDC-W027 scan: 554 files, 0 IDs). Nothing faculty-only belongs here.

## 2. Rules carried over (in force until VDClass's own CLAUDE.md says otherwise)
- Code development guidelines: VDClass `README.md`, section "Code development guidelines" (same text in VDCore and 2026Fall; change all three together). Work goes in stages: 1 what works keeps working, 2 quality, 3 new quantity; a task starts only when earlier stages are done for the code it touches (VDC-D096). A deadline may pull one forward; say so to Sean.
- Conventions: README parts B–C (C2 path offset: + when the vehicle is LEFT of the path; C4 state order `[X Y Phi U V r …]` for new code; C5 wheels 1 FL, 2 RL, 3 RR, 4 FR; C6 names incl. `omegaFL…`, `omegaFront/omegaRear`, `omegaMotor`); D1 one list of standard test cases (`fcn_VD_fillStandardTestCase`); D2 one place for tolerances (`fcn_VD_getTestTolerances`: MATLAB vs Simulink 1E-6, ode4).
- Claude's permissions on a branch (VDC-D100, Sean 2026-12-02 09:57 and 10:32): Claude works under E1–E6 without asking, including interface or result changes, moves, and changes to `OLD_`/`DEPRECATED/` files; each listed in the commit notes with its test; Sean tests and reviews before merge. Tracked files may be moved/deleted with git; untracked files go to the Recycle Bin, asked first. Commits, pushes and merges are Sean's (owner-commits mode).
- `OLD_` files are reference copies, not brought into compliance (Sean 2026-12-02 09:31, VDC-D097).
- Commit messages (VDC-L022, Sean 2026-12-03 03:05): post the full message in one code block in the chat; after `git log` shows the commit, move the `_PASTE_THIS.txt` file to `commits\<Repo>\used\`. Smaller commits: one or two items each.
- Every test section must run on its own (the release check runs sections alone with `testsuite`); test scripts are checked both top to bottom and section by section.
- Build and test in the repo that holds the core functions the work calls (VDC-D114, see W050 below).

## 3. Open work, in stage order (VDC-D096; from VDCore `work_queue.md` under VDC-W019)
Off = Claude alone; On = needs Sean. ⏰ = deadline.

### Stage 1: what works keeps working
- VDC-W038 (Off): real tests for the 38 placeholder `script_test_*` scripts (each now only checks the code is found and has a help header). Order: st2dof, kinematic, st5dof, dt7dof. Also the 9 older test scripts whose function was renamed (e.g. `script_test_fcn_VD_plotLateralTireForce`, `script_test_dt7dofModelPathFollowing`, `script_test_rotations`).
- VDC-W039, second half (On: network): check GitHub for newer releases of the 8 libraries in `Utilities\` (DebugTools has a new release with the subfolder-search fix; install it and rerun the release check without the scratch copy).
- Release-check demo flags (from VDC-W063): bootstrap v1.2 builds `MATLABFLAG_VD_FLAG_CHECK_INPUTS` / `_DO_DEBUG` with sprintf; the release check looks for the literal text. VDClass works around it with a comment naming both flags. Check whether the new DebugTools release fixed it; if so the comment may stay or go.
- VDC-W056 (Off, then On): caller finder (reverse of `matlab.codetools.requiredFilesAndProducts`), so "run the tests of callers" is a script. Belongs in DebugTools: send as a change request to DebugTools' `Documents\Claude\requests\`.

### Stage 2: quality before quantity
- VDC-W057, rest (Off): move the 3 dt7dof/st5dof test scripts to `fcn_VD_simulateRungeKutta`. `fcn_VD_st2dofClosedLoopRK4` stays on `fcn_VD_RungeKutta` by design (its controller reads the state each step), so `fcn_VD_RungeKutta` is NOT deprecated unless the solver gains a feedback option.
- VDC-W030, rest (Off): move callers that index states by number to `fcn_VD_getStateNames` / `fcn_VD_statesToStruct`, model by model; build the C6 helper that maps `omegaFront/omegaRear` to four wheels.
- VDC-W036 (Off, VDC-D087): replace `fcn_VD_checkInputsToFunctions` in 28 files (dt7dof_MATLAB, st5dof_MATLAB) with `arguments` blocks or DebugTools' checker; inputs stay positional; list every caller first; run callers' tests.
- VDC-W029 (Off): map the dt7dof driver controller (MATLAB and Simulink): `fcn_VD_lookAheadLatController`, `fcn_VD_dt7dofModelForController`, `fcn_VD_snapLookAheadPoseOnToTraversal`, `fcn_VD_velocityController`, the 3 `mdl_VD_dt7dof…Control` models. Reading only; a one-page map.
- VDC-W045 (On): Sean's walkthrough of dt7dof/st5dof and the 2DOF-to-higher-DOF "shambles". Best after W029.
- VDC-W046 (Off, VDC-D099): steering-actuator lag as an explicit, tested model state (none / first order with time constant; second order later), not hidden in the controller.
- VDC-W042, then VDC-W049 (Off, then On): list `ToAddFromOld/` and `DEPRECATED/` (duplicate, still needed, dead); Sean approves moves and deletes.
- VDC-W041 (Off): a script that rebuilds the per-release `.slx` copies from the R2025b model.
- VDC-W054 (Off, then On): VDClass README "About The Project" still describes the Laps library; draft the right text; add what `OLD_` files are (reference copies until their replacements are built and tested) and what `DEPRECATED/` is for. Sean's words (2026-12-02 09:31): "a "catch" item for when the library may be called by other code sets that did not yet update their calls into this code set, with intent to throw a clear warning to the user. The warnings are often global-flagged so that only one will be shown in a session, to avoid flooding screen of user when deprecated functions are repeatedly called."

### Stage 3: new quantity, clear scope
- VDC-W044 (Off, VDC-D099): folder layout and naming rule (e.g. `Functions/<Model>/{MATLAB,Simulink}`, shared controllers, `ComparisonScripts/`). Claude decides; Sean reviews before merge. First in stage 3.
- VDC-W060 (Off, VDC-D101): component families in their own subfolders with one interface each: `TireModels/`, `PathTrackingControllers/` (rename of `Controllers/`), `RoadSurfaces/`. Chassis models take them as inputs.
- VDC-W061 (Off, VDC-D101): merge the st/dt duplicates (slip angle, wheel slip, normal force, brush force, aligning moment, combined slip, wheel velocity) into one N-wheel function each.
- VDC-W066 (Off, VDC-D107/D108, cleanup): reorder dt7dof's wheels to C5 (code now [FL FR RL RR]; 15 files, 29 places, plus the Simulink models); same physics, columns permuted; then switch the dt7dof row of `fcn_VD_getStateNames`.
- ⏰ VDC-W050 (Off, then On): the driver-controller homework (Sean's "HW1", VDC-D091), DUE Fri 2026-12-04 12:00, on the st2dof closed loop (VDC-D089). MVP: one maneuver, tune one gain and one look-ahead. Then PID on lateral position only (expected poor), PID on a look-ahead point (works; 4 parameters), look-ahead time 0.5 s and 2 s (optional distance 2 m, 20 m). Maneuvers: intersection corner 10 m/s; lane change 20 and 30 m/s. CG projection. Needs a PID whose memory is an explicit state passed in and out (same in Simulink), and corner/lane-change path makers in `fcn_VD_fillStandardTestCase`. Where and when (VDC-D114, Sean 2026-12-03 03:16, "Q102 (A) Agree - this should be built/tested first in the parent directory that holds the core functions it would call. This allows very rapid debug of functions that fail."): built and tested here in VDClass first, by this session; VDCore builds the assignment after a VDClass release. Known: the P-only look-ahead controller settles ~2.9 m outside a 50 m circle at 20 m/s (teaching point).
- VDC-W032, VDC-W033 (Off): dt7dof closed loop and its Simulink twin, compared at 1E-6. Needs dt7dof's stage 1–2 items.
- VDC-W034 (Off): the same for st5dof.
- VDC-W051 (Off, then On): tire-model homework ("HW2"), not due Friday (VDC-D099: "I don't want to give something sloppy to the students"); needs W032–W034 and W060/W061.
- Parked: VDC-W052 (the project), VDC-W048 (VDClass as a kit project: done by the kit install).

## 4. What VDCore needs back
- A VDClass RELEASE once the work is merged: VDCore and 2026Fall install VDClass from `Utilities/` (now `VDClass_2026_11_13d`), so W050's homework reaches students only through a release (VDCore W019).
- Notice when W050 is ready, so VDCore can build the assignment folder, the worked example (9000000) and the 2026Fall copy (D003).

## 5. Where the history is
- VDCore `Documents/Claude/work_queue.md` (W019 and the stage list), `decisions.md` (D086–D114), commit texts in `C:\Users\snb10\Desktop\Claude\Project_VDCore\commits\VDClass\used\`.
- Claude's runners and results: `C:\Users\snb10\Desktop\Claude\Project_VDCore\scratch\VDClass_baseline\` (e.g. `claudeRun_VDClass_W043_baseline.m`, `W043_results.tsv`, `claudeRun_VDClass_runTestList.m`, `W038_inventory.tsv`). Reading them needs that folder approved in VDClass's `CLAUDE.local.md` (Sean adds it); copy what is needed into VDClass's own `Project_VDClass` folder.
