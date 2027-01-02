# Handoff — 2027-01-01 23:50 ET
Was doing: preparing the next release, planned name VDClass_2027_01_02 (card #1), on branch `claude/2027-01-01-template`, pushed, not merged. Everything built since VDClass_2026_12_28 is approved by Sean except the washboard demo (W194), which a background agent is building: `DemoScripts/script_demo_VD_washboard.m`, `Data/demoData_washboard.mat`, its explanation page and pictures.
Next step: look at the washboard's pictures; then add it to the library: its row in `demoList` of `script_demo_VD.m` (title "Road shape and friction: A washboard road: a smoother ride, and less steering", last in that group); a line in `Documents/Documentation_VDClass_ReleaseNotes.md` under VDClass_2027_01_02 (the notes live there now, no longer in the script); menu test case 20041, its name in `builtName` of case 20001, and its labels without a unit. Pattern: scratch `claudeRun_W204_integrate.m`. Run only `claudeRun_menuCasesAlone(1,<its case>)` (L046). Commit, push, ask Sean to play it (T050).
Then the release, skills `merge-and-release` and `git-workflow`: template check on the commit to be merged (PASS needed); a clean install, scratch `claudeRun_W188_install.m`, or say "not tried"; close card #1, and write this file as it should read after the release; merge request MRG027 in one copy/paste box; after the merge, the release request with its six lines and the notes in Markdown with emoji headings. If the release goes out on another day, change its name in the release notes' heading and in the one line of `script_demo_VD.m`.
Tests on the code of commit a8b602a, 2027-01-01 23:22 to 23:33: 229 of 229 function tests; 37 of 38 menu cases (two of them after a fix); case 1 waits for the washboard in the menu. Since then only the map's axis label, the move of the old UDP code to `Archive/`, comments and documents have changed.
To tell Sean in the merge request (D269): the speed planner's two functions read MATLABFLAG_VD_... debug flags; the setup block is the template's v1.8 (Sean ran it, 12:31 PM: "It ran fine").
"Still open" for the release request: card #2 (W192, W208: the Prius' pitch and yaw inertias are estimates, low beside NHTSA's measurements); the MATLAB options that Simulink does not have; W037; the someday ideas (Sean, D397: "Yes, keep as ideas"); the requests at Templates. 41 approved exceptions in `style_exceptions.md`, each to be named.
Running now: the washboard agent. In a new session it is gone: look at `git status` and at scratch `W194_*` for what it left.
Open questions: none. Waiting on the user: nothing.
Waiting on other repos, nothing to do here: Templates (REQ_VDClass_W195, W201, W203: the menu; W206: the player's four additions), W104 (_Kit), W034 (VDCore), W004 (RepoCensus). `REQ_RepoCensus_W042.md` is listed as new at start-up; it is done (W179, D329).
Commit message ready: none pending.
Context not carried over: none.

## Rules that bite (CLAUDE.md has the words)
- No request to another repo before Sean says yes (L040). Demos open within a few seconds, from stored results (L041).
- No merge request before Sean has seen and approved a demo item for every change (D269, L036). No release before the kit's template check says PASS (D331).
- After a change, only the test of what changed, once; the full suite once, when the batch is done (L046). Every test case runs on its own (L045).
- Demos: solid lines only, one color per thing (L037); a sequence plays once, a still panel 3 s (L044); panel numbers and units in every text (T045). "Lag" only for a pure delay (L038).
- A mechanism changed in some models becomes a W-item for the others in the same turn (L035).

## How the checks run (all in `Project_VDClass\scratch`)
- The template check's failures by kind: `claudeRun_templateList` (its output in `template_check.txt`).
- Full suite, as nine background commands: `claudeRun_suite('others',k,4)` and `claudeRun_suite('demos',k,5)`, logs `suite_*.txt`; about 10 min.
- Named tests: `claudeRun_batchTests('name',...)`. Menu cases by position: `claudeRun_menuCasesAlone(13,...)`. A demo's form and pictures: `claudeRun_W189_form('<topic>')`, `claudeRun_W189_copyLast('<topic>')`. Seconds to a demo's first panel: `claudeRun_startTimes(part,parts)`.
- The menu runs every demo in one workspace; BUG case 90001 of the menu test reads each demo for variables that are filled but never cleared (B025).
- Stored results: demos load `Data/demoData_*.mat`; `demoRecompute = true` first computes them again, and the menu test does so and fails when a file no longer matches. A changed vehicle file rebuilds them; they must then be committed.
- Off means unchanged: `claudeRun_W131_fingerprint.m` (13 solver runs), `claudeRun_W131_compareA/B.m` (MATLAB vs Simulink), `claudeRun_W202_baseline` (16 runs without `TireSlipStates`).
- A clean install in an empty folder: `claudeRun_W188_install.m`, then `claudeRun_W188_tests.m`.
- Every place that runs a Simulink model calls `fcn_VD_reloadIfStale`; its test finds any that forgets (B019). Models that read the base workspace run from a script's top level, not inside a function.
- The dt14dof Simulink model is built by a script, `claudeRun_W156_buildSlx.m`: change that and run it again, or change the model by hand from now on, not both.
- The kit's guard refuses `sed -i`, scripts typed into a shell command, and heredocs: use Edit, or a `claudeRun_` file. Edit scripts for records stop when the result holds a dollar sign and a digit (L039). Change `CLAUDE.md` only with Edit: a MATLAB script drops its icons. Python is not installed here.
- The kit's hook may rename a new commit-message file to `COMMITTED_...` before `git commit` runs; commit with the new name then.

## Worth knowing
- Estimated, not from data: the brush friction's exponent and speed scale, the Magic Formula's q1, the friction peak 1.15, the ABS thresholds, the relaxation length, the friction map's sensor error, the body's mass, and the vehicle's roll, pitch and yaw inertias. Nothing has been compared with measured tire or car data.
- dt14dof: its arms push at the height of the ground unless `ArmPivots` or `RollCenterHeights` are given (D351). One simulated second takes 0.5 s. The roll center stays fixed in the body.
- Both quarter-cars take 1 ms steps inside (D338). The quarter-car demo's stored runs were made with 0.25 ms, so its approved numbers stay.
- The thesis PDFs in `LargeData/References/`, `LargeData/950311.pdf` and the lecture text in scratch `W157_slides\` are never committed: the repo is public.
- `AveragePassengerVehicleChassisParameters` is approved for reading only (W192); do not run its script, which writes files there.
