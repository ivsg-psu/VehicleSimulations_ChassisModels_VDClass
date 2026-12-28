# Handoff — 2026-12-28 10:31 ET
Was doing: the quarter-car demo's panels 6 to 8 with `fcn_VD_suspensionQuarterCarFlexibleTire` (W186, D326; the whole-car panel is out); before it, a new first demo with the vehicle drawings side by side, for Sean's students, `script_demo_VD_vehicleDrawings` (W185, D325); before it, the stick figure from the side, `fcn_VD_plotVehicleStickFigureSide` (W184), after the jump panel with `fcn_VD_suspensionQuarterCarAirborne` (W183), the drawn damper (W181) and the lift-off panel (W182), all approved (D321 to D324), on `claude/2026-12-27-suspension-animation`: `fcn_VD_plotSpringPoints` (W178), the demo `script_demo_VD_quarterCar` (a 306 kg box above a rigid tire) with `fcn_VD_suspensionQuarterCarRigidTire` and `fcn_VD_roadSurfaceRandomHeight` (W180), and the shorter library list (W179). Their tests, the demo's panel check and the menu test's cases for it pass; the full suite has not been run on this branch.
Files touched: all committed on that branch.
Running now: nothing.
Next step: Sean's look (T025; the quarter-car demo is approved, D327); then, if Sean wants it in students' hands, the full suite and a merge request; then the half-car with its own demo (W187), and the stick figure's front and rear views. When this branch is on main, add `Done:` to the receipt `Requests\RepoCensus\RCPT_VDClass_for_RepoCensus_W040.md` (W179).
Open questions: Q407 (parked with the suspension plan).
Waiting on the user: T025.
Waiting on other repos: W104 (_Kit), W034 (VDCore, its W152), W004 (RepoCensus).
Found this session: the kit's template check counts 876 failures in this repo, none in the three new functions and their tests; the new demo has four about the file names and version of this repo's demos. Drawing one frame of a two-plot panel takes about 80 to 150 ms, depending on what else the computer does, mostly the panel player's own redrawing; the quarter-car demo gives each frame 0.12 s.
Commit message ready: none pending.
Context not carried over: none.

## Rules that bite (CLAUDE.md has the words)
- No request to another repo before Sean says yes (L040). Demos open within a few seconds, from stored results (L041).
- No merge request before Sean has seen and approved a demo item for every change (D269, L036). Demos: solid lines only, one color per thing, settings shown in every step (L037). "Lag" only for a pure delay (L038).
- A mechanism changed in some models becomes a W-item for the others in the same turn (L035).

## How the checks run (all in `Project_VDClass\scratch`)
- Full suite in five MATLABs side by side: `claudeRun_suite_demos1..3.m`, `claudeRun_suite_others1..2.m` (logs `suite_*.txt`), 8 to 12 min; start them as five background commands. The old test that always failed is archived (D303), and nothing fails now. Menu case 14 needs case 13: `claudeRun_cases13and14.m`.
- Off means unchanged: `claudeRun_W131_fingerprint.m` (13 solver runs) and `claudeRun_W131_compareA/B.m` (five MATLAB vs Simulink comparisons).
- A demo's panels: `claudeRun_W109_panelCheck('<script>')`; its limit is 6 GB of memory, 8 GB for the Simulink demo.
- Thirteen demos load stored results (`Data/demoData_*.mat`); `demoRecompute = true` first computes them again, and the menu test does so for the eight newest and fails when a file no longer matches. A changed vehicle file rebuilds them, and they must then be committed.
- One or more tests by name: `claudeRun_batchTests('name',...)`. Seconds to a demo's first panel: `claudeRun_startTimes(part,parts)`. Pictures of Demo 3's steps: `claudeRun_rk4_steps.m`. Sean's shift rule for many boxes against brute force: `claudeRun_W159_shift.m`.
- Every place that runs a Simulink model calls `fcn_VD_reloadIfStale`; its test finds any that forgets (B019).
- The kit's hook may rename a new commit-message file to `COMMITTED_...` before `git commit` runs; commit with the new name then.
- Edit scripts for records: stop when the result holds a dollar sign and a digit (L039).
- Models that read the base workspace run from a script's top level, not inside a function. Python is not installed here; Perl (Git Bash) is.

## Worth knowing
- Estimated, not from data: the brush friction's exponent and speed scale, the Magic Formula's q1, the friction peak 1.15, the ABS thresholds, the relaxation length, the friction map's sensor error. Nothing has been compared with measured tire data.
- The thesis PDF in `LargeData/References/` is git-ignored; the repo is public: never commit it.
- Small things seen, not fixed: the README's look-ahead tuning GIF shows results from before the tire change (left on purpose, W176); the seven demos sped up last (2, 8, 17, 18, 19, 22, 23) were not run by Sean since.
