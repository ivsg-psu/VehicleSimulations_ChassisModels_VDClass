# Handoff — 2026-12-23 19:52 ET
Was doing: card #1, W159 stage 1. The table of path corrections (D296, D297) is built and tested: three new functions in `Functions/ManeuverEnvelopes`. The method and a trial of the last swerve past an obstacle are in `Documentation_VDClass_ManeuverTrees.md` (D298). Part 3 there is Sean's sine swerve and the last-moment outline (keep-out zone), now library code: `fcn_VD_maneuverEnvelopesSwerveTable`, `...SwervePaths`, `...KeepOutZone` (D299, D300), shown by the new demo `script_demo_VD_lastMomentSwerve` (D301). 150 cases, none late. The demo was reworked at 5:05 PM to Sean's notes (D302). The full suite passes (2026-12-23 18:25; menu cases 13 and 14 run together, case 26 by claudeRun_W159_menuCase).
Files touched: the three functions and tests above, the demo with `Data/demoData_lastMomentSwerve.mat`, the menu and its test (case 20026), the documents and records; committed on `claude/2026-12-23-after-release`.
Running now: nothing.
Next step: Sean merges MRG018 (this branch; the demo is approved, D305); then a new branch from `origin/main`, and the Plan in `Documentation_VDClass_ManeuverTrees.md`. After card #1's stages: the suspension models, starting with W037 (high priority).
Open questions: G5 and G6 done-when (Q260 B); Q358 (parked with the suspension plan).
Waiting on the user: the merge of MRG018; one review of the delete list (`Project_VDClass\delete_ready.txt`); two leftover worktrees under `.claude\worktrees` (2026-12-17, detached): the demo8-panels one can go, the tire-anchors one is not checked.
Waiting on other repos: W104 (_Kit), W034 (VDCore, its W152), W004 (RepoCensus). PlotRoad: a receipt that W162 is dropped (W163). Templates_2026_12_22 is done, but its new menu parts are not taken here yet; ask Sean whether to.
Found this session: Demo 22's bend is 0.41 g, where a tree made for a car going straight is 0.87 m off; the st2dof tree uses only 0.42 g of the 0.75 available, which matters from stage 2 on.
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
- Small things seen, not fixed: `README.md` line 13 points to a logo file that is not in the repo; the README's look-ahead tuning GIF shows results from before the tire change; the seven demos sped up last (2, 8, 17, 18, 19, 22, 23) were not run by Sean since.
- Process entries 51256 and 86208 (MATLAB) have ended but still show in Windows; harmless, gone at the next restart.
- `sfcn_estimateFrictionForce` and `..._Bicycle` are called by no model any more (card #2).
