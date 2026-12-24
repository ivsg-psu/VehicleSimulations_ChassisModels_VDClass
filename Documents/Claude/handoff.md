# Handoff — 2026-12-23 22:38 ET
Was doing: card #1 (W159), after MRG018 (main 81b6ec1, D306). On `claude/2026-12-23-several-objects`: `fcn_VD_maneuverEnvelopesKeepOutZone` takes several objects (Sean's shift rule) and roads whose radius changes (mean curvature, 0.3 m beside the car, D308), with kept tests; the new demo `script_demo_VD_severalObjects` (D307, 9 panels, stored results); W164. Written up in `Documentation_VDClass_ManeuverTrees.md` parts 4 and 5.
Files touched: all committed on `claude/2026-12-23-several-objects`. The full suite passes (2026-12-23 21:43): 217 function tests, menu cases 1 to 27 (13 and 14 together; 26 and 27 by claudeRun_W159_menuCase and claudeRun_SO_menuCase if the split run leaves them out).
Running now: nothing.
Next step: Sean merges MRG019 (this branch; the demo is approved, D310) and MRG020 (card #2, `claude/card2-cleanups-3db36b`), in any order, both as merge commits. Then: fetch, check main, start a new branch, run the full suite once on both together, do the closing work listed on card #2, then W165 (the first demo's outline, Q388 A). No release was asked for; `script_demo_VD.m` has its notes under "Release in progress". After card #1: the suspension models, starting with W037 (high priority).
Open questions: G5 and G6 done-when (Q260 B); Q358 (parked with the suspension plan).
Waiting on the user: the merges of MRG019 and MRG020; delete the branch `claude/2026-12-23-after-release` on GitHub (merged; Claude's push brought it back, and it holds nothing that is needed); one review of the delete list (`Project_VDClass\delete_ready.txt`); two leftover worktrees under `.claude\worktrees` (2026-12-17, detached): the demo8-panels one can go, the tire-anchors one is not checked.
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
