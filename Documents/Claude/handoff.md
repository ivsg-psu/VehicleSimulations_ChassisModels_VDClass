# Handoff — 2026-12-30 10:50 ET
Was doing: W156 (card #1): the four-wheel car on its suspension, named `dt14dof` (D349), not built yet. Its page is ready to build from: `Documents/Documentation_VDClass_FourWheelSuspension.md` (24 states; a free body diagram and equations for each mass; the solver's 14 equations in section 3; values; Sean's five demo panels; tests to build). W193: all suspension models now have 39 kg wheels (D348). Before it, W191, the half-car that rolls, approved (D345), and W187, the half-car that pitches, approved (D343). The demo player `fcn_VD_demoPanels` can now move a drawing in place (field `InPlace`), so animations keep real time; new demos with animations use it. Templates owns that player: ask Sean before reporting the change there (L040). Before that, W190, approved and through the full suite. Built: the road's height grid, eight test roads, their menu demo (approved, D335), and the suspension's forces as shared functions for any number of wheels, which the quarter-cars now use (D336 to D338). Overview: `Documents/Documentation_VDClass_SuspensionModels.md` section 1.1.
Files touched: committed and pushed on `claude/2026-12-28-after-release`. The full suite passed on everything before W193 (2026-12-29 23:40: 227 other tests, 31 demo cases). Since then: all 14 suspension tests and the menu cases of the three suspension demos passed; the full suite has not run. Not ready to merge: T032.
Running now: nothing.
Next step: read the four-wheel page, run the full suite once (T032 may still wait for Sean), then build W156 in `Functions/dt14dof_MATLAB/`: derivatives (section 3 of the page, reusing the shared functions of `Documentation_VDClass_SuspensionModels.md` section 1.1 and dt7dof's tires), a function to drive it, tests, then the demo in the form of `script_demo_VD_halfCarRoll` (real time, still curves with dots, green for the good case). The page's equations were checked in `claudeRun_W156_equations.m`; its diagrams come from `claudeRun_W156_figures.m`; numbers with the old and new wheels: `W193_texts_old.txt`, `W193_texts_new.txt`. Checks of W191: `claudeRun_W187_tests.m` with the test names, `claudeRun_W191_menuTest.m`, `claudeRun_W191_panelCheck.m`, `claudeRun_W191_pics.m`.
Open questions: none.
Waiting on the user: T032; a review of `delete_ready.txt` (7 entries, all Claude's own copies).
Waiting on other repos: W104 (_Kit), W034 (VDCore, its W152), W004 (RepoCensus).
Releases: none is asked for before the kit's template check says PASS, or Sean gives a new yes for that release (D331). The check's list is too long for one tool output, so its verdict on the new files is not known; they were written to the same layout as the newest functions.
Found this session: both quarter-cars take 1 ms steps inside (D338) and need about 0.08 s (one contact point) or 0.03 s (rigid tire) per simulated second. The step is set by the road's edges, not the car's frequencies. The quarter-car demo loads stored runs (`Data/demoData_quarterCar.mat`), made with 0.25 ms so its approved numbers stay. Checks: `claudeRun_W190_faster.m`, `claudeRun_W190_oneMs1..3.m`, `claudeRun_W190_demoNumbers.m`. A demo is for one model (D326). Checks of W190: `claudeRun_W190_sharedTests1..3.m`, `claudeRun_W190_quarterBaseline.m` (old against new answers), `claudeRun_W190_tolerance.m`, `claudeRun_W190_menuTestQuarter.m`.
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
- The quarter-car demo (`claudeRun_W180_panels.m`; its menu cases `claudeRun_W180_menuTest.m`; pictures and GIFs of panels 6 to 8 `claudeRun_W186_gifs.m`). A clean install in an empty folder: `claudeRun_W188_install.m`, then `claudeRun_W188_tests.m`.
- Every place that runs a Simulink model calls `fcn_VD_reloadIfStale`; its test finds any that forgets (B019).
- The kit's hook may rename a new commit-message file to `COMMITTED_...` before `git commit` runs; commit with the new name then.
- Edit scripts for records: stop when the result holds a dollar sign and a digit (L039).
- Models that read the base workspace run from a script's top level, not inside a function. Python is not installed here; Perl (Git Bash) is.

## Worth knowing
- Estimated, not from data: the brush friction's exponent and speed scale, the Magic Formula's q1, the friction peak 1.15, the ABS thresholds, the relaxation length, the friction map's sensor error. Nothing has been compared with measured tire data.
- The thesis PDF in `LargeData/References/` is git-ignored; the repo is public: never commit it.
- Small things seen, not fixed: the README's look-ahead tuning GIF shows results from before the tire change (left on purpose, W176); the seven demos sped up last (2, 8, 17, 18, 19, 22, 23 in the menu before VDClass_2026_12_28; since then one or two higher) were not run by Sean since.
