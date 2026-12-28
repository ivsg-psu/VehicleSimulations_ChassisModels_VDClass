# Handoff — 2026-12-28 11:44 ET
Was doing: finished. VDClass_2026_12_28 is released (main 4b4b859; GitHub lists it as Latest): the quarter-car demo with its three suspension models, the vehicle drawings side by side as the first demo, the stick figure from the side. The full suite passes on what was merged (2026-12-28 11:23, MATLAB R2025b), and a clean install works.
Files touched: records only, committed on `claude/2026-12-28-after-release` (no merge needed; go on working on this branch).
Running now: nothing.
Next step: ask Sean Q417 (half-car or IVSG template first). Half-car (card #1, W187): outline its demo panel by panel and agree it with Sean before building. Template (card #2, W189): list the check's failures by kind, read only.
Open questions: Q417; Q407 (parked with the suspension plan, needed before the four-wheel suspension).
Waiting on the user: Q417; a review of `delete_ready.txt` (7 entries, all Claude's own copies).
Waiting on other repos: W104 (_Kit), W034 (VDCore, its W152), W004 (RepoCensus).
Releases: none is asked for before the kit's template check says PASS, or Sean gives a new yes for that release (D331: this one was "a one-time exception because a student is waiting").
Found this session: a demo is for one model: a half-car panel does not belong in the quarter-car demo (D326). Drawing one frame of a two-plot panel takes about 80 to 190 ms, depending on what else the computer does, mostly the panel player's own redrawing; the quarter-car demo gives each frame 0.12 s, so it may play a little slow. A clean install takes the newest libraries: GPSClass came in as v2026_12_27, and the 11 library tests pass with it.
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
