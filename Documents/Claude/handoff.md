# Handoff — 2026-12-23 23:14 ET
Was doing: the release VDClass_2026_12_23b (card #1, W166), on Sean's request of 11:08 PM. Main d5e574a holds both cards of the evening: the last moment to swerve (W159; MRG018, MRG019) and one function for each st5dof and dt7dof twin (W017, W016, W086; MRG021). Branch `claude/2026-12-23-after-merges` holds the release notes, the one-line history, the README's folder lists and the records.
Files touched: documents, README and the history in `script_demo_VD.m` only; no code. On main d5e574a (2026-12-23 23:14) everything passes: 204 function tests, menu cases 1 to 27, and the five MATLAB against Simulink comparisons (`claudeRun_W131_compareA`, `...B`).
Running now: nothing.
Next step: Sean merges MRG022, then makes the release; check it on GitHub (latest, not a pre-release). Then card #2 (W165): the prepared change is `Project_VDClass\scratch\W159_src\w165.pl`. After the cards: the suspension models, starting with W037 (high priority).
Open questions: G5 and G6 done-when (Q260 B); Q358 (parked with the suspension plan).
Waiting on the user: the merge of MRG022 and the release; delete the branches `claude/2026-12-23-after-release` and `claude/card2-cleanups-3db36b` on GitHub (their work is on main); one review of the delete list (`Project_VDClass\delete_ready.txt`); two leftover worktrees under `.claude\worktrees` (2026-12-17, detached): the demo8-panels one can go, the tire-anchors one is not checked.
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
