# Handoff — 2026-12-23 05:39 ET
Was doing: clearing the cards with Sean for a clean slate (D277, D279), on `claude/2026-12-22-clean-slate` (code and records, pushed, not merged). Four cards are left; Sean reviews them. No new cards until they are cleared.
Files touched (uncommitted): none.
Running now: nothing.
Next step: W147 and W148 are approved (Q371, D288). W135 with W160 is built and committed (all six groups); its demo items (Demo 3, panel 8) wait for Sean's look (Q373). W097 is installed: VDClass draws the map through PlotRoad, in PlotRoad's format (D290). A background agent of this session makes seven slow demos open from stored results (L041; it edits those demo scripts, the menu and its test). Then Sean's looks, W097, the merge request (each change with its approval, D269), the release (card #4). After that W159, then the suspension models (W155 to W157).
Open questions: Q373 (Demo 3, panel 8), Q367 (release before or after W159), Q359 (older items); G5 and G6 done-when (Q260 B); Q358 (parked with the suspension plan).
Waiting on the user: card #3 (the questions); one review of the delete list (`Project_VDClass\delete_ready.txt`, 15 lines, among them three `.slx.r2019b` backups); two leftover worktrees under `.claude\worktrees` (2026-12-17, detached): the demo8-panels one was re-applied and can go, the tire-anchors one is not checked.
Waiting on other repos: W102 (DebugTools), W104 (_Kit), W034 (VDCore, its W152), W004 (RepoCensus). Templates_2026_12_22 and its new menu parts are not taken here yet (card #4).
Commit message ready: none pending.
Context not carried over: the chat was compacted several times; the decisions are in D241 to D291. Nothing else known to be missing.

## Rules that bite (CLAUDE.md has the words)
- No request to another repo before Sean says yes (L040). Demos open within a few seconds, from stored results (L041).
- No merge request before Sean has seen and approved a demo item for every change (D269, L036). Demos: solid lines only, one color per thing, settings shown in every step (L037). "Lag" only for a pure delay (L038).
- A mechanism changed in some models becomes a W-item for the others in the same turn (L035).

## How the checks run (all in `Project_VDClass\scratch`)
- Full suite in five MATLABs side by side: `claudeRun_suite_demos1..3.m`, `claudeRun_suite_others1..2.m` (logs `suite_*.txt`), about 6 min. One old test fails, `script_test_fcn_VD_rotateReachabilityTree` (W159). Menu case 14 needs case 13: `claudeRun_cases13and14.m`.
- Off means unchanged: `claudeRun_W131_fingerprint.m` (13 solver runs) and `claudeRun_W131_compareA/B.m` (five MATLAB vs Simulink comparisons).
- A demo's panels: `claudeRun_W109_panelCheck('<script>')`; its limit is 6 GB of memory, 8 GB for the Simulink demo.
- Three demos and the work-zone and tuning demos load stored results (`Data/demoData_*.mat`); `demoRecompute = true` first computes them again. A changed vehicle file rebuilds them, and they must then be committed.
- Models that read the base workspace run from a script's top level, not inside a function. Python is not installed here; Perl (Git Bash) is.

## Worth knowing
- Estimated, not from data: the brush friction's exponent and speed scale, the Magic Formula's q1, the friction peak 1.15, the ABS thresholds, the relaxation length, the friction map's sensor error. Nothing has been compared with measured tire data.
- The thesis PDF in `LargeData/References/` is git-ignored; the repo is public: never commit it.
- The release note of VDClass_2026_12_21 on GitHub says "(Svendenius, 2007)"; Sean can change it to 2003.
- `sfcn_estimateFrictionForce` and `..._Bicycle` are called by no model any more (card #2).
