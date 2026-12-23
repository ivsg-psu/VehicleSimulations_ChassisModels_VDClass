# Handoff — 2026-12-22 23:54 ET
Was doing: rebuilding the cards for a clean slate (Sean, 11:51 PM, D277), on `claude/2026-12-22-clean-slate` (records only, from main a21aa9c). MRG016 is merged.
Files touched (uncommitted): none.
Running now: nothing.
Next step: Sean names the two core features (Q356, card #1) and says whether the old items may close (Q357). Without an answer: W146 (card #2) on its own branch, one steering actuator in every dt7dof model; its details are in the work queue, Item notes.
Open questions: Q356, Q357, SUB-Q002, Q323; G5 and G6 done-when (Q260 B).
Waiting on the user: card #4, about 30 min of looks (T008 and the pictures); when to release (card #5); three leftover `.slx.r2019b` files on the delete list (`Project_VDClass\delete_ready.txt`).
Waiting on other repos: W102 (DebugTools), W104 (_Kit), W034 (VDCore, its W152), W004 (RepoCensus). Templates_2026_12_22 and PlotRoad's newest release are not taken here yet (card #5).
Commit message ready: none pending.
Context not carried over: the chat was compacted several times; the decisions are in D241 to D277. Nothing else known to be missing.

## Rules that bite (CLAUDE.md has the words)
- No merge request before Sean has seen and approved a demo item for every change (D269, L036). Demos: solid lines only, one color per thing, settings shown in every step (L037). "Lag" only for a pure delay (L038).
- A mechanism changed in some models becomes a W-item for the others in the same turn (L035).

## How the checks run (all in `Project_VDClass\scratch`)
- Full suite in five MATLABs side by side: `claudeRun_suite_demos1..3.m`, `claudeRun_suite_others1..2.m` (logs `suite_*.txt`), about 6 min. Five old tests fail, all in `Functions/DEPRECATED` (card #3). Menu case 14 needs case 13: `claudeRun_cases13and14.m`.
- Off means unchanged: `claudeRun_W131_fingerprint.m` (13 solver runs) and `claudeRun_W131_compareA/B.m` (five MATLAB vs Simulink comparisons).
- A demo's panels: `claudeRun_W109_panelCheck('<script>')`; its limit is 6 GB of memory, 8 GB for the Simulink demo.
- Three demos and the work-zone and tuning demos load stored results (`Data/demoData_*.mat`); `demoRecompute = true` first computes them again. A changed vehicle file rebuilds them, and they must then be committed.
- Models that read the base workspace run from a script's top level, not inside a function. Python is not installed here; Perl (Git Bash) is.

## Worth knowing
- Estimated, not from data: the brush friction's exponent and speed scale, the Magic Formula's q1, the friction peak 1.15, the ABS thresholds, the relaxation length, the friction map's sensor error. Nothing has been compared with measured tire data.
- The thesis PDF in `LargeData/References/` is git-ignored; the repo is public: never commit it.
- The release note of VDClass_2026_12_21 on GitHub says "(Svendenius, 2007)"; Sean can change it to 2003.
- `sfcn_estimateFrictionForce` and `..._Bicycle` are called by no model any more (card #3).
