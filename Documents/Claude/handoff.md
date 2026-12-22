# Handoff — 2026-12-22 08:57 ET
Was doing: Sean's clean-up batch (D250 to D256, W141): on `main`, merged by Sean as c8fa924 (MRG011). Records updated for a session restart.
Files touched (uncommitted): none.
Running now: nothing.
Next step: ask Sean Q327 (still open): the runtime panel in the Tires demo (W143). If Sean says yes: (1) make `fcn_VD_tireBrush` solve its static friction once, not at every call (about three quarters of a call's time), with the same forces; (2) a mockup of the panel for Sean first, then the panel, just before the summary. Start from `scratch\claudeRun_runtimes.m`; its equations-alone code is not yet checked against the library, so check it before its numbers go on screen. Otherwise card #3 stage 2 (W131, relaxation length), after Sean's review of stage 1. New branches start from `origin/main`.
Open questions: Q327, Q325 (W142, the friction estimators), Q323, SUB-Q001 to SUB-Q003 (work queue, "Waiting on the user"). G5 and G6 done-when (Q260 B).
Waiting on the user: whether to make a release (its notes are cut first, D135); the stage 1 review (steering lag demo, the menu's last item); card #1 LA3 to LA5 (work zone); card #2 T008; older looks in the work queue; W060 held on Sean's word.
Waiting on other repos: REQ_VDClass_W112 (Templates, no receipt); REQ_VDClass_W034 (VDCore took it as W152); W102 (DebugTools), W104 (_Kit).
Commit message ready: none pending.
Context not carried over: the chat was compacted several times; the decisions are in D241 to D256. Nothing else known to be missing.

## State of the 2026-12-22 batch
- W141: the aligning moment takes the wheel slip in both MATLAB functions (optional fifth input) and the four Simulink blocks; blocks match MATLAB to 1E-13 N-m. Scripts: `scratch\claudeRun_simMoment.m`, `claudeRun_mfVsBrush.m`, `claudeRun_estimatorBias.m`. Model tests that read the base workspace must run from a script's top level (`claudeRun_simTopA.m`, `B`), not inside a function.
- Full suite in parallel parts: only the five older failures (2DOFBicycleModelRK4, bicycle2dofModel, derivatives2DOFBicycleModelStateSpace, rotateReachabilityTree, wheelVelocitiesBicycleModel). Menu-test case 14 needs case 13's variables: run them together (`scratch\claudeRun_cases13and14.m`); the splitter reports a false failure.
- The five MATLAB vs Simulink comparisons that involve the changed code or solvers agree within 1E-6.
- Estimated, not from data: the brush friction's exponent and speed scale, the Magic Formula's q1. Neither model has been compared with tire data.
- Two demos (look-ahead tuning, work zone gravel) store the vehicle they ran with: when a value in the vehicle file changes, they rebuild `Data/demoData_*.mat`, which must then be committed.
- Section 5 of `Documentation_VDClass_TireAnchors.md` still has the older one-friction brush figure (it says so).
- The thesis PDF: `LargeData/References/` (git-ignored; public repo, never commit it). It is the 2003 licentiate thesis. An old stash on `claude/2026-12-21-tires-demo` holds only another copy; Sean may discard it.
- The GitHub release note of VDClass_2026_12_21 says "(Svendenius, 2007)"; Sean can change it to 2003.
- `claude/2026-12-21-subsystems-0fd909` (728fabd) is fully re-applied here; its worktree can go now.

## What happened 2026-12-21 (details in decisions D241 to D249)
- Card #3 runs in three stages, each with a demo and Sean's review (D241); the ABS form and two new Someday cards, #8 and #9 (D242).
- The full suite runs in five MATLABs side by side: `Project_VDClass\scratch\claudeRun_suite_demos1..3.m` and `claudeRun_suite_others1..2.m` (logs `suite_*.txt`). Five old tests fail, as before this branch (`2DOFBicycleModelRK4`, `bicycle2dofModel`, `derivatives2DOFBicycleModelStateSpace`, `rotateReachabilityTree`, `wheelVelocitiesBicycleModel`).
- Every demo panel must read at 760x720 px (L034).

## What happened 2026-12-20 (details in decisions D224 to D240)
- W018 done in six stages; Sean rewired part models 1 to 3 by hand, then chose shared Subsystem References (D229 to D231); where copies disagreed the shared file follows MATLAB (L032, D233 to D235). R2025b format is fine (D237).
- Demo 7 panel 6 showed MATLAB vs Simulink 8 apart in Sean's MATLAB: the pre-W018 `mdl_VD_dt7dofModel` was still loaded in memory (reproduced exactly: `Project_VDClass\scratch\claudeRun_W018_staleModel.m`). Fix: W137, `fcn_VD_reloadIfStale` compares the loaded model's LastModifiedDate with the save time inside the .slx (ModelVersion does not work for older-format files; D239). Lesson L033 (Sean): demos exist to catch breakage after a fix, so hidden stale state is particularly troublesome.
- Demo 7 stays a visual check; no test asserts its panels (D240).
- Found: Windows refuses writes into a loaded model's file but allows a new file renamed over it (how git updates), which is how a stale copy arises.
- The demo history had no entries for the merges of Dec 17 to 19 (D135 lapsed); a 2026_12_19 entry was written from the merge messages at the release.

## What happened 2026-12-17/18 (for orientation; details in decisions D177 to D211)
- Cards became themes (D192, D194); the ranking rule (D195): broken code others see, blocking, the next step of work just done, new.
- Tires: one family of five models held to physics anchors (D197 to D205); the anchors moved (D209) and the Prius file now has cornering coefficients 8 / 11 per rad for the whole vehicle (D210), with every quoted number updated (README B, work zone, steering tuning).
- Friction: per-wheel estimator and real tests (D207); station-transverse friction grid stGrid (D208, Sean's Q247: st, not XY, for memory).
- Simulink models read the grade along the road (W115); the code follows README C2's signs (W130, D211; runs bit for bit unchanged).
- Demo 8 as panels (W110); demo 9's stepped parameter window (W127, D185, T007), with the vehicle-field template in its own function.
- New rule L030 (Sean): demo updates move in sync with feature updates; a merge request names its demo changes.

## Gotchas found this session (rules Claude missed; for the next session to watch)
- Q244 was given twice (a question ID reused). The ledger had not been bumped after Q245/Q246; read the ledger line before every new ID.
- A placeholder time ("12:0x") was written into decisions.md; the kit hook caught it. Read the clock in the step just before writing a time.
- A stray `python -` command ran while editing a demo script (it read nothing and changed nothing). Python asks every time and is only for when MATLAB and Claude's tools cannot do the job.
- The overnight run of 2026-12-18 never happened: MATLAB started 8 hours late (the computer likely slept). Do not report unattended work as running without a start line in its log.
- Status footers said "6 older items" from habit; count them from the work queue instead.
- Claude first planned the friction grid in XY on its own assumption, against D069 (friction follows the road in st); Sean caught it. Check the design doc before choosing coordinates.
- Claude's Q248 options were both physically impossible (a tire curve lies below its starting slope); found only after Sean answered. Check an option's arithmetic before offering it.
- Demo 9 already opening the new window was buried in a long message; Sean did not know (L030 now asks merge requests to name demo changes on their own line).
- Every merge request carries its copy/paste merge box (summary line first), records-only branches included; the 2026-12-19 records branch was first offered without one (Sean caught it).
- Git: `git merge` and `git switch -c` without `--no-track` are denied; branches start with `git switch --no-track -c claude/<date>-<topic> origin/main`; merging is Sean's.
