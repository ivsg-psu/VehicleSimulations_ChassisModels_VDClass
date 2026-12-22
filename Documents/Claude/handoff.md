# Handoff — 2026-12-22 05:48 ET
Was doing: the Tires demo and three tire-library fixes (D243 to D249): merged by Sean as PR #28 (2026-12-22 5:43 AM) and released as VDClass_2026_12_21. Nothing is half done.
Branch now: `claude/2026-12-22-records` (this handoff and the cards only, from the merged main). New work starts from `origin/main` on its own branch, or from this one if it is not merged yet.
Files touched (uncommitted): none.
Running now: nothing.
Next step: Sean reviews card #3 stage 1 (W010, steering lag; details just below); then stage 2 (W131, relaxation length) and its demo. Sean may name another batch first.
Open questions: SUB-Q001 to SUB-Q003 (below). G5 and G6 done-when wording is Sean's (Q260 B).
Waiting on the user: the W010 review; card #1 LA3 to LA5 (work zone); card #2 T008 (LA6 to LA11, tire plots, redrawn); older looks in the work queue; W060 held on Sean's word.
Waiting on other repos: REQ_VDClass_W112 (Templates, no receipt); REQ_VDClass_W034 (VDCore took it as W152); W102 (DebugTools), W104 (_Kit).
Commit message ready: none pending (all used).
Context not carried over: the 2026-12-21 chat was compacted twice; the decisions are in D241 to D249. Nothing else known to be missing.

## W010, the steering lag: what the next session needs
- Built and tested by its own session on `claude/2026-12-21-subsystems-0fd909` (commit 728fabd, pushed, worktree still in place). Its results are that session's report; not re-checked here.
- **It was cut before PR #28.** Both changed `script_demo_VD.m`, `fcn_VD_demoRunExample.m` and its test, `work_queue.md` and `handoff.md`, so expect conflicts. Claude may not merge or rebase: re-apply the change on a fresh branch from `origin/main` (git-workflow section 3 step 6), keep main's copies of the records files, move its release note under a new release, and rerun its tests plus the st5dof and dt7dof tests (PR #28 changed their brush force code).
- To review: `Documentation_VDClass_SteeringSubsystem.md` ("Review now") and the demo `script_demo_VD_steeringLag` (menu's last item), both only on that branch.
- SUB-Q001: `fcn_VD_st2dofClosedLoopControllerRK4` lacks the option. (A, recommended) add it, so a driver can be tuned with the lag in the loop; (B) leave it.
- SUB-Q002: with a long-look-ahead driver a small lag first lowers the peak error (0.29 m with none, 0.10 m at 0.3 s, diverging by 0.6 s). (A, recommended) leave it in the docs; (B) add panels; (C) a later demo.
- SUB-Q003: the Simulink models have no actuator (L032). (A, recommended) a W-item for later; (B) MATLAB only, said in the README.

## The Svendenius thesis PDF (D247, D249)
- Not on GitHub (checked 2026-12-22). `Documents/References/` is gone from Sean's working folder: the PDF is in a git stash made on `claude/2026-12-21-tires-demo`. **Don't delete that local branch or its stash unless the other copy is safe:** `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\svendenius_download\svendenius_lup_8840416.pdf`.
- An untracked file there is stashed or offered for commit at every branch change. Open for Sean: a permanent home that git ignores (`LargeData/`, or a `.gitignore` line for `Documents/References/`).

## Not verified in the 2026-12-21 work
- The `script_compare_*_MATvsSIM` scripts were not rerun after the brush force code changed (every vehicle file has friction_ratio 1, so results should not move).
- The Magic Formula's combined-slip rule (D248) is a simplification, not compared with tire data.
- `Documentation_VDClass_TireAnchors.md` section 5 still shows the one-friction brush (its change log says so).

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
