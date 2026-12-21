# Handoff — 2026-12-20 22:03 ET
Was doing: nothing open. Today W018 (dt7dof wheels in README C5 order, 6 shared Simulink Subsystem References, PR #25) and W137 (every Simulink wrapper closes a stale loaded model, `fcn_VD_reloadIfStale`, PR #26) were merged, and Sean made the release **VDClass_2026_12_20** (notes cut by PR #27, D135).
Branch now: `claude/2026-12-20-records2` (records only: cards, receipts, this handoff); pushed; a records commit, no merge request needed until the next code batch.
Files touched (uncommitted): none after the records commit.
Running now: nothing.
Next step: Sean picks the next card. Claude's ready work: card #6 W097 (make `fcn_VD_plotDriveOnMap` a thin wrapper of PlotRoad's `fcn_plotRoad_plotDriveOnMap`, PlotRoad_v2026_12_20; the option map is in `C:\Users\snb10\Desktop\Claude\Requests\VDClass\RCPT_PlotRoad_for_VDClass_W097.md`; compare VDClass's AxesMode layout first), or card #4 W135 (a plan first: Simulink parameters and inputs set at every call, for Sean's agreement).
Open questions: none. G5 and G6 done-when wording is Sean's (Q260 B).
Waiting on the user: card #1 (a glance at two redrawn demo pictures and the work-zone finding), card #2 T008 (tire plots); W060 held on Sean's word.
Waiting on other repos: REQ_VDClass_W112 (Templates, no receipt, 3 days); REQ_VDClass_W034 (VDCore took it as W152; waits for Sean's go-ahead in VDCore's chat). Closed today: W136 (VDCore: no dt7dof callers), W097's PlotRoad part (Done, PlotRoad_v2026_12_19). PlotRoad's notice REQ_PlotRoad_W036 answered (receipt: VDClass does not call its drawing yet).
Commit message ready: none pending (all used).
Context not carried over: none known.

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
