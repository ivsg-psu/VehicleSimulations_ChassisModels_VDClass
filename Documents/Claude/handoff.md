# Handoff — 2026-12-19 02:54 ET
Was doing: the unattended batch of 2026-12-19 (Sean's GO, 2:09 AM; D217 to D222). Done on branch `claude/2026-12-19-batch` (pushed; merge request in the review sheet): card #2 (tire anchors settled, D217) with B005 (Prius file re-saved); card #1 (W132, work-zone and tire documents rerun, a new cone finding); card #4's W129 (InputSampling="stage", MATLAB = Simulink to 3E-13 with steering), W133 (all 124 baseline tests still pass), W018 part 1 (Sean's wrong-wheel test). Held: W018's reorder, for Q268 (`Documentation_VDClass_WheelOrderC5.md`).
Review sheet for Sean: `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\batch_review_2026-12-19.md`.
Files touched (uncommitted): none after the records commit.
Running now: nothing after the demo-menu test (started 2:55 AM).
Next step: Sean's review (T008, Q268, the two pictures), then the merge; then W018 by Q268's answer.
Open questions: Q268 (W018's way). G5 and G6 done-when wording is Sean's (Q260 B).
Waiting on the user: T008, Q268, the merge of `claude/2026-12-19-batch`; W060 held on Sean's word.
Waiting on other repos: REQ_VDClass_W112 (Templates, navigator limits), REQ_VDClass_W034 (VDCore, C2 wording); no receipts yet.
Commit message ready: none pending (all used).
Context not carried over: none known.
Lessons this batch (for the next session): Claude's panel check (`scratch\claudeRun_W109_panelCheck.m`) removes every path entry outside the repo, so a runner that calls it twice must add the scratch folder back before each call. Demos that store their runs key them on the whole vehicle structure, so any re-save of the Prius file rebuilds `Data/demoData_*.mat` (the runs came out identical this time).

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
