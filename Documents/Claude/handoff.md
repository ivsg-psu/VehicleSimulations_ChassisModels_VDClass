# Handoff — 2026-12-20 02:15 ET
Was doing: W018 (card #4), the full wheel reorder to FL RL RR FR, MATLAB and Simulink: **complete**, all six stages (D224), on branch `claude/2026-12-19-W018-reorder`, pushed. Stage 5 turned the dt7dof Simulink subsystems into six shared Subsystem Reference files `Functions/dt7dof_Simulink/sub_VD_dt7dof*.slx` (D229 to D235); Simulink choices follow the MATLAB functions (L032, in `CLAUDE.md`). Summary: `Documents/Documentation_VDClass_WheelOrderC5.md` sections 1, 5, 6.
Branch now: `claude/2026-12-19-W018-reorder`, waiting for Sean's review and merge; then a release (notes cut from `script_demo_VD.m`, D135).
Files touched (uncommitted): none after the stage-6 commit.
Running now: nothing.
Next step: Sean merges; Claude then starts the next card's work. Later (not urgent): W135, the dt7dof Simulink models' parameters and test inputs as variables and external inputs (D227).
Open questions: none. G5 and G6 done-when wording is Sean's (Q260 B).
W018 merged by Sean (d0de5fa, #25); R2025b format fine (D237); PlotRoad's drive needs no posted-limit version (D238). Next session first: cut the release notes from `script_demo_VD.m` into `Documents/Documentation_VDClass_ReleaseNotes.md` (D135), merge, then ask for the release with the notes box.
Waiting on the user: T008 (tire plots) and a glance at the two redrawn demo pictures; W060 held on Sean's word.
Waiting on other repos: REQ_VDClass_W112 (Templates), REQ_VDClass_W034 and REQ_VDClass_W136 (VDCore: C2 wording; dt7dof's new wheel order); no receipts yet. PlotRoad's REQ_PlotRoad_W033 answered (W134, Done).
Commit message ready: none pending (all used).
Scratch tools for the Simulink models (in `Project_VDClass\scratch\`): `claudeRun_W018_buildShared.m` (makes and swaps the shared files on copies), `claudeRun_W018_allCheck.m` (all 10 models against the old-wiring baselines), `claudeRun_W018_fingerprint.m` and `...Diff.m` (copy survey), `claudeRun_W018_frictionChase.m` (logs one estimator's signals, old vs new).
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
