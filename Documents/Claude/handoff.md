# Handoff — 2026-12-19 00:13 ET
Was doing: a card review at Sean's request (00:11), before a session restart (Sean saw context drift: rules missed and not caught). All work of 2026-12-17/18 is merged into `main`; the cards in `work_queue.md` are updated; this record is on `claude/2026-12-19-records`.
Files touched (uncommitted): none after this record's commit.
Running now: nothing. No other sessions (the two sub-sessions of 2026-12-17 were archived 2026-12-19 12:22 AM, L031).
Next step: card #1 (W132): run the work-zone demo hidden, update `Documentation_VDClass_DemoWorkZoneGravel.md` and its explanation (the numbers toward the cones and on the patch, marked "not yet rerun") and redraw `Images/DemoExplanation_WorkZoneGravel_lastPanel.png` (it still shades tapers below 25 m; the demo now shades below 30 m). Then card #2: rerun `script_compare_tireModelsToAnchors` with the D209 anchors and update `Documentation_VDClass_TireAnchors.md` (its tables and pictures still show the old 10.2 / 14.2 anchors).
Open questions: none from Claude. Goals G1, G2, G6 still "(draft)" (D154).
Waiting on the user: B005 (which Prius weight split is right); DONE EDITING for older design files (listed in the work queue); Templates request W060 held on Sean's word.
Waiting on other repos: REQ_VDClass_W112 (Templates, navigator limits), REQ_VDClass_W034 (VDCore, C2 wording); no receipts yet.
Commit message ready: none pending (all used).
Context not carried over: none known.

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
