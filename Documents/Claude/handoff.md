# Handoff — 2026-12-06 04:22 ET
Was doing: Sean's offline list (03:51: "Please continue with the hidden demos until done. Please stage remainder in one commit so that they can be finished without my inputs"). Branch `sean-claude/2026-12-04-demo-flow`. Done since `c60aee8`, all uncommitted, one commit note:
- W033: tires demo (option 9, test 20012) and assessment demo (option 11, test 20013).
- W050: steeringControllers, brakeAndSwerve, lowFrictionPatch and maneuverEnvelopes reworked to one story figure each. Numbers match the old scripts.
- W011: read-only survey of the old code: `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W011_oldCodeSurvey_summary.md`.
- Evidence: `claudeRun_W033_tests` PASS 35.7 s, the menu stand-in PASS, vehicle file unchanged. Each reworked demo was run hidden and its figure viewed: `scratch\W033c_<script>.png`.

Files touched (uncommitted):
- `script_demo_VD_tires.m`, `script_demo_VD_assessment.m` (new)
- `script_demo_VD_steeringControllers.m`, `script_demo_VD_brakeAndSwerve.m`, `script_demo_VD_lowFrictionPatch.m`, `script_demo_VD_maneuverEnvelopes.m`
- `Functions/Demos/fcn_VD_demoRunExample.m`, `Functions/Demos/script_test_fcn_VD_demoRunExample.m`
- `Documents/Documentation_VDClass_DemoFlow.md`, `Documents/Claude/work_queue.md`, `Documents/Claude/handoff.md`

Running now: nothing

Next step:
1. Sean commits with `C:\Users\snb10\Desktop\Claude\Project_VDClass\commits\VDClass\commit_message_VDClass_2026_12_06_0422_PASTE_THIS.txt`.
2. Sean looks at the four reworked demos (W050 closes then). Menu options 4, 10, 12, 13, or the PNGs.
3. Then W051: the `AxesHandle` option for `fcn_VD_plot*`. List every caller first. After that, the plotting demo (option 15).
4. Then W052: `script_simulateFrictionUtilization.m` calls old names.
5. Then W008: the dt7dof driver-controller map (read only; not reached tonight).

Open questions:
- Q075: branch mode (asked in the chat as "Q028"; the work queue has the options).
- Q023, Q024, Q025: design notes, not urgent.

Waiting on the user:
- Sean's look at the reworked demos and at menu options 1, 2, 3, 6, 8, 9, 11.
- After Sean's DONE EDITING of `Documents/Documentation_VDClass_DemoBrakeAndSwerve.md` and `Documentation_VDClass_DemoLowFrictionPatch.md`: Claude updates their step and figure descriptions.
- His OK to add the VDClass_baseline folder line (D002).

Gotchas found this session:
- In `matlab -batch`, resizing a figure after it is drawn does not reach `exportgraphics`. `claudeRun_W033c_demo` now sets `DefaultFigurePosition` (1000 x 720) before the demo runs. Earlier PNGs of brakeAndSwerve, lowFrictionPatch and maneuverEnvelopes were drawn at the default 703 x 423, which is smaller than what a user sees.
- Story text in a tile is in points and does not shrink with the figure. Keep lines under about 120 characters, and give the story strip about 9 lines of height.
- `fcn_INTERNAL_tellStory` prints only the newest line. When two lines are added, call it after each one (0 pause for the first).
- Chat question IDs must come from the ledger. Q026–Q028 collided with old IDs and were renumbered to Q073–Q075.

Commit message ready: `C:\Users\snb10\Desktop\Claude\Project_VDClass\commits\VDClass\commit_message_VDClass_2026_12_06_0422_PASTE_THIS.txt`. The old 00:37 note (already committed as `c60aee8`) goes to the Recycle Bin: `C:\Users\snb10\Desktop\Claude\Project_VDClass\commits\VDClass\commit_message_VDClass_2026_12_06_0037_PASTE_THIS.txt`.

Context not carried over: the earlier part of tonight's session was compacted. This handoff is from Claude's summary, the files and the test output; nothing known is missing.
