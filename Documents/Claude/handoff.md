# Handoff — 2026-12-07 00:57 ET
Was doing: menu item 4 (D073) became two demos, the core of the homework (Sean 00:47: "These 2 we just finished are the core for the homework, so let's commit now so that the VDCore agent can get that homework ready"). Branch `sean-claude/2026-12-04-demo-flow`. Sean's computer is about to hard-reboot (00:47 ASIDE); stopped after the commit note.

Done this session (all uncommitted, one commit note):
- W053 scout (scratch only): four high-speed cases; Sean picked C2b (D075): 45 m lane change at 25 m/s, dt7dof, mu 0.75.
- W054 Workflow 3a, `script_demo_VD_trackOneSetting.m` (menu 4, test 20014): one setting (look-ahead 0.75 s, gain 10^-1.25), animated with the stick figure and a grey body outline, six assertion-evidence steps; peak error 0.438 m, peak rate 5.61 deg/s.
- W055 Workflow 3b, `script_demo_VD_tuneLookAhead.m` (menu 5, test 20015): 65 settings searched live (26 s), seven steps in Sean's words (D078), zones, traces, point-origin box, Pareto front; legend top right throughout (D081), look-ahead as time and distance (D080).
- Both hold 25 m/s by a planned drive torque (`fcn_INTERNAL_holdSpeed`, a copy in each: W058 moves it to the library).
- `Images/tuneLookAheadController.gif` (3.1 MB) for the README; made from the scout data by `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\claudeRun_W055_story.m`; the README does not link it yet.
- The old controller demo (`script_demo_VD_steeringControllers.m`) is off the menu, file kept (W059: Sean decides).
- Evidence: `matlab -batch "claudeRun_W033_tests"` (scratch) at 00:55: PASS 59.6 s script_test_fcn_VD_demoRunExample (20014, 20015 included; 3a's run equals 3b's grid point to 1E-6), PASS mock menu (15 options; 4 and 5 are 3a and 3b), PASS vehicle file unchanged. The repo versions were not viewed as pictures; the scratch prototypes (same drawing code) were, step by step, by Sean.

Files touched (uncommitted):
- New: `script_demo_VD_trackOneSetting.m`, `script_demo_VD_tuneLookAhead.m`, `Images/tuneLookAheadController.gif`
- Changed: `Functions/Demos/fcn_VD_demoRunExample.m`, `Functions/Demos/script_test_fcn_VD_demoRunExample.m`, `script_demo_VD.m` (history), `script_demo_VD_workflowClosedLoop.m` (points to 3a/3b), `Documents/Claude/decisions.md` (D075 to D081), `Documents/Claude/work_queue.md`, `Documents/Claude/handoff.md`

Running now: nothing

Next step:
1. Sean commits with `C:\Users\snb10\Desktop\Claude\Project_VDClass\commits\VDClass\commit_message_VDClass_2026_12_07_0057_PASTE_THIS.txt` (also in the chat as one block, L002).
2. The VDCore session builds the homework on Workflow 3a/3b (W056's ideas: switch controllers, drop or add a limit, speed and friction changes).
3. Then: W058 (speed hold into the library), the README section with the GIF, W059.
4. Then the older list: W051 (`AxesHandle` for `fcn_VD_plot*`), plotting demo, W052, W008.

Open questions:
- Q075: branch mode.
- Q023, Q024, Q025: design notes, not urgent.

Waiting on the user:
- Sean's look at the reworked demos (options 10, 12, 13 in the old numbering: now brakeAndSwerve 10, lowFrictionPatch 12, maneuverEnvelopes 13).
- DONE EDITING for `Documents/Documentation_VDClass_DemoBrakeAndSwerve.md` and `Documentation_VDClass_DemoLowFrictionPatch.md`.
- W059 (the old controller demo's fate).

Gotchas found this session:
- dt7dof has no speed controller: a coasting run loses about 2 m/s in this lane change. Planned torque from the coasting run's slowing holds it within 0.2 m/s in one more run; adding a proportional pull each pass made it oscillate (25 to 40 m/s).
- `fcn_VD_plotStickFigure2DOFBicycleModel` needs fields `a`, `b` and a COLUMN `[front; rear]` steering (W057).
- `set(handles, {'XData','YData'}, N x 2 cell)` sets several lines in one call.
- Title lines: about 10.6 pixels per character at 17 pt bold; 122 characters fit a 1400-pixel figure.
- The assertion-evidence PDF (Sean's link, D078) could not be read: the fetch gave raw binary and the saved copy is in a denied folder.

Context not carried over: the start of this session was compacted; this handoff is from the files, the tests and the chat since.
