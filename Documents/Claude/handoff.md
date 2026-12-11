# Handoff — 2026-12-08 01:51 ET
Update 2026-12-11 3:49 AM: W006 finished on the same branch (states read by name in demos, solvers, tests, controllers; pushed through `625d53e`). Also done since 3:20: W013 (release-copy exporter), W010's actuator (wiring waits on Sean's OK), W004 sent to DebugTools. W069 retagged Sean light (waits on W066 step 4). MRG003 still for the morning.
Update 2026-12-11 3:20 AM (overnight batch, Sean 2:38 AM: unattended items, one large merge in the morning): on `claude/2026-12-11-tire-load`, pushed through `7fec0ed`: B002/B003/B004 fixed, W080, W082 (16 demo explanation docs), W045, W066 step 3 (dt7dof closed loop = Simulink to 1E-10), W094 (`.gitattributes` for AnimateCar3D's request; its receipt gets Done with the next release's name), W001 (8 Simulink tests real). For Sean in the morning: MRG003 and a release (W094); routes for W052, W066 (missing `sfcn_estimateFrictionForce`; what the current RK4s should match); W093's look; B005's Prius value.
Update 2026-12-11 2:21 AM: Sean merged MRG002 (PR #9, `3e894dd`) and released VDClass_2026_12_11 (first release since VDClass_2026_11_13d). W091 closed; receipt to AnimateCar3D has Done. Claude's branch is now `claude/2026-12-11-tire-load`. Next: Sean's detail items, then W092 (THINK on the load-sensitive tire).
Update 2026-12-11 1:30 AM: W091 (AnimateCar3D's body pitch/roll helper, D127) built and tested on `claude/2026-12-10-tire-load` in `Functions/BodyMotion/`; waits on Sean's merge and a release, then the receipt to AnimateCar3D gets Done.
Update 2026-12-10 11:55 PM: Sean merged `claude/2026-12-09-tires` into `main` (MRG001, PR #8, `e745265`; equal to the branch tip `120782e`). Claude's working branch is now `claude/2026-12-10-tire-load` (from `origin/main`, branch mode). Paused: the THINK round on a load-sensitive tire (D126, Q136 C). Not built yet: the W076 menu demo.
Update 2026-12-08 04:50: on `claude/2026-12-08-demos`, done and tested since `c970699`: W063 (`fcn_VD_controllerDriverSpeedProportionalIntegral`), W041 (`Model="st2dof"` in the capability function), W049 (`fcn_VD_maneuverEnvelopesNoManeuverZone`; its design-note section waits for DONE EDITING), W008 (`Documentation_VDClass_dt7dofControllerMap.md`). W064 stopped at Q094 (callers and proposed names in scratch `W064\W064_callers_and_renames.md`: VDCore not readable from here; the st2dof Simulink closed loop takes the controller's name as text). Next: W005, W006, W010, W056 draft, W045, W031. Open for Sean: Q094 (W064 renames), Q095 (W052 move or fix), Q096 (W061 as a menu demo), Q089.
Update 2026-12-08 04:36: D086 batch (Sean's offline tick-lists) under way on `claude/2026-12-08-demos`. Committed `c970699`: W051 (plot functions take an axes; `script_demo_VD_plotting`; every menu item built), W057 (stick figure), W062 (GIF), B006 (brush aligning moment with per-wheel patch length) and the queue/decisions. W061 study is in scratch only (`W061\W061_workZoneGravel.md`). Next in the batch: W063 PI speed controller, then W064, W041, W049, W008, W005, W006, W010, W056 draft, W045, W031. Open for Sean: Q089; W052 (move the friction-utilization script?); whether W061 becomes a menu demo.
Update 2026-12-08 03:41: Sean merged the demo-flow branch into `main` (PR #5, `ca1f7c2`). Claude's working branch is now `claude/2026-12-08-demos` (from `origin/main`, branch mode). Staged offline tick-lists Q090–Q093 await Sean's ticks.

Was doing: W058 (speed keeping as driver controllers) and the Assessment folder move, both DONE and tested, uncommitted; Sean asked for a handoff at 01:51 (session restart). Branch `sean-claude/2026-12-04-demo-flow`.

Done this session (2026-12-07 21:29 to 2026-12-08 01:51):
- README section "Tuning a controller: the trade-off plane" with `Images/tuneLookAheadController.gif` (Sean 22:54: "README is most important").
- Controller organization decided (D082, D083, D084): driver controllers in `Functions/ControllersDriver/` (`fcn_VD_controllerDriver<Speed|Path>...`), subsystem controllers in `Functions/ControllersSubsystem/` (`fcn_VD_controllerSubsystem<ABS|Steering>...`, fine-scale model and coarse approximations side by side), one model option per input channel (`SteeringController`, `TorqueController`), limits from vehicle parameters; names within 63 characters; "Speed" not "Cruise".
- Built: `fcn_VD_controllerDriverSpeedPlannedTorque` (today's demos' planned torque, bit-for-bit the same numbers) and `fcn_VD_controllerDriverSpeedProportional` (P law of the old `fcn_VD_dt7dofVelocityController`, limits from the vehicle: gain m·Re/2 s, drive power from EnginePeakHorsepower, brake 1 g; "defaults" call), each with its test; option `TorqueController` in `fcn_VD_dt7dofRK4` and `fcn_VD_st5dofRK4`; Workflow 3a/3b use the library.
- Moved (git mv, names unchanged): assessSignal, driverAssessment, errorAssessment, inputAssessment, pathTrackingError (+ tests) to `Functions/Assessment/`.
- Evidence: scratch `claudeRun_W058_tests` (12 scripts: both new tests, dt7dof, st5dof, 5 assessment, evaluate/tune, demoRunExample): 10 PASS; 2 FAIL on Claude's guessed 0.3 m/s limit (a P controller settles 0.52 m/s short, = drag torque / gain); asserts changed to that law; `claudeRun_W058_retest`: both PASS. Workflow 3a unchanged: 0.437609 m, 5.6145 deg/s. Vehicle file unchanged.

Files touched (uncommitted): `README.md`; `script_demo_VD_trackOneSetting.m`, `script_demo_VD_tuneLookAhead.m`; `Functions/ControllersDriver/` (4 new files); `Functions/dt7dof_MATLAB/fcn_VD_dt7dofRK4.m` + test; `Functions/st5dof_MATLAB/fcn_VD_st5dofRK4.m` + test; `Functions/Assessment/` (10 files moved from `Functions/Controllers/`, staged by git mv); `Documents/Claude/decisions.md` (D082–D085), `work_queue.md`, `handoff.md`.

Running now: nothing

Next step:
1. Sean commits with `C:\Users\snb10\Desktop\Claude\Project_VDClass\commits\VDClass\commit_message_VDClass_2026_12_08_0151_PASTE_THIS.txt` (also in the chat as one block, L002). "Commit everything changed" (L009).
2. Tidy `work_queue.md`: about 13 finished items still sit under Now/Next (W019 "Now" is from 12-03; W025–W029, W035, W040, W042, W043, W045, W047, W048, W053–W055): move them to Done. Sean was told at 22:50 this would happen.
3. Q082 (redraw the README GIF from the finished demo): Claude's 00:06 view is that B (after W058) is now natural, and W058 is done, so the redraw can go ahead once Sean answers.
4. Then: W056 (homework request to VDCore through the shared Requests folder, KIT-D052, skill change-requests), W051, plotting demo, W052, W008. Path following moves to `ControllersDriver` later (callers listed first, VDCore's HW1 included; DEPRECATED wrappers per D066).

Open questions: Q082 (GIF redraw), Q075 (branch mode), Q023–Q025 (design notes, not urgent).
Waiting on the user: Q082, W059 (old controller demo: keep / Archive / remove), a look at demos 10, 12, 13 (W050), DONE EDITING for the design files (DemoBrakeAndSwerve, DemoLowFrictionPatch, DemoFlow, and old names in TireModels, RoadSurface, ThinkReversedFlow), Q075. W060 (Templates change request) is held until Sean says the mailbox system is ready (D085). No requests out or in waiting (start-up hook: "Nothing new").

Gotchas found this session:
- A P speed controller settles below its target by (steady torque)/gain: 0.52 m/s at 25 m/s for the Prius with the default 2 s time constant. A PI version would remove it (TO-DO in the function).
- `git mv` needs the destination folder to exist (made with mkdir, one prompt).
- `fcn_VD_getTestTolerances` says "First write (W058)" (2026-12-02): that is VDCore's W058, from before VDClass's own IDs; not this W058.
- L012 (move commit notes into `Committed\`) conflicts with the newer global rule (leave used PASTE_THIS files where they are); the global rule is followed; the weekly review settles it.

Commit message ready: `C:\Users\snb10\Desktop\Claude\Project_VDClass\commits\VDClass\commit_message_VDClass_2026_12_08_0151_PASTE_THIS.txt`

Context not carried over: the start of the 12-07 evening session was compacted; this handoff is from the files, the test output and the chat since. None known missing.
