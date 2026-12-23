# Work queue: VDClass
**ID ledger: next Q356 · S001 · W155 · D276 · T009 · B017 · L039 · R001**
<!-- Kit v0.9. The priorities are cards (skill session-handoff, cards.md); converted from the old High/Medium/Low list 2026-12-15 01:58. The start-up text stops at "## Item notes", so what a new session must see stays above it. Claude updates the ID ledger in the same edit that assigns an ID. -->
<!-- Tidied 2026-12-08 04:07 (D086, item 4.1): finished items moved to Done as one line each; the full text of every entry before the tidy is in git: `git show be7f241:Documents/Claude/work_queue.md`. W001–W025 came from VDCore's request of 2026-12-03 (KIT-D049); VDC-… IDs are VDCore references only. Stages (VDC-D096): 1 what works keeps working, 2 quality, 3 new quantity. Off = Claude alone; On = needs Sean. -->

## Goals
- **G1 Students and new users see, in the menu demos, how each vehicle model behaves and how it differs from the simpler one below it.** Done when: the animated model ladder plays from the menu with each model's stick figure, its GIF is in the README, the models are documented side by side, and Sean has judged the look.
- **G2 Every model, solver and tool in the library runs, is checked and is explained, and MATLAB and Simulink give the same answers.** Done when: every model has an asserted MATLAB = Simulink comparison, no placeholder tests are left, and the pieces that cannot run either work or are retired.
- **G3 Each tire model is cross-model consistent, physically justified, compared on one plot, and documented with its sources.** (Sean, 2026-12-15 3:31 AM, D154.) Done when (Claude's draft, carried over): every built tire model is on the template plot in the tire demo, each figure uses one tire in both directions, and Sean has judged it.
- **G4 The repo installs well as a core utility for use within other IVSG repos: clear layout and names, code organized clearly within the repo, unrelated code moved out of this repo to the other repos where it belongs.** Done when: the Template v1.4 rules are met, the old-code moves are applied, and all functions and scripts reside in clearly designated folders with supporting demonstration scripts, comparison scripts, and documentation. (Sean, 2026-12-15 3:31 AM, D154.)
- **G5 The repo has processes to stay tidy and responsive: shared release rules, internal mechanisms to rapidly respond to requests received, and an internal list of other repos that have or are likely to require coordination activities, documented in the README.** (Sean, 2026-12-15 3:31 AM, D154.) Done when: not set yet.
- **G6 The backward direction, the repo's core: maneuver envelopes, transforms and the plainly exposed Runge-Kutta solver take motion back to inputs, capability and points of no return, and are shown and explained.** (Sean chose to add this goal, Q174 A, 2026-12-15; wording Claude's.) Done when: not set yet.

## Names
- **The model ladder (rungs)**: VDClass's five vehicle models, simplest first: point mass, kinematic bicycle, st2dof, st5dof, dt7dof.
- **st2dof, st5dof, dt7dof**: single-track (bicycle) models with 2 or 5 degrees of freedom; a double-track (four-wheel) model with 7.
- **Stick figure**: the simple top-view drawing of a vehicle, suited to each model (`fcn_VD_plotVehicleStickFigure`, finished 2026-12-14).
- **C5 wheel order**: README guideline C5: per-wheel values listed FL RL RR FR (front left, rear left, rear right, front right).
- **RK4**: the repo's plainly written Runge-Kutta solvers in MATLAB, beside the Simulink models.
- **Brush, Magic Formula, Dugoff, LuGre**: tire models (force from slip); the Magic Formula is Pacejka's fitted curve, coded here in stages.
- **Requests folder, receipt**: `%USERPROFILE%\Desktop\Claude\Requests\`, the shared mailbox for change requests between repos; a receipt is the other repo's answer (Taken, Done, Declined).
- **LargeData**: the git-ignored folder for files never committed (here, tire references).
- **The menu**: the list of demos that `script_demo_VD.m` offers (`fcn_VD_demoRunExample`).

## Priorities
*As of: 2026-12-22 10:33. Card #1 (demos and their documents) closed, so every card moved up one rank; notes and decisions before this time use the old numbers (old #2 is #1, old #3 is #2, and so on). Theme cards (Sean, D191, Q230 A): a card is a theme of work; its What is 1 to 3 lines, its Next one line. The details of each W-item are in "Item notes", "The W-item listings" (search the W-ID). Order of work: broken code others see, then blocking, then the next step of work just done, then new (D195). Demos and their documents move with the features (L030).*

**Agents working now:** none (2026-12-22 20:38). MRG014 (ABS) is merged (180e9ae). W142 and W145 are built on `claude/2026-12-22-subsystems-close`; MRG015 is WITHDRAWN (D269) until Sean has approved every demo item: the steering-actuator and friction demos are approved (D272), W149 to W151 are built and wait for his review (D273).

### #1 Tire modeling: one family, physically justified, compared on one plot
*Done 2026-12-19 (unattended, D217): the anchor comparison rerun with D209's anchors; section 6's open questions all settled (the longitudinal coefficient per axle by the patch rule, 17.96 / 35.48; a smooth load corner; anchor 12, the moment's peak at a quarter of its zero crossing); B005 fixed in the same re-save of the Prius file. Branch `claude/2026-12-19-batch`, not merged.*
- **Status:** Waiting
- **Goal:** G3
- **What:** Sean's look at `Documentation_VDClass_TireAnchors.md` (section 4's three plots, section 6's settled choices); the card closes on his word.
- **Why:** the comparison is the tire card's deliverable.
- **Then:** card closes; Magic Formula hard and the LuGre forms stay Someday (D203).
- **Next by:** Sean
- **Next:** T008, a look at the plots and section 6 (about 15 min); the brush tire changed again on 2026-12-22 (D250, D251), so start with 6.5 and 6.9 to 6.11. The Tires demo is closed (Sean, D260).
- **Sean's part:** Light: about 15 min.
- **Waits on:** Sean's look (the branch was merged as PR #24, 2026-12-19)
- **Duration:** Sean 15 min
- **Can start:** now
- **As of:** 2026-12-22 07:08
- **ID:** W092, W076, W086, W085, W089, W079, W084, W077, W032, W023, W113

### #2 Subsystems: steering lag, ABS and actuators
- **Status:** Waiting
- **Goal:** G2
- **What:** three stages, each built, given a demo, then reviewed by Sean before the next (D241): (1) the steering lag `SteeringSubsystem=` (W010, D175); (2) the tire relaxation length as a subsystem switch (W131); (3) the slip-threshold ABS controller (W138, D242), then the wet-road ABS demo.
- **Why:** real steering lags and real brakes modulate; controllers tuned without them hide that.
- **Next by:** Sean
- **Next:** all three stages merged (180e9ae); W142 and W145 (D268) built, NOT merged: their demo items come first (D269); W146 (one steering lag in every dt7dof model; Item notes) and SUB-Q002 (below) are what is left of this card.
- **Sean's part:** approve the demo items, then the merge; one short question.
- **Duration:** not estimated yet
- **Can start:** now
- **As of:** 2026-12-22 20:49
- **ID:** W010, W141 (done 2026-12-22, D254: the vehicle models' aligning moment takes the wheel slip, MATLAB and Simulink), W142 (done 2026-12-22, D268: the friction estimators take the wheel slip, MATLAB and Simulink), W145 (done 2026-12-22, D268: the steering actuator in the driver solver, the tuner and Simulink), W146 (open: the same steering actuator in the dt7dof path-following models, MATLAB and Simulink), W131 (relaxation length, D203; `fcn_VD_tireRelaxation` already built, unused), W138 (done 2026-12-22, D267: ABS, slip thresholds), W114 (the animated wet-road ABS scene; Someday, D265), W144 (Someday, D261, D263: compare the relaxation length, one rolling radius, with cornering stiffness over carcass stiffness, which grows with the load, and find a citable source; Sean, 2026-12-22, online: most reported values are around 0.3 m)

### #3 Simulink models: parameters and inputs set at every call
*Done 2026-12-20: W018, dt7dof's wheels in README C5 order FL RL RR FR everywhere, MATLAB and Simulink, with 6 shared Subsystem Reference files (PR #25); W137, every Simulink wrapper closes a stale loaded model (PR #26); released as VDClass_2026_12_20.*
- **Status:** Someday
- **Goal:** G2
- **What:** W135: the dt7dof Simulink models' hard-coded values (for example the Vehicle Parameters mask defaults such as `Ca`) become variables that every sim call sets, as the st2dof models do; the part models' built-in input blocks become external input signals in the MATLAB functions' form (D227, Q272 A).
- **Why:** Sean, 2026-12-19 11:34 PM: "These models have VERY poor practice of hard-coding parameters. The parameters should be variable entries and explicitly set at the model call step at each sim call (see st2dof examples). Otherwise, the model could error silently. We should add a card to fix this later, not urgent, but a very likely source of errors in the future if not fixed."
- **How:** Simulink choices follow the MATLAB functions (L032); a fix goes into the shared `sub_VD_dt7dof*.slx` file, never a copy (D231); tests pair injected inputs with outputs.
- **Next by:** Claude
- **Next:** a plan for W135 (which values, which models, the st2dof pattern), for Sean's agreement before any model edit.
- **Sean's part:** Light: agree the plan.
- **Waits on:** nothing
- **Duration:** not estimated yet
- **Can start:** now
- **As of:** 2026-12-20 22:02
- **ID:** W135; done 2026-12-20: W018, W137; done 2026-12-19: W129, W133; done 2026-12-18: W115, W130

### #4 Code layout and organization
- **Status:** Waiting
- **Goal:** G4
- **What:** the layout rule (accepted, D191) applied: component families in subfolders with one interface, single- and double-track duplicates merged, the old-code survey applied, the parking code moved out.
- **Why:** a core utility other repos install must be easy to find one's way in.
- **Next by:** Claude
- **Next:** Claude orders the work inside this theme (D193).
- **Sean's part:** Light: reviews of results.
- **Waits on:** its turn: Later in Sean's sort (D194), after card #1
- **Duration:** not estimated yet
- **Can start:** after card #1
- **As of:** 2026-12-19 00:12
- **ID:** W016, W017, W012, W039, W004 (RepoCensus, Blocked)

### #5 Other repos: requests waiting in the mailbox
- **Status:** Someday
- **Goal:** G5
- **What:** fixes and moves that belong in other repos, sent as requests: DebugTools (path clean-up message, release check), the Kit (release notes step), PlotRoad (map drawing), the OSM route tools' own repo, Templates (held request; navigator limits), VDCore (C2).
- **Why:** each fix belongs where every repo gets it.
- **Next by:** Sean and Claude
- **Next:** W097: PlotRoad released its drawing (PlotRoad_v2026_12_19, receipt Done); `fcn_VD_plotDriveOnMap` becomes a thin wrapper of `fcn_plotRoad_plotDriveOnMap` (the receipt maps every option; compare VDClass's AxesMode layout first). Also W100 when Claude is next in the demo.
- **Sean's part:** Light: the held Templates request (W060) waits on Sean's word; the OSM repo needs Sean to make it.
- **Waits on:** receipts from DebugTools, _Kit; Templates closed W112 (Done, release Templates_2026_12_22: items 1 to 3, 6, 7 and 9 done, 8 in part, 4 declined by Sean, 5 not the navigator); VDClass has not taken that release yet; VDCore took W034 (its W152) and waits for Sean's go-ahead there; VDCore closed W136 (no dt7dof callers, 2026-12-20)
- **Duration:** not estimated yet
- **Can start:** someday, unattended
- **As of:** 2026-12-19 00:12
- **ID:** W097, W100, W102, W104, W096, W060, W112, W034; done 2026-12-20: W136

### #6 Menus and demos: ideas for later (unattended)
- **Status:** Someday
- **Goal:** G1
- **What:** the menu's reorganization (signal flow, a student path, one showcase per theme); demo 17's splash page (W125); same model with different drivers (W119); a look-ahead overlay helper (W120); demo notes W121 to W124.
- **Why:** none is broken or blocking (D195: low).
- **Next by:** Claude
- **Next:** picked up when Sean is away.
- **Sean's part:** Light: looks at results.
- **Duration:** not estimated yet
- **Can start:** someday, unattended
- **As of:** 2026-12-19 00:12
- **ID:** W125, W119, W120, W121, W122, W123, W124

### #7 Proportional Integral ABS Control
- **Status:** Someday
- **Goal:** G2
- **What:** W139: a PI controller that tracks a target wheel slip, fed by a Kalman filter that estimates the slip from simulated accelerometer and wheel-speed measurements (D242).
- **Why:** Sean (D242): option B of Q289, after the industry-standard threshold ABS (W138).
- **Next by:** Claude
- **Next:** waits for card #8 (simulated measurements).
- **Sean's part:** not yet known.
- **Waits on:** card #8 (W140); W138
- **Duration:** not estimated yet
- **Can start:** after card #8
- **As of:** 2026-12-21 13:49
- **ID:** W139

### #8 Simulated Measurement Error
- **Status:** Someday
- **Goal:** G2
- **What:** W140: simulated outputs become simulated sensor measurements (accelerometer, wheel speed first), with sensor characteristics specified (random variation, random walk, power spectral density, sampling rate) so they read like a real vehicle's (D242).
- **Why:** card #7's Kalman filter needs realistic measurements to estimate wheel slip from.
- **Next by:** Claude
- **Next:** a plan for Sean's agreement (which sensors, which characteristics, sources for their values).
- **Sean's part:** agree the plan.
- **Duration:** not estimated yet
- **Can start:** someday
- **As of:** 2026-12-21 13:49
- **ID:** W140

## Waiting on the user
*Only what is still undecided or untested.*
### Questions
- G5 and G6 have no done-when (D154; G1, G2, G6 accepted as written, D214): Sean words them himself (Q260 B, D215).
- Q323: may Claude download Svendenius's 2007 PhD thesis ("Tire Modeling and Friction Estimation") from Lund University? The vehicle models' brush code cites it, unchecked. (A) yes; (B) no, the 2003 thesis is enough.
- SUB-Q002: with a long-look-ahead driver a small lag first lowers the peak error (0.29 m with none, 0.10 m at 0.3 s, diverging by 0.6 s). (A, recommended) leave it in the design document; (B) add panels; (C) a later demo.
### Looks and reviews
- **Before the merge (D269, D273):** changed as Sean asked (D275), for a second look: Q351 the new demo `script_demo_VD_steeringControllerWithDynamics` (starts at once); Q355 the map, panel 3 of `script_demo_VD_frictionFromMoment` (`demoStartPanel = 3`); Q354 whether the Simulink friction estimators may be covered by tests alone; and the menu's new groups (W152).
- Demos 10, 12, 13 reworked to the L010 figure rules (W050): pictures `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W033c_script_demo_VD_<name>.png`.
- Brake-and-swerve figures (W045) and low-friction patch figures (W048).
### Tests to run
- T008 (2026-12-19, card #1): the three template plots of `Documentation_VDClass_TireAnchors.md` section 4: do the differences read as modeling differences; is the moment panel's scale useful; do the dotted anchor-12 lines help or clutter?

## Item notes
- **W149** (Sean, 2026-12-22, D272; card #2; blocks the merge) **New demo: a driver tuned with the dynamics in the loop.** After the four steering controller examples: actuator dynamics and tire relaxation can make a tuned driver unstable; tuning with both in the loop works again. Uses the tuner's option `SteeringSubsystem` (W145).
- **W150** (Sean, 2026-12-22, D272; card #2; blocks the merge) **MATLAB against Simulink with the steering actuator:** a panel in `script_demo_VD_rk4VsSimulink`.
- **W151** (Sean, 2026-12-22, D272; card #2; blocks the merge) **The Simulink friction estimate while braking:** shown with the friction demos, right after the low-friction-patch demo.
- **W153** (Sean, 2026-12-22, D272; card #6; a plan first) **Standard maneuvers from ISO, SAE, ASTM and others.** Today: five paths (lane change, corner, eased corner, work zone, winding road) and five steering cases (zero, constant, single sine, repeated sine, PRBS), none tied to a standard. First step: a list of the standard tests with their sources checked, which of them this library can run, and Sean's choice.
- **W154** (Sean, 2026-12-22 11:10 PM, D275; card #3; Off, numbers for Sean to agree) **The 2021 test car's tires are the wrong way round.** Its cornering stiffness (95000 and 110000 N/rad) is larger than its longitudinal one (65000 N); normal tires are about twice as stiff lengthwise (Sean; the Prius file here has 2.2 to 3.2). About 40 `.m` files hold these numbers (a search for 65000: Simulink tests, comparisons, solver tests, the MATLAB vs Simulink demo). First step: list them, propose one set of values in one place, then change them together, since the stored expected values move too.
- **W147** (Sean, 2026-12-22 9:38 PM, L037; card #6; Off) **Solid lines in every demo.** The two new demos follow it; a first search found dotted or dashed lines in 17 more demo scripts (the most in the Work Zone, Tires, maneuver-envelope, model-ladder and RK4-vs-Simulink demos). Give each curve its own color, and a width where curves coincide; check lines drawn by the plotting functions too. Done when: no demo figure holds a dotted or dashed line, a test over all demos checks it, and Sean has looked at the changed panels.
- **W148** (Sean, 2026-12-22 9:38 PM, L038; card #2; Off) **"Lag" only for a pure delay.** The demo, its documents and the test titles are renamed; still to do: comments and names elsewhere that call the actuator's or the tire's dynamics a lag (the option descriptions in the solvers, `fcn_VD_controllerSubsystemSteeringFirstOrder`, `Documentation_VDClass_SteeringSubsystem.md` section 3.6, the tire relaxation demo). `...SteeringLag` stays the name for the planned pure delay.
- **W146** (Sean, 2026-12-22 8:48 PM; card #2; Off, no question needed to start) **One steering lag in every dt7dof model.** Found with W145: three Simulink models, `mdl_VD_dt7dofModelPathFollowing`, `...WithSteeringControl` and `...WithFullControl`, have a block "Steering Lag" of their own (each step moves halfway to the command: y = 0.5 u + 0.5 y_before), and the MATLAB controller `fcn_VD_dt7dofLookAheadLatController` has the same filter inside it (`delta_f = 0.5*(delta_f + ...)`, kept in a persistent variable). Its time constant is deltaT/ln 2, 14 ms at 0.01 s, so the car changes when only the time step does; the other models use `SteeringSubsystem`.
  - *Fix:* take the filter out of the three models and the controller, and put the shared part `sub_VD_steeringActuator.slx` in its place (off by default, as everywhere else); MATLAB callers get the lag from `SteeringSubsystem`. Results change by design: the old lag can be had with the first-order actuator, but not bit for bit, since the shared one gives the step's mean angle.
  - *Touches:* `script_compare_dt7dofPathFollowing_MATvsSIM`, `script_test_dt7dofModelWithSteeringControl`, `script_test_fcn_VD_dt7dofLookAheadLatController` (it expects half the angle at the first step), the three models' test scripts, `Documentation_VDClass_RK4vsSimulink.md` section 5, `Documentation_VDClass_SteeringSubsystem.md` section 6. Check for callers outside this list first.
  - *Also:* look through the other models for further differences of this kind (a private filter, limit or constant that its twins do not have) and list them here before fixing any.
  - *Done when:* no model or controller has a steering lag of its own; MATLAB and Simulink agree within 1E-6 with the actuator off and on; halving deltaT no longer changes the lag.

### The W-item listings: the 40 detailed cards until 2026-12-17 22:10, unchanged (D192, Q230 A; the theme cards in Priorities point here by W-ID)
*As of: 2026-12-17 17:17 (close-out batch, D177 to D187: W075, W069, W049, W002, W014, W059, W111 finished; cards renumbered, 47 to 40; new card #40 W130, the signs of C2)*
*Ranks keep the old list's order (High, Medium, Medium to low, Low), for Sean to re-rank; this morning's new cards sit at the end. Someday items stay in "Parked / Someday" below. The old text of every item is under "Item notes". Branch: `claude/2026-12-17-records` (records only, from main).*

#### old #1 The menu and demos read and run as Sean's review asked
*From Sean's review of the menu, 2026-12-17 11:06 to 11:28 AM (D171 to D173, MF1 to MF18). Ranked first (Q195 A); this session's batch is cards #1 to #4 (D176). Done 11:50 AM: MF9 (menu titles and the demos' own text say "Steering controller example 1" to "4"; code analyzer clean; demos not yet re-run). Found: demo 18 (`script_demo_VD_lastChance`) is a working demo, not a placeholder (it passed its hidden check overnight; Sean saw it grey only because it had not been run yet): kept on the menu unless Sean says otherwise.*
- **Status:** Now
- **Goal:** G1
- **What:** MF1 menu wide enough for full titles; MF2 each menu item ends with its play time (timed at speed 1); MF3 demo 2's panel 1 and 2 pictures swapped; MF4 demo 2's drive gets pairwise-comparison buttons that move the camera; MF5 sharp-curve and slippery-road signs at the top and bottom of demo 2's road stack; MF6 demo 2's summary: right labels (lateral acceleration, station) and four focus panels (stations 0-350 agree, 350-600 model variation, 600-800 the severe turn with crash places, the ice: not physically feasible, the models that pass are wrong); MF7/MF11 a loading message or waitbar for every slow-starting demo (2, 6, 16, 17); MF12 demo 8 no longer draws into the menu's window; MF13 demo 8's car shows its wheels turning; MF16 demo 16 loads its 168 runs from a stored data file (made only when missing); MF9 demos 3 to 6 named "Steering controller example 1" to "4"; MF18 demo 18 (a placeholder) off the menu, its plan in the README and the cards.
- **Why:** Sean's words, D171 to D173: titles cut off, demos that look locked up while loading, a menu that loses track when a demo runs long.
- **How:** in the demos and the menu (our copy of Templates' menu: any change there is also reported to Templates, W112).
- **Then:** Sean runs the menu again.
- **Next by:** Sean
- **Next:** done 2026-12-17 12:52 (D176 batch), each checked hidden: MF1 the menu as wide as its longest row (at most the screen; test 20010); MF2 every demo re-timed at speed 1 (`scratch\W128_demoTimes.txt`; demo 8's "about 2 min" is an estimate: its live play cannot be timed hidden); MF7/MF11 a "starting" window with a moving bar from the click until the demo's figure opens, for every demo (in the menu; `fcn_VD_demoPanels` and demo 8 close it); MF16 demo 16's 168 runs stored in `Data/demoData_workZoneGravel.mat` (3.0 MB), loaded when the settings match, so it plays in about 1 min 45 s (was about 5 min); MF12 demo 8 draws in figures 8001-8003, never the menu's (checked with a stand-in menu in figure 1); MF13 its toy car's wheels drawn 4x (`fcn_VD_plotDriveOnMap` option SteeringDrawGain, test 20003); demo 2: MF3 panels 1 and 2 swapped, MF4 comparison buttons "1&2" to "4&5" and "auto", MF5 warning signs at the danger bend and the ice, MF6 lateral acceleration against station and four focus panels (8 panels now; panel check PASS). Unattended choices for Sean's look: MF4 neighboring pairs only (the view holds two roads); MF5 the signs beside the bottom and top roads IN VIEW, so they show while driving; the pair buttons do not refresh the narration's "In view" line until the next frame. MF18: demo 18 kept (a working demo, not a placeholder). The menu and navigator changes go to Templates with W112. Then: Sean runs the menu. 2026-12-17 2:07 PM (D178): T001 passes (MF1, MF2); the wait bar helped (MF7). T002 gave MF19 to MF26 for demo 2 (patches on panel 2's road plot; one wording "Danger Bend"/"Icy Downslope"; all five cars visible at widest zoom; pair buttons inside the drive panel with meaning text and a checkmark; zoom strip above the figure's zoom corner; signs 2x, a wall on both sides, 1 s of travel ahead of each patch; panel 8's new line and no "Press the x button" line): Claude's to fix in this batch. 2:12 PM (D179): T003 passes for MF7, MF11, MF12, MF13, MF16; MF27 demo 6 loads stored runs (as demo 16), Claude's in this batch; demo 17's empty first plot added to W125 (Someday). 4:55 PM: MF19 to MF27 built and checked hidden (commit 3e9fe6c): demo 2 per D178 (Sean's "850 m" is the crash station on the ice, about 852 m, taken from the run), demo 6 stores its search (start-up about 1 s, was about 25 s). Then Sean's next look at demos 2 and 6.
- **Sean's part:** Light: run the menu after (about 15 min).
- **Duration:** Claude about 3-4 h
- **Can start:** now
- **As of:** 2026-12-17 12:52
- **ID:** W128

#### old #2 Every MATLAB/Simulink model pair that can be compared is compared
*The st5dof and dt7dof open loops and the dt7dof path-following closed loop match Simulink to 1E-10. Two pieces need Sean's route.*
- **Status:** Now
- **Goal:** G2
- **What:** (a) the two friction-estimation Simulink models cannot run: they call `sfcn_estimateFrictionForce`, which is not in the repo; (b) the current `fcn_VD_dt7dofRK4`/`st5dofRK4` add drag, rolling resistance and the brake split that the Simulink models lack.
- **Why:** the comparisons are how the repo shows that its Simulink and Runge-Kutta versions match (Sean, 2026-12-08).
- **How:** (a) find the S-function, strip the estimation, or move the models to old code; (b) decide what to match.
- **Then:** the MATLAB = Simulink demo (W069) shows the agreed pair.
- **Next by:** Sean
- **Next:** (b) done 2026-12-17 12:52: `script_compare_brushModelSolvers_MATvsSIM` (PASS). With drag and rolling resistance off and the torque per axle or wheel, the public solvers' equations match Simulink to 7E-14 in all 5 load-transfer cases; with no steering the public solvers match to 2E-13; with the sine steer they differ by about 3 cm, because they hold each input for the whole step while Simulink takes it at each Runge-Kutta stage (`Documentation_VDClass_RK4vsSimulink.md` section 6). An option to sample inputs at each stage is card W129 (not built). (a) still waits: Sean says where `sfcn_estimateFrictionForce` lives (Q196 C).
- **Sean's part:** Light: where the S-function lives (one line).
- **Duration:** (a) after Sean's answer
- **Can start:** (a) after Sean's answer
- **As of:** 2026-12-17 12:52
- **ID:** W066

#### old #3 Steering lag is an opt-in state of the closed-loop solvers
*The first-order actuator `fcn_VD_controllerSubsystemSteeringFirstOrder` is built and tested (2026-12-11).*
- **Status:** Now
- **Goal:** G2
- **What:** plug the actuator into the closed-loop solvers (st2dof, st5dof, dt7dof) as an option.
- **Why:** real steering lags the command; controllers tuned without lag hide that.
- **How:** a new solver option such as `SteeringSubsystem=` beside `SteeringController=` (D082), then a test that a lag changes the path.
- **Then:** Claude wires it (Q198 A, D175: `SteeringSubsystem=`, off by default).
- **Next by:** Claude
- **Next:** in a fresh session (Sean, 11:45 AM: the first foundationally new item, "would require new context and therefore a restart").
- **Sean's part:** Unattended: none until the result.
- **Duration:** Claude 1–2 h
- **Can start:** in the next session
- **As of:** 2026-12-17 11:45
- **ID:** W010

#### old #4 The friction-utilization Simulink script runs, or moves to old code
*Found 2026-12-11: it runs a model that is not in the repo, loads data that is not in it, queries a road database and adds another person's folders to the path.*
- **Status:** Blocked
- **Goal:** G2
- **What:** `script_simulateFrictionUtilization.m` cannot be fixed as it stands.
- **Why:** a script in the main folders that cannot run misleads its users.
- **How:** (a) rewrite it on `mdl_VD_dt7dofModelFriction.slx` and `reference_traversal.mat`, keeping only the friction-utilization plot; (b) move it to old code.
- **Then:** Claude does the chosen route.
- **Next by:** Claude
- **Next:** DONE 2026-12-17 9:42 PM (D189, Q224 A): moved to `Archive/` (git mv); to Finished at the night's end.
- **Sean's part:** Light: one decision (2 min); route (a) may need the model's inputs explained.
- **Duration:** Claude 2–3 h for (a) or 10 min for (b), Sean 2 min
- **Can start:** on Sean's pick
- **Waits on:** Sean's choice of route
- **As of:** 2026-12-15 01:58
- **ID:** W052

#### old #5 Path clean-up messages come only from DebugTools, and the main demo's stopgap lines are gone
*Unblocked 2026-12-14: release Templates_2026_12_12 is out with bootstrap v1.4.*
- **Status:** Now
- **Goal:** G4
- **What:** take bootstrap v1.4 (its one-line clean-up report) and remove the menu-header lines, `pathBeforeSetup` and `fcn_INTERNAL_findRepoRoot` from `script_demo_VD.m`.
- **Why:** every repo should show the same clean-up message, from `fcn_DebugTools_cleanPath`'s report (D134).
- **How:** copy the v1.4 block byte for byte from Templates, remove the three pieces, run the demo hidden.
- **Then:** close request REQ_VDClass_W100.
- **Next by:** Claude
- **Next:** copy bootstrap v1.4 into `script_demo_VD.m` and remove the three stopgap pieces.
- **Sean's part:** Unattended: nothing.
- **Duration:** Claude 10 min
- **Can start:** now
- **As of:** 2026-12-15 01:58
- **ID:** W100

#### old #6 DebugTools' release check warns when a released entry is still written in full
*Asked of DebugTools 2026-12-12 (REQ_VDClass_W102), taken there.*
- **Status:** Blocked
- **Goal:** G4
- **What:** the release check flags a demo whose past release entries were not cut to one line (D136).
- **Why:** keeps every repo's demo history short, as VDClass's now is.
- **How:** DebugTools builds it; VDClass checks it passes.
- **Then:** on DebugTools' release, Claude runs the check here.
- **Next by:** DebugTools
- **Next:** DebugTools finishes and sends a Done receipt.
- **Sean's part:** Unattended: nothing.
- **Duration:** Claude 5 min
- **Can start:** on DebugTools' release
- **Waits on:** DebugTools, REQ_VDClass_W102 (sent 2026-12-12)
- **As of:** 2026-12-15 01:58
- **ID:** W102

#### old #7 The kit's release steps include cutting the release notes, as a must
*Asked of the kit 2026-12-12 (REQ_VDClass_W104), taken there.*
- **Status:** Blocked
- **Goal:** G4
- **What:** Claude's release steps say to cut the demo's full notes into the release-notes file before asking for a release (D136).
- **Why:** VDClass does this by its own rule; every repo should.
- **How:** the kit changes its skill; VDClass checks the installed copy.
- **Then:** on the kit's Done, Claude checks the Check line and closes this card.
- **Next by:** _Kit
- **Next:** the kit sends a Done receipt with a Check line.
- **Sean's part:** Unattended: nothing.
- **Duration:** Claude 5 min
- **Can start:** on the kit's receipt
- **Waits on:** _Kit, REQ_VDClass_W104 (sent 2026-12-12)
- **As of:** 2026-12-15 01:58
- **ID:** W104

#### old #8 The general map drawing lives in PlotRoad, and VDClass calls it
*Agreed 2026-12-12 (D131): merge first, move after. PlotRoad's receipt says Taken (seen 2026-12-15).*
- **Status:** Blocked
- **Goal:** G4
- **What:** move the map drawing of `fcn_VD_plotDriveOnMap` to PlotRoad; the VDClass function becomes a short one that looks up the vehicle's numbers and calls PlotRoad's.
- **Why:** map drawing is general and belongs in the road-plotting library.
- **How:** after PlotRoad's release, take it here; same name, inputs and tests (BUG case 90001 too).
- **Then:** Claude.
- **Next by:** PlotRoad
- **Next:** PlotRoad moves the drawing and releases it.
- **Sean's part:** Unattended: nothing until the release.
- **Duration:** Claude 1–2 h
- **Can start:** on PlotRoad's release
- **Waits on:** PlotRoad, REQ_VDClass_W097 (sent 2026-12-12)
- **As of:** 2026-12-15 01:58
- **ID:** W097

#### old #9 The OpenStreetMap route tools move to their own repo
*Built and released here (VDClass_2026_12_12): a route from place to place on OSM, with speed limits and a friction-limited speed plan, driven by dt7dof in menu demo 7.*
- **Status:** Blocked
- **Goal:** G4
- **What:** export the OSM route functions and their tests to the OSM repo (D129).
- **Why:** map routing is general and belongs in its own repo, where others can use it.
- **How:** once the repo exists, move the functions; VDClass installs it as a dependency.
- **Then:** Claude moves them, Sean releases.
- **Next by:** Sean
- **Next:** Sean creates the OSM repo (Sean, 2026-12-12: "Maybe in 2 weeks").
- **Sean's part:** Light: create the repo, later a release (about 15 min).
- **Duration:** Claude 1–2 h (E: the old item gave none), Sean 15 min
- **Can start:** when the OSM repo exists
- **Waits on:** Sean, the OSM repo
- **As of:** 2026-12-15 01:58
- **ID:** W096

#### old #10 The load-sensitive tire for Sean's next task is chosen in a THINK round
*Paused 2026-12-09 after Sean's first views (D126, Q136 C); moved to medium to low by D139.*
- **Status:** Now
- **Goal:** G3
- **What:** with Sean: load-proportional cornering stiffness, a relaxation length, an error budget of about 10 %, and what "friction" means in the docs.
- **Why:** Sean's next task needs a tire whose force changes with load; at about 10 % model error, 1 % accuracy is wasted (Sean, 2026-12-09).
- **How:** a THINK round; the outcome becomes a decision.
- **Then:** the tire demo (W076) and the load stages (W086) follow it.
- **Next by:** Sean
- **Next:** Sean sets a time for the THINK round.
- **Sean's part:** Heavy: 30–60 min of discussion.
- **Duration:** Claude 30–60 min, Sean 30–60 min
- **Can start:** now
- **As of:** 2026-12-15 01:58
- **ID:** W092

#### old #11 A menu demo compares the tire models on one template plot
*The template plot `fcn_VD_plotTireCurves` exists, with the linear, brush and saturated linear tires.*
- **Status:** Now
- **Goal:** G3
- **What:** a tire-model comparison menu demo, after "Tires" (D117), with every built tire model.
- **Why:** students see peak friction, sliding friction and cornering stiffness side by side, under one sign convention (Sean, 2026-12-09).
- **How:** plan in `Documentation_VDClass_DemoExplanation_TireCurves.md`; grow `script_demo_VD_tires.m` onto the template.
- **Then:** the load stages (W086) follow it (D118).
- **Next by:** Sean
- **Next:** after the THINK round (W092), Claude builds it; Sean judges. Sean, 2026-12-17 (D186, Q218 A): it waits for the tire work; nothing built before.
- **Sean's part:** Light: judge the look (about 10 min).
- **Duration:** Claude 1–2 h, Sean 10 min
- **Can start:** after W092
- **As of:** 2026-12-15 01:58
- **ID:** W076

#### old #12 The Magic Formula load stages are physically right
*Bugs B010 and B011: two figures pair different tires in the two directions.*
- **Status:** Now
- **Goal:** G3
- **What:** one tire for both directions in each figure (peak Fx within 10 % of peak Fy); an aligning moment from every load-stage function, as Fy times a pneumatic trail from the contact-patch length.
- **Why:** Sean, 2026-12-09: "I would much rather have a working function that is physically correct that has a very well-worded and clear explanation that certain portions are estimated".
- **How:** published sets kept only as reproduction checks, labeled so; the trail from W085.
- **Then:** closes B010 and B011.
- **Next by:** Sean
- **Next:** after W076, Claude builds it; Sean checks the explanation.
- **Sean's part:** Light: read the explanation (about 15 min).
- **Duration:** Claude 3–4 h, Sean 15 min
- **Can start:** after W076
- **As of:** 2026-12-15 01:58
- **ID:** W086

#### old #13 The contact-patch length is checked against published data
*The brush-trail diagram is done (TireCurves section 6.1).*
- **Status:** Now
- **Goal:** G3
- **What:** compare the repo's patch-length estimate with published data; keep the diagram's script in the repo if the diagram stays.
- **Why:** the trail and the aligning moment depend on the patch length, a quantity that is easy to mistake (B008).
- **How:** from the LargeData tire references, cited, nothing copied (D121).
- **Then:** the load stages (W086) use the trail.
- **Next by:** Claude
- **Next:** find published patch lengths in the LargeData references and compare.
- **Sean's part:** Unattended: nothing.
- **Duration:** Claude 1–2 h
- **Can start:** now
- **As of:** 2026-12-15 01:58
- **ID:** W085

#### old #14 Each LargeData tire reference is kept or dropped, model by model
*LargeData is a holding spot until this is done (D125).*
- **Status:** Now
- **Goal:** G3
- **What:** assess each reference against VDClass's tire models (adds a model, backs an assumption, gives usable parameters), in one review doc with a keep/drop row and a citation per item.
- **Why:** Sean removes what is not kept, and only then backs LargeData up.
- **How:** per model as each comes up (Q135 A): Lesson 26 with W085/W086, Lesson 29 with W079, the rest last.
- **Then:** Sean removes and backs up.
- **Next by:** Sean
- **Next:** Sean reads the keep/drop rows as each batch comes up.
- **Sean's part:** Light: decide per row (about 15 min per batch).
- **Duration:** Claude 2–3 h
- **Can start:** with W085
- **As of:** 2026-12-15 01:58
- **ID:** W089

#### old #15 Pneumatic trail and kingpin geometry are vehicle parameters
*Sean, 2026-12-09: these "are not even contained in the parameter definitions".*
- **Status:** Now
- **Goal:** G3
- **What:** fields, defaults with sources (E where estimated) and checks in `fcn_VD_getStudentVehicle` and `fcn_VD_processParameters`, with tests; also check the brush trail factor (patch length/3 vs the textbook's /6).
- **Why:** the aligning moment and steering work need them.
- **How:** reasonable approximations to start, each with its source.
- **Then:** Sean reviews the defaults.
- **Next by:** Sean
- **Next:** Claude drafts the fields and defaults; Sean reviews them.
- **Sean's part:** Light: review the defaults (about 15 min).
- **Duration:** Claude 2–3 h, Sean 15 min
- **Can start:** now
- **As of:** 2026-12-15 01:58
- **ID:** W078

#### old #16 The Dugoff and LuGre tires are on the template plot
*Completes the list of tire models Sean named (2026-12-09). Dugoff coded 2026-12-17 (`fcn_VD_tireDugoff`, test PASS): the brush tire's slope at zero slip (0.09% apart at 0.0002 rad) and its limit mu Fz (2.7% apart at 0.6 rad), but not its shape between (the brush force leaves the line at once; Dugoff only past half the limit).*
- **Status:** Now
- **Goal:** G3
- **What:** code Dugoff and LuGre, each matched to the brush model at small slip and at the peak, with tests, and put them on the plot.
- **Why:** students compare all the common tire models on one plot.
- **How:** LuGre carries internal states, so it also needs the interface decision in `Documentation_VDClass_TireModels.md` (Q023, Q024; W016).
- **Then:** they join the tire demo (W076).
- **Next by:** Claude
- **Next:** put Dugoff on the template plot (`Documentation_VDClass_DemoExplanation_TireCurves.md`); LuGre after Q023 and Q024.
- **Sean's part:** Unattended: nothing until LuGre's interface.
- **Duration:** Claude 30 min for the plot; LuGre 4–6 h
- **Can start:** now
- **As of:** 2026-12-17 03:23
- **ID:** W079

#### old #17 Every tire model lives in `Functions/TireModels/`
*One folder per component family (W016).*
- **Status:** Now
- **Goal:** G3
- **What:** move every tire model into one folder.
- **Why:** a student finds every tire model in one place.
- **How:** plan first: every caller listed, Simulink models included.
- **Then:** Claude moves them after Sean's OK.
- **Next by:** Sean
- **Next:** Claude writes the plan with its caller list; Sean OKs it.
- **Sean's part:** Light: OK the plan (about 10 min).
- **Duration:** Claude 2–4 h, Sean 10 min
- **Can start:** now
- **As of:** 2026-12-15 01:58
- **ID:** W084

#### old #18 The Magic Formula MF 5.2 aligning moment reproduces a published figure
*Stages 0–3 and the load stages are done.*
- **Status:** Blocked
- **Goal:** G3
- **What:** code the MF 5.2 aligning moment and reproduce a figure from a full published parameter set.
- **Why:** a reproduced figure is the check that the coded equations match the source.
- **How:** needs Pacejka's Appendix 3 parameter set, which is paywalled.
- **Then:** Claude codes and checks it.
- **Next by:** Sean
- **Next:** Sean provides the Appendix 3 parameter set.
- **Sean's part:** Light: provide the set (about 10 min).
- **Duration:** Claude 2 h, Sean 10 min
- **Can start:** when the set is here
- **Waits on:** Sean, the paywalled Pacejka Appendix 3 parameter set
- **As of:** 2026-12-15 01:58
- **ID:** W077

#### old #19 The last four placeholder tests are real
*28 of 33 are real; each of the last four has its own blocker.*
- **Status:** Blocked
- **Goal:** G2
- **What:** snapLookAheadPoseOnToTraversal (needs W002); fcn_udpDB2V_receiveFriction (opens a UDP socket on a lab address, which Claude does not open); the dt7dof WithSteeringControl and WithFullControl models (missing S-function, W066).
- **Why:** a placeholder test passes without checking anything.
- **How:** each as its blocker clears.
- **Then:** Claude.
- **Next by:** Sean
- **Next:** the W002 part done 2026-12-17: with PathClass at its newest release the snap test passes (it still prints PathClass's deprecation warning: the dt7dof snap helper calls fcn_Path_snapPointOntoNearestTraversal; only old-code scripts call that helper). Left: Sean's route for the friction-estimation models (W066 (a), Q196 C: where `sfcn_estimateFrictionForce` lives) and the lab UDP address.
- **Sean's part:** Light: covered by W066's decision.
- **Duration:** Claude about 1 h (E: the old item gave none)
- **Can start:** as each blocker clears
- **Waits on:** W002, W066's route, and a lab UDP address Claude does not open
- **As of:** 2026-12-15 01:58
- **ID:** W001

#### old #20 RepoCensus offers a caller finder (the reverse of requiredFilesAndProducts)
*Declined by DebugTools 2026-12-12 (searches across repos live only in RepoCensus) and passed on as REQ_DebugTools_W053.*
- **Status:** Blocked
- **Goal:** G4
- **What:** a tool that lists every caller of a function across repos: direct calls, names in quoted text, prefix lists, handles, Simulink blocks, comments.
- **Why:** renames and input changes must list every caller first.
- **How:** RepoCensus builds it; VDClass uses it.
- **Then:** Claude uses it at the next rename.
- **Next by:** RepoCensus
- **Next:** RepoCensus answers the passed-on request.
- **Sean's part:** Unattended: nothing.
- **Duration:** Claude 15 min to try it (E)
- **Can start:** on RepoCensus's release
- **Waits on:** RepoCensus, REQ_DebugTools_W053
- **As of:** 2026-12-15 01:58
- **ID:** W004

#### old #21 Component families live in subfolders with one interface each
*RoadSurfaces is done; tire models are next (W084).*
- **Status:** Now
- **Goal:** G4
- **What:** families (TireModels, path-tracking controllers, RoadSurfaces) each in a subfolder with one interface.
- **Why:** a student can find a family and swap one member for another.
- **How:** one family at a time, callers listed first.
- **Then:** the tire homework (W023) needs it.
- **Next by:** Sean
- **Next:** Sean OKs the tire-model plan (W084) first.
- **Sean's part:** Light: OK each family's plan (about 10 min each).
- **Duration:** Claude 3–5 h
- **Can start:** with W084
- **As of:** 2026-12-15 01:58
- **ID:** W016

#### old #22 Single-track and double-track duplicates are merged into one N-wheel function each
*Plan first.*
- **Status:** Now
- **Goal:** G4
- **What:** merge each st/dt pair of duplicate functions into one function that takes any number of wheels.
- **Why:** two copies of one law drift apart.
- **How:** a plan with every caller listed, then one pair at a time with its tests.
- **Then:** the tire homework (W023) needs it.
- **Next by:** Sean
- **Next:** Claude writes the plan; Sean OKs it.
- **Sean's part:** Light: OK the plan (about 15 min).
- **Duration:** Claude 6 h, Sean 15 min
- **Can start:** now
- **As of:** 2026-12-15 01:58
- **ID:** W017

#### old #23 The dt7dof model's wheels follow the C5 order
*Plan first, with W017.*
- **Status:** Now
- **Goal:** G4
- **What:** reorder dt7dof's per-wheel arrays to FL RL RR FR.
- **Why:** the rest of the repo, and the stick figures, use C5; two orders invite wrong-wheel mistakes.
- **How:** a plan with every caller listed, then the change with its tests.
- **Then:** Claude.
- **Next by:** Sean
- **Next:** Claude writes the plan; Sean OKs it.
- **Sean's part:** Light: OK the plan (about 10 min).
- **Duration:** Claude 4 h or more, Sean 10 min
- **Can start:** now
- **As of:** 2026-12-15 01:58
- **ID:** W018

#### old #24 The old-code survey's moves and deletes are applied
*From W011's read-only survey (2026-12-06).*
- **Status:** Now
- **Goal:** G4
- **What:** Sean decides each move or delete in `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W011_oldCodeSurvey_summary.md`; Claude applies them.
- **Why:** old code in the main folders confuses students and can shadow current functions.
- **How:** `git mv` and `git rm` only as Sean decides.
- **Then:** Claude applies them in one commit.
- **Next by:** Sean
- **Next:** Sean decides on the survey's list.
- **Sean's part:** Light: 15–30 min of decisions.
- **Duration:** Claude 30 min, Sean 15–30 min
- **Can start:** now
- **As of:** 2026-12-15 01:58
- **ID:** W012

#### old #25 The folder layout and naming rule is written and reviewed
*Partly settled by D061, D064, D065, D083.*
- **Status:** Now
- **Goal:** G4
- **What:** one written rule for where functions go and how they are named.
- **Why:** new functions land in predictable places.
- **How:** gather the settled decisions into one rule.
- **Then:** Sean reviews it.
- **Next by:** Sean
- **Next:** drafted 2026-12-17 in `README.md`, "Where files go, and how they are named" (D061, D064, D065, D066, D083, D114, L024 gathered; a list of what does not follow it yet). Sean reviews it.
- **Sean's part:** Light: review (about 15 min).
- **Duration:** Sean 15 min
- **Can start:** now
- **As of:** 2026-12-17 17:17
- **ID:** W015

#### old #26 README guideline C2 (signs) is reworded by Sean
*The wording is shared with VDCore and 2026Fall (D032).*
- **Status:** Now
- **Goal:** G4
- **What:** Sean rewords guideline C2 in all three repos.
- **Why:** shared wording across three repos is Sean's to set.
- **How:** Sean writes it; each repo takes it in its own session.
- **Then:** VDClass takes the wording.
- **Next by:** Sean
- **Next:** done in VDClass 2026-12-17 (D182, Q210 A); Waiting on VDCore: REQ_VDClass_W034 (Sean, Q211: VDClass and VDCore only, not 2026Fall). Closes on VDCore's Done receipt.
- **Sean's part:** none left.
- **Duration:** done here
- **Can start:** done
- **Waits on:** VDCore's receipt for REQ_VDClass_W034
- **As of:** 2026-12-17 15:04
- **ID:** W034

#### old #27 The tire-model homework is built
*From VDCore's request (its W051).*
- **Status:** Blocked
- **Goal:** G3
- **What:** the tire-model homework "HW2".
- **Why:** classwork for the course.
- **How:** on the component families (W016) and the merged functions (W017).
- **Then:** Claude.
- **Next by:** Sean
- **Next:** Sean OKs the plans for W016 and W017.
- **Sean's part:** Light: covered by those plans.
- **Duration:** Claude 3 h or more
- **Can start:** after W016 and W017
- **Waits on:** W016, W017
- **As of:** 2026-12-15 01:58
- **ID:** W023

#### old #28 Road surfaces carry a friction layer
*Design notes drafted (`Documents/Documentation_VDClass_RoadSurface.md`); the friction slice is built (W048).*
- **Status:** Blocked
- **Goal:** G2
- **What:** a road-surface look-up that gives friction where the vehicle is.
- **Why:** demos and solvers then take friction from the road, not from the vehicle (D052).
- **How:** as the design notes say, once Sean answers.
- **Then:** Claude.
- **Next by:** Sean
- **Next:** Sean answers Q025 (friction layer in the road structure).
- **Sean's part:** Light: about 15 min with W032's questions.
- **Duration:** Claude about 1 h (E), Sean 15 min with W032
- **Can start:** on Sean's answer
- **Waits on:** Sean's Q025
- **As of:** 2026-12-15 01:58
- **ID:** W030

#### old #29 The tire-model family has one interface
*Design notes drafted (`Documents/Documentation_VDClass_TireModels.md`).*
- **Status:** Blocked
- **Goal:** G3
- **What:** one interface for every tire model, including where tire parameters live and how stiffness changes with load.
- **Why:** models can then be swapped one for another (W016).
- **How:** as the design notes say, once Sean answers.
- **Then:** Claude.
- **Next by:** Sean
- **Next:** Sean answers Q023 (tire stiffness vs load) and Q024 (where tire parameters live).
- **Sean's part:** Light: about 15 min with W030's question.
- **Duration:** Claude about 1 h (E), Sean 15 min with W030
- **Can start:** on Sean's answers
- **Waits on:** Sean's Q023 and Q024
- **As of:** 2026-12-15 01:58
- **ID:** W032

#### old #30 The parking code lives in the maneuver repo
*Needs the repo first.*
- **Status:** Blocked
- **Goal:** G4
- **What:** move the parking code (and the HW4 parking script held in scratch, not opened) to the maneuver repo.
- **Why:** parking maneuvers are not chassis models.
- **How:** move with the tests; list callers first.
- **Then:** Claude.
- **Next by:** Sean
- **Next:** Sean creates the maneuver repo.
- **Sean's part:** Light: create the repo (about 10 min).
- **Duration:** Claude about 1 h
- **Can start:** when the maneuver repo exists
- **Waits on:** Sean, the maneuver repo
- **As of:** 2026-12-15 01:58
- **ID:** W039

#### old #31 Templates gets VDClass's change request held since D085
*Held until Sean said the mailbox system was ready.*
- **Status:** Blocked
- **Goal:** G4
- **What:** a change request to the Templates owner (D085).
- **Why:** a fix that belongs in the template is made there, not copied here.
- **How:** through the requests folder (skill change-requests).
- **Then:** Templates answers with a receipt.
- **Next by:** Sean
- **Next:** Sean says the mailbox system is ready.
- **Sean's part:** Light: one message.
- **Duration:** Claude 20 min
- **Can start:** on Sean's word
- **Waits on:** Sean saying the mailbox system is ready
- **As of:** 2026-12-15 01:58
- **ID:** W060

#### old #32 The map-to-drive demo plays as panels without running out of memory
*The last menu demo not in panel form. Fork D's attempt (2026-12-17) read the drive's map GIFs into memory and its check passed 12 GB (L025); it is kept in `scratch\W109\_forkD\`, and the committed script is unchanged (D161).*
- **Status:** Now
- **Goal:** G1
- **What:** `script_demo_VD_osmRouteDrive` in the v1.6 panel form.
- **Why:** every menu demo should play, pause, step and jump the same way (W109).
- **How:** first let `fcn_VD_plotDriveOnMap` draw one moment into axes it is given (a PlotRoad-bound function, D131: check with Sean where that change belongs), so the drive is drawn live in the panel with few map tiles, not from GIF frames; check memory at each step.
- **Then:** Sean judges the drive panel.
- **Next by:** Claude
- **Next:** Sean, 2026-12-17 (D190, Q226 A): here, now; it moves to PlotRoad later with the rest. Claude builds it in a session of its own.
- **Sean's part:** Light: one answer, then a look (about 10 min).
- **Duration:** Claude about 2 h; Sean 10 min
- **Can start:** on Sean's answer
- **As of:** 2026-12-17 02:55
- **ID:** W110

#### old #33 Templates hears the navigator's limits found while converting VDClass's demos
*Five limits met by the forks on 2026-12-17, each worked around inside the demos; the fix belongs in Templates' `fcn_Templates_demoPanels`.*
- **Status:** Now
- **Goal:** G5
- **What:** a change request to Templates: (1) the axes' look (limits, scaling, ticks, color, labels) carries from one step to the next; (2) the axes' title is blanked after each draw; (3) the legend band holds only about 3 rows, a 4th overlaps the x label; (4) a click near a mark lands on the mark, so a test's click cannot reach a still panel just before an animation (Claude's check takes the marks off); (5) one batch MATLAB holds about 4 GB, so a demo check must run alone (L025). Added 2026-12-17 05:38: (6) an OPTIONAL animation strip, off by default (Sean, 5:35 AM: "I don't think the zoom in, zoom out buttons should go with the template, always ... the vast, vast majority of these do not have animations. we might simply suggest another subpanel that is specific for an animation type ... turned on with an optional flag input. How about we mock this up here so that that idea is a little more clear when we pass it along to template."). The mockup is `fcn_INTERNAL_animationStrip` in `DemoScripts/script_demo_VD_modelLadderAnimated.m`: zoom -, zoom +, the zoom shown, on the animation's panel only. What the navigator would need: a flag (e.g. AnimationControls=true), and a public "redraw this step" call (the mockup reads the navigator's private state to redraw); (7) the axes' limits are set by each frame, so a reader's scroll-wheel zoom is undone at the next frame (the mockup keeps it). Added 2026-12-17 07:35: (8) the navigator's own work per step (narration text box, progress bar, legend placement, screen update) took about 110 ms of a 170 ms step in the five-model ladder (profile, hidden run), more than the demo's own drawing (57 ms): the narration is rewritten each step even when unchanged.
- **Why:** every repo that copies the navigator meets the same limits.
- **How:** skill change-requests: `REQ_VDClass_W112.md` in Templates' mailbox.
- **Then:** Templates answers with a receipt; VDClass copies the fixed navigator.
- **Next by:** Templates
- **Next:** sent 2026-12-17 9:45 PM (D190, Q227 A): REQ_VDClass_W112 in Templates' mailbox, with tonight's placements (strip in the plot's top-right corner, panel-owned controls along the plot's bottom). Waiting on Templates' receipt.
- **Sean's part:** Light: one look, one word.
- **Duration:** Claude 20 min
- **Can start:** on Sean's go
- **As of:** 2026-12-17 05:38
- **ID:** W112

#### old #34 The models feel a road grade that changes along the road
*The MATLAB part is built and merged (abf80c9, PR #12): st5dof's and dt7dof's solvers take a grade that changes along a road, and the ladder's icy downgrade uses it; braked on ice, both speed up at 0.47 m/s^2 on the 12 degree slope (TEST 20011 of `script_test_fcn_VD_simulateModel`). A grade case is in each solver's own test script too (st5dof test 20011, dt7dof test 20013, PASS 2026-12-17 10:47). Left: only the Simulink models, if Sean wants them.*
- **Status:** Waiting
- **Goal:** G1, G2
- **What:** st5dof and dt7dof (MATLAB RK4s, then Simulink) read the grade at the vehicle's station from a grade profile (`pathInfo.GradeProfile`, rows [station start, station end, grade in rad]) instead of one fixed `road_properties.grade`; `fcn_VD_simulateModel` passes it. The point mass and kinematic models have no forces, so they cannot feel grade; the demo says so.
- **Why:** Sean, 6:01 AM: "we need to add it if it isn't there now, especially for the higher-dof models".
- **How:** the force and normal-load equations already have the grade term; only where its value comes from changes. A test: a car on a 12 degree icy slope, fully braked, gains 0.60 m/s^2.
- **Then:** st5dof and dt7dof on the ladder road slide down the downgrade into the curve.
- **Next by:** Claude
- **Next:** DONE 2026-12-18 10:04 AM: the Simulink st5dof and dt7dof models look up the grade profile too (the W115 note after D210 in decisions.md). Left: a direct MATLAB-vs-Simulink run on one grade profile.
- **Sean's part:** Light: one decision.
- **Duration:** done (MATLAB 2026-12-17, Simulink 2026-12-18)
- **Can start:** now
- **Waits on:** Sean's decision on the Simulink side
- **As of:** 2026-12-17 10:47
- **ID:** W115

#### old #35 A nonlinear st2dof rung shows what a saturating lateral tire adds
*Sean, 2026-12-17 5:17 AM (D164): the ladder becomes point mass, kinematic bicycle, st2dof (linear), st2dof (nonlinear tire), st5dof, dt7dof.*
- **Status:** Waiting
- **Goal:** G1
- **What:** a single-track, constant-speed model like st2dof whose lateral tire force saturates (through the tire family's one interface), in MATLAB first; on the menu ladder between st2dof (linear) and st5dof; "st2dof" renamed "st2dof (linear)" wherever it is shown.
- **Why:** between st2dof and st5dof three things change at once (a saturating tire, the speed as a state, wheel spin); this rung shows the lateral saturation alone, so st5dof then adds only the longitudinal side.
- **How:** the st2dof derivatives with the tire force from the tire family (W016) instead of -Ca alpha; its RK4 and closed loop as st2dof's; a test that it equals st2dof at small slip and saturates at mu Fz.
- **Then:** added to `fcn_VD_simulateModel` and the animated ladder.
- **Next by:** Sean
- **Next:** after the tire models (Q023, Q024; W016).
- **Sean's part:** Light: the interface answers he owes anyway.
- **Duration:** Claude about 3 h
- **Can start:** after the tire family's interface
- **Waits on:** Q023, Q024 (the tire family's interface)
- **As of:** 2026-12-17 05:17
- **ID:** W113

#### old #36 A menu demo focuses on hard braking on a wet road, with and without ABS
*Sean, 2026-12-17 5:19 AM: "a wet road area where a vehicle has to make a hard braking maneuver and requires ABS [...] if we do this setup well, we can borrow this same stylistic choice and have another menu item that simply focuses on that particular area. Sean's preference is using particular focus for ABS just because this sequence is going to be very long otherwise." Claude agreed.*
- **Status:** Waiting
- **Goal:** G1
- **What:** its own menu demo, in the animated ladder's style: st5dof and dt7dof brake hard on a wet stretch, wheels locking without ABS and steering lost, keeping grip and steering with it.
- **Why:** ABS needs wheel spin, so only the upper models show it; in the ladder it would lengthen a demo about model fidelity with a different lesson.
- **How:** first move the ladder's road-scene drawing (roads, zone tints, shading, snow, trees) out of the demo into one plotting function in `Functions/VD_plot` with its test, so both demos call it; a wet zone is one more surface tint; the ABS controller (planned) on the wheel torques.
- **Then:** Sean judges the demo.
- **Next by:** Sean
- **Next:** the ladder's look settled (W070), then the ABS controller (not yet a card: Sean's "planning to add soon"). Sean, 2026-12-17 (D186, Q218 A): it waits for the ABS work, the shared scene function included.
- **Sean's part:** Light: judge the look (about 10 min).
- **Duration:** Claude about 1 h for the shared scene function, 2–3 h for the demo once ABS exists
- **Can start:** after W070's look and the ABS controller
- **Waits on:** W070's look; the ABS controller
- **As of:** 2026-12-17 05:19
- **ID:** W114

#### old #37 Every plot uses one unit standard: radians, with degrees beside them where intuition needs it
*Sean, 2026-12-17 11:28 AM (D173), from the plotting demo: its yaw and steering plots are in radians, earlier demos in degrees.*
- **Status:** Now
- **Goal:** G1
- **What:** every plotting function and demo plot of an angle labels it in radians (the standard); steering angle (and others where a driver's intuition helps) gets a second y-axis on the right in degrees.
- **Why:** Sean: "The standard is to use radians. So we might go through all of the plots and make sure that they all have a consistent standard."
- **How:** list every angle plot (the `fcn_VD_plotTime*` family and the demos), change labels and values, a right-hand degree axis by `yyaxis` where wanted; each function's test still passes.
- **Then:** Sean looks at a before-and-after sheet.
- **Next by:** Sean
- **Next:** built 2026-12-17 (D187, Q220 C): `fcn_VD_plotAddDegreeAxis` (Functions/VD_plot, with its test) lays a degree axis over a radian plot (right for y, top for x), following its limits; used in the plotting functions (`fcn_VD_plotTime` Yaw, YawRate, SlipAngle, SteeringInputs; `fcn_VD_plotTireCurves`; `fcn_VD_tireDugoff`; `fcn_VD_maneuverEnvelopesPrimitives`) and in 11 demos' angle plots (the rate planes keep their deg/s ticks on the right). Function tests PASS. Not converted: narration numbers in some demos still in degrees only (maneuver envelopes, tires, track one setting, workflow open loop); wheel speed (rad/s) has no degree axis (a rotation speed, not an angle). Then Sean looks at the demos.
- **Sean's part:** Light: look at a few demos (about 10 min).
- **Duration:** done; Sean 10 min
- **Can start:** now
- **As of:** 2026-12-17 17:17
- **ID:** W126

#### old #38 Demo 9 sets the vehicle parameters in a window, not a text menu
*Sean, 2026-12-17 11:10 AM (D172, MF14): "For demonstration 9, we need a parameter entry menu to replace the text-based one that we're using now."*
- **Status:** Now
- **Goal:** G1
- **What:** `script_demo_VD_vehicleParameters` opens a window to view and edit the vehicle parameters (fields grouped as the README's parameter section groups them, units shown, defaults restorable, saved to a file), instead of its Command Window menu.
- **Why:** a text menu in the Command Window is out of step with the other demos and hard to use.
- **How:** a uifigure form built from the parameter structure's fields; hidden in test mode (`'Visible','off'`, matlab-from-claude §5); a test that the form reads and writes every field.
- **Then:** Sean tries it.
- **Next by:** Claude
- **Next:** BUILT 2026-12-18 10:50 PM (fcn_VD_vehicleParameterWindow, fcn_VD_vehicleParameterTemplate; demo 9 opens it); waits on Sean's look, T007.
- **Sean's part:** Light: try the window (about 15 min).
- **Duration:** Claude about 4 h (E: a drawing per step adds to the first 3 h)
- **Can start:** next session
- **As of:** 2026-12-17 16:10
- **ID:** W127

#### old #39 The public st5dof and dt7dof solvers can take inputs at each Runge-Kutta stage, as Simulink does
*Found 2026-12-17 by W066 (b): their equations match Simulink to 7E-14, but holding each input for the whole 0.01 s step moves the car about 3 cm on a 3 s sine steer.*
- **Status:** Someday
- **Goal:** G2
- **What:** an option (for example `InputSampling="stage"`) in `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4` that takes open-loop inputs at t, t + dt/2 and t + dt; the default stays "held" (controllers are called once per step either way).
- **Why:** then the public solvers match Simulink to round-off with steering too, and the comparison script can assert it.
- **How:** the loop is already written out in `script_compare_brushModelSolvers_MATvsSIM` (fcn_INTERNAL_rk4Stages); new solver code, for a session of its own (D176).
- **Then:** case 2 of that script asserted within the tolerance.
- **Next by:** Claude
- **Next:** wanted (Sean, 2026-12-17, D190, Q228 A); a session of its own.
- **Sean's part:** Light: yes or no.
- **Duration:** Claude about 1 h
- **Can start:** after Sean's yes
- **As of:** 2026-12-17 12:52
- **ID:** W129

#### old #40 The code's path errors follow README C2's new signs
*Sean rewrote C2 on 2026-12-17 (D182); its heading error and its lateral-error example have the opposite sign to the code's. Sean, Q214 B (D184): the code follows the new C2.*
- **Status:** Now
- **Goal:** G2
- **What:** heading error = path heading at the projected point minus vehicle heading (now vehicle minus path in `fcn_VD_controllerDriverPath`, `fcn_VD_controllerDriverPathLookAhead`); lateral error e = r - y, positive when the vehicle is right of the path (now positive left in `fcn_VD_pathTrackingError`); C2's "lateral offset positive left" (`fcn_VD_pathLateralOffset`) stays as it is.
- **Why:** README C2 is the repo's rule, shared with VDCore (REQ_VDClass_W034); code and rule must agree.
- **How:** list every caller of the four functions and every place that uses their sign (controller gains, closed-loop solvers' stored errors, plots, demos, tests); flip the signs and the gains together, so every closed-loop path is unchanged (a test compares paths before and after to round-off).
- **Then:** VDCore hears of it with the C2 receipt.
- **Next by:** Claude
- **Next:** the caller list, in a session of its own (new code, D176).
- **Sean's part:** Unattended: none until the result.
- **Duration:** Claude about 2-3 h (E)
- **Can start:** next session
- **As of:** 2026-12-17 15:19
- **ID:** W130

*Longer records by ID. The start-up text stops here.*
### The old priorities list (until 2026-12-15 01:58), each line unchanged except `- ` became `- `
*Open W- and T-items only, highest first in each group; redrawn after each finished item, and a finished item moves to "Finished" (bottom of this file) at once. The tag after each ID says who the item needs: **Blocked** (cannot start; why and on whom at the end), **Sean heavy**, **Sean light**, **Unattended** (Claude alone, Sean away). Tags never reorder the list. E = Claude's rough working time (Sean's own time marked as his). Details of each item: "Next" below. Branch: `claude/2026-12-12-release-notes` (from `main` a356697, release VDClass_2026_12_12).*
### High (D139: demo drawings first; nothing here is urgent)
- W108 (Blocked: on Templates, REQ_VDClass_W108, sent 2026-12-14) `Images/` holds only images a README or document uses, named after that use, never after a work item; review pictures stay out of it (L024, D149). Done here 2026-12-14: 28 images renamed, links updated and checked, unused `parkingXIntercepts.gif` removed. Left: Templates' answer, for its README_IMAGES · E 5 min here
- W107 (Unattended) `fcn_VD_simulateModel`: `WheelTorques` and `SlipAngles` in README C5's wheel order, FL RL RR FR, not FL FR RL RR (D144 ← Q160 A); callers: its test, and the ladder work · E 20 min
- W095 (Sean light) Animated ladder maneuver and timing (D128), now that W072's stick figures are done: the camera climbs over at most three models driving in step along a road that never runs straight, maybe growing twistier (D147); every model driven by the same path-following controller (D149); the view about 15 m wide, so the stick figures show (D145). Their tire forces need `fcn_VD_simulateModel` to give them out (W107 first) · E 2–3 h
  - Wider use of the stick figures (Sean 2026-12-12 4:13 AM): "improved stick figure-like representations of the vehicle that are appropriate to their respective models. That would help a lot of the demos". The other demos switch to `fcn_VD_plotVehicleStickFigure` under W093.
- W070 (Sean light) Demo: animated model ladder, after W095 and W072 (W071, W073 done) · E 2–3 h
- W075 (Sean light) Doc: the models side by side, with W072's stick figures and W070's pictures (D140) · E about 2 h
- W093 (Sean light) Demo look fixes seen while writing W082 (2026-12-11): the story lines run past the figure's right edge in 6 demos (workflow 1 and 2, rk4VsSimulink, maneuvers, tires, assessment; wrapping them adds lines to the story strip, so Sean judges the look); legends cover data in the plotting demo · E 1 h
### Medium
- W066 (Sean light) RK4 vs Simulink: the dt7dof closed loop (path following) matches to 1E-10 (2026-12-11, `script_compare_dt7dofPathFollowing_MATvsSIM`, PASS; `Documentation_VDClass_RK4vsSimulink.md` section 5). Left, each needing Sean's route: (a) the two friction-estimation models (steering control, full control) cannot run: they call `sfcn_estimateFrictionForce`, never in this repo (find it, strip the estimation, or move to old code); (b) step 4, the current `fcn_VD_dt7dofRK4`/`st5dofRK4` against Simulink: those add drag, rolling resistance and the brake split the Simulink models lack, so what to match is a decision · E 1–3 h after the routes
- W069 (Sean light) Demo: MATLAB = Simulink, all five rungs. Retagged 2026-12-11 3:49 AM: for st5dof and dt7dof the MATLAB side the comparisons match is the old open-loop code, not the public `fcn_VD_st5dofRK4`/`dt7dofRK4` (those add drag, rolling resistance and the brake split), so which pair the demo shows is W066's step-4 decision · E 1.5–2 h after it
- W010 (Sean light) Steering lag as an opt-in model state: the actuator `fcn_VD_controllerSubsystemSteeringFirstOrder` is built and tested (2026-12-11 3:30 AM, PASS). Left: Sean's OK on how it plugs into the closed-loop solvers (a new option such as `SteeringSubsystem=` beside `SteeringController=`, D082), then the wiring and a test that a lag changes the path · E 1–2 h after the OK
- W052 (Blocked: on Sean, which route; found 2026-12-11 2:50 AM) Friction-utilization Simulink script: D088's "fix it" cannot be done as it stands: the script runs a model that is not in the repo (`mdl_VD_simulateFrictionUtilization.slx`), loads data files that are not in it (`sc2pm`, `pm2sc`, a vehicle trajectory), queries a road database, and adds another person's folders to the path. Routes: (a) rewrite it on `mdl_VD_dt7dofModelFriction.slx` and `reference_traversal.mat`, keeping only the friction-utilization plot (E 2–3 h, may need the model's inputs explained); (b) move it to old code. · E see routes
- W049 (Blocked: on Sean's DONE EDITING of `Documentation_VDClass_ManeuverEnvelopes.md`) No-maneuver zone: the design-file section (function done) · E 20 min
- W100 (Unattended: unblocked, release Templates_2026_12_12 is out with bootstrap v1.4, seen in its W103 receipt 2026-12-14; request REQ_VDClass_W100) Every path clean-up message comes from `fcn_DebugTools_cleanPath`'s verbose mode, the same in all repos, and is not wiped by the menu (D134; replaces W099's items on the display). After that bootstrap: remove the menu-header lines, `pathBeforeSetup` and `fcn_INTERNAL_findRepoRoot` from `script_demo_VD.m` · E 10 min
  - W099 and W100 taken as DebugTools W051 (2026-12-12 3:11 AM), one release; it also found that libraries with a digit in the name (CarMesh3D) stayed on the path. Done in DebugTools_2026_12_12 (receipts and Sean, 3:52 AM): the clean-up takes off every other repo by itself; its report is off by default (`Report="none"`, `"oneLine"`, `"summary"`, `"everyFolder"`), so that other repos' silent code stays silent; the menu no longer clears the screen before its first page. The clean-up stopgap is gone (W099, finished); the menu-header lines stay until W100. Seen 2026-12-12 4:53 AM in Templates' README: its bootstrap v1.4 asks for the one-line report; take it once Templates says it is released.
- W102 (Blocked: on DebugTools, REQ_VDClass_W102, sent 2026-12-12 3:32 AM) The release check warns when a released entry is still in full (D136) · E 5 min here
- W104 (Blocked: on _Kit, REQ_VDClass_W104, sent 2026-12-12 3:32 AM) Claude's release steps include the cut, as a must (D136) · E 5 min here
- W097 (Blocked: on PlotRoad, REQ_VDClass_W097, sent 2026-12-12 2:30 AM) Move the general map drawing of `fcn_VD_plotDriveOnMap` to PlotRoad (D131). After PlotRoad's release: take that release here, and make the VDClass function a short one that looks up the vehicle's numbers and calls PlotRoad's; same name and inputs, same tests (BUG case 90001 too) · E 1–2 h
### Medium to low (D139: the map export, then the tire truth model and what depends on it)
- W096 (Blocked: on the OSM repo, not created yet; Sean 2026-12-12: "Maybe in 2 weeks") Only the export to that repo is left; the rest is released. Route from place to place on OpenStreetMap as a VDClass reference path (Sean 2026-12-11 1:32 PM); built here, exported later (D129). Done 1:50 PM: campus extract in `Data/OSM_PennStateUniversityPark/` (4.9 MB, ODbL, D130, LICENSE.txt), and a scratch prototype (`Project_VDClass\scratch\claudeRun_osm_route.m`). It reads the file, builds a directed graph of the drivable roads (one-way streets and no-vehicle tags respected), and finds the shortest route: Reber Building to Berkey Creamery is 1,476 m, North Burrowes Rd then Curtin Rd. It turns the route into [X Y] every 1 m with GPSClass and draws it with PlotRoad (`Images/W096_routeReberToCreamery.gif`). Sean 2:03 PM: "This route looks good", and asked for speed limits. Done 2:07 PM: OSM's `maxspeed` tag gives a limit for the whole route (15 mph on both roads; 296 drivable ways in the file carry one, 15 to 45 mph). The reference path now carries a limit per 1-m point in m/s, and `Images/W096_routeSpeedLimits.gif` colors the roads by limit. Sean 2:12 PM: test-drive the route with dt7dof "as fast as possible" before the library work. Done 2:17 PM (scratch `claudeRun_osm_drive.m`, `claudeRun_osm_driveSweep.m`):
  - the route is smoothed (25 m Gaussian, within 0.51 m of OSM);
  - a friction-circle speed plan uses 85 % of mu g at mu 0.75, with engine power capped;
  - dt7dof drives it with `lookAheadP` steering and a speed controller that follows the plan with 1 s preview, through the `TorqueController` option;
  - results: 57.7 s against the plan's 53.2 s and 219 s at 15 mph; top speed 91 mph; path error peak 0.90 m, RMS 0.26 m (look-ahead 15 m, gain 0.08, best of 12);
  - the softest setting (10 m, 0.02) spun out;
  - `Images/W096_dt7dofFastestRoute.gif`.
  - Sean 2:19–2:22 PM asked for the drive colored by speed, red (slow) to green (fast), keeping the one-hue version too, and for a camera that follows the car. Done 2:30 PM with `claudeRun_osm_driveViews.m`: `Images/W096_dt7dofSpeedColored_redgreen.gif`, `_blue.gif` (on the dark street map), and `W096_dt7dofFollowCamera_satellite.gif` (car to scale with steered wheels on PlotRoad's satellite map, 44 m window, 5x real time, 8.2 MB).
  - Sean 7:24 PM: "Yes, build them". Built by 7:48 PM: 8 functions with test scripts (all pass), in `Functions/Maps/` and `Functions/ControllersDriver/`; demo `DemoScripts/script_demo_VD_osmRouteDrive.m`; doc `Documents/Documentation_VDClass_DemoExplanation_OSMRouteDrive.md` (its name since 2026-12-12). The images were redrawn with the library functions. The library run takes 59.2 s to a full stop (the prototype's 57.7 s was to within 3 m of the end). Found by the tests: the prototype's smoothing pulled each end of the path in by 1.7 m; fixed.
  - `fcn_VD_planSpeedFrictionLimited` overlaps the older `fcn_VD_computeSpeedProfile` (A. Batchu, after Gao). A test shows they agree within 0.3 m/s. Keep both, or merge them: Sean's choice.
  - Sean 2026-12-12 1:57 AM, before merging: the camera view jumps around. Fixed (B012), animation redrawn.
  - Sean 2026-12-12 2:22 AM, before merging: should `fcn_VD_plotDriveOnMap` live in PlotRoad (Q145), and should the doc be a `_DemoExplanation_` one, with the demo on the menu (Q146)? Answered: merge now, move after (D131, W097); on the menu for new users, doc renamed and reworked (D132). Done 2:30 AM: menu item 7, test 20018 (the demo takes 9 s hidden).
  - Merged (MRG004, PR #11, `a356697`) and released as VDClass_2026_12_12 (Sean, 2026-12-12 4:52 AM). Left: the export to the OSM repo (D129).
- W092 (Sean heavy) THINK: the load-sensitive tire for Sean's next task (D126, Q136 C): load-proportional Cα, relaxation length, error budget about 10 %, what "friction" means in the docs; paused 2026-12-09 5:06 PM · E 30–60 min with Sean
- W076 (Sean light) Tire-model comparison menu demo, after "Tires" (D117); plan in `Documentation_VDClass_DemoExplanation_TireCurves.md`; the saturated linear tire (W083) joins it · E 1–2 h
- W086 (Sean light) Magic Formula load stages made physically right (B010, B011): one tire both directions, Mz from Fy × trail · E 3–4 h; after W076 (D118)
- W085 (Unattended) Contact patch and trail: patch length checked against published data (diagram done) · E 1–2 h
- W089 (Sean light) Sort LargeData's tire references, keep/drop per item, per model as each comes up (D125, Q135 A); Sean then removes and backs up · E 2–3 h
- W078 (Sean light) Pneumatic trail and kingpin geometry into the vehicle parameters · E 2–3 h
- W079 (Unattended) Dugoff and LuGre on the template plot · E 2 h; LuGre 4–6 h
- W084 (Sean light) Every tire model into `Functions/TireModels/`; plan first (callers, Simulink) · E 2–4 h
- W077 (Blocked: on Sean, for the paywalled Pacejka Appendix 3 parameter set) Magic Formula MF 5.2 aligning moment and a figure reproduced from a full published set (stages 0–3 and load stages done) · E 2 h
### Low
- W002 (Unattended) Check GitHub for newer library releases · E 15 min
- W001 (Blocked: the 4 left wait on W002, on W066's route for the friction-estimation models, and on a lab UDP address Claude does not open) Placeholder tests: 28 of 33 real (8 Simulink model tests made real 2026-12-11 3:18 AM, all PASS)
- W004 (Blocked: on RepoCensus, REQ_DebugTools_W053) Caller finder (the reverse of requiredFilesAndProducts). DebugTools declined it 2026-12-12 4:01 AM: Sean decided that searches over other repos live only in RepoCensus, and DebugTools passed the request on
- W016 (Sean light) Component families in subfolders (with W084) · E 3–5 h
- W017 (Sean light) Merge st/dt duplicates; W018 reorder dt7dof wheels; both plan first · E 6 h and 4 h or more
- W012 (Sean light) Moves and deletes from the old-code survey: Sean decides, Claude applies · E 30 min (+15–30 min of Sean's)
- W015 (Sean light) Folder layout and naming rule, then Sean's review · E about 1 h
- W014 (Sean light) Sean reads the README "About" · 10 min of Sean's time
- W034 (Sean light) Sean rewords README guideline C2 · 15 min of Sean's time
- W023 (Blocked: on W016, W017) Tire-model homework · E 3 h or more
- W030 (Blocked: on Sean's Q023–Q025) W030/W032 road surface and tire family · E 15 min of Sean's
- W039 (Blocked: on Sean creating the maneuver repo) Move the parking code there · E about 1 h
- W059 (Blocked: on Sean's Q089, one click) Old steering-controllers demo off the menu · E 5–10 min
- W060 (Blocked: on Sean saying the mailbox system is ready) Change request to Templates · E 20 min
- Bugs left: B005 (unblocked 2026-12-19, D212: CG 1.63 m stays, axle masses set to match; the same re-save also updates B004's old help text in the file)
### Someday
- W009, W021, W024, W028, W036 (b), W037, W038, W046 (Parked section)

### The former "Now" section (until 2026-12-15 01:58), unchanged
*At most two items, each with what "done" looks like.*
- W095, on Sean's GO; W107 (the wheel order, and the tire forces it should give out) comes first, since the ladder's stick figures need them. Done when: the five rungs drive the winding road under the climbing camera, with their stick figures, and Sean has judged the GIF.

### The former "Next" section: details by ID, unchanged
*Details for the Priorities lines (moved here from the list at the 2026-12-11 redraw, unchanged). Format: `W### [level] (Off|On) Title — done when: … — links`*
- W092 [High] THINK round (Q136 C, 2026-12-09 4:42 PM): before W086 or W076, with Sean, on the load-sensitive tire for his next task (D126): which model, what "validated" means, what the task needs. Sean's 4:58 PM views (current models driven by friction and cornering stiffness; Cα scaled with load is common; Mz not used in dynamic simulation; a higher-order truth model with a suspension at each corner and vertical road geometry; bias toward a relaxation-length term; load-proportional is fine; LuGre physical but hard; Dugoff's coupling ad hoc; validation only model-vs-model; about 10 % error, so 1 % accuracy is wasted; camber someday) and 5:06 PM (friction is not a tire property: define the term in the tire docs) are in the session record; to be written into a D-item when Sean decides.
- W086 [High] Magic Formula load stages made physically right (B010, B011; Sean 2026-12-09 10:18 AM: "I would much rather have a working function that is physically correct that has a very well-worded and clear explanation that certain portions are estimated"): one tire for both directions in each figure (peak Fx within 10 % of peak Fy; published sets kept only as reproduction checks, labeled as such); an aligning moment from every load-stage function, as Fy times a pneumatic trail estimated from the contact patch length (W085), with the missing coefficients' meaning documented. After W076 (D118 ← Q127 A).
- W085 [High] Contact patch and trail (Sean 2026-12-09 10:06 AM): diagram done 10:34 AM (`Images/W085_brushTrailDiagram.png`, TireCurves section 6.1). Left: the repo's patch-length estimate compared with published data, and the diagram's script into the repo if kept.
- W089 [High] Sort LargeData's tire references (D125, Sean 2026-12-09 4:37 PM): assess each item against VDClass's tire models: does it add a model, back up an assumption (e.g. the brush trail L/6, the patch-length estimate, Fx peak about 5 % above Fy), or give usable parameters? Results in one review doc with a keep/drop row per item and its citation; Sean then removes what is not kept, and only then backs LargeData up. LargeData is a holding spot until then (copies safe in VDCore's cold storage). Order (Q135 A): per model, as each comes up: Lesson 26 with W085/W086, Lesson 29 with W079, the rest last; after W076. Sources (W087, finished): cite in the docs, copy nothing into committed files (D121).
- W081 [High, Blocked] REQ_VDClass_W081 to DebugTools (sent 2026-12-09 10:10 AM): NaN in `_of_numbers` input checks, a clearer message or a decision on NaN. Taken as DebugTools W048 (2026-12-10 10:44 PM): clearer message and header text under way; whether NaN is allowed goes to DebugTools' owner. Reaches VDClass through a DebugTools release.
- W088 [High, Blocked] REQ_VDClass_W088 to RepoCensus (sent 2026-12-09 4:33 PM): its cross-repo sweep checks that `LargeData/` is git-ignored and nothing under it is tracked (Q134 A, replacing Q133's in-repo test).
- W091 [FINISHED 2026-12-11 2:21 AM, released in VDClass_2026_12_11; entry kept until the next tidy] Body pitch and roll from accelerations (REQ_AnimateCar3D_W013, taken 2026-12-11 12:47 AM; D127 ← Q137 B, Q138 A): built by 1:30 AM as `Functions/BodyMotion/fcn_VD_calcBodyPitchRollFromAccel.m` with its test (PASS; same numbers as AnimateCar3D's copy in 4 cases, `scratch\claudeRun_W091_tests.m`; commit a43ef26). Changes from the offered copy: DebugTools input checks (D107), so inputs must be K x 1 columns; ISO signs and the steady-turning form of the sideways acceleration stated; TESTs 20005–20006. MRG002 withdrawn (L019): it waits on the branch for the next large update. Left: the receipt's Done line with the release name. Later, its TO-DO (each wheel's load from the same accelerations) ties to D126.
- W057 [FINISHED 2026-12-08 04:34, see Finished; entry kept until the next tidy] (Off) `Functions/VD_plot/fcn_VD_plotStickFigure2DOFBicycleModel.m` line ~185: `isfield('L',vehicleParameters)` has its arguments reversed (always false), so L is always recomputed from a and b; the function needs fields `a`, `b` (Sean 00:16: CG to front axle, CG to rear axle), which the Prius file does not have under those names (Demo A builds them: a 1.070 m, b 1.630 m). Done when: fixed with a test. Sean 2026-12-06 23:54: "something I threw together [...] The goal here is "self contained" and "fast progress"."
- W062 [FINISHED 2026-12-08 04:34, see Finished; entry kept until the next tidy] (Off) ← Q087 A (D086): `Images/tuneLookAheadController.gif` (README) regenerated from `script_demo_VD_tuneLookAhead.m` instead of the scout data. Done when: the GIF is from the demo's own run, frames checked, Sean looks.
- W052 [High] (Off) ← W011 finding F1: `Functions/dt7dof_Simulink/script_simulateFrictionUtilization.m` calls `fcn_VD_plotStationFrictionUtilization`, `fcn_VD_plotTimeLateralOffsetError`, `fcn_VD_plotTimeSteeringAngle`, which exist only as `_OLD` / `DEPRECATED_` copies (guess from names; not run). Done when: run hidden; fix proposed or move to old code (Sean decides).
- W049 [Medium] (Off) The obstacle's "no-maneuver zone" (Sean 2026-12-05 11:48; full words in `git show be7f241:Documents/Claude/work_queue.md`): from a nominal start (0 lateral velocity, yaw rate, yaw angle), the set of start positions where every maneuver is blocked. Idea: simulate one envelope, place it at a grid of start positions. Done when: a function returns the boundary, checked against the point of no return straight ahead; design-file section waits for DONE EDITING. Links: W040, D039–D045. 04:47: function and test done (see Done); only the section in `Documents/Documentation_VDClass_ManeuverEnvelopes.md` is left, after Sean's DONE EDITING.
- W006 [Medium] (Off; OFFLINE ONLY: done while Sean is away, D104 ← Q111) ← VDC-W030: callers that index states by number → `fcn_VD_getStateNames` / `fcn_VD_statesToStruct`, model by model; C6 helper mapping `omegaFront/omegaRear` to four wheels. Survey 2026-12-08 6:07 PM: about 300 places in about 60 current files (solvers, tests, 14 demos). Not in the rename release. Done when: each model's callers use names, each with its tests passing; demos students read first.
- W010 [Medium] (Off) ← VDC-W046: steering-actuator lag as an explicit, tested model state (none / first order), opt-in. Now a subsystem controller per D083 (`fcn_VD_controllerSubsystemSteering...`). 2026-12-11: `Functions/ControllersSubsystem/fcn_VD_controllerSubsystemSteeringFirstOrder.m` built: exact first-order lag per step (does not depend on deltaT), returns the step's mean angle, keeps its angle in its own controllerStates, optional rate and angle limits; default time constant 0.1 s is an estimate (E). Its test checks the exact exponential, step independence, both limits and symmetry (PASS). Not wired into `fcn_VD_st2dofClosedLoopRK4`/`st5dofRK4`/`dt7dofRK4` yet: that adds a solver option, so Sean's OK first.
- W056 [CLOSED 2026-12-12, D139; entry kept until the next tidy] Homework variations for VDCore (D073): switch controllers and meet the limits with other knobs; drop or add a limit (settling); the class builds the trade-off plane by hand before Demo B; speed and friction changes on the same maneuver. Draft for VDCore's mailbox in `C:\Users\snb10\Desktop\Claude\Requests\` (skill change-requests); Sean OKs before it is placed.
- W066 [Medium] (Off; On only for Simulink subsystem help) **MATLAB Runge-Kutta and Simulink give the same answers, for dt7dof and st5dof.** Goal (Sean 2026-12-08 7:44 PM): "the goal of the comparison is to ensure that the simulink and Runge Kutta implementations match. If Claude needs help breaking out subsystem blocks, for example the driver controller implementation, please let Sean know." Found 7:29 PM: the old open-loop comparisons (`Functions/ComparisonScripts/ToAddFromOld/script_compare_dt7dofModel_MATvsSIM.m`, `..._st5dofModel_MATvsSIM.m`) still match to 1E-13 in states and 1E-10 N in tire forces, but stop at a retired plot function; the closed-loop and current-solver pairs have never been compared; the dt7dof/st5dof Simulink tests fail inside a function (the models read their variables from the base workspace). Steps, each its own check:
  1. Simulink models run inside a function, so `matlab -batch` and the release test can run them. Pattern to follow (Sean 7:48 PM: "An example of how to stage a simulink model to run inside a function can be seen in the simulink implementations of the st2dof models. Essentially, an empty model is staged as a copy of the existing wiring and parameters are set by a helper function."): `Functions/st2dof_Simulink/fcn_VD_st2dofSimulink.m` makes `Simulink.SimulationInput(model)`, gives it each variable with `setVariable`, calls `fcn_VD_setSimulinkFileFolders`, then `sim(simulationInput)`. So each dt7dof/st5dof model gets a wrapper `fcn_VD_dt7dof...Simulink` / `fcn_VD_st5dof...Simulink` (with its test) in that form, not `SrcWorkspace`.
  2. Open loop: the two old comparisons become active scripts in `Functions/ComparisonScripts/`, current function names and plots, with an assert at the tolerance of `fcn_VD_getTestTolerances` (MATLAB vs Simulink).
  3. Closed loop: steering control and velocity control (`mdl_VD_dt7dofModelWithSteeringControl`, `...WithFullControl`, `...PathFollowing`) against the MATLAB scripts changed in W005, same tolerance.
  4. The current solvers, `fcn_VD_dt7dofRK4` and `fcn_VD_st5dofRK4` (closed loop with `fcn_VD_controllerDriverPath`), against Simulink. Likely needs the driver controller as its own Simulink subsystem: Claude lists what it needs and asks Sean before building it.
  Done when: every pair above is an active comparison script whose assert passes under `matlab -batch`, or a pair that cannot be compared yet is named with the subsystem it waits for.
  Progress 2026-12-08 8:10 PM (Sean 7:51 PM: "try w066 using the method and pattern you identified above, perhaps with one of the simpler cases"): st5dof open loop done, uncommitted: `fcn_VD_st5dofSimulink` (+ test, PASS), `Functions/ComparisonScripts/script_compare_st5dofOpenLoop_MATvsSIM.m` (PASS: every state, slip and force within 1.3E-10, with and without load transfer; Mz only where slip >= 0, B007), figure `Images/W066_st5dofOpenLoop_MATvsSIM.png`. Run inside a function, base workspace empty. Next: dt7dof open loop the same way, then the closed loops.
  Progress 2026-12-08 8:42 PM (Sean 8:37 PM: "Go for W066 and W067, any order is fine"): dt7dof open loop done, uncommitted: `fcn_VD_dt7dofSimulink` (+ test, PASS), `Functions/ComparisonScripts/script_compare_dt7dofOpenLoop_MATvsSIM.m` (PASS, 3 load-transfer cases, largest difference 3.8E-11), figure `Images/W066_dt7dofOpenLoop_MATvsSIM.png`. Results: `Documents/Documentation_VDClass_RK4vsSimulink.md`. Next: closed loops (step 3).
  Progress 2026-12-08 9:41 PM: after the B007 fix (W067), the st5dof comparison asserts Mz too (4.3E-12); both open-loop comparisons PASS again. Next: step 3, closed loops (these also give the 3 closed-loop models their first real run since the fix).
- W067 [FINISHED 2026-12-08 9:41 PM, see Finished; entry kept for its sign findings until the next tidy] (On: Sean decides the fix) **Aligning-moment sign convention in the Simulink brush models (B007).** Split from W066 (Sean 2026-12-08 8:00 PM: "Let's leave this as a B item choice. But let's assign it a different W number because it's a no longer a question of model agreement. It's now a question of sign convention."). Closes Q112 unanswered as asked (A Claude by script / B Sean by hand / C later): the choice stays open under B007. Convention (Sean 8:12 PM): "aligning moment for positive slip angles initially is negative, and for very large slippings becomes positive. For negative slip angles the reverse behavior is seen ... the shape is very similar in sign convention to a negative sine wave that has been cropped after the sine wave crosses the x-axis in both the positive and negative directions away from the origin." Found 8:13 PM (Claude): VDClass's slip angle is `atan(vy/vx) - steer` (`fcn_VD_st5dofSlipAngles` line 95), so a left turn gives negative slip and positive Fy (seen in the st5dof run). The fixed MATLAB brush Mz is negative there, which is physically self-aligning (Mz = -trail x Fy, z up), but by Sean's description it has the wrong sign: it is positive for positive slip. The brush formula also never crosses zero; it falls to 0 at full sliding and stays 0. The Simulink Mz is not odd at all (B007), so it is wrong under either convention. Q113 (flip the slip-angle definition, flip Mz, or discuss first?): C (Sean 8:19 PM: "C, at issue is that it's unclear whether or not one diagram is following SAE convention and another one following ISO. They each have different sign conventions for this variable. Sean can look at this before we do the THINK."). So W067 waits on Sean's look, then a THINK. Sean 8:20 PM: "Your hint tells us that this is ISO standard. That said, the student programming, it may have changed convention in the middle of the diagram without documentation." For the THINK: audit each slip, force and Mz block or function (st2dof, st5dof, dt7dof; MATLAB and Simulink) for which sign it assumes, and note the one consistency rule found so far: with this slip angle, Fy has the opposite sign to slip, so a self-aligning Mz has the same sign as slip at small slip (as the fixed MATLAB function does). Cornering stiffness signs (Sean 8:24 PM asked; Claude checked 8:25 PM, `scratch\claudeRun_W067_stiffness.m`): all positive. Prius file: TireFrontCorneringCoefficient 10.2, TireRearCorneringCoefficient 14.2 (1/rad); `fcn_VD_brushModelParameters` gives Ca st5dof [83363 76183], dt7dof [41681 41681 38091 38091] N/rad; every hand-set `vehicle.Ca` in the test scripts is positive (95000, 110000). Every model puts the minus sign in the force equation instead: st2dof `Fyf = -1*Caf*slip` (`fcn_VD_st2dofTireForcesLinear` lines 167-168; +0.01 rad gives -834 N), brush `Fay = -vehicle.Ca.*sigma_y...` and `Fsy = -(sigma_y./sigma)...` (st5dof lines 97, 104; dt7dof lines 98, 105). Slip angle is `atan(vy/vx) - steer` in st2dof (line 193), st5dof (95), dt7dof (80). The Simulink forces match MATLAB (st2dof comparison; st5dof 1E-10 and dt7dof 1E-12 tonight), so they follow the same signs. The brush Mz (Xi1 = l*Ca*tan|slip|/3, positive Ca) has the sign of the slip angle. Convention settled as ISO, D105 (Sean 8:34 PM): positive slip gives positive Mz near the origin; a local SAE-derived sign change may be needed for the friction estimator. Claude 8:34 PM: the MATLAB estimators (`fcn_VD_st5dofEstimateFrictionCoefficient` line 99, dt7dof likewise) invert the fixed brush formula after `sign(slip_angle).*aligning_moment`, so they expect the D105 sign; the Simulink friction models (`mdl_VD_st5dofModelFriction`, `mdl_VD_dt7dofModelFriction`) have their own estimator blocks, not checked yet. Next for W067: read those estimator blocks and the Simulink Mz blocks (st5dof, dt7dof) for their sign; then Sean decides the B007 fix. Done 8:42 PM (`Documents/Documentation_VDClass_RK4vsSimulink.md` section 4): all four Simulink Mz subsystems (st5dof, dt7dofAligningMomentsBrush, both friction models) have B007 (dt7dof run: 9E-13 for slip >= 0, up to 4.2E3 off for slip < 0); the Simulink estimators (`sfcn_estimateFrictionForce_Bicycle`, dt7dof MATLAB Function block) invert that same 2021 formula from "fric est Calculate Xis" blocks with signed tan(slip), so they recover mu for both slip signs (st5dof friction model: median 0.900 both signs, true 0.9). So the local difference is the old formula used consistently, not an SAE flip; a fix must change the Mz blocks and the Xi blocks together (|slip|, sign(slip)*Mz into the estimator, as the MATLAB estimators do). Waiting on Sean: whether and how to fix. Steps: (1) check whether `mdl_VD_dt7dofModel` has the same sign behavior; (2) Sean picks the convention and who changes the subsystem; (3) the fix; (4) 'Mz' back into `comparedSignals` in `script_compare_st5dofOpenLoop_MATvsSIM` (and the dt7dof one).
  DONE 2026-12-08 9:41 PM (Q114 A, Sean 9:30 PM; D106), uncommitted: `scratch\claudeRun_W067_fix.m` added Abs/Sign/Product blocks (names end "W067") to the Mz subsystem of 8 models and to the estimator of 5, each saved in its own release (backups in `Project_VDClass\backups\2026_12_08_W067_models_before_fix\`). Three of the 8 were beyond the four Sean named (dt7dof PathFollowing, WithFullControl, WithSteeringControl: same block). Checks: Mz vs MATLAB for slip < 0 went from up to 4.2E3 off to 7E-13; friction estimate median 0.9000 for both slip signs (true 0.9); all 8 old tests pass (the 3 closed-loop ones are placeholders: wiring checked, no unconnected port); st5dof comparison asserts Mz again (4.3E-12). `mdl_VD_dt7dofModel` has no Mz block, so step (1) needs nothing. Results: `Documents/Documentation_VDClass_RK4vsSimulink.md` section 4.1.
- **Two demo threads (Sean 2026-12-08 11:51 PM),** W069–W075. Sean: "The completion of the Simulink to MATLAB comparison suggests that at least for the main model families that we have so far, we've done a pretty good job of populating the side-by-side stacks of solution methodologies on both the MATLAB and Simulink side. There's holes to fill, but not critical differences." Found 11:53 PM (Claude): every rung already has a MATLAB RK4 and a Simulink wrapper (`fcn_VD_kinematicPointMassRK4`/`...Simulink`, `fcn_VD_kinematicBicycleRK4`/`...Simulink`, `fcn_VD_st2dofRK4`/`...Simulink`, `fcn_VD_st5dofRK4` + `fcn_VD_st5dofSimulink`, `fcn_VD_dt7dofRK4` + `fcn_VD_dt7dofSimulink`); menu items `rk4VsSimulink` (st2dof only) and `modelLadder` (3 rungs, D030: "st5dof, dt7dof and others join later") are the starting points. Placement: Medium, after W066, W010, W056, W045, W031 (D108 ← Q116 C).
- W069 [demo] (Off) **Menu demo: MATLAB and Simulink give the same answers, for every model.** Sean: "The one branch is simply to show that Simulink and MATLAB are essentially the same thing. The target audience for this repo includes students who may be more familiar with one or the other. And showing that this choice has really no accuracy repercussions is a good thing to do. That could be as simple as showing a simple maneuver test for each of the degrees of freedom model and for each showing that both MATLAB and Simulink give exactly the same answers to the levels of reasonable numerical accuracy." Grows `script_demo_VD_rk4VsSimulink` from st2dof to all five rungs: one simple maneuver each, the two paths overlaid and the largest difference per model against the tolerance (one row per rung). Includes listing the "holes to fill" (rung × MATLAB, Simulink, comparison script, closed loop) in `Documents/Documentation_VDClass_RK4vsSimulink.md`. Needs W066 (st5dof/dt7dof comparisons done; point mass and kinematic bicycle wrappers to check against). Done when: the menu item runs all five in about 30 s, each asserted, figure in the review doc.
- W070 [demo] (Off, after W095 and W072; W074's THINK is folded into them, D140) **Menu demo: the model-complexity ladder, animated.** Sean: "we're climbing up the model complexity ladder and we really haven't documented the models very well side by side. This is also another key purpose of this repo, namely to show students that higher complexity does often give more fidelity but can create more opportunities for confusion parameter mismatch, errors in assumptions. etc. We really need a demonstration option that shows the point mass model doing some type of complex trajectory then a kinematic model then the 2 degree of freedom bicycle model then the 5 DOF model then the 7 DOF model, etc." Layout (Sean): "visually, there's usually just two models on the screen, that are being compared. Side by side, with the same exact trajectory. And perhaps a third fade out trajectory that's occurring. An easy way to do that is to have the trajectories mostly be left to right, and to have the camera or view essentially pan with the vehicles. Uniformly in speed. And the trajectory of the lower order model slowly drops off the screen while a new trajectory for the higher order model begins to appear above [...] an animation done well very clearly shows the differences in models far better than explanations." Grows `script_demo_VD_modelLadder` (now 3 rungs, still figure) into the animated 5-rung ladder; built from W071–W073 and W074's course. Done when: the menu item plays the ladder, a GIF of it is in `Images/` for the README, Sean judges the look.
- W071 [helper] (Off) **One call runs any rung on the same inputs.** A function that takes a model name and one input set (steering, wheel torque or speed, friction, one vehicleParameters) and returns one common trajectory struct: `[t X Y yaw speed]` plus what the drawing needs (front and rear road-wheel angles, per-wheel torque, slip angles where the model has them). It is also where parameter mismatch shows (which parameters each rung uses, and which it ignores or derives). Done when: all five rungs return the same struct, with a test script.
- W072 [helper] (Off, look On) **A drawing for each rung, one pose at a time** (axes handle in, graphics handles out, so an animation only updates them). Sean: "a point mass model could literally just be a circle with the bounding box of the vehicle attached to it. And because the point mass model has no orientation state, the box simply travels at exactly the same orientation always. A kinematic bicycle model is just a box attached to a bicycle where the front tire always points exactly in the direction of the path underneath it. A 2 degree of freedom bicycle model is the same bicycle model, but now the front and rear tires clearly have angles relative to the path. The 5 DOF model now can speed up and slow down and so would show up as a vehicle that actually slows down on the turns and then speeds up again after. Its tires would also probably be color-coded as green for full torque blue for idle, and red for full brake. So that students could see intuitively that the tires were individually different. The 7 DOF model suddenly adds 4 tires instead of 2." Starts from `fcn_VD_plotStickFigure2DOFBicycleModel` (W057). Done when: five drawing functions (or one with a Model option), each with a test, and a comparison sheet of the five for Sean's look.
- W073 [helper] (Off, look On) **Animation engine for paired models.** Camera panning left to right at a uniform speed; lanes stacked, the lower rung's lane sliding off the bottom while the next rung's lane appears above; fade out/in of a model and its trace; GIF/video export (reuse W062's GIF code). Takes W071 trajectories and W072 drawings, so it knows nothing about models. Done when: a test animates two dummy trajectories, hidden, and writes a GIF.
- W074 [CLOSED 2026-12-12, folded into W095 and W072 (D140); entry kept because W095 uses its questions] **The ladder's course: which trajectory exercises every rung.** Sean: "what's the trajectory going to be? That exercises the model's pretty clearly. Across maneuver sets. Speeds, conditions. etc." and "how do we display the model complexity to the user in a way that is intuitive?" A THINK first: straight → curve → speed change (brake into the curve, drive out) → a friction change? Which moment shows each rung's added state (orientation, tire angle, slip, speed, four wheels), and at which speeds the rungs part. Done when: Sean picks the course and the order of pairings; written in a design file. When (D109 ← Q117, Sean 11:57 PM): "After developing a comparison of tire models (another script_demo item we need to discuss tonight)". That tire-model demo gets its W-ID when Sean and Claude discuss it.
- W075 [doc] (Off, review On) **The models side by side, documented.** `Documents/Documentation_VDClass_ModelLadder.md`: per rung, its states, inputs, parameters (and where each comes from), assumptions, what it adds over the rung below, and the mismatches a student can trip on (for example linear Ca in st2dof vs the brush tire in st5dof/dt7dof; B005). Figures from W070/W071. Done when: Sean has read it.
- W076 [Active] (Off, look On) **Tire-model comparison: the template plot, README and demo.** Sean 2026-12-09 12:06 AM: "we really haven't compared the different tire models yet. Right now we've got the linear tire model, and a brush type tire model. Other models would include a saturated linear, the Dugoff model, the magic tire model, and the LuGre model." 12:19 AM: "getting the plots of the models set up first is a good idea. That way we can visually tune the model behavior to match, for example, peak friction, sliding friction, cornering stiffness, etc. As well, we can establish sign conventions to make comparisons clearer. [...] please create a README document for the tire models that will live in the documents folder. Please set up a template plot that we can use to model the lateral, longitudinal, and aligning moment force on the tire I suggest that the y-axes be normalized by a tire's normal force for now [...] The x-axis will be in radians, percent slip (different for traction and braking), and radians [...] Let's use the vehicle parameters from the Prius". Done 12:28 AM, uncommitted: `Functions/VD_plot/fcn_VD_plotTireCurves.m` + test (PASS, 5.7 s; DEMO 10001 = linear and brush, Prius front axle), `Images/W076_tireCurves_linearBrush.png`, `Documents/Documentation_VDClass_TireCurves.md`. Next: grow the `tires` menu demo (`script_demo_VD_tires.m`) onto the template as models are added. Done when: every built tire model is on the plot in the menu demo, and Sean judges the look.
- W077 [Active] (Off, equations checked On) **Magic Formula, coded in its stages** (Sean 12:19 AM: "The magic formula actually has several intermediate approximation phases that we might as well code also. As it could teach students more directly what the terms in the model actually do in terms of the curve's shape."). Stages from Lesson 26 (file slides 17–32; Sean's numbers are one lower): sine, shape C, curvature E, shifts, load. The load stage follows a published version (Sean 12:25 AM: "I don't actually trust these slides because they're quite dated"): Q122 (which version), Q124 (how Claude reads the references); Q119/Q120 were never asked as clickable questions and are replaced by Q122/Q123. Sean 1:28 AM: "The refs I could find, and we need to cite these in the code: http://www.racer.nl/reference/pacejka.htm https://publications.tno.nl/publication/34606988/ORSVMS/schmeitz-2013-mftyre-presentatie.pdf" (every W077 function header cites them). Plan and sources: `Documents/Documentation_VDClass_TireCurves.md` sections 4–5. Done when: each stage is coded with tests (each reduces to the one before; matches linear and brush at small slip and peak; ISO signs; a figure from the source reproduced), and is on the template plot.
- W078 [Active] (Off, then On) **Pneumatic trail and kingpin geometry as vehicle parameters.** Sean 12:19 AM: "pneumatic trail and the kingpin axis. That said, I don't think these specific parameters are even contained in the parameter definitions. which suggests that we want to eventually add these and put that in. Expectation into the parameter entry code elsewhere in this same repo. But we can use some reasonable approximations to start." Done when: fields, defaults with sources (E where estimated) and checks are in the parameter entry code (`fcn_VD_getStudentVehicle`, `fcn_VD_processParameters`), with tests. Also check the brush trail factor (README TireCurves section 3 item 2: patch length/3 vs the textbook's length/6).
- W079 [Active] (Off) **Saturated linear, Dugoff and LuGre on the template plot**, each matched to the brush model at small slip and at the peak. LuGre carries internal states, so it also needs the interface decision in `Documentation_VDClass_TireModels.md` (Q023/Q024, W016). Done when: each is coded with tests and on the plot.
- W045 [Medium] (Off) Leftover of the brake-and-swerve work: why st5dof ends 3.42 m and dt7dof 3.66 m with firm braking. Write-up in scratch.
- W031 [CLOSED 2026-12-12, D140; entry kept until the next tidy] ← D024: target X = max(2 x tuned best worst-case error, 0.10 m) over the vehicles in the repo: reachable, not trivial, similar across vehicles? Done when: a table, and Sean's call.
- W001 [Low] (Off) ← VDC-W038: 28 of 33 placeholder tests real. 2026-12-11: the 8 runnable Simulink model tests (`script_test_mdl_VD_*`: KinematicPointMass, KinematicBicycle, FirstOrderEngine, st2dof, st2dofClosedLoop, st2dofSlipAngles, st2dofTireForcesLinear, dt7dofModelPathFollowing) now check MATLAB-twin agreement and a hand-worked value each, all PASS. Left: snapLookAheadPoseOnToTraversal (needs W002), fcn_udpDB2V_receiveFriction (opens a UDP socket on a lab address; not run by Claude), the dt7dof WithSteeringControl and WithFullControl models (cannot run: missing S-function, W066; their scripts now say so).
- W002 [Low] (On: network) ← VDC-W039: check GitHub for newer releases of the 8 libraries in `Utilities\`; install the new DebugTools and rerun the release check.
- W003 [Low] ← VDC-W063: release check looks for literal `MATLABFLAG_VD_FLAG_CHECK_INPUTS` text; check whether the new DebugTools fixed it.
- W004 [Low] (Off, then On) ← VDC-W056: caller finder (reverse of `requiredFilesAndProducts`), as a change request to DebugTools. Sent 2026-12-11 3:23 AM as REQ_VDClass_W004 (six kinds of use: direct calls, names in quoted text, prefix lists, handles, Simulink blocks, comments); declined there and passed on to RepoCensus (Priorities, W004).
- W012 [Low] (On) ← VDC-W049: Sean approves the moves and deletes from W011's survey (`C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W011_oldCodeSurvey_summary.md`).
- W014 [Low] (On) ← VDC-W054: README "About" rewritten 2026-12-03 (Claude's guesses listed in the old entry); waiting for Sean's read.
- W015 [Low] (Off) ← VDC-W044: folder layout and naming rule (partly settled by D061, D064, D065, D083); Sean reviews.
- W016 [Low] (Off) ← VDC-W060: component families in subfolders with one interface each (`TireModels/`, path-tracking controllers, `RoadSurfaces/` done). TireModels first (HW2).
- W030/W032 [Low] (Off, then On) Road-surface look-up and tire-model family: design notes drafted (`Documents/Documentation_VDClass_RoadSurface.md`, `..._TireModels.md`); friction slice built (W048); waiting on Q023–Q025.
- W017 [Low] ← VDC-W061: merge st/dt duplicates into one N-wheel function each. W018 [Low] ← VDC-W066: reorder dt7dof wheels to C5. Both need a plan first.
- W020, W022 [Low] ← VDC-W032, W034: dt7dof and st5dof closed loops; likely covered by the `SteeringController` option (W045); to check and close.
- W023 [Low] ← VDC-W051: tire-model homework "HW2"; needs W016, W017.
- W034 [Low] (On) ← D032: README guideline C2 wording, shared with VDCore and 2026Fall; Sean rewords all three.
- W039 [Low] (On) Maneuver repo (Sean 2026-12-04 17:36): needs Sean to create the repo; first homes the parking code and the HW4 parking script held in scratch (not opened).
- W059 [Low] (On) Old `script_demo_VD_steeringControllers.m` off the menu: Q089.
- W060 [Low] (On) Change request to the Templates owner (D085): held until Sean says the mailbox system is ready.
- From the former "Blocked" section (until 2026-12-15 01:58; the item is finished and also listed under Finished): [x] ~~W065~~ DONE 2026-12-08 1:47 PM: the kit's receipt says Done (Kit commit 8b9520d, installed by Sean 12:53), and the installed `%USERPROFILE%\.claude\CLAUDE.md` line 38 holds "Results for review go in one Markdown file, GitHub-ready" (checked by Claude). Still to come on the kit's side, as its own items: `design-files.md` and the figure resolution. Was: Waiting on _Kit: REQ_VDClass_W065 (sent 2026-12-08 12:11; Sean 12:11: send L013, Markdown docs as GitHub-ready previews with embedded figures, to the kit for the global rules and skills). Closes on the kit's Done receipt, checked through its Check line. Taken as Kit W052 (12:11); Check after install: `%USERPROFILE%\.claude\CLAUDE.md` contains "Results for review go in one Markdown file, GitHub-ready". Kit Q218 answered A (12:43): `Images/`, linked `../Images/<name>.png`, as VDClass already does; Templates asked to widen `README_IMAGES.md`.

## Bugs (open)
- B016 FIXED 2026-12-22 (D263; test: BUG case 90001 of `script_test_fcn_VD_st2dofClosedLoopRK4`) (Sean, 2026-12-22 11:42 AM, Q338 C, on the tire relaxation demo, panel 2, step 2): "Adding lag should not cause yaw rate to oscillate - this is a very odd behavior. Looks wrong. Was lag added as a 1st order term? Seems like it was. Low speed behavior, in particular, would never oscillate this way." Repro: `script_demo_VD_tireRelaxation`, 5 m/s, "circumference". Expected: no lasting swing. Actual: 50% overshoot, still swinging 3.4 s later. Found (`scratch\claudeRun_B016_yawSwing.m`, `claudeRun_B016_fixes.m`): the code solves its equation exactly; the swing comes from the loop (lagged force, car motion, slip) with a length of 2.0 m, which makes the tire side-ways as soft as 33 kN/m per axle. With one rolling radius (0.32 m; Pacejka's guideline, as quoted by Wikipedia) and a 3.5 Hz steering actuator the overshoot is 7%, settled in 0.33 s. Also from Sean: no dotted lines on panel 2 (done: solid).
- ~~B015~~ FIXED 2026-12-22 (D250): with one tire in the air, the tire library's brush gave zero force for another tire on the ground. Expected: the grounded tire keeps its force. Test: `script_test_fcn_VD_tireModel`, BUG case 90001.
*Full B-items are kept here until closed (skill debugging).*
- ~~B014~~ FIXED, confirmed by Sean 2026-12-12 4:13 AM; remove from this list at the next tidy. (found 2026-12-12 3:38 AM by Sean, rerunning demo 7) "if the demo is rerun and the figures are already open, they move around all over the place". Repro: draw `fcn_VD_plotDriveOnMap` in a figure, move it, draw again. Expected: it stays. Actual (old code): back to [0 0 660 720], and undocked. Cause: the function set the figure's Position at every call. Fix: size and place only for a new figure. Guard: BUG case 90002 in `script_test_fcn_VD_plotDriveOnMap`, and menu test 20018 for the demo's three windows. Closes when Sean sees it; the same in three other demos is W106.
- ~~B013~~ FIXED, confirmed by Sean 2026-12-12 5:01 AM ("Confirmed. It's fixed. We can close B013."); remove from this list at the next tidy. (found 2026-12-12 2:49 AM by Sean, running `script_demo_VD.m` after W098) "I'm still not seeing the path cleanup occur"; 2:51 AM "it also looks like it didn't run at all"; 2:52 AM "the VD core path items are still there". Two parts:
  - Nothing is seen: the menu clears the Command Window as it opens (`fcn_DebugTools_menuManageSelections` line 548), wiping the clean-up's report; with nothing to remove, it prints nothing at all. Claude's W098 test had the menu off, so it missed this. Fixed in the script: the menu shows the result above its table (tested hidden with the real menu, `claudeRun_B013_menuShowsCleanup.m`: PASS).
  - VDCore's folders stay. Likely cause, not yet confirmed in Sean's MATLAB: `fcn_DebugTools_cleanPath` keeps, on purpose, a folder that has no function name in common with this repo, and takes off only library copies and same-name folders. Sean about 2:53 AM, Q147 (A): every other git repo comes off, here now, and DebugTools is asked to do it (D133, W099). Built: a section of `script_demo_VD.m` after the setup; the same test now has a made-up repo with no names in common, which comes off: PASS. Closes when Sean sees VDCore gone; if not, `Project_VDClass\scratch\seanRun_pathReport.m`, run by Sean, shows why.
- ~~B012~~ FIXED 2026-12-12 2:09 AM; remove from this list at the next tidy. (found 2026-12-12 1:57 AM by Sean, in the camera-on-the-car animation) `fcn_VD_plotDriveOnMap`, follow view: the map's width and the colorbar jump from frame to frame. Repro: the GIF of release candidate `99732c2`: the colorbar moved in 104 of 119 steps, the map's right edge in 70. Expected: only the map's content moves. Cause: with the colorbar placed automatically, MATLAB fits the map and the colorbar together again when the longitude labels change (2 or 3 of them as the camera moves); with no longitude labels, or no colorbar, the map never changed width. Fix: the map's and the colorbar's places are set in the code; tick spacing and decimals are fixed; the title is lined up on the left. Also fixed: the first GIF frame's colors differed slightly from the later ones. Guard: BUG case 90001 in `script_test_fcn_VD_plotDriveOnMap` (fails with the fix taken out: 858 pixels, width 0.44 to 0.51). The two speed animations do not have the problem (0 of 49 steps).
- B010 (found 2026-12-09 10:18 AM by Sean, reading TireCurves section 5.1 item 1) The 1989-form load-stage figure and test pair two different tires: the lateral curves come from Claude's illustration a-set (peak Fy/Fz = 1.0), the longitudinal curves from Racer's Genta (Ferrari) b-set (peak Fx/Fz = 1.69). Sean: "the friction ellipse does not allow significant variation in the peak lateral force versus the peak longitudinal force [...] That isn't physically possible." Repro: `script_test_fcn_VD_tireMagicFormulaCoefficients1989`, DEMO figure (`Images/W077_magicFormulaLoad1989.png`). Expected: one tire in both directions, peak Fx about 5 % (at most 10 %) above peak Fy (Sean). Actual: 69 % above. The function computes each direction from whatever coefficients it is given; the mix is in the test's DEMO and the doc, which present it as one tire (the doc does not say so plainly). Also: the lateral formula is Lesson 26's 1987 form, while the longitudinal and moment forms are Racer's 1989 ones. Fix: W086. Guard (planned): a test that the figure's Fx and Fy peaks are within 10 % of each other.
- B011 (found 2026-12-09 10:18 AM by Sean, section 5.1 item 2) The MF 5.2 figure pairs TNO's fitted longitudinal set (peak Fx/Fz 1.222, 1.189, 1.155 at 2, 4, 6 kN) with Racer's lateral example extract (PDY1 1.04, so peak Fy/Fz 1.04 at every load): Fx peaks 11 %, 14 % and 18 % above Fy (Claude's arithmetic from the doc's numbers), past the 10 % Sean gives as the most for a real tire, and again two different tires. Repro: `script_test_fcn_VD_tireMagicFormulaCoefficientsMF52`, DEMO figure. Fix: W086. Guard (planned): as B010.
- ~~B009~~ FIXED 2026-12-09 by 2:02 AM (W068; guard: BUG case 90001 in `script_test_fcn_VD_parkingGenerateRandomParkingSpot`; remove from this list at the next tidy). (found 2026-12-09 between 1:42 and 2:02 AM by Claude, W068) `fcn_VD_parkingGenerateRandomParkingSpot` read `roundingLevel` from `varargin{1}` (the 5th input, flagDifficulty's) under `if 1 <= nargin`, a copy of the flagDifficulty block. Repro: a call with the 4 required inputs. Expected: runs with the defaults (the header documents the rest as optional). Actual: "Index exceeds array bounds". And with 5 or more inputs, roundingLevel took flagDifficulty's value. Fix: `7 <= nargin`, `varargin{3}`.
- ~~B008~~ FIXED 2026-12-09 10:34 AM (D119, replacing a first fix at 10:10 AM, D115, that made the builder store the half length): `contact_patch_length` is the full length everywhere; the 4 brush moment and estimator functions and the 13 Simulink `tp0` blocks (8 models) use half of it. Guards: `script_test_fcn_VD_brushModelParameters` checks the full length; `script_test_fcn_VD_plotTireCurves` cases 3a and 3b check the trail L/6 and the peak 0.1055 mu Fz a; the hand-value cases in `script_test_fcn_VD_dt7dofAligningMomentsBrush` use a = 0.15/2; MATLAB = Simulink comparisons PASS. Remove from this list at the next tidy. (found 2026-12-09 between 1:42 and 2:02 AM by Claude, D112 plot) The brush aligning moment is twice brush theory's when the vehicle comes from `fcn_VD_brushModelParameters`. The moment code (`fcn_VD_st5dofAligningMomentsBrush` lines 118-121, the dt7dof one, both `...EstimateFrictionCoefficient`, and the Simulink Xi blocks) uses `contact_patch_length` as the HALF length a: trail at zero slip = length/3, peak Mz = 0.1055 x mu Fz x length, as in brush theory with a = half length (Hsu and Gerdes' form, Mz = mu Fz a z(1-z)^3). But `fcn_VD_tireGeometryFromSidewall` (line 171: area/width) gives the FULL length, and `fcn_VD_brushModelParameters` (line 185) passes it on unchanged. Repro: `script_test_fcn_VD_plotTireCurves`, DEMO case: Prius front patch 0.0868 m (full), trail 0.0289 m (= L/3), Mz/(Fz L) peaks at 0.105. Expected by theory with the full length: trail L/6 = 0.0145 m, peak 0.053. Only Mz is affected (Fy and Fx do not use the length); the estimators invert the same formula, so their friction estimate is not affected; Mz does not feed back into the motion. Hand-built test vehicles use 0.15 m (plausible as either). Needs Sean: Q125. Guard: case 3a in `script_test_fcn_VD_plotTireCurves` checks the slope Ca/(3 Fz) and changes with the fix.
- ~~B007~~ FIXED 2026-12-08 9:41 PM (W067, D106; 8 models; guard: Mz asserted in `script_compare_st5dofOpenLoop_MATvsSIM`; remove from this list at the next tidy). (found 2026-12-08 approx. 8:05 PM by Claude, W066 st5dof comparison) The Simulink model `Functions/st5dof_Simulink/mdl_VD_st5dofModel.slx`, subsystem "Bicycle Model/Brush Model/Aligning Moment_Brush Model", still has B001, the aligning-moment sign bug fixed in the MATLAB functions on 2026-12-04 (D055). Repro: `script_compare_st5dofOpenLoop_MATvsSIM` prints Mz separately. Expected: Simulink Mz = `fcn_VD_st5dofAligningMomentsBrush` (odd in the slip angle). Actual: equal to 1E-12 where the slip angle is 0 or more; for negative slip, Simulink's moment is too large (e.g. -1231 N-m vs -88.7 at t = 0.99 s); it equals the 2021 formula from before the fix to 7E-13. Mz does not feed back into the motion (states match to 1E-13). Why it went unseen: the 2021 comparison in `ToAddFromOld` plotted MATLAB's Mz against itself (line 184). Probably the same in the dt7dof model (not checked yet). Tracked as W067 (a sign-convention question, not model agreement; Sean 8:00 PM). Possible fix, choice open: in the subsystem, take |slip| into the formula and multiply the result by sign(slip); the model is saved in R2019b. Guard: then put 'Mz' back into `comparedSignals` in the comparison script (its TO-DO).
- ~~B006~~ FIXED 2026-12-08 04:30 (W051 batch; tests pass; remove from this list at the next tidy). (found 2026-12-08 approx. 04:25 by Claude, W051 plotting demo) The brush aligning moment fails for a vehicle built from a parameter file. Repro: `vehicle = fcn_VD_brushModelParameters(vehicleParameters, "dt7dof")` (or `runResults.Vehicle` from `fcn_VD_dt7dofRK4`), then `fcn_VD_dt7dofAligningMomentsBrush(0.02*ones(4,1), 4000*ones(4,1), 0.9*ones(4,1), vehicle)`. Expected: 4 moments, one per wheel. Actual: "Incorrect dimensions for matrix multiplication" at `vehicle.contact_patch_length*vehicle.Ca` (line 95): the builder gives one patch length per wheel, the formula multiplies as if it were one number (every test built the vehicle by hand with 0.15). Same lines in `fcn_VD_st5dofAligningMomentsBrush` and both `...EstimateFrictionCoefficient` functions. Fix: `contact_patch_length(:).*` in the four. Guard: a test case with a builder-made vehicle in each of the four test scripts.
- ~~B004~~ FIXED 2026-12-11 2:43 AM: "front axle" in the help text of `fcn_VD_getStudentVehicle` and `fcn_VD_processParameters`; guard TEST 20001 in `script_test_fcn_VD_processParameters` (overhangs + wheelbase = length; template text names the front axle). The saved Prius `.mat` still holds the old text in its own `_Text` field: re-save it together with B005's fix. Remove at the next tidy. (2026-12-04 13:03, found while answering Q048) The help text `DistancesFrontOverhang_Text` in `fcn_VD_getStudentVehicle.m` (line 504) and `fcn_VD_processParameters.m` (line 420) says the front overhang is measured "from the center of the rear axle". Expected (Sean 13:03, and the Prius data: 2.700 + 0.924 + 0.856 = 4.48 = DistancesLength): from the front axle to the front bumper. Actual: the text says rear axle, so a student typing values by that text would enter the wrong number. Fix: one word in each file, plus a test that Wheelbase + FrontOverhang + RearOverhang = Length for the saved Prius.
- ~~B002~~ FIXED 2026-12-11 2:43 AM, in all 12 current plot functions with the same block (`fcn_VD_plotTime...`, `fcn_VD_plotTrajectory`; script `scratch\claudeRun_B002_apply.m`): fast mode (-1) draws nothing and opens no figure; no figNum still opens a new one. Guards: FAST case 80001 in `script_test_fcn_VD_plotTimeLongitudinalTireForce` (was BUG 90001); the Yaw, YawRate and LateralVelocity tests had encoded the bug (a handle back in fast mode) and now expect none. 15 tests PASS (`claudeRun_batch1211_tests('B002B004')`). Remove at the next tidy. (found 2026-12-03 approx. 06:00 by Claude, W001) `Functions/VD_plot/fcn_VD_plotTimeLongitudinalTireForce.m`: FAST mode still plots. Repro: `fcn_VD_plotTimeLongitudinalTireForce((0.01:0.01:2)', ones(200,4), -1)`. Expected: no figure (FigNum -1 = fast, no plots). Actual: a new figure with the plot. Cause: `flag_do_plots = 1` by default and, with figNum empty, `fig = figure` opens one. Likely fix: default `flag_do_plots = 0`, set it to 1 only when a FigNum is given (or when none is given, if the template says so). Guard: BUG case 90001 in its test script. Small fix, Claude may do it under W007 (template inputs) unless Sean says otherwise.
- ~~B003~~ CLOSED 2026-12-11 2:41 AM by Claude, as a convention, not a bug: 103 uses of `fullfile(pwd,'Data',...)` in 41 test files; all runners (the demo, the release test, Claude's) run from the repo root. Documented in `CLAUDE.md` Gotchas. Reopen if Sean wants tests runnable from their own folder. Remove at the next tidy. (found 2026-12-04 01:10 by Claude, W035 test run) `Functions/st2dof_Simulink/script_test_fcn_VD_st2dofSimulink.m` (5 sections) and the comparison scripts `script_compare_dt2dofSlipAngles_MATvsSIM.m`, `script_compare_st2dofTireForcesLinear_MATvsSIM.m`: they load `fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat')`, so they work only when the current folder is the repo root. Repro: `runtests` or `run` on the script (both change to the script's folder). Expected: the file loads from `<repo>\Data\`. Actual: "Load file not found: ...\Functions\st2dof_Simulink\Data\...", then "Unrecognized field name DistancesWheelbase" (guess, not checked: some older vehicleParameters is used after the failed load). Not caused by W035: it fails before `sim`; section 20002 of the same script runs 13 Simulink cases and matches MATLAB to 2e-12. Likely fix: build the path from the repo root (e.g. `fileparts(which('script_demo_VD'))`), not `pwd`. Guard: the W035 runner reports these sections.
- ~~B005~~ FIXED 2026-12-19 2:17 AM (D212, D218; branch `claude/2026-12-19-batch`): the axle masses re-saved as 833.1 / 546.9 kg to match the CG; guard TEST 20002 in `script_test_fcn_VD_processParameters`. Remove at the next tidy. (found 2026-12-04 17:28 by Claude, W036 parameter read) `Data/vehicleParameters_2013ToyotaPriusFour.mat`: `MassCurbFrontAxle`/`MassCurbRearAxle` (765.9/614.1 kg, 55.5% front) disagree with `DistancesCGFromRearAxle` = 1.63 m (60.4% front; the axle masses imply 1.50 m). Repro: `vp.MassCurbFrontAxle/vp.Mass*vp.DistancesWheelbase` vs `vp.DistancesCGFromRearAxle`. Expected: equal (within rounding). Needs Sean: which one is right. Guard: a test that the axle masses and the CG location agree. Listed in README "Vehicle and road parameters" A.

## Parked / Someday
*Someday items stay here, not as cards (cards.md §4 step 3).*
- W121 (Sean, 2026-12-17 11:28 AM, D173, someday): demo 12 (brake and swerve), panel 3 shown beside the AASHTO curve-geometry guideline, "which is essentially the same curve in the lateral direction ... both curves foundationally come from the relationship of tire behavior to road friction".
- W122 (Sean, 2026-12-17 11:28 AM, D173, someday): demo 12, panel 4 as 3D animations of vehicles making an offset maneuver with an open-loop steering input, from the AnimateCar3D repo (in development); "hold our edits on this particular demo item until that repo is ready".
- W123 (Sean, 2026-12-17 11:28 AM, D173, someday): demo 13 (assessment) redone from panel 3: lateral error and arrival time as complementary goals; arrival time against time (an ideal 45-degree line, its error a lower and upper bound, in green); a time-space plot (arrival-time error x, lateral error y, time z): a green square tube moving up, the measurement a blue string that should stay inside it (and leaves it, as in panel 6). "a lot of iteration": not to hold up the release.
- W124 (Sean, 2026-12-17 11:28 AM, D173, someday): demo 15 (low-friction patches) polished once the library has a model with dynamic weight transfer from suspension travel, which would change its results.
- W125 (Sean, 2026-12-17 11:28 AM, D173, someday): demo 17 (maneuver envelopes) opens with a splash page: a clear diagram of the vehicle situation and of what "point of no return" means, before any results plot. Sean, 2:12 PM (D179): "17 was a bit slow but tolerable. And empty plot at the start, though, really does not give a cognitive improvement. We need to work on this later (someday item)."
- W120 (Sean, 2026-12-17 11:06 AM, D171 MF10, someday): "a helper function that utilizes the stick figure diagrams of the vehicle to overlay the physical meaning of the look ahead point. We've done this already for a few of the animations, but having an explicit helper function that overlays on top of the stick figure plots of each of the vehicles, that would be very helpful." Where it is done now: `fcn_INTERNAL_drawAim` in `script_demo_VD_workZoneGravel`, the look-ahead lines in `fcn_INTERNAL_drawCar` of `script_demo_VD_trackOneSetting`.
- W119 (Sean, 2026-12-17 6:20 AM, on Q193, D168, someday): "It would be good, later, to allow side-by-side comparisons (this one, essentially) that are the SAME model, but DIFFERENT drivers." A demo in the ladder's style: one model on several roads, each with its own driver (lookAheadP, lookAheadPCurvature, PID, state feedback), the mirror image of the model ladder. The driver is already one setting (W118).
- W046 (Sean 2026-12-05 09:29, someday): "a formal method for tuning the controller gains. In that note, please mention that an easy way to do this would be to analyze the eigenvalues of the closed loop system and use pole placement. Another option is to use LQR methods." Why: the `stateFeedback` gains in `script_demo_VD_brakeAndSwerve.m` step 4 and the dt7dof/st5dof tests 20006–20007 (L 5 m, Kp 0.05, Kh 0.5) were set by hand (Claude 2026-12-05 09:26). Ways: (a) pole placement: linearize the st2dof bicycle model plus the look-ahead error at a speed, close the loop, place the eigenvalues; (b) LQR: choose state and steering weights, get the gains from the Riccati equation. Either way the gains depend on speed (a gain schedule). Related: W028 (tune on simple models, evaluate on fuller ones), `fcn_VD_tuneSteeringController` (today's grid search).
- W038 (Sean 2026-12-04 17:29, someday): "the collection and move of all the parameter specific functions and helpers into a separate repo". Scope when started: `Functions/Parameters/` (`fcn_VD_getStudentVehicle`, `fcn_VD_processParameters`, ...), the parameter `.mat` files in `Data/`, and the W036 helpers (tire geometry from sidewall markings, friction guide); the README "Vehicle and road parameters" section moves with them. Needs the repo owner to create the repo; list every caller first; VDClass then installs it as a dependency through the bootstrap.
- W037 (Sean 2026-12-04 17:19, someday): "One of the things that this reveals is that we need to populate the parameter structure a little more deeply. I'd put that on this as a someday item." Found while building W036: no fields for wheel inertia, tire radius/pressure, CG height, longitudinal stiffness, brake split, drag (Cd, frontal area), rolling resistance; W036 adds only what st5dof/dt7dof need (D048–D052). Road-surface friction stays a road input, not a vehicle field (D052; see W030 note).
- W036 (b) (Sean 2026-12-04 15:41): st5dof run time: step size, vectorizing, transforms. Part (a) (RK4 wrappers for st5dof/dt7dof) done 2026-12-04 18:56 and merged. Left: Re = R0 - deflection/3 is Claude's choice, to confirm.
- W028 ← D020 (Sean 10:09): tune controllers on "controller" models (simple), evaluate them on "evaluation" models whose steering output has rate limits, amplitude saturation, maybe torque limits. Related: W010, `fcn_VD_steeringApplyRateLimit`.
- W009 (On) ← VDC-W045: Sean's walkthrough of dt7dof/st5dof and the 2DOF-to-higher-DOF path. After W008.
- W024 ← VDC-W052: the project (parked in VDCore).
- W021 ← VDC-W033: Simulink twins of the closed loops, compared at 1E-6. Parked by D004 (MATLAB only this semester).

## Rules learned (to place into the kit)
- L038 (Sean, 2026-12-22 9:38 PM, D271) "lag usually implies pure delays. This is steering dynamics." → CLAUDE.md, Conventions.
- L037 (Sean, 2026-12-22 9:38 PM, D271) "Avoid dotted lines (this should be a general rule in demos)." → CLAUDE.md, Conventions; a candidate for the template's demo guide.
- L036 (Sean, 2026-12-22 8:51 PM, D269) "Please add a hard rule: there should be no merges until demo items of the code being merged have been completed and approved." → placed in CLAUDE.md, Git section. For the kit: `git-workflow` section 3 step 3 and the merge checklist that its hook prints after a push should ask for the demo approval first.
- L035 (Sean, 2026-12-22 8:48 PM, on the leftover steering filter) "The models should not have inconsistencies between each other in terms of implementation details like this." → when Claude changes a mechanism in some models, it lists every model that has its own version, and the ones not changed become a W-item in the same turn, not only a sentence in a message.
- L033 (Sean, 2026-12-20 9:40 PM, Q285 A: "We should probably clear this variable before running demos, for whichever variables the demo is testing. One purpose of the demos is to perform exactly these kinds of tests - has anything broken due to a recent fix? - so these types of hidden errors are particularly troublesome.") Rule: code that runs a Simulink model makes sure the copy it runs is the file on disk (a model loaded before a pull stays old in memory and hides breakage); in this repo, `fcn_VD_reloadIfStale` in every wrapper (W137, D239). Found when demo 7 reported a difference of 8 from a stale loaded `mdl_VD_dt7dofModel`. → proposed layer: profile (matlab, Simulink), and this repo's wrappers.
- L032 (Sean, 2026-12-20 12:47 AM, with Q280: "for future questions, especially as we build out changes in the Simulink diagram: let's chose whichever answers match to the MATLAB function behaviors. Our goal is to "test" the Simulink models by side-by-side comparison with the RungeKutta codes, so at every Simulink choice, let's choose the situation that maintains this match.") Rule: in this repo, any Simulink choice (block contents, parameters, signal forms) follows the MATLAB function's behavior, so MATLAB vs Simulink comparisons keep testing both; Claude asks only where MATLAB does not settle it → layer: this repo's `CLAUDE.md` Conventions (repo rule, not a kit rule).
- L026 (Claude, 2026-12-17 4:44 AM; Sean 4:43 AM, a screenshot of "Index in position 1 exceeds array bounds", and: "Demo seems to be frozen up - won't "play" with the player buttons. Throws errors when advancing") The animated ladder filled runs(ith_model) in the base workspace without clearing it, so a runs left by the earlier five-model version kept three stale elements; the drawing errored inside the navigator's button callback and the player stopped. Claude's hidden check runs in a fresh MATLAB, so it could not see this. Rule: a demo script clears or starts empty every array it fills element by element (it runs in the base workspace, where an earlier run's variables wait); and a demo check also runs the demo once over a base workspace holding stale variables of the same names → layer: Templates' demo-script rules (section 2), the kit's demo check.
- L025 (Claude, 2026-12-17 2:20 AM; Sean 2:18 AM: "I'm getting a warning from the system that this agent is using nearly all of the computer's memory. It threw up a warning that more than 12 gigabytes of memory were being occupied. There's something going wrong with a process somewhere that needs to be fixed.") During the unattended run Claude had up to four batch MATLABs running at once (its own checks plus four forks, each running its own), and one hidden demo check (osmRouteDrive, a long map animation redrawn step by step) reached 12.3 GB. Rule (Q182 A, D161): an unattended run uses ONE batch MATLAB at a time, and no forks that run MATLAB; a hidden check of a long animation redraws a sample of its frames, not every one → layer: skill matlab-from-claude §4 (a limit on parallel batch MATLABs and on memory), and the kit's demo check.
- L021 (Claude, 2026-12-11 1:22 PM; Sean 1:20 PM: "The session was held up by a permissions request.") At 4:01 AM Claude committed with `git commit -m "..." -m "..."` instead of `git commit -F <PASTE_THIS file>`; only the `-F` form is pre-approved, so it prompted and the unattended batch stood still until 1:19 PM (9 h). Claude did it again at 1:20 PM. Rule: every commit, records included, uses `git commit -F` with a commit-message file, never `-m`; written into `CLAUDE.md` Gotchas so the next session meets it → layer: skill git-workflow §1 (say "never -m" outright).
- L024 (Sean, 2026-12-14 2:19 PM) "please do not use the images folder for temporary or scratch images. The purpose of this folder is for archival long-term image keeping in support of documentation, particularly for README and documentation markdowns. The use of W items in the file names, particularly at the start, decouples the relationship between the image and the file for which it supports. Ideally, the image name should directly point to its usage." Also: W numbers may be reset ("Many repos are already in the W items well beyond 600"), which would leave W-named images out of context. Rule: `Images/` holds only images a README or document uses, named after that use, never after a W-item; images for review in the chat live in `Project_VDClass\scratch\` and are posted in the chat. Changes Claude's L013 practice (review figures were committed to `Images/` with W names) → layer: project now; Templates' README_IMAGES (request); kit global rule "Results for review" at the weekly review.
- L023 (Sean, 2026-12-12 4:50 AM: "Can you make the release notes more human-readable, e.g. use markdown formatting?") Release notes for GitHub are written in Markdown: a one-sentence summary, then headed sections (New, Improved, To update, Please note), with the key words of each bullet in bold, and one emoji at the start of each section heading (️ New, ✨ Improved, ⬆️ To update, ⚠️ Please note). Sean, 5:01 AM: "I like the emoji's. Please keep them!. You might have started a trend that the other repos must follow, laugh." → layer: project now (`CLAUDE.md`, Git); skill git-workflow §3 step 8 at the weekly review.
- L022 (Sean, 2026-12-11 1:44 PM, Q144 A: "Yes, ODbL OK for OSM") OpenStreetMap data under the ODbL is an allowed download, beside CC0 and "Free Standard", with its conditions: a LICENSE note with the data, "© OpenStreetMap contributors" on every figure made from it, changed copies of the data kept ODbL (D130) → layer: skill asset-downloads rule 2.
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- L029 (Sean, 2026-12-17 11:47 AM) "Can you please repost the question 199 to me in terms of cards and not W items? It's extremely difficult to look up W item details ... This is not how humans think. Our context is based on generalities and not specifics, which is exactly the opposite of how Claude works ... The card system seems to work very well to summarize for me general themes and main points. And so if we can cast the question in terms of cards, that would be helpful. If we cannot, then please add some more context". Rule: a question names cards by their rank and plain title ("card #2, the model doc"), never by W-ID alone, and says in a few general words what each card is for; jargon such as "MATLAB = Simulink" is explained the first time. → proposed layer: global (Questions from Claude).
- L030 (Sean, 2026-12-18 11:21 PM) "I'd like the demo updates to move in sync with the feature updates, so that anyone jumping into the repo can use the demo to know, at that moment, where development cycle has progressed." Rule: a branch that changes a feature a demo shows also brings that demo, its menu text and its demo explanation (Documentation_VDClass_DemoExplanation_<topic>.md) up to date before the merge request; the merge request lists them. → proposed layer: repo (CLAUDE.md Conventions), perhaps profile (matlab demos).
- L034 (Sean, 2026-12-21 3:01 PM, Q306 B) "most of the time, the demos are running on PCs with large-format displays (such as now). But it does happen, and not infrequently, that we're doing demos on laptops in the field to explain concepts, and in that case we need to think about how visuals would appear there. And in those situations, it is especially difficult to scroll around a window." Rule: every demo panel must read at the navigator's default 760x720 px window (fcn_VD_demoPanels); mockups and panel checks are judged at that size. If fitting a panel would need major styling changes, Claude says so and proposes a larger window instead. → proposed layer: repo (CLAUDE.md Conventions), perhaps profile (matlab demos).
- L031 (Sean, 2026-12-19 12:26 AM, Q254 A; asked at 12:26 AM: "Is it safe to always assume that sub-sessions stop work after merge requests, and handle hand-offs, etc. in that process? Sean didn't want to touch them as the to/from tasking at the time was from the main session, not from Sean.") Rule, for Claude: the session that starts sub-sessions owns them to the end. Once a sub-session's branch is merged and no look, test or follow-up waits on it, the starting session archives it (asking once, by click) before its own handoff, so its worktree stops holding its branch; the handoff lists any sub-session still open, and why. Found when Sean could not delete three merged branches (2026-12-19). → proposed layer: global (Starting other sessions).
- L028 (Sean, 2026-12-17 10:46 AM) "Please avoid merge requests for minor items. Typically, PRs should occur after major cards are completed, or roughly twice a day, usually at whichever is LESS frequent. Sometimes major cards are being completed very quickly and thus more PRs are needed. But renumbering, MD updates, record keeping, these details are fine to reside in commits rather than doing PRs constantly. The work other people need us to do now is to finish items quickly, and the PR process is slow." Rule: records, renumbering and doc updates stay as commits on the open `claude/` branch; a merge request only after major cards are done, about twice a day at most, whichever is less frequent. Builds on L019. → proposed layer: skill `git-workflow` §1 ("Merge or just commit?").
- L027 (Sean, 2026-12-17 9:58 AM) "If a task of finishing a card is as simple as making the card, then please do not make a new card. Just please finish this demo item." Context: Claude asked whether to make a card for W070's README GIF, a 30-minute task. Rule: when what is left of an item takes about as long as writing its card (a GIF, a README line, a small test), Claude does it in the same turn instead of proposing a card or asking. → proposed layer: skill session-handoff (cards.md, rules).
- L020 (Sean, 2026-12-11 1:36 AM) "Sean's time is very valuable, and roughly 50% of it is handling merge requests, permissions, and Q's thrown at him. Trying to streamline this so that real work gets done." Claude's practice from here: (1) merges only for large code updates (L019); (2) a question only when the answer changes the work and a wrong default would be costly to undo; otherwise proceed on the default and say so in one line of the report (safety rules, such as folder approval, still ask); (3) no shell command that is not pre-approved when Claude's own tools or a pre-approved form can do the job (this session caused one prompt with `sha256sum` and one denial with `git merge-base`); (4) items already put to Sean are not repeated in every status footer: listed once, then kept in the work queue. → proposed layer: global (Questions from Claude; Stop prompts before they happen).
- L019 (Sean, 2026-12-11 1:35 AM) "Please don't ask for a merge for only 2 code changes, essentially. Leave merges for large code updates, not minor fixes or additions." Context: Claude asked for MRG002 (one new function and its test, from AnimateCar3D) right after pushing, because the kit's post-push hook prompts a merge request on every pushed code batch. Rule: a push is not a reason to ask for a merge; small additions and fixes stay on the open `claude/` branch and gather until the branch holds a large code update (or Sean asks). A waiting release request from another repo does not change this; it waits with the branch. → proposed layer: skill `git-workflow` §1 ("Merge or just commit?") and the kit's post-push hook text (W071), which should say "only if this ends a large batch".
- L018 (Claude, 2026-12-09 4:40 PM; Sean found it 4:39 PM) A stray `mdl_VD_dt7dofModel.slxc` and `slprj/` at the repo root came from Claude's `claudeRun_W066_inspect7.m` (2026-12-08 8:38 PM): `Simulink.findVars(..., 'SearchMethod','compiled')` compiles the model, and that runner had not pointed Simulink's cache to scratch (the repo's wrappers call `fcn_VD_setSimulinkFileFolders`; a bare compile in a runner does not). Rule: every `claudeRun_` script that loads a Simulink model sets `Simulink.fileGenControl('set','CacheFolder',<scratch>,'CodeGenFolder',<scratch>)` first, with an `onCleanup` reset (as `claudeRun_W087_tests.m` does), and ends by checking that no new `.slxc` or `slprj` appeared in the repo. → proposed layer: skill `matlab-from-claude` (a Simulink section).
- L017 (Sean, 2026-12-09 10:28 AM) "codes are often shared and developed without clear documentation or diagrams. And unless we add diagrams and explanation to our own work, we're just continuing the same problem forward." Context: B008, where a half length named "length" doubled the aligning moment, and Claude's first fix kept the confusing meaning. Rule: a quantity whose meaning is easy to mistake (which length, which sign, which frame) gets a diagram in the technical doc when it is introduced or fixed, and the code's comment at the point of use says which one it is and why. → proposed layer: global (Docs and state) or skill `matlab-ivsg-style`.
- L016 (Claude, 2026-12-09 02:02, a slip, not Sean's words): during 20 minutes of offline work Claude wrote estimated times (2:15, 2:35, 2:55, 2:57 AM) into the work queue, the tire README, the git log, a receipt in DebugTools' mailbox and three commit-message file names, without reading the clock; the clock then read 2:02 AM, so the stamps marked work done up to 55 minutes in the future. All corrected except the file names (never renamed; the git log notes them). Rule: read the clock (the pre-approved command, alone) right before naming a commit-message file and before writing any time into a file; with no clock read since, write "between <last read> and <now>" instead of a guess. → proposed layer: global (Time section already says it; add "before naming a commit-message file").
- L015 (Sean, 2026-12-09 00:00 and 00:01) "can you put some time estimates roughly for the items that are remaining in the queue? I realize that many of them haven't even been considered, and that's okay. But I don't want to simply pass by some items that are really only 10 or 15 minutes, but that may be needed very soon." and "feel free to take the crossed-off items off the priority list, so we are only seeing active ones". Rule: the priority list shows open items only, each with a rough estimate (E, Claude's working time; Sean's own time marked as his), plus a "Quick ones" group for items of 20 minutes or less. A finished item moves to "Done" at once instead of being struck through. This replaces the global rule's "finished items are ticked and struck through". Estimates are durations here (start times are not known for a backlog), so it is an exception to "estimates as clock start–end times". → layer: global (Docs and state, the priorities list); kit candidate.
- L014 (Sean, 2026-12-08 16:10, during Claude's `matlab -batch` storyboard runs at about 4:05–4:09 PM) "Some of the plotting is leaking visibility onto the desktop." The script set `DefaultFigureVisible` to `'off'` before making its two figures, and windows still showed; the exact call is not yet known (candidates: `exportgraphics`, `print -RGBImage` for the GIF frames). Rule: a Claude figure script makes every figure with `'Visible','off'` by name, never relying on the default, and after every export or frame checks `findall(groot,'Type','figure','Visible','on')`, hides any it finds and prints where (`fcn_INTERNAL_keepHidden` in scratch `claudeRun_W061_storyboard.m`). A window drawn by the OS while `Visible` stays `'off'` would not be caught by that check: if Sean still sees windows, stop and find the call. → layer: skill matlab-from-claude §5 (kit candidate).
- L013 (Sean, 2026-12-08 12:09, after testing an image embedded in `Documentation_VDClass_DemoWorkZoneGravel.md`: it showed in VS Code's preview and in the Claude app's file pane, also through `../Images/`) "From now on, we could essentially set up the markdown files as GitHub ready previews. As well, especially for image intensive work such as this particular small task, it gives us one spot to aggregate all the results very clearly for review. Please use this tool extensively. as it saves a tremendous amount of time and adds an exceptional amount of clarity." Rule: design and review Markdown files are written as GitHub-ready previews. Figures are embedded where the text discusses them, `![what it shows](../Images/<name>.png)`, with the image committed in the repo's `Images/` folder (small PNGs; 20 MB rule). Results for review, especially image-heavy ones, are gathered in one such file, and the chat links to it, instead of describing charts in words. → layer: project (CLAUDE.md Conventions); kit candidate (design-files rule; the Templates `README_IMAGES.md` still says README images only); sent to the kit at Sean's request, 12:11 (W065, REQ_VDClass_W065). Found after sending (Sean): a preview left open updates by itself as Claude adds images (12:20), and animated GIFs play in it (12:22); told to the Kit session 12:22.
- L012 (Sean, 2026-12-06 15:36, after Claude's 04:23 message asked him to send the 00:37 note to the Recycle Bin) "After commits, do not delete any commit messages. This includes ones that are not used, require revisions, contain errors, or are merged into other commits. Just leave in move into a subfolder with clear naming, such as "Committed". The goal is to avoid constant posting to me of permission requests." Rule: no commit note is ever deleted or sent to the Recycle Bin, and Sean is never asked to; after a commit, Claude moves the used notes (and any unused, revised or merged ones) into `commits\<Repo>\Committed\`. Note: the global rules say "leave each used PASTE_THIS file where it is; never move", and skill git-workflow §1 says the previous version "goes to the Recycle Bin"; both disagree with this. Moving outside a repo asks permission today (Sean, 15:38: the Kit session is fixing scratch-area prompts). → layer: kit (global rules "Commit-message files" and skill git-workflow §1) at the weekly review.
- L011 (Sean, 2026-12-06 00:05, correcting Claude's 00:01 "leave it out") "the autoInstaller should be committed - it's a result of running the new DebugTools install. This is one of the few auto-updated files that may have changes whenever Sean runs the code. This is normal." Rule: a change to `Installer/fcn_DebugTools_autoInstallRepos.m` is normal and goes in the commit with everything else; Claude does not ask to leave it out. → layer: project (CLAUDE.md Gotchas).
- L010 (Sean, 2026-12-05 23:45, after trying the menu) "echo the call to set up the workspace as needed, and then the script containing the demo commands. We want the copy/paste to be a few lines. We do not want to echo the contents of the script (pages and pages of code)." / "make the last plot - the one that sits on the screen at end - be the "money plot" [...] minimizing the use of multiple plots and instead redraw - with comments on the screen - onto the same plot like a narrative [...] One figure that tells a story by getting more and more detailed is far better than many plots opening up across many figures." / "on the menu, we need to give some estimate of how long each option takes to run, in the menu option itself." / "let's not put the (coming) items in front of the already deployed items." / "each option should just be calling a script". Rule: a menu option = a script (plus at most a setup line or two), its run time shown, built options first; a demo tells its story on one figure that fills in, with comments on screen, and ends on its money plot. Enforced by tests 20001/20003 of `script_test_fcn_VD_demoRunExample.m` (script only, ≤3 lines, run time present, script code not echoed). → layer: project (DemoFlow design file); kit candidate (demo template) at the weekly review.
- L009 (Sean, 2026-12-05 15:50) "Please avoid "tick these files" - This is extremely time consuming if more than 3 or 4 items, and it ties up the GitHub for other sessions during the entire time." Rule: Claude checks `git status` before asking for a commit; when every changed file belongs in the commit (the usual case), Claude says "commit everything changed" and lists only what must NOT be committed, if anything. → layer: kit (git-workflow skill, commit requests).
- L008 (Sean, 2026-12-05 09:32) "For time slips, let's make a local rule that these do not have to be reported if they are less than 5 minutes. Minutes. For context, the purpose of these timestamps is so that Sean can understand when messages post after returning to sessions from a long absence. As well, they give an easy way to reference previous messages to ask for clarification. Within this context, the exact timing is not required as long as messages are appearing in their correct chronological order." Rule: a time written less than 5 minutes off the clock is fixed quietly, with no report; 5 minutes or more, or any slip that puts a message or entry out of order, is still reported. The clock is still read before writing a time (L001 stays). → layer: project now (CLAUDE.md Gotchas); kit candidate at the weekly review.
- L007 (Sean, 2026-12-04 20:32, correcting Claude's 20:24 report and W041) "The cause is that tires require slip to produce force in the st2dof model, but have no slip in the kinematic model. Slip is only produced when the motion of the vehicle into the turn is less than the commanded turn. Understeer is a characteristic where the steering input changes with speed [...] because there was no calculation of the understeer or oversteer gradient for the Prius, it's quite confusing to have that label suddenly appear both in the code and as a W recording." Rule: name a physical effect (understeer, oversteer, saturation...) only after a calculation shows it, and give the mechanism the model actually has; when unsure, describe what was seen ("st2dof reaches 7.3 m, kinematic 13.8 m") and label the cause a guess. Claude's slip: it called the kinematic vs st2dof gap "understeer" with no gradient computed → layer: project (review of W-item and report wording); kit candidate at the weekly review.
- L006 (Sean, 2026-12-04 17:36, Q046 "Yes, record for review") Add a `THINK:` message tag to the kit: open-ended idea discussion, no edits or runs (like PLAN:) → layer: kit, weekly review.
- L005 (Sean, 2026-12-04 17:31) "In groups of two? Or maybe three depending on similarity, can you post questions at me and I'll try to solve them in these groupings? I'm having a hard time because each time I answer one I get a large text reply back that scrolls everything away from me and up the screen. Finding my way back to new open questions is taking way more time than answering them!" Rule: when many questions are open, post them as clickable question groups of 2-3 similar ones; keep the reply to each answer short (a few lines), so the open questions stay on screen → layer: kit (message format) at the weekly review.
- L004 (Claude, 2026-12-04 15:39, from the live demo) A gain sweep scored only on tracking error chose an unstable gain twice (2 m look-ahead at 55 mph: steering oscillation growing at Kp 7.9; then at the 1 g edge). Guard: a tuning score must also require the steering to settle and the run to stay feasible (<= 1 g), and pick the smallest gain near the best, not the best itself. Check `fcn_VD_tuneSteeringController` for the same gap → layer: project (code test).
- L001 (Claude, 2026-12-03 11:12) Claude wrote a time into a file ahead of the clock twice (09:45 for 09:42; 11:15 for 11:12) by guessing when the edit would land. Rule already exists ("read a clock before writing any time"); the slip is in files, not messages. Proposed guard: a hook that rejects an Edit/Write whose new text has an HH:MM later than the clock → layer: global (kit hook).
- L002 (Sean, 2026-12-03 11:22) "For commit messages, please stage here in the chat, alongside the commits folder as noted, for quick copy/paste. This helps keep my focus here, where it needs to be" → proposed layer: skill git-workflow §1 (owner-commits mode: post the message in the chat as well as the file). Amended 11:31 (Sean): "for the textbox of commits, please keep header with Description as one copy/paste item. I copy/paste all together into github's commit description, then select/copy first line of description into summary. The reason? It keeps me from accidentally grabbing a summary from one commit and accidentally putting a description from another. As well, it forces me to check/read the description at least for a sanity check" → ONE code block, summary line first. Made a project rule 2026-12-05 10:43 (Sean: "Please make a project rule that commit requests should include a copy/paste box..."): `CLAUDE.md`, Git section.
- L003 (Claude, 2026-12-04 03:02) Claude put a CAUSE to Sean as fact ("the 30 deg/s rate limit caps the gains, so every type ends as P") from partial evidence (one diagnosis of the best-error setting per type, on the old corner and grids); Sean decided D038 on it; the counter-run (same search without the steering tests) gave the same answer, so the claim was wrong. Also: an edit error (decisions.md D037, "Found 2 matches") went unnoticed until after Sean's commit. Proposed rules: (1) a claimed cause that a decision will rest on comes with the run that tests it (remove the cause, see the effect go away), or is labeled a guess; (2) after a batch of edits, check every result for errors before reporting → layer: global (Honesty about state).

## Finished
- W152 BUILT 2026-12-22 (D273 ← Q350), not merged: the demo menu in six groups by topic.
- W145 BUILT 2026-12-22, not merged: waits for its demo item (D269) (card #2; D268 ← SUB-Q001, SUB-Q003): option `SteeringSubsystem` in `fcn_VD_st2dofClosedLoopControllerRK4`, `fcn_VD_controllerDriverPathEvaluate`, `...Tune`, `fcn_VD_st2dofClosedLoopSimulink`, `fcn_VD_st5dofSimulink` and `fcn_VD_dt7dofSimulink`; the shared part `sub_VD_steeringActuator.slx`.
- W142 BUILT 2026-12-22, not merged: waits for its demo item (D269) (card #2; D268 ← Q325): the friction estimators take the wheel slip, `fcn_VD_tireBrushFrictionFromMoment` and `sfcn_VD_frictionFromMoment` (five Simulink models).
- W138 FINISHED 2026-12-22, accepted (D267), merged 180e9ae (card #2, stage 3; D265, D266): options `BrakeSubsystem` and `TirePeakOverSliding` in `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4`, off by default; `fcn_VD_controllerSubsystemABSSlipThreshold`; the menu demo `script_demo_VD_ABS`.
- W131 FINISHED 2026-12-22, merged e98bdf2 (card #2, stage 2; D261 to D264, B016): option `TireRelaxationLength` in the three closed-loop solvers, off by default; `fcn_VD_tireRelaxationLength`; the menu demo `script_demo_VD_tireRelaxation`.
- Card "Demos and their documents say what the code does now" CLOSED 2026-12-22 (then card #1; Q333 A; merged 0093374): the Work Zone demo's summary and legends fixed (D257, D258); earlier W132, W110, W126, W078, W128, W127. LA3 to LA5 done.
- W143 FINISHED 2026-12-22 (merged 0093374; D257, D258): the brush tire keeps its solved friction; the runtime panel in the Tires demo; `fcn_VD_tireEquationsAlone`.
- Brush tire's friction fall switched to exponent 2, scale V/2 2026-12-22, merged c8fa924 (card #2; Q324 A, D256).
- Anchor 10, the moment's zero crossing, moved from 0.16 to 0.298 rad 2026-12-22, merged c8fa924 (card #2; Q326 A, D255).
- W141 FINISHED 2026-12-22, merged c8fa924 (card #3; D254): the aligning moment of st5dof and dt7dof takes the wheel slip, MATLAB and Simulink; Tires demo panels 6 and 7 list the anchors first; README misprint note; TireAnchors 6.11 (brush against Magic Formula).
- Clean-up batch built 2026-12-22, merged c8fa924 (D250 to D253): brush tire and Magic Formula follow the 2003 thesis; second-order steering actuator and 2-panel demo; README References and LargeData location.
- Release VDClass_2026_12_21 made 2026-12-22 by Sean (PR #28, merged 5:43 AM): the Tires demo retold in 8 panels; Dugoff, brush and Magic Formula corrected (D243 to D249).
- Release VDClass_2026_12_20 made 2026-12-20 ~10:00 PM by Sean (notes cut from `script_demo_VD.m`, D135; PR #27).
- W137 FINISHED 2026-12-20 (card #4; D239, L033; PR #26): `fcn_VD_reloadIfStale` in all 7 Simulink wrappers; a loaded model saved at a different time than its file is closed, so the file runs. Found when demo 7 reported 8 from a stale loaded dt7dof model.
- W136 FINISHED 2026-12-20 (card #6; RCPT_VDCore_for_VDClass_W136 Done): VDCore has no dt7dof callers; no change needed.
- W018 FINISHED 2026-12-20 (card #4; D223 to D236, L032; PR #25): dt7dof's wheels in README C5 order FL RL RR FR, MATLAB and Simulink; 6 shared Subsystem Reference files.
- W134 FINISHED 2026-12-19 23:14 (card #6; REQ_PlotRoad_W033): a saved data file of the demo's campus route drive (steps 1-5 of `script_demo_VD_osmRouteDrive.m`, same settings) sent to PlotRoad through the shared requests folder, for its menu demo; nothing in this repo changed. Runner: `Project_VDClass\scratch\claudeRun_W134_reberDrive.m`.
- W130 FINISHED 2026-12-19 (card #4; D211, Q253 A; merged from claude/2026-12-18-c2Signs, d4767cc): the code follows README C2: tracking error r - y (+ right), heading error path minus vehicle; closed-loop runs bit for bit unchanged.
- W127 FINISHED 2026-12-18 (old card #8; D185, T007; merged from claude/2026-12-18-demo9Window): demo 9's stepped parameter window, the one template of vehicle fields, demo 9's explanation rewritten (L030).
- W115 FINISHED 2026-12-18 (card #4; Q225 B; merged from claude/2026-12-18-simulinkGrade, ada559a): the Simulink st5dof and dt7dof models read the grade along the road.
- Card #3 friction FINISHED 2026-12-18 (W066 part a, W030 friction grid; D207, D208, D210; merged in PRs #17 and #18): the per-wheel friction estimator, both friction models' tests real (front and rear 0.900 vs 0.9), the station-transverse friction grid stGrid.
- D209/D210 FINISHED 2026-12-18 (card #2; PR #18): the Prius tires at 8 / 11 per rad for the whole vehicle; every moved number updated (README B, work zone, steering tuning).
- W110 FINISHED 2026-12-18 (card #1; T006; PR #15): demo 8, the map drive, as panels, maps on panels 1 to 3.
- W015 FINISHED 2026-12-17 (old card #25; D191, Q229 A): the layout and naming rule in README "Where files go, and how they are named"; README contents list rebuilt from the headings.
- W052 FINISHED 2026-12-17 (old card #4; D189, Q224 A): `script_simulateFrictionUtilization.m` moved to `Archive/`.
- W128 FINISHED 2026-12-17 (old card #1; D188): Sean's menu review closed (T001 to T005); the Danger Bend arrow follows the bend (checked hidden).
- W111 FINISHED 2026-12-17 (old card #39; D177, Q202 A): `fcn_VD_demoFigure` and its test moved to `Archive/` (git mv, commit 3e9fe6c); nothing calls them.
- W059 FINISHED 2026-12-17 (old card #36; D177, Q089 A): `script_demo_VD_steeringControllers.m` and `steeringControllerTuning_st2dof.mat` moved to `Archive/` (git mv, 3e9fe6c), off the path; README points there.
- W014 FINISHED 2026-12-17 (old card #30; D182): Sean rewrote README "About The Project" himself; Claude's two word fixes (Q210 A).
- W002 FINISHED 2026-12-17 (old card #22): all 8 libraries in `Utilities\` match their newest GitHub releases (`gh api .../releases/latest`, one by one); DebugTools_2026_12_14 is current, so no new install. The release check runs at the next release.
- W049 FINISHED 2026-12-17 (old card #7; D182, D183, Q212 A): section 7.6, the no-maneuver zone, in `Documentation_VDClass_ManeuverEnvelopes.md`, with `Images/ManeuverEnvelopes_noManeuverZone.png` (3e9fe6c).
- W069 FINISHED 2026-12-17 (old card #4; D181, Q205 A): demo 7's story accepted; card W129 (stage-sampled inputs) stays Someday.
- W075 FINISHED 2026-12-17 (old card #2; D180, D181, Q206 A): model doc accepted; diagram 4.5 redrawn as a side view on Sean's CarMesh3D picture (3e9fe6c).
- W109 FINISHED 2026-12-17 11:29 AM (merged in abf80c9; Sean: "Sean's review is over, and I think this closes out card number 1 and card number 2"): every menu demo but osmRouteDrive and vehicleParameters plays as panels from the figure menu. The review's fixes are W128.
- W093 FINISHED 2026-12-17 11:01 AM (on `claude/2026-12-17-cards`): story lines wrap and legends sit under the plot (done inside W109, D158); the two demos that drew their own cars now draw the library's stick figure (`fcn_VD_plotVehicleStickFigure`, double track, as the dt7dof they drive): `script_demo_VD_trackOneSetting` (was a body box and the older `fcn_VD_plotStickFigure2DOFBicycleModel`) and `script_demo_VD_workZoneGravel` (was colored body boxes; each run now keeps its steering). Both demos' hidden panel checks PASS; one drive frame of each looked at. Pictures: `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W109\script_demo_VD_trackOneSetting\script_demo_VD_trackOneSetting_panel03.png`, `...\script_demo_VD_workZoneGravel\script_demo_VD_workZoneGravel_panel03.png`.
- W070 FINISHED 2026-12-17 9:55 AM (merged in abf80c9, PR #12; Sean: "Keep both choices; finish the W070 card", D170): `script_demo_VD_modelLadderAnimated`, all five rungs on the four-zone ladder road, one driver and one speed plan (80% of dry grip, read by station), shoulders and crash rule, ghost marks, ice and grade for st5dof and dt7dof, a camera that climbs a road per zone. The README GIF it also named was made right after (L027, Sean 9:58 AM: "Just please finish this demo item"): `Images/README_modelLadderAnimated.gif` (58 frames, 723 x 330 px, 1.2 MB), in README "About The Project". Found while making it, and fixed: after a crash the camera followed the crashed cars' later (unshown) positions away from them.
- W118 FINISHED 2026-12-17 (merged in abf80c9, PR #12): the driver is one setting of the ladder demo (`driverChoice`), defaulting to the new `lookAheadPCurvature` in `fcn_VD_controllerDriverPath` (look-ahead shortens in tight bends; TEST 20013: 9.11 m on a 20 m bend, 9.13 by hand). The kinematic models' largest offset on the iced curve fell from 2.36 m to 0.43 m, so only grip-limited models fail there. Known limit: steering jitter 0.08 deg rms (0.04 before). The side-by-side drivers demo is W119 (Someday). Sean's look of the result: W070's card.
- W117 FINISHED 2026-12-17 (merged in abf80c9, PR #12): ghost marks in the ladder demo, one at the first moment of each stretch where a grip-free model asks more than the road's grip (Sean, 6:43 AM: "One per stretch"): a dashed body outline, "would have slid here", and a circle in the summary. Sean's look: W070's card.
- W116 FINISHED 2026-12-17 (merged in abf80c9, PR #12): one speed plan for every rung, `fcn_VD_simulateModel` option SpeedProfile ([station speed]; by station, so a lagging model brakes at the same place); TEST 20009 PASS. The ladder's plan uses 80% of dry grip (at 90% dt7dof left the road in the danger bend): 14.6 m/s for the danger bend, 11.1 for the iced curve. Sean's look: W070's card.
- W095 FINISHED 2026-12-17 (merged in abf80c9, PR #12): the ladder's road and driving, now the four-zone 'ladderRoad' (D163, D167), one driver and one speed plan for all five rungs, the camera climbing a road per zone (Q181 answered by D162: two roads in view). Sean's look: W070's card.
- W107 FINISHED 2026-12-17 (commit db0cb73): `fcn_VD_simulateModel` gives per-wheel values in README C5's order, FL RL RR FR, and a new `TireForces` (N x 4 x 2, the forces each model used: st5dof and dt7dof from new third outputs of their derivative functions, recorded by their RK4s). Tests PASS; the forces add up to mass x deceleration (6.71 against 6.85 m/s^2, the gap drag and rolling resistance).
- W108 FINISHED 2026-12-17 ← Templates' receipt Done (release Templates_2026_12_16): `Images/README_IMAGES.md` v1.2 names images after their use, never a work item (checked by Claude: its line 3 and section "Names", read 2026-12-17 1:25 AM).
- W072 FINISHED 2026-12-14 11:28 PM: `Functions/VD_plot/fcn_VD_plotVehicleStickFigure.m` and its test (PASS), one drawing for all five models; call agreed first (D142 to D144), look settled over five rounds (D148, D150 to D153, Sean's pick Q172 D); sheet in `Documentation_VDClass_DemoModelLadderAnimated.md` section 4.3.1.
- W103 FINISHED 2026-12-14 ← Templates' receipt Done (release Templates_2026_12_12): its README has "Making a release" and the step for older repos; Sean's Templates D019 allows the full notes in their own file, as VDClass does. Check: section "Making a release" in Templates' README (read 2026-12-12 4:53 AM).
- W088 FINISHED 2026-12-14 ← RepoCensus's receipt Done (commit 7ab8fbf, `fcn_RepoCensus_checkLargeData`): every census checks LargeData in every repo; VDClass passes (its report of 2026-12-13, row "VehicleSimulations_ChassisModels_VDClass ... pass", checked by Claude).
- W074 CLOSED 2026-12-12 (Q153 A, D140): no separate THINK; Sean reviews the maneuver (W095) and the stick figures (W072) as each is made.
- W031 CLOSED 2026-12-12 (Q152 A, D140): the homework's error limit is VDCore's to check.
- W056 CLOSED 2026-12-12 5:09 AM by Sean: the homework variations are "now done in VD Core". No request was sent.
- W101 FINISHED 2026-12-12 4:55 AM (D135; on `claude/2026-12-12-release-notes`, not merged): `script_demo_VD.m` is 625 lines shorter. All 41 released entries are now in `Documents/Documentation_VDClass_ReleaseNotes.md`, newest first, under release headings; the demo has one line per release (as Templates' README now says, not one per entry). Checked against git's copy of the release (`scratch\claudeRun_W101_check.m`): 3,057 words, the same in the same order, and nothing else in the demo changed; the demo runs hidden. Release VDClass_2026_12_11b had no entry: a summary was written from its merge message. README section "Release notes" links to the file.
- W106 FINISHED 2026-12-12 (Q150 A, D138; on `claude/2026-12-11-routes`): new `Functions/Demos/fcn_VD_demoFigure.m` + test: the named window a demo draws in. Run again, a demo leaves its window where it is; a window left by another demo keeps its top left corner and gets the size this demo needs; a docked one stays docked. Used by `trackOneSetting`, `tuneLookAhead`, `workZoneGravel` and `lastChance` (which now has a window name).
- W099 FINISHED 2026-12-12 (Q150 A, D138; same branch): the path clean-up stopgap is out of `script_demo_VD.m`; DebugTools_2026_12_12 takes off every other repo by itself. Tested hidden with that release: a made-up git repo with no function names in common comes off, all 66 VDClass folders stay (`claudeRun_B013_menuShowsCleanup.m`, PASS). `fcn_INTERNAL_findRepoRoot` stays until W100, since the menu's report uses it.
- W105 FINISHED 2026-12-12 4:13 AM (Sean 3:38 AM, D137; on `claude/2026-12-11-routes`, `f30a0d0`): demo 7 plays the drive live in one window, three linked views, both color schemes; named windows that stay put; distance labels on the route. `fcn_VD_plotDriveOnMap` View "all" with Animate. Sean: "Demo looks great! Works great as well. Tested with window resizing during animations, closing/opening again between runs, and repeated runs into the same figures. All worked." PlotRoad (W097) should be told of the new view.
- W098 FINISHED 2026-12-12 2:42 AM (Sean 2:37 AM: "the path cleanup functionality has not been implemented yet in the main script. Can you please add this?"): `script_demo_VD.m` moved from IVSG BOOTSTRAP v1.2 to v1.3, copied byte for byte from Templates, which has had the path clean-up since 2026-12-06, so Templates needs nothing. The library list moved to `dependencies.json`. Tested hidden, installed libraries only (GitHub not contacted, menu off): two made-up folders (another repo's library copy, a function with a VDClass name) stayed on the path with the old script and are taken off by the new one; a harmless folder stays; the `osmRouteDrive` demo runs after it. Not moved: the rest of main demo v1.4 (menu options that skip the "really submit?" question, menu skipped under `-batch`).
- W094 FINISHED 2026-12-11 1:32 PM: `.gitattributes` reached main through MRG003; Sean released VDClass_2026_12_11b. Receipt to AnimateCar3D has Done with that release name.
*Newest first, one line each; full entries before 2026-12-08 04:07: `git show be7f241:Documents/Claude/work_queue.md`. Merged into `main` up to PR #9 (`3e894dd`, release VDClass_2026_12_11) unless noted.*
- W073 FINISHED 2026-12-11 4:01 AM (on `claude/2026-12-11-tire-load`, `bd146da`): `Functions/VD_plot/fcn_VD_plotAnimateLanes.m` animates any runs (Time, X, Y, Phi) in stacked lanes: uniform pan with the vehicles two thirds across, the view sliding up one lane at a time with fades, traces, a caller drawing per lane (W072 plugs in), GIF frames via `print -RGBImage` (hidden figures and `matlab -batch`). Its test PASSES hidden (GIFs to the temporary folder). Sample `Images/W073_modelLadderLanes.gif` (461 kB) and the look settings for Sean (pan, lane spacing or a Y stretch, slides, colors). Sean 1:25 PM: "exactly the right style"; his changes became D128, W095 and W072, recorded in `Documents/Documentation_VDClass_DemoModelLadderAnimated.md` (renamed from `Documentation_VDClass_ModelLadderAnimation.md`) section 4.
- W071 FINISHED 2026-12-11 3:53 AM (on `claude/2026-12-11-tire-load`, `c879499`): `Functions/VD_Utilities/fcn_VD_simulateModel.m` runs any of the five rungs on one input set ([t steering (totalTorque)], speed, the standard structure) and returns one structure for all: Time, X Y Phi, U V r, SteeringAngles [front rear], WheelTorques and SlipAngles [FL FR RL RR] (NaN where a rung has no tires), the model's own states, and Parameters.Uses/Ignores/Derives (the brush values listed by name for st5dof/dt7dof), where parameter mismatch shows. Its test (PASS): same fields and sizes for all five, each rung equal to its solver called directly, point mass on the kinematic bicycle within 0.01 m, constant-speed rungs list torque and friction as ignored, st5dof/dt7dof slow under braking and less on ice. Placed in `VD_Utilities` (no new folder before W015/W016).
- W006 FINISHED 2026-12-11 3:49 AM (on `claude/2026-12-11-tire-load`, pushed through `625d53e`, 7 commits): states read by name (`fcn_VD_statesToStruct`), not by column, in all 11 menu demos (printed stories unchanged line for line against baselines, `scratch\claudeRun_W006_demos.m`), the st2dof, kinematic, st5dof and dt7dof solvers' plots and their tests, the speed and path controllers and their tests, three plot tests, the st2dof closed-loop comparison and the envelope capability test; every changed script PASSES. Matches went from 349 in 75 files to 131 in 36. Left on purpose: pose arrays `[X Y Phi]` (the same order in every model: body-to-global, relative transform, reachability tree, reference-path filler), Simulink wrappers that build the states from `simout` by name, logged Simulink blocks (`States` with accelerations in it), controller-state columns, the 3-D pages of `fcn_VD_maneuverEnvelopesSimulate` (commented), old scripts (`script_test_dt7dofModel*`, Parking, `script_simulateFrictionUtilization` under W052) and DEPRECATED/ToAddFromOld.
- W013 FINISHED 2026-12-11 3:21 AM (on `claude/2026-12-11-tire-load`) ← VDC-W041: `Functions/VD_Utilities/fcn_VD_exportSimulinkReleaseCopies.m` saves the newest copy of a per-release model (`..._R2025b_SLX`) again in each older release's format (default R2018b up to the one before), under the matching names; its test writes only into the temporary folder and checks each file's saved release (PASS). Not run on the repo's own copies: regenerating them changes many committed binary files, so that is Sean's call when he next edits a model. The st2dof slip-angle, tire-force and closed-loop models have only their R2025b copy so far.
- W001 PARTLY DONE 2026-12-11 3:18 AM: 8 Simulink model tests real, all PASS (details in "Next"; 4 left, blocked).
- W066 step 3 DONE 2026-12-11 3:09 AM: the dt7dof closed loop (path following) matches Simulink to 1E-10 (`script_compare_dt7dofPathFollowing_MATvsSIM`); the two friction-estimation models cannot run (missing S-function). W066 stays open for Sean's routes.
- W082 FINISHED 2026-12-11 3:01 AM (on `claude/2026-12-11-tire-load`): a demo explanation doc for every menu demo (D114), 15 new `Documents/Documentation_VDClass_DemoExplanation_<Demo>.md` plus the earlier TireCurves one; each says what to notice panel by panel, the design choices and what is left out, and points to the technical doc where one exists (BrakeAndSwerve, LowFrictionPatch, WorkZoneGravel keep their design docs). Figures: `Images/W082_<demo>.png`, each demo's last frame from a hidden run (14 images, 925 kB; `scratch\claudeRun_W082_demos.m`, `claudeRun_W082_images.m`, which also checks every image link resolves). All 14 runnable demos PASS hidden. Look fixes seen on the way: W093.
- W045 FINISHED 2026-12-11 2:57 AM: the st5dof/dt7dof gap in the braking lane change (3.42 vs 3.66 m, measured 2026-12-04) is gone: today 3.416 vs 3.438 m, both stopped after 99.7 m at 0.588 g, paths within 0.055 m at the same X (`scratch\claudeRun_W045_gap.m`); it went away with the tire fixes since (D119, B007). Guard: TEST 20007 in `script_test_fcn_VD_st5dofRK4` now runs dt7dof too and checks they agree within 0.1 m (PASS). `Documentation_VDClass_DemoBrakeAndSwerve.md` open note moved to its Change log.
- W081 FINISHED 2026-12-11 2:56 AM ← receipt Done from DebugTools (its W048): release DebugTools_2026_12_11 gives a clearer NaN message pointing to the `'_of_mixed'` form; its owner decided `'_of_numbers'` keeps refusing NaN (DebugTools D089). Nothing to change in VDClass: the bootstrap installs the newest release at Sean's next online run; check then that `Utilities/DebugTools_2026_12_11/` exists. Also answered the kit's W064 survey and W078 (no rule to retire) in its mailbox.
- W080 FINISHED 2026-12-11 2:47 AM (on `claude/2026-12-11-tire-load`, not merged): `script_compare_st2dofTireForcesLinear_MATvsSIM` failed because the model's gain blocks read `Caf`, `Car` by name but they were passed only inside `parameters`; now passed on their own too, and the script PASSES. `script_test_dt7dofModelPathFollowing` (`reference_traversal.mat`) PASSES when run in the base workspace, as its `sim('<model>')` call needs (a runner matter, not a code bug).
- W020/W022 FINISHED 2026-12-11 2:47 AM ← VDC-W032, W034: the dt7dof and st5dof closed loops are covered by the `SteeringController` option (W045), with closed-loop TEST cases in `script_test_fcn_VD_dt7dofRK4` (20006, 20007) and `script_test_fcn_VD_st5dofRK4` (20007); both PASS, as do `script_test_dt7dofModelWithSteeringControl` and `...WithVelocityControl`.
- W003 FINISHED 2026-12-11 2:47 AM ← VDC-W063: DebugTools_2026_12_09's release check still looks for the literal text `MATLABFLAG<SHORTNAME>FLAG_CHECK_INPUTS` in the main demo (`fcn_DebugTools_testRepoForRelease`, lines 313–318); VDClass already passes it (fixed on our side 2026-12-02), so nothing to do here.
- B002, B003, B004 fixed or closed 2026-12-11 2:43 AM (commit 761b229; see Bugs).
- W091 FINISHED 2026-12-11 2:21 AM ← REQ_AnimateCar3D_W013: `fcn_VD_calcBodyPitchRollFromAccel` (Functions/BodyMotion) released in VDClass_2026_12_11 (PR #9, Q139 B); receipt to AnimateCar3D has Done and a Check line. Its TO-DO (each wheel's load from the same accelerations) is for W092's tire work.
- W087 FINISHED 2026-12-11 (closed at the redraw) ← REQ_VDCore_W107, W108: the tire references are in `LargeData/` (git-ignored, never committed, D121); solutions and student work removed by Sean (D122); their use continues under W085, W086, W079, W089.
- W083 FINISHED 2026-12-09 10:13 AM, merged in PR #8: saturated linear tire `fcn_VD_tireSaturatedLinear` with test, plot and TireCurves doc section 2.1; it joins the W076 demo.
- W064, W005 FINISHED 2026-12-08 6:31 PM, merged in PR #7: path-following controllers renamed into `Functions/ControllersDriver/`; old test scripts step with `fcn_VD_simulateRungeKutta`.
- W090 DONE 2026-12-10 10:04 PM, commit 705da06 on `claude/2026-12-09-tires` ← REQ__Kit_W067: project code KT → VDCLS in `CLAUDE.md` and `claude_app_project_instructions.md`; receipt has Done.
- W068 DONE 2026-12-09 by 2:02 AM, on `claude/2026-12-09-offline` (not merged) ← REQ_DebugTools_W045: the parking input-check type texts corrected in 5 files. Two of DebugTools' proposed texts were changed after checking the data: the t/u distance tables hold NaN, so they use `'1column_of_mixed'` (the proposed `'1column_of_numbers'` would stop every call); flagDifficulty and roundingLevel may be 0, so `'positive_1column_of_integers'`. Line 200's `inputRange` is 1 x 6 as checked. Also fixed B009. All 7 parking test scripts PASS, run from the repo root (`scratch\claudeRun_W068_tests.m`; they load data by `pwd`, B003's pattern, and fail when run from their own folder).
- 2026-12-09 12:56 AM, uncommitted (commit with W066/W067, D107): W007 (Sean 12:50 AM: "Let's fix this now (here and throughout the repo). We should be using DebugTools for input checks throughout the repo."): 83 calls in 27 files of `st5dof_MATLAB` and `dt7dof_MATLAB` now use `fcn_DebugTools_checkInputsToFunctions` (script `claudeRun_W007_apply.m`; same sizes and signs; NaN now refused). Tests (62 pass, the same 4 old failures, W080) before and after: the old checker ran in 32 tests before, 0 after (`W007_tests_before/after.tsv` in scratch). Cost: each check 40 µs vs 4 µs, so the old ode-style model functions run 2–2.5× slower (dt7dof open-loop comparison 5.9 → 14.7 s); the RK4 solvers are not affected. D110 (← Q121 A): the 26 functions now read MATLABFLAG_VD_FLAG_CHECK_INPUTS / _DO_DEBUG (IVSG template); with both '0' the comparisons take 3.0 s and 1.8 s (tests rerun: same 62 pass). Left alone: `DEPRECATED\`, `ToAddFromOld\` (old code).
- 2026-12-08 9:41 PM, uncommitted (commit after the renames merge, D107): W067 / B007 aligning-moment sign fixed in 8 Simulink models and 5 estimators (D105, D106); W066 open loops (st5dof, dt7dof wrappers, comparison scripts, `Documents/Documentation_VDClass_RK4vsSimulink.md`).
- 2026-12-08 6:31 PM, on `claude/2026-12-08-renames` (not merged yet): W064 path-following controllers to `Functions/ControllersDriver/` as `fcn_VD_controllerDriverPath...`, no wrappers (D102; README table; Renames doc 4.9; Simulink comment); W005 old dt7dof/st5dof test scripts step with `fcn_VD_simulateRungeKutta` (D103; TEST 20006).
- 2026-12-08 5:04 PM, merged (PR #6, `592872a`): W061 work-zone gravel demo, the `workZoneShift` path, `StiffnessReferenceFriction`; W063, W041, W049 (function), W008, W051, W057, W062, B006.
- W065 FINISHED 2026-12-08 1:47 PM ← the kit's receipt Done (Kit commit 8b9520d): results for review go in one GitHub-ready Markdown file (moved here from the old "Blocked" section at the 2026-12-15 conversion; full text under Item notes).
- 2026-12-08 05:06 W061 stiffness follow-up (Sean 04:58: "Please try this scaling (Cornering stiffness proportional to friction)"), uncommitted: `fcn_VD_dt7dofRK4` option `StiffnessReferenceFriction` (each wheel's Ca × mu under it / reference, every step; opt-in, calls without it unchanged; test 20012, all RK4 tests PASS). Study rerun with it: at the MUTCD taper the dry-tuned error goes 0.045 → 0.083 m (friction only: 0.044); tight trackers get 1.3–3× worse on the shoulder, corner-cutters 0.7–0.9×; retuning on gravel only reaches 0.080 m. Write-up updated: `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W061\W061_workZoneGravel.md`, figure `W061_stiffness.png`.
- 2026-12-08 04:50 W008 done (uncommitted): `Documents/Documentation_VDClass_dt7dofControllerMap.md`, one page: old MATLAB, Simulink and current MATLAB controllers side by side; laws (Simulink "Steering Lag" = the old 0.5/0.5 lag; the Simulink speed PID has I = D = 0, so it is P); the workspace variables the models need; five gaps for W009 (no real Simulink controller tests, old `vehicle` names, fixed limits inside the models, lag inside the driver model, W052). From headers and three read-only model scans (closed without saving).
- 2026-12-08 04:47 W049 done in code (uncommitted): `fcn_VD_maneuverEnvelopesNoManeuverZone` (new, with test): a grid of start positions, heading 0; one envelope, the grown obstacle grown once and shifted per start; zone = every maneuver blocked AND straight braking too short; outputs flags per start, each row's front/back edge, an outline. Prius at 55 mph, 10 in cube at 80 m: zone from X = 64.5 m (straight at it) to past the cube, |Y| <= 0.75 m on a 0.25 m grid; at 20 m/s it starts at 67.0 m. Every start of six rows equals `fcn_VD_maneuverEnvelopesPointOfNoReturn` along that row (clear counts, steering, braking, either). PASS.
- 2026-12-08 04:44 W041 done (uncommitted): `fcn_VD_maneuverEnvelopesCapability` option `Model="st2dof"`: steady turn steering = (L + K U^2) x curvature, K = (1/g)(1/cf - 1/cr); fields Model, UndersteerGradient; oversteer past the critical speed gives "unstable". Prius at 55 mph: 3.07 deg to reach mu g (kinematic 1.88 deg); checked against the st2dof state-space steady state (1E-9) and an 8 s RK4 run (7.357 vs 7.358 m/s^2). Tests: capability (new 20005–20007), primitives, simulate PASS.
- 2026-12-08 04:40 W063 done (uncommitted): `fcn_VD_controllerDriverSpeedProportionalIntegral` (new, with test), the P law with an integral term and anti-windup (the integral holds while the torque limit pushes the same way as the error); IntegralTime default 4 x TimeConstant (damping ratio 1). dt7dof, 20 to 25 m/s: PI ends at 25.016 m/s (P stays 0.52 short); overshoot 0.40 m/s, inside the textbook PI bound e^-2 x step (the PI zero; first test draft wrongly expected none). Tests: PI and P both PASS (`claudeRun_batch0208_tests`).
- 2026-12-08 04:34 W051 done (uncommitted, branch `claude/2026-12-08-demos`): `fcn_VD_plotTargetAxes` (new, with test); all 17 `fcn_VD_plotTime*`/`plotTrajectory` take a figure number OR an axes handle (old calls unchanged; `set` names its axes); `script_demo_VD_plotting` (menu "plotting", every menu item now built) + test 20016. B006 fixed on the way (found approx. 04:25 by the demo): brush aligning moment and friction estimate, st5dof and dt7dof, now take one contact-patch length per wheel/axle as `fcn_VD_brushModelParameters` makes it; guard cases in the four test scripts (failed before the fix, pass after). Also done earlier this batch: W061 study (scratch `W061\`), W057 stick figure, W062 GIF.
- 2026-12-08 04:02 Q090–Q093 answered (D086: all items, plus W061). 03:40 Q088 closed (merge; branch `claude/2026-12-08-demos`). 02:01 Q075 closed (branch mode, `15ac89e`). Q087 answered A by D086 (→ W062).
- 2026-12-08 01:50 W058 speed-keeping driver controllers + Assessment folder (D082–D084), `3a52b2c`.
- 2026-12-07 00:57 W054 Workflow 3a demo, W055 Workflow 3b demo + README GIF section (D073–D081), `06c0585`. W053 scout (Q077 → D075).
- 2026-12-06 04:22 W011 old-code survey (read only). W050 four older demos reworked, `8381048` (Sean's look still open, above).
- 2026-12-06 W033 rounds 1–2: menu, `fcn_VD_demoRunExample`, demos modelLadder, workflowOpenLoop, rk4VsSimulink, maneuvers, tires, assessment, workflowClosedLoop (`8fa34ab`, `1c483a7`, `8d7a79b`, `60bb458`, `9b99415`, `c60aee8`, `8381048`). W042 (menu option "last chance").
- 2026-12-05 W043 renames: names point to their folder; old names as DEPRECATED wrappers (D061, D064–D066). Left: old names in design files (DONE EDITING).
- 2026-12-05 14:08 W048 low-friction patch demo + `Functions/RoadSurfaces/`, `b475e9a`. 09:37 W047 lane change while braking, four controllers (doc section 4.4; idea sent to VDCore).
- 2026-12-04 21:55 W045 closed-loop lane change while braking (`SteeringController` option in dt7dof/st5dof RK4). Left: the st5dof/dt7dof gap (now its own Next entry).
- 2026-12-04 19:49 W040 maneuver envelopes steps 1–10 (`Functions/ManeuverEnvelopes/`). Left: diagram redraw, design-note status.
- 2026-12-04 18:56 W036 (a) st5dof/dt7dof RK4 wrappers and parameter helpers. B001 fixed (D055).
- 2026-12-04 01:47 W035 Simulink cache outside the repo, `4209d7d`; old files recycled (D035). 00:21 W044 signal-flow diagrams in `Images/`.
- 2026-12-03 W019, W026, W027, W029 HW1 tools: reference paths, tracking error, assessment functions, evaluate/tune steering controller, steering-controller demo (`02fb8f6`, `38c2be5`, `06fa7ef`). W025 release entry `46cdac6`; request to VDCore placed (W025's remaining steps, if any, are VDCore's). Closed at the 2026-12-08 tidy: the HW1 deadline (2026-12-04) has passed; reopen if anything was left.
- 2026-12-03 Project set up from Claude_BrennanStarterKit (core, matlab); closes VDC-W048. Q001 answered.
