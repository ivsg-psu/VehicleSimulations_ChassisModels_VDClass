# Design: the demo flow (`script_demo_VD.m` menu and README "How it works")

*Words: a **stage** is one block of the top-level signal flow (section 2). A **signal** is what passes between stages (states, steering, errors); it is never drawn as a box, so it is not mistaken for a function. A **demo** is one menu option: it shows one path of signals through the stages, from where they start to where they end.*

**Status:** menu BUILT (round 2, after Sean's try), 2026-12-05 23:54, Claude (W033, D071, D072, L010); model ladder added 2026-12-06 00:06, open-loop workflow 00:10, RK4 vs Simulink 00:16 (every new-user demo now runs), maneuvers 00:37; tires, assessment and the W050 reworks 2026-12-06 04:18; 14 options run, 1 is still "coming" (plotting, W051). Round 1: 2026-12-05 19:29. Drafted by Claude 2026-12-04 00:21 for W033 (D027, D028, D029). Diagrams approved by Sean 2026-12-04 00:20 ("These look very good, and are very clear").

## Review now

- **(Claude to user)** Section 3.3 (the menu after round 2: options that run first, each with its time) and section 4 (every option is a script; the rules of L010). Option 1 is the new closed-loop workflow demo (`script_demo_VD_workflowClosedLoop.m`), told on one figure.

## 1. What it is for

- VDClass is the bottom layer that other vehicle-dynamics repos build on; it depends on none of them (D027). Its demos are named for what they show, never for a course or an assignment.
- The demos show off the modeling tools (D029): grouped by topic since 2026-12-22 (section 3.3); before that, first a few short paths for new users, then the depth of each group for programmers. The menu is easy to change, so it can grow with the library.
- Sean (00:20): the diagrams "directly suggest signal flows, origins, and destinations that we need to present and show using the demos". So every demo is described by the arrows it exercises (section 3).

## 2. The two diagrams

Saved for the README as plain SVG with fixed colors (the chat's color classes do not exist on GitHub):

![Top-level signal flow](../Images/VDClass_signalFlow_topLevel.svg)

`Images/VDClass_signalFlow_topLevel.svg`: maneuvers give paths and trajectories to the driver, and open-loop commands straight to the chassis model (D033); driver → chassis model → assessment and plotting; vehicle states loop back to the driver; assessment tunes the driver (dashed).

![Inside a chassis model: one RK4 step](../Images/VDClass_signalFlow_chassisRK4Step.svg)

`Images/VDClass_signalFlow_chassisRK4Step.svg`: one RK4 time step of st2dof. Signals in: state at step k, steering from the Driver block, parameters. The derivative function chains slip angles → tire forces → body motion → map motion; RK4 calls it 4 times per step; the state at step k+1 is saved and becomes step k.

- dt7dof adds stages inside the chassis (load transfer, wheel spin, later the road lookup of W030). It gets its own version of the second diagram only where its stages differ.

## 3. The menu, demo by demo

Letters are placeholders (to check: whether `fcn_DebugTools_menuManageSelections` takes two-character keys such as `a1`). Each demo prints its commands before running them, as in CarMesh3D.

### 3.1 For new users (first in the menu)

| Demo | What it shows | Signals (origin → destination) |
|---|---|---|
| `a1`, `a2`, `a3` | the same inputs into models of growing complexity; paths and states overlaid | maneuver (open-loop steering, speed) → point mass, kinematic bicycle, st2dof (D030; more later) → plotting |
| `a` → `b` → `c` | the whole workflow on st2dof: open loop, then closed loop, then steering-controller tuning and selection | `a`: maneuver → chassis → plotting. `b`: reference path → driver → chassis → states back to driver; → assessment and plotting. `c`: `b` plus assessment → tune → driver (the dashed arrow) |
| `A` | the same st2dof run by RK4 and by Simulink, and their difference | maneuver → chassis (RK4) and chassis (Simulink) → plotting of both and of the difference |

### 3.2 For programmers (one per group, showing its depth)

| Demo | What it shows | Signals |
|---|---|---|
| maneuvers | the standard reference paths and steering test cases | maneuver → plotting |
| tires `t1`, `t2`, ... | tire models side by side on the same slips and loads (linear and brush today; more after W032) | inside the chassis: slip angles → tire forces → plotting |
| controllers `c1`–`c4` | lookAheadP, lookAheadPD, lookAheadPID, stateFeedback on one maneuver | reference path → driver → chassis → states back → assessment |
| chassis variants | st5dof, dt7dof beside st2dof (after W006, W017) | maneuver → chassis → plotting |
| assessment | lateral error, arrival-time error, steering limits, pass/fail windows | chassis outputs → assessment |
| plotting | the plotting tools on one saved run | chassis outputs → plotting |
| environment | pavement under each tire: height, normal, friction (after W030; until then a menu line saying it is coming) | road → parameters into the chassis step |
| real-time tools | the transforms and the maneuver tree (`fcn_VD_createTransformMatrix`, `fcn_VD_convertTrajectoryToRelativeTransform`, `fcn_VD_forwardReachabilityTreeRK4`) | chassis step reused many times from one state → a tree of reachable states → plotting |

### 3.3 The menu since 2026-12-22 (D273, Q350 A)

Six groups by topic replace "new users" and "programmers", which had become confusing (Sean): **Models** · **Vehicle and its parts** · **Maneuvers, scoring, plotting** · **Drivers** · **Road friction** · **Working backward**. Their order lets each demo use only what an earlier one showed: the actuator and the tires' relaxation come before the drivers that must live with them. The list and its order are in the code only (`Functions/Demos/fcn_VD_demoRunExample.m`, EDIT HERE block). Refer to a demo by its name or title, never by its number: numbers change when a demo is added.

### 3.4 The first menu as built (history; round 2, 2026-12-05 23:54; D071, D072, L010)

Keys are numbers, not the letters above: the menu function matches keys without regard to case (so `a` and `A` would clash), and it walks through numbered options in order as its default. Every option runs one script (D072, L010). Options that run come first, in list order; the "coming" ones after them (Sean, 2026-12-05 23:45), so the numbers move as demos get built.

| Key | Group | Demo (`Name`): what it runs | Time shown |
|---|---|---|---|
| 1 | new users | `modelLadder` (a1/a2/a3): `script_demo_VD_modelLadder` | about 10 s |
| 2 | new users | `workflowOpenLoop` (a): `script_demo_VD_workflowOpenLoop` | about 10 s |
| 3 | new users | `workflowClosedLoop` (b): `script_demo_VD_workflowClosedLoop` | about 10 s |
| 4 | new users | `trackOneSetting` (Workflow 3a): `script_demo_VD_trackOneSetting` | about 30 s |
| 5 | new users | `tuneLookAhead` (Workflow 3b): `script_demo_VD_tuneLookAhead` | about 1 min |
| 6 | new users | `rk4VsSimulink` (A): `script_demo_VD_rk4VsSimulink` (needs Simulink) | about 20 s |
| 7 | new users | `osmRouteDrive` (W096, D132): `script_demo_VD_osmRouteDrive` (maps need the internet; the drive is played live, W105) | about 1 min |
| 8 | programmers | `vehicleParameters`: `script_demo_VD_vehicleParameters` (menu on a temporary copy) | waits for your answers |
| 9 | programmers | `maneuvers`: `script_demo_VD_maneuvers` | about 10 s |
| 10 | programmers | `tires`: `script_demo_VD_tires` | about 5 s |
| 11 | programmers | `brakeAndSwerve` (chassis variants): `script_demo_VD_brakeAndSwerve` | about 15 s |
| 12 | programmers | `assessment`: `script_demo_VD_assessment` | about 5 s |
| 13 | programmers | `plotting` (W051): `script_demo_VD_plotting` | about 15 s |
| 14 | programmers | `lowFrictionPatch` (environment): `script_demo_VD_lowFrictionPatch` | about 15 s |
| 15 | programmers | `workZoneGravel` (environment, W061): `script_demo_VD_workZoneGravel` (design: `Documentation_VDClass_DemoWorkZoneGravel.md`) | about 5 min |
| 16 | programmers | `maneuverEnvelopes` (real-time tools): `script_demo_VD_maneuverEnvelopes` | about 10 s |
| 17 | programmers | `lastChance` (W042, D059): `script_demo_VD_lastChance` | about 5 s |

Every option is built (2026-12-08). The order above is the code's (`Functions/Demos/fcn_VD_demoRunExample.m`, EDIT HERE block), checked 2026-12-12 2:30 AM (item 7 added, so the programmers' items moved down by one).
| s | | start over: clear the "shown" marks | |
| q | | quit; the last demo's lines are printed again | |

The "controllers c1–c4" row of section 3.2 is covered for now by option 4, which shows all four controllers.

**The open-loop workflow (option 2), as built:** the standard lane change is, by construction, the kinematic bicycle's path under one sine period of steering (`fcn_VD_fillStandardReferencePath`, amplitude 0.99 deg for the Prius at 20 m/s). The demo plays that planned steering into st2dof with nothing watching: st2dof ends in the new lane but 1.08 m short of its center, heading straight, and stays there 3 s later. The three workflows then read as one story: plan in advance (lands off), add a driver (follows within 0.31 m), tune the driver.

**RK4 vs Simulink (option 6), as built:** the 3 deg single sine at 20 m/s, run by `fcn_VD_st2dofRK4` and `fcn_VD_st2dofSimulink` at the same 0.01 s step, plus RK4 at 0.1 s. The paths lie on top of each other; below, on a log scale, Simulink minus RK4 stays under 5E-15 m, while the 0.1 s step changes Y by 0.2 m. The point for a new user: the tool does not matter here, the time step does. Simulink took 4 to 9 s of computer time (counting loading the model), RK4 under 0.1 s.

**The model ladder (option 1), as built:** a point mass has no steering; its input is a yaw rate. So "the same steering" reaches it as the yaw rate a kinematic bicycle would have, speed x tan(steering)/wheelbase. With that, rungs 1 and 2 are the same model (their paths differ by 6E-17 m), which the demo says out loud: the kinematic bicycle is the point mass plus one rule. The third rung, st2dof, differs: on the 3 deg single sine at 20 m/s its yaw rate peaks 0.08 s later and at 71 % of the kinematic one, and it ends 3.17 m to the side; at 5 m/s the gap is 0.02 m.

**Maneuvers (option 9), as built:** one figure, two halves. Top: the three standard reference paths (`laneChange`, `intersectionCorner`, `intersectionCornerEased`), for a driver to follow (closed loop). Bottom: the five standard steering test cases (`zero`, `constant`, `singleSine`, `repeatedSine`, `PRBS`, at 3 deg), given in advance (open loop). Each line's legend is the call that makes it; the story strip says where each kind goes (Workflow 2 and Workflow 1) and that each function's last output lists its names, so code can loop over all of them.

**Tires (option 10), as built 2026-12-06:** the Prius front axle (8.2 kN per wheel), linear and brush tire on the same slip angles (±20 deg) at friction 1.0 and 0.5. The linear tire is the brush tire's slope at zero (83 kN/rad per axle); the brush tire flattens at mu x load (8.2 kN dry from 16.4 deg, 4.1 kN wet from 8.4 deg); the linear model stays within 10 % below 1.8 deg. Money plot: braking at 4 deg of slip angle, the tire keeps 41 % of its lateral force (the friction circle). The library prints a deprecation warning from `fcn_VD_checkInputsToFunctions` (W007), not from the demo.

**Assessment (option 12), as built 2026-12-06:** the Workflow-2 run (lookAheadP on the lane change at 20 m/s) graded by six tests: within 1 m; a strict 0.25 m (fails at 3.9 s); settled to 5 cm in the last 2 s; arrival time within 0.1 s; steering at most 30 deg and 30 deg/s. Each test is first run alone (`fcn_VD_errorAssessment`, `fcn_VD_inputAssessment`), then all at once (`fcn_VD_driverAssessment`). Money plot: each test's worst value as a fraction of its limit, green pass, red fail; overall FAIL (the strict test is at 124 % of its limit), on purpose, so the failure display is seen.

**Plotting (option 15), not built:** the older `fcn_VD_plot*` functions draw into whatever axes are current, and the newer ones clear the whole figure, so neither can fill one tile of a story figure. Each needs an `AxesHandle` option (a both-form change, KIT-D031) first: W051.

**W050 reworks (2026-12-06):** `steeringControllers`, `brakeAndSwerve`, `lowFrictionPatch` and `maneuverEnvelopes` now each tell their story on one figure (L010). Every printed number matched a run of the old script made just before.
- steeringControllers: maneuvers and the untuned controller on top; money plot: the four tuned controllers against the untuned one where it did worst (the corner at 6 m/s), lateral error and steering.
- brakeAndSwerve: braking, swerve (end offset against steering size, three models) and split-mu heading; money plot: the lane change while braking, dry and wet, with locked wheels marked.
- lowFrictionPatch: stopping speed, friction under each wheel, the lane change; money plot: the split-patch path. Step 1 no longer draws the road figures (the script's notes say how).
- maneuverEnvelopes: capability, the primitives, the envelope; money plot: the envelopes placed around a parked car, blocked maneuvers red, clear ones green, and the last chance to act.

## 4. How it is built

- The CarMesh3D pattern (read 2026-12-03 23:41, not run): a `demoMenu` struct array passed to `fcn_DebugTools_menuManageSelections`.
- **`Functions/Demos/fcn_VD_demoRunExample.m`** holds the list of demos in one EDIT HERE block (Name, Group, Title, Description, RunTime, Setup, Script, IsInteractive; Commands and IsBuilt are filled in from them). Called with `'examples'` it returns the list; with a demo's name it prints the title, its time, what it shows, and the few lines that run it (setup, if any, then the script's name, then "edit <script>"), then runs them in the base workspace (`evalin`), so the results stay there; `Run=false` prints only; `'last'` prints the last demo's text again. A demo with no Script prints "coming" and runs nothing.
- **Rules for every demo (L010, Sean 2026-12-05 23:45):** a menu option is one script plus at most a setup line or two; the script's code is never printed (pages of code overwhelm a new user; `edit` opens it); the option shows about how long it takes; the demo tells its story on one figure that fills in step by step, with comments on the figure, and ends on its "money plot". New demos follow this from the start; the older ones are reworked under W050.
- **A slow step gets its own option.** The controller demo loads its search from `Data/steeringControllerTuning_st2dof.mat`; option 3 sets `flag_recomputeTuning = true;` first, and the script clears the flag after use. If the saved file no longer matches the script's settings, the script warns and names what differs (test 20007 fails on that warning): on 2026-12-05 a changed vehicle field (`DistancesCGAboveGround`) had made every run search again for about 4 minutes, which is what Sean saw.
- **The menu** is built from that list at the top of the demo code in `script_demo_VD.m` (`flagShowDemoMenu = true`, EDIT HERE). The menu runs each option's command through `sprintf`, so those commands hold no `%` or `\`; the demos' own commands are run by `fcn_VD_demoRunExample`, not by the menu, so they may.
- **No demo writes to committed data.** The old section of `script_demo_VD.m` called `fcn_VD_getStudentVehicle(<Prius file>, 22)`, which opens its menu and then saves over the file. Now the script loads the Prius with `-1` (no menu, no save), and option 6 copies the file to `tempdir` and opens the menu on the copy. The menu's own "shown" marks go to `Data/answersSoFar_VD_demo.mat`, which `.gitignore` keeps out (`answersSoFar_*.mat`).
- Each demo uses the professor's vehicle (`Data/vehicleParameters_2013ToyotaPriusFour.mat`) unless the demo is about vehicles.
- The README's "How a simulation works" section uses the two diagrams and points to the menu.

## 5. Code tests (`Functions/Demos/script_test_fcn_VD_demoRunExample.m`)

1. 20001: every demo has a unique name, a group, a title, a description and a run time; a built demo is one existing `script_demo_VD_` script plus at most two setup lines; new users come first in the list; the eight built options are built.
2. 20002: no demo script saves a file (except the controller demo's save switch, which no menu option turns on); the vehicle-parameter demo works on a copy in `tempdir`.
3. 20003: printing only (`Run=false`) shows the setup and script name, the title and the time, and runs nothing; the script's code is not printed; under 15 lines; `'last'` gives the same text again.
4. 20004: a demo not built yet prints "coming".
5. 20005: the last-chance demo runs; the last chance is the nearer of braking and steering; wet needs more room than dry at every speed.
6. 20006: the closed-loop workflow demo runs (no pauses), passes its assessment with an error between 5 cm and 1 m, and uses one figure.
7. 20007: the controller demo loads its saved search, with no "stale" warning, in under a minute.
8. 20008: the model ladder runs; point mass and kinematic bicycle agree to 1E-9 m; st2dof ends more than 1 m apart at 20 m/s and less than 0.1 m at 5 m/s; its yaw-rate peak is lower; one figure.
9. 20009: the open-loop workflow runs; the planned steering replayed on the kinematic bicycle ends one lane over (within 1 cm); st2dof ends between 0.5 m and half a lane short, and does not move more than 5 cm after; one figure.
10. 20010: the RK4-vs-Simulink demo runs; Simulink and RK4 differ by under 1E-6 m (as in `script_test_fcn_VD_st2dofSimulink`); the coarse step differs by over 1E-3 m; one figure.
11. 20011: the maneuvers demo runs; one line per standard path and per test case, each labeled with its call; one figure.
12. 20012: the tires demo runs; the brush peak is mu x load within 1 %; at 0.1 deg or less the brush tire is within 1 % of the linear one; signs agree; braking keeps the force inside the friction circle and lowers the lateral force; the 10 % angle lies between 0 and the saturation angle; one figure.
13. 20013: the assessment demo runs; the six results equal the single calls (1E-9); pass flags are pass, fail, pass, pass, pass, pass; overall fail; one figure.
14. FAST 80001: `FigNum=-1` gives the same list and text.

Not in the test script: the other demo scripts (each is run as a whole in Claude's full test run), and the menu, which waits for typed answers. The menu block is checked hidden with a stand-in menu that types nothing (Change log).

## 6. Plan

1. Done 00:22: Q030, Q031 answered (D030, D031); README "How a simulation works".
2. Done 2026-12-04: the first demo, steering-controller tuning and selection (`c`, D031).
3. Done 2026-12-05 19:29 (round 1, D071): the menu, `fcn_VD_demoRunExample`, the vehicle-file fix, W042's entry.
4. Done 2026-12-05 23:54 (round 2, Sean's try 2026-12-05 23:45): L010 rules, run times, built options first, the controller demo split into load and search, `workflowClosedLoop` (b).
5. Next: the other coming demos (Sean 23:45: "keep working on the scripts for the other missing items. No need to wait for me on those"), new users first (ladder, a, then RK4 vs Simulink; all done 00:16), then maneuvers (done 00:37), tires and assessment (done 2026-12-06), plotting (waits on W051), each told on one figure; then W050 (the four older demos reworked to L010: done 2026-12-06, waiting for Sean's look).
6. README "How a simulation works": the two diagrams, and a pointer to the menu (done 19:30).

## Tests for the user

Key: see `Documentation_VDClass_template.md`.

(none yet. Once the new-user demos are built, one T-step will ask Sean to walk through them and judge whether they are clear for a first-time user.)

## Open questions

Key: see `Documentation_VDClass_template.md`.

### Question list

(none)

## Change log

- 2026-12-03 23:41, Claude: CarMesh3D's demo menu read as the pattern (Sean's request, 23:41).
- 2026-12-03 23:57, Sean: D027, no homework names in VDClass; demos follow the signal flow. Claude drew the first two diagrams.
- 2026-12-04 00:16, Sean: D028 (Q028 A: Assessment is a stage), D029 (Q029 A with changes: the menu shows off the modeling tools), and notes on both diagrams. Claude redrew them.
- 2026-12-04 00:20, Sean: diagrams approved. 00:21, Claude: this note, and the diagrams saved as SVG in `Documents/Images/`. 00:35, Claude: moved to the repo's `Images/` folder, where the IVSG template (`Images/README_IMAGES.md`) puts README images.
- 2026-12-04 00:22, Sean answered (asked by Claude 00:18, during design):
  - Q030 (which models in the `a1`/`a2`/`a3` ladder; A point mass, kinematic bicycle, st2dof; B kinematic bicycle, st2dof, dt7dof): "Q030 (A) agree. We can add more later, as we test/refine them" (D030). Section 3.1 uses A.
  - Q031 (what to build first; A the tuning-and-selection demo `c`, then the ladder, `A`, the menu, the programmer demos; B the menu first, with stubs): "Q031 (A) completely agree." (D031). Section 6 follows A.
- 2026-12-04 00:22, Claude: README section "How a simulation works" added with both diagrams (Sean's request, 00:22).
- 2026-12-04 00:24, Sean: Q032 A (D032): README "About" reworded without a course; shared guideline C2 left for Sean (W034).
- 2026-12-04 00:26, Sean: Q033 (open loop: an arrow from maneuvers to the chassis, or text that passes it through the driver): "Maneuvers produces two arrows: 1) paths and trajectories - these feed into steering/throttle controllers, and 2) open-loop steering/throttle commands - these feed directly into the vehicle plant models." (D033). 00:27, Claude: top-level diagram and README redrawn to match.

- 2026-12-05 19:18, Sean answered (asked by Claude 19:14):
  - Q070 (how much round 1 builds; A the menu, the list function, the vehicle-file fix and W042, with "coming" entries; B all of section 3 now): "Q070 (A)" (D071).
  - Q071 (how an entry runs an existing demo script; A the whole script by name, W042 as its own short example; B split each script into steps): "Q071(A)" (D072).
- 2026-12-05 19:29, Claude: round 1 built (sections 3.3, 4, 5). Hidden checks (`C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\claudeRun_W033_tests.m`): the test script passes; the menu block of `script_demo_VD.m` run with a stand-in menu (`scratch\W033_menuMock`) that chose options 1 (coming), 14 (last chance), s, 1, q: every option ran, the marks and the quit worked; `Data/vehicleParameters_2013ToyotaPriusFour.mat` byte-for-byte unchanged. Last-chance numbers as before: steering beats braking from about 12 m/s (27 mph) dry, 8 m/s (18 mph) wet.
- 2026-12-05 23:45, Sean (after trying options 4, 6, 9, 12, 13, 14; "the menu works for me, as do the several scripts I tested"): demo 4 too slow; show run times in the menu; built options before "coming" ones; every option calls a script; echo only the setup and the script name (bug: "The commands are printed above" when none were, for the vehicle-parameter demo); one narrative figure per demo ending on the money plot; build option "closed loop" before sending; keep building the others without waiting (L010).
- 2026-12-05 23:54, Claude: round 2 built (sections 3.3, 4, 5). Demo 4's slowness: the saved search no longer matched the script's settings (one vehicle field, `DistancesCGAboveGround`, had changed), so every run searched again (about 3.5 min); the file was made again with the script's own save switch, and a stale file now warns and fails test 20007. Load version 6.7 s, search version 213 s (hidden runs). Hidden checks (`claudeRun_W033_tests.m`): test script passes (8 sections, 14.8 s); menu block with the stand-in menu (options 9 coming, 8 last chance, s, 9, q) passes; vehicle file unchanged. Closed-loop demo: 3.8 s without pauses; lookAheadP 10 m, Kp 0.05 on the lane change at 20 m/s: largest error 0.31 m, PASS.
- 2026-12-06 00:03, Sean: round 2 committed (`1c483a7`). 00:05, Sean: the auto-installer file is committed whenever it changes (L011).
- 2026-12-06 00:06, Claude: model ladder built (option 1; section 3.3). A first draft gave "peaks 1.58 s later": it compared the largest |yaw rate| of each model, which fell on opposite lobes of the sine; fixed to compare the first (positive) peaks: 0.08 s. Test script passes (9 sections, 16.6 s); menu block with the stand-in menu passes; vehicle file unchanged.
- 2026-12-06 00:07, Sean: model ladder committed (`8d7a79b`).
- 2026-12-06 00:10, Claude: open-loop workflow built (option 2; section 3.3). A first draft said st2dof was "still drifting" afterward; the numbers showed it heading straight (0.0 deg, same offset 3 s later), so the text now follows the numbers. Test script passes (10 sections, 17.9 s); menu block with the stand-in menu passes; vehicle file unchanged.
- 2026-12-06 00:14, Sean: open-loop workflow committed (`60bb458`).
- 2026-12-06 00:16, Claude: RK4 vs Simulink built (option 6; section 3.3); every new-user demo now runs. Test script passes (11 sections, 23.5 s); menu block with the stand-in menu passes; vehicle file unchanged.
- 2026-12-06 00:34, Sean committed it (`9b99415`).
- 2026-12-06 00:37, Claude: maneuvers built (option 8; section 3.3; test 20011). Test script passes (24.1 s); menu block with the stand-in menu passes; vehicle file unchanged.
- 2026-12-06 04:18, Claude (Sean offline, 03:51: "Please continue with the hidden demos until done"): tires built (test 20012; a first sweep of ±12 deg never reached the dry saturation at 16.4 deg, widened to ±20 deg); assessment built (test 20013; a first draft passed every test and taught little, so the strict 0.25 m test was added; a story line that called a 0.001 s error "a little late" was reworded, L007). Plotting not built: waits on W051 (section 3.3). W050: the four older demos reworked to one story figure each, numbers unchanged against a baseline run of each old script. Section 3.3 table renumbered (built options first).

## Sources

- `C:\Users\snb10\Desktop\GitHubRepos\IVSG\VehicleSimulations\VehiclePlotting\CarMesh3D\script_demo_CarMesh3D.m` and `Functions\fcn_CarMesh3D_runDemoExample.m` (read only).
- Decisions D027, D028, D029 in `Documents/Claude/decisions.md`.
- Existing code: `fcn_VD_st2dofDerivatives`, `fcn_VD_RungeKutta`, `fcn_VD_st2dofClosedLoopControllerRK4`, `fcn_VD_st2dofClosedLoopSimulink`, the `*_MATLAB` and `*_Simulink` model folders.
