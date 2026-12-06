# Design: the demo flow (`script_demo_VD.m` menu and README "How it works")

*Words: a **stage** is one block of the top-level signal flow (section 2). A **signal** is what passes between stages (states, steering, errors); it is never drawn as a box, so it is not mistaken for a function. A **demo** is one menu option: it shows one path of signals through the stages, from where they start to where they end.*

**Status:** menu BUILT (round 1), 2026-12-05 19:29, Claude (W033, D071, D072); 9 of the 14 demos are still "coming". Drafted by Claude 2026-12-04 00:21 for W033 (D027, D028, D029). Diagrams approved by Sean 2026-12-04 00:20 ("These look very good, and are very clear").

## Review now

- **(Claude to user)** Section 3.3 (the menu as built: 14 numbered options, new users first) and section 4 (how it is built). Run `script_demo_VD` once to see the menu; option 14 is W042's "last chance".

## 1. What it is for

- VDClass is the bottom layer that other vehicle-dynamics repos build on; it depends on none of them (D027). Its demos are named for what they show, never for a course or an assignment.
- The demos show off the modeling tools (D029): first a few short paths for new users, then the depth of each group for programmers. The menu is easy to change, so it can grow with the library.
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

### 3.3 The menu as built (round 1, 2026-12-05; D071, D072)

Keys are numbers, not the letters above: the menu function matches keys without regard to case (so `a` and `A` would clash), and it walks through numbered options in order as its default. Each existing demo script is one option that runs the whole script (D072).

| Key | Group | Demo (`Name` in `fcn_VD_demoRunExample`) | Built? |
|---|---|---|---|
| 1 | new users | `modelLadder` (a1/a2/a3) | coming |
| 2 | new users | `workflowOpenLoop` (a) | coming |
| 3 | new users | `workflowClosedLoop` (b) | coming |
| 4 | new users | `steeringControllers` (c): `script_demo_VD_steeringControllers` | yes |
| 5 | new users | `rk4VsSimulink` (A) | coming |
| 6 | programmers | `vehicleParameters`: `fcn_VD_getStudentVehicle`'s menu on a temporary copy of the Prius file | yes (asks questions) |
| 7 | programmers | `maneuvers` | coming |
| 8 | programmers | `tires` | coming |
| 9 | programmers | `brakeAndSwerve` (chassis variants): `script_demo_VD_brakeAndSwerve` | yes |
| 10 | programmers | `assessment` | coming |
| 11 | programmers | `plotting` | coming |
| 12 | programmers | `lowFrictionPatch` (environment): `script_demo_VD_lowFrictionPatch` | yes |
| 13 | programmers | `maneuverEnvelopes` (real-time tools): `script_demo_VD_maneuverEnvelopes` | yes |
| 14 | programmers | `lastChance` (W042, D059): step 8 of the envelopes demo, on its own | yes |
| s | | start over: clear the "shown" marks | |
| q | | quit; the last demo's commands are printed again | |

The "controllers c1–c4" row of section 3.2 is covered for now by option 4, which shows all four controllers.

## 4. How it is built

- The CarMesh3D pattern (read 2026-12-03 23:41, not run): a `demoMenu` struct array passed to `fcn_DebugTools_menuManageSelections`.
- **`Functions/Demos/fcn_VD_demoRunExample.m`** holds the list of demos in one EDIT HERE block (Name, Group, Title, Description, Commands, IsBuilt, IsInteractive). Called with `'examples'` it returns the list; with a demo's name it prints the title, what it shows and the exact commands, then runs them in the base workspace (`evalin`), so the results stay there; `Run=false` prints only; `'last'` prints the last demo's text again. A demo with `IsBuilt = false` prints "coming" and runs nothing.
- **The menu** is built from that list at the top of the demo code in `script_demo_VD.m` (`flagShowDemoMenu = true`, EDIT HERE). The menu runs each option's command through `sprintf`, so those commands hold no `%` or `\`; the demos' own commands are run by `fcn_VD_demoRunExample`, not by the menu, so they may.
- **No demo writes to committed data.** The old section of `script_demo_VD.m` called `fcn_VD_getStudentVehicle(<Prius file>, 22)`, which opens its menu and then saves over the file. Now the script loads the Prius with `-1` (no menu, no save), and option 6 copies the file to `tempdir` and opens the menu on the copy. The menu's own "shown" marks go to `Data/answersSoFar_VD_demo.mat`, which `.gitignore` keeps out (`answersSoFar_*.mat`).
- Each demo uses the professor's vehicle (`Data/vehicleParameters_2013ToyotaPriusFour.mat`) unless the demo is about vehicles.
- The README's "How a simulation works" section uses the two diagrams and points to the menu.

## 5. Code tests (`Functions/Demos/script_test_fcn_VD_demoRunExample.m`)

1. 20001: every demo has a unique name, a group, a title and a description; built demos have commands, others none; new users come first; the five built demos and W042's entry are built; every script a demo names exists.
2. 20002: no demo saves a file; the vehicle-parameter demo works on a copy in `tempdir`.
3. 20003: printing only (`Run=false`) shows the commands and runs nothing; `'last'` gives the same text again.
4. 20004: a demo not built yet prints "coming".
5. 20005: the last-chance demo runs by itself; the last chance is the nearer of braking and steering; wet needs more room than dry at every speed.
6. FAST 80001: `FigNum=-1` gives the same list and text.

Not in the test script: the four demo scripts themselves (about 5 minutes together; each is run as a whole in Claude's full test run), and the menu, which waits for typed answers. The menu block was checked hidden with a stand-in menu that types nothing (Change log, 19:29).

## 6. Plan

1. Done 00:22: Q030, Q031 answered (D030, D031); README "How a simulation works".
2. Done 2026-12-04: the first demo, steering-controller tuning and selection (`c`, D031).
3. Done 2026-12-05 19:29 (round 1, D071): the menu, `fcn_VD_demoRunExample`, the vehicle-file fix, W042's entry.
4. Next, one at a time, each agreed with Sean first (D071): the coming demos, new users first (ladder, a, b, then RK4 vs Simulink).
5. README "How a simulation works": the two diagrams, and a pointer to the menu (done 19:30).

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

## Sources

- `C:\Users\snb10\Desktop\GitHubRepos\IVSG\VehicleSimulations\VehiclePlotting\CarMesh3D\script_demo_CarMesh3D.m` and `Functions\fcn_CarMesh3D_runDemoExample.m` (read only).
- Decisions D027, D028, D029 in `Documents/Claude/decisions.md`.
- Existing code: `fcn_VD_st2dofDerivatives`, `fcn_VD_RungeKutta`, `fcn_VD_st2dofClosedLoopControllerRK4`, `fcn_VD_st2dofClosedLoopSimulink`, the `*_MATLAB` and `*_Simulink` model folders.
