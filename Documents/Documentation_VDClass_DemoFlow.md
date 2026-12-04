# Design: the demo flow (`script_demo_VD.m` menu and README "How it works")

*Words: a **stage** is one block of the top-level signal flow (section 2). A **signal** is what passes between stages (states, steering, errors); it is never drawn as a box, so it is not mistaken for a function. A **demo** is one menu option: it shows one path of signals through the stages, from where they start to where they end.*

**Status:** DESIGN. Drafted by Claude 2026-12-04 00:21 for W033 (D027, D028, D029). Diagrams approved by Sean 2026-12-04 00:20 ("These look very good, and are very clear"). Nothing built yet.

## Review now

- **(Claude to user)** Section 3 (which signals each demo shows). The README now carries both diagrams ("How a simulation works").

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

## 4. How it is built

- The CarMesh3D pattern (read 2026-12-03 23:41, not run): a `demoMenu` struct array passed to `fcn_DebugTools_menuManageSelections`; one function holds the list of demos in an EDIT HERE block (name, title, description, commands), prints a demo's commands, then runs them in the base workspace (proposed: `fcn_VD_runDemoExample`, with its test script).
- Each demo uses the professor's vehicle (`Data/vehicleParameters_2013ToyotaPriusFour.mat`) unless the demo is about vehicles.
- The README's "How it works" section uses the two diagrams and lists the demos in the same order.

## 5. Code tests (`script_test_fcn_VD_runDemoExample.m`)

1. The list returns every demo with a unique name, a title and commands.
2. Each demo's commands run hidden without error (fast mode, no figures left open).
3. Printing only (no run) gives the same text as the run prints.
4. A demo that needs something not built yet (environment) prints that it is coming and runs nothing.

## 6. Plan

1. Done 00:22: Q030, Q031 answered (D030, D031); README "How a simulation works".
2. The first demo, steering-controller tuning and selection (`c`, D031), its commands checked hidden.
3. The rest of the new-user demos, then the menu around them, then the programmer demos one at a time.
4. README "How it works": the two diagrams and the demo list.

## Tests for the user

Key: see `Documentation_VDClass_template.md`.

(none yet. After the menu exists, one T-step will ask Sean to walk through the new-user demos and judge whether they are clear for a first-time user.)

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

## Sources

- `C:\Users\snb10\Desktop\GitHubRepos\IVSG\VehicleSimulations\VehiclePlotting\CarMesh3D\script_demo_CarMesh3D.m` and `Functions\fcn_CarMesh3D_runDemoExample.m` (read only).
- Decisions D027, D028, D029 in `Documents/Claude/decisions.md`.
- Existing code: `fcn_VD_st2dofDerivatives`, `fcn_VD_RungeKutta`, `fcn_VD_st2dofClosedLoopControllerRK4`, `fcn_VD_st2dofClosedLoopSimulink`, the `*_MATLAB` and `*_Simulink` model folders.
