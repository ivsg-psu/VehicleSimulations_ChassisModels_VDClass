# Demo: Workflow 2 of 3, a driver follows a path, closed loop

*`DemoScripts/script_demo_VD_workflowClosedLoop.m` (menu: "Steering controller example 2: drive st2dof closed loop (a driver follows a path)"); it shows `fcn_VD_fillStandardReferencePath`, `fcn_VD_st2dofClosedLoopControllerRK4`, `fcn_VD_pathTrackingError` and `fcn_VD_driverAssessment`. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The workflow it shows is `README.md`, "How a simulation works" (D033); the driver is `fcn_VD_controllerDriverLookAheadP` (see `Documents/Documentation_VDClass_dt7dofControllerMap.md`).*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** New in the panel form: the driver panel marks the car and the point it looks at, 10 m ahead; the driver's knobs and the assessment's numbers, printed to the Command Window before, are now in the panels' narration, so the demo prints nothing. Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_workflowClosedLoop
```
To open it at a panel, for example the assessment:
```matlab
demoStartPanel = 5; script_demo_VD_workflowClosedLoop
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
The path is on top (the Y axis is stretched), the lateral error below. This is the second of three workflows: maneuver, driver, chassis, and back to the driver (the loop), then an assessment. Units: distances in m, speeds in m/s, times in s, steering in degrees and degrees per second.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal | Nothing is drawn yet. |
| 2 of 6 | Maneuver: the reference path (wide grey) | The standard 60 m lane change at 20 m/s (45 mph), with straight road added after it. This time it is a *path to follow*, not steering planned in advance. |
| 3 of 6 | Driver: the car at the start (blue dot) and the point it looks at (triangle) | A look-ahead proportional driver ("lookAheadP"): it looks 10 m ahead, finds how far that point is off the path, and steers 0.05 rad per meter of that offset. Its knobs: `LookAheadDistance`, `ProportionalGain`, `MaxSteeringAngle`. |
| 4 of 6 | Chassis: where st2dof went (blue), for 12.4 s | It lands on the new lane, with a small overshoot just after the lane change. |
| 5 of 6 | Assessment: the lateral error along the path (below), inside a green band of ±1 m | The largest error is about 0.43 m (circle, at the overshoot, on both plots); the steering stays under 2° and 4°/s, far inside the 30° and 30°/s limits. Result: PASS. |
| 6 of 6 | Summary | The same st2dof that missed the lane by 1.3 m open loop (Workflow 1) now lands on it. |

## The idea
The driver keeps correcting, so the error stays small; the price is a small overshoot, and the assessment decides whether that is good enough. The closed loop and its assessment, as a student would type them:
```matlab
controllerParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.05, 'MaxSteeringAngle', 30*pi/180);
[stateHistory, ~, timeHistory, steeringUsed] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 endTime], ...
    'lookAheadP', referencePath, controllerParameters, vehicleParameters, 20, FigNum=-1);
vehicle = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);
[lateralErrors, stations, errorSummary] = fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath, FigNum=-1);
```

## The last panel
![Workflow 2's last panel: the reference lane change (wide grey), the st2dof path driven by a look-ahead driver (blue), the largest error (circle), and the lateral error along the path inside its allowed band (bottom).](../Images/DemoExplanation_workflowClosedLoop_lastPanel.png)

**What to take away:** feedback turns a plan that misses into one that lands. Changing the knobs changes the trade between error and steering effort, which Workflow 3 searches.

## Design questions and choices
1. **Why a look-ahead driver?** It is the simplest driver that works at speed: steering toward a point ahead damps the overshoot that steering on the error at the car itself would cause.
2. **Why these limits (1 m, 30°, 30°/s)?** Loose on purpose: this demo shows the workflow, not a hard test. Workflow 3 tightens them.
3. **Why does the bottom plot use station, not time?** The error is a property of where the car is on the path; station lines it up with the top plot's X.
4. **Why the same lane change as Workflow 1?** So the two demos compare directly.
5. **Why is the error plot's lower part empty?** It holds the legend, under the allowed band, so the legend never covers the error.

**Left out on purpose:**
- **Tuning:** one setting only; Workflows 3a and 3b search the knobs.
- **Speed control:** the speed is held at 20 m/s.

## Try this
- Set `'LookAheadDistance', 5` in the settings: watch how the overshoot and the steering rate change (Workflow 3b maps this trade).
- Set `maxLateralError = 0.25;`: the same run now FAILs; the band shrinks under the error.

## Where it is tested
The functions: `script_test_fcn_VD_st2dofClosedLoopControllerRK4`, `script_test_fcn_VD_pathTrackingError`, `script_test_fcn_VD_driverAssessment`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo (W033).~~ Done 2026-12-06.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Wrap the story lines so they fit the figure.~~ Done by the panel form (W109, D158), 2026-12-17.
4. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the summary names the panel. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; panel table, how to run it, the idea, try this; the driver panel marks the look-ahead point; nothing printed to the Command Window; the picture is the new last panel, `..._lastPanel.png` (L024); legends sit where there is no data (W093).
- 2026-12-23, Claude (W147): solid lines only, told apart by color and width; the picture redrawn, and panel 5's and 6's numbers from the same run (they were from before the tire parameters changed).

## Sources
- `DemoScripts/script_demo_VD_workflowClosedLoop.m` and its panels (hidden run, 2026-12-17).
