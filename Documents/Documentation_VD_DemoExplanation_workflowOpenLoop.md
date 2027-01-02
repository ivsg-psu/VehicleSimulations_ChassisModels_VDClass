# Demo: Workflow 1 of 3, steering planned in advance, open loop

*`DemoScripts/script_demo_VD_workflowOpenLoop.m` (menu: "Steering controller example 1: drive st2dof open loop (steering given in advance)"); it shows `fcn_VD_fillStandardReferencePath`, `fcn_VD_steeringFillTestCase` and `fcn_VD_st2dofRK4`. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The workflow it shows is `README.md`, "How a simulation works" (D033).*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** The story lines that ran past the figure's edge (seen 2026-12-11) now wrap, as panel narration (D158). The legend sits above the road, in two columns, so it covers no line (W093). Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_workflowOpenLoop
```
To open it at a panel, for example the assessment:
```matlab
demoStartPanel = 4; script_demo_VD_workflowOpenLoop
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
The road is on top (the Y axis is stretched), the steering below. This is the first of three workflows: maneuver straight to chassis, no driver (README, the arrow from Maneuvers to the chassis). Units: distances in m, speeds in m/s, times in s, angles in rad with degrees beside them.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 5 | The goal; the road, its lane lines and the new lane's center (green) | Nothing is driven yet. |
| 2 of 5 | Maneuver: the plan (black) and its steering (below) | A one-lane change (3.66 m) at 20 m/s. The steering, one sine period of about 1° at the road wheels, is planned on the kinematic bicycle; on that model it gives exactly the black path, ending on the new lane's center. |
| 3 of 5 | Chassis: st2dof (blue) gets exactly that steering, open loop | It turns less than the plan. |
| 4 of 5 | Assessment: where the plan ends (circle) and 3 s later (square) | st2dof is about 1.3 m short of the new lane's center, and 3 s later it is still there, heading straight (0.0°): nothing corrects it. |
| 5 of 5 | Summary, with the reason | The plan assumed tires that never slip; st2dof's tires must slip to turn. |

## The idea
A plan made on one model and played into another (or into a real car) lands somewhere else, and open loop, the error stays. The chassis step, as a student would type it:
```matlab
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
plannedSteering = fcn_VD_steeringFillTestCase(1, {pathInfo.SteeringAmplitudeDegrees, ...
    pathInfo.LaneChangeLength/pathInfo.U, 50/pathInfo.U}, (0:0.01:13)', -1);   % [t, steering]
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);                     % the standard vehicle
[st2dofStates, timeSt2dof] = fcn_VD_st2dofRK4([0 0 0 0 0], 0.01, [0 13], plannedSteering, ...
    testCase.VehicleParameters, pathInfo.U, -1);
st2dof = fcn_VD_statesToStruct(st2dofStates, 'st2dof', FigNum=-1);             % st2dof.Y, ...
```

## The last panel
![Workflow 1's last panel: the planned lane change (black), where st2dof went (blue), where the plan ends and 3 s later, and the planned steering below.](../Images/DemoExplanation_workflowOpenLoop_lastPanel.png)

**What to take away:** steering planned in advance is only as good as the model it was planned on. Workflow 2 adds a driver that watches the path.

## Design questions and choices
1. **Why plan on the kinematic bicycle?** The standard lane change (`fcn_VD_fillStandardReferencePath`) is by construction the kinematic bicycle's path under one sine period of steering, so the plan is exact for that model, and every difference seen is the chassis model's.
2. **Why 3 s of straight road after the lane change (`extraTime`)?** To show the error does not go away by itself: the heading is straight, so the offset stays.
3. **Why is the Y axis stretched?** A 3.66 m lane change over about 200 m of road would be a flat line at equal scales.
4. **Why is there empty room above the road?** It holds the legend, so the legend never covers the road or the paths.

**Left out on purpose:**
- **A driver or any feedback:** that is the point; Workflow 2 adds it.
- **Speed change:** the speed is held, so the only difference is in the lateral motion.

## Try this
- Set `extraTime = 10;`: the square stays at the same offset, however long the straight road.
- In the script, multiply `pathInfo.SteeringAmplitudeDegrees` by a factor above 1 before planning: st2dof gets closer to the new lane, but a fix found this way holds only for this speed and this car.

## Where it is tested
The functions: `script_test_fcn_VD_fillStandardReferencePath`, `script_test_fcn_VD_steeringFillTestCase`, `script_test_fcn_VD_st2dofRK4`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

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
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, and the summary names the panel. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; panel table, how to run it, the idea, try this; the picture is the new last panel, `..._lastPanel.png` (L024); the story lines now wrap (D158); the legend sits above the road (W093).
- 2026-12-23, Claude (W147): solid lines only, told apart by color; the picture redrawn, and panel 4's number from the same run (it was from before the tire parameters changed).

## Sources
- `DemoScripts/script_demo_VD_workflowOpenLoop.m` and its panels (hidden run, 2026-12-17).
