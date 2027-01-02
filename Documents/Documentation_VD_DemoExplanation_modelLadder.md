# Demo: models from simple to detailed, the same steering into three

*`DemoScripts/script_demo_VD_modelLadder.m` (menu: "Models from simple to detailed: the same steering into point mass, kinematic bicycle, st2dof"); it shows `fcn_VD_kinematicPointMassRK4`, `fcn_VD_kinematicBicycleRK4` and `fcn_VD_st2dofRK4`. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The models themselves are described in `README.md` and in each function's header.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** Panel 6 is new: the 5 m/s run on its own scale (it was too small to see on the 20 m/s axes). Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_modelLadder
```
To open it at a panel, for example the st2dof rung:
```matlab
demoStartPanel = 5; script_demo_VD_modelLadder
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
The steering is one sine period ("singleSine"), 3° at the road wheels, at 20 m/s (45 mph): roughly a lane change. Paths are on top (the Y axis is stretched), yaw rates below. Units: speeds in m/s, distances in m and yaw rates in rad/s.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal; the steering's shape (thin dark grey, scaled to the yaw rate) | Every model will get exactly this steering. |
| 2 of 7 | The setup: steering case, angle, speed, time | Nothing has been simulated yet. |
| 3 of 7 | Rung 1, the point mass (thick grey) | It has no steering: it is *given* the yaw rate a kinematic bicycle would have. |
| 4 of 7 | Rung 2, the kinematic bicycle (orange, thin) | It lies exactly on the point mass (largest gap about 10⁻¹⁶ m, round-off): it is the point mass plus one rule, yaw rate = speed × tan(steering) / wheelbase. |
| 5 of 7 | Rung 3, st2dof (blue) | Its yaw rate peaks about 0.09 s later and at about 68 % of the kinematic peak; it ends about 3.7 m short, sideways. A tire makes sideways force only after it slips, and mass and yaw inertia take time to respond. |
| 6 of 7 | The same steering at 5 m/s, axes rescaled | The kinematic and st2dof paths end only about 0.02 m apart, and their yaw rates nearly match. |
| 7 of 7 | Summary, back at 20 m/s | The two kinematic models are one model said two ways; the first real difference comes from tires and inertia. Each point names the panel that shows it. |

## The idea
The same steering goes into three models of growing detail, one rung of the "model ladder" at a time (D030), so the reader sees what each rung adds. The st2dof rung, as a student would type it:
```matlab
testCase = fcn_VD_fillStandardTestCase('singleSine', AmplitudeDegrees=3, FigNum=-1);
[st2dofStates, timeSt2dof] = fcn_VD_st2dofRK4([0 0 0 0 0], testCase.DeltaT, testCase.TimeInterval, ...
    testCase.SteeringInputsVsTime, testCase.VehicleParameters, 20, -1);
st2dof = fcn_VD_statesToStruct(st2dofStates, 'st2dof', FigNum=-1);   % st2dof.Y, st2dof.r, ...
```

## The last panel
![The model ladder's last panel: the paths of the point mass, kinematic bicycle and st2dof (top) and their yaw rates (bottom), for a 3 degree single-sine steer at 20 m/s.](../Images/DemoExplanation_modelLadder_lastPanel.png)

**What to take away:** at low speed a kinematic model is enough; at highway speed it is not.

## Design questions and choices
1. **Why give the point mass a yaw rate rather than a steering angle?** A point mass has no wheels, so it cannot be steered. Feeding it the kinematic bicycle's yaw rate shows that the bicycle is "the point mass plus one rule".
2. **Why 3° and 20 m/s?** Small enough that the st2dof tires stay in their linear range, large enough that the 3 m gap is plain on the plot.
3. **Why is the Y axis stretched?** The lateral motion (about 11 m) is small next to the forward motion (about 90 m); at equal scales the three paths would look like one line.
4. **Why does panel 6 change the axes?** At 5 m/s the run covers about 22 m and moves less than 1 m sideways; on the 20 m/s axes it was a short line near the origin.
5. **Why two plots in one panel?** The path alone hides the timing; the yaw rate alone hides where the car ends up. They are drawn as two tiles in the navigator's plot area.

**Left out on purpose:**
- **st5dof and dt7dof** (the higher rungs): they need wheel torques and a speed state; the animated ladder of all five rungs is W095 and W070.
- **Tire saturation:** at 3° the linear tire is right; the "Tires" demo shows where it stops being right.

## Try this
- Set `speed = 30;` in the script's settings: the st2dof path falls further behind.
- Set `steeringAmplitudeDegrees = 6;`: the gap grows, and st2dof's linear tire is getting close to where it stops being right.

## Where it is tested
The models: `script_test_fcn_VD_kinematicPointMassRK4`, `script_test_fcn_VD_kinematicBicycleRK4`, `script_test_fcn_VD_st2dofRK4`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo (W033).~~ Done 2026-12-06.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the summary names the panels. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; panel table, how to run it, try this; the picture renamed `..._lastPanel.png` (L024) and remade from the new last panel; panel 6 (5 m/s on its own scale) added.
- 2026-12-23, Claude (W147): solid lines only, told apart by color and width; the picture redrawn, and panel 5's numbers from the same run (they were from before the tire parameters changed).

## Sources
- `DemoScripts/script_demo_VD_modelLadder.m` and its panels (hidden run, 2026-12-17).
