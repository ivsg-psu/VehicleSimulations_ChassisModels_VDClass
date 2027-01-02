# Demo: every plotting function on one run

*`DemoScripts/script_demo_VD_plotting.m` (menu: "Every plotting function on one run, each in a tile of one figure"); it shows all 17 time-history plotting functions, `Functions/VD_plot/fcn_VD_plot*`, on one dt7dof run. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The functions' headers give their inputs.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** The 17 functions are now in five panels of two to four tiles each, big enough to read, instead of one crowded figure. Every legend with several lines sits to the right of its tile, off the data; one-line legends are gone, since each tile's title names its function (W093). The last panel is the catalog of all 17, as text. Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_plotting
```
To open it at a panel, for example the tires:
```matlab
demoStartPanel = 5; script_demo_VD_plotting
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
The run: a look-ahead driver takes dt7dof through the 60 m lane change at 20 m/s, braking (−1000 N·m) from 2 to 3.5 s over a wet patch; 601 steps. Each tile is titled with the function that drew it. Units: SI, as the plotting functions label them (m, m/s, N, N·m), angles in rad with degrees on the right axis.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal, and the four groups of functions | Each function is given a tile's axes as its last input. |
| 2 of 7 | The setup, and where and how fast: `fcn_VD_plotTrajectory` (with the wide grey reference path added to the same axes), the longitudinal and lateral velocities | The speed falls from 20.0 to 15.5 m/s while braking. |
| 3 of 7 | How it turned, and what the driver did: yaw rate, yaw angle, steering, wheel torque | Yaw rate up to 4.7°/s; steering up to 1.1°; the brake torque, split over the four wheels (more at the front). |
| 4 of 7 | What the body felt, and the wheels: longitudinal and lateral acceleration, wheel speeds, wheel slips | ax down to −2.44 m/s² while braking; ay up to 1.33 m/s²; wheel slip down to −0.019. Four-wheel signals have four lines, FL RL RR FR. |
| 5 of 7 | The tires (a): slip angles, loads, longitudinal forces | Slip angles up to 1.06°; loads from about 2.1 to 4.8 kN (the fronts load up under braking, the outside wheels in the turn). |
| 6 of 7 | The tires (b): lateral forces, aligning moments, friction under each wheel | The friction, 0.75, drops to 0.50 on the wet patch, front wheels first, then rear. |
| 7 of 7 | Summary: the catalog of all 17 functions, by group | How to call any of them. |

## The idea
Every `fcn_VD_plot*` function takes, as its last input, either a figure number (its own figure, as before) or an axes handle (a tile of your own figure). So any set of them can be combined into one figure:
```matlab
vehicle = fcn_VD_statesToStruct(states, 'dt7dof');               % each state by name, no column numbers
yawRateAxes = subplot(2,1,1);
fcn_VD_plotTimeYawRate(timeHistory, vehicle.r, yawRateAxes);      % into the given axes
fcn_VD_plotTimeYaw(timeHistory, vehicle.Phi, 12);                 % or into figure 12
```

## The last panel
![The plotting demo's last panel: the catalog of all 17 fcn_VD_plot* functions, grouped by what they show, under the line that says how to call them.](../Images/DemoExplanation_plotting_lastPanel.png)

**What to take away:** the plotting functions are building blocks; the axes-handle input is what lets them share one figure.

## Design questions and choices
1. **Why tiles in five panels, not one figure?** To show the whole catalog, and the axes-handle input that makes it possible (W051), with tiles big enough to read. The navigator's plot area is too small for 17 tiles at once.
2. **Why braking over a wet patch, during a lane change?** So every signal moves: without braking the torque, slip and longitudinal tiles would be flat; without the patch the friction tile would be.
3. **Why dt7dof?** It is the only model that produces all 17 signals.
4. **Why are the one-line legends removed?** Each tile is titled with its function, so a one-entry legend said nothing new, and it ran into the next tile (W093).
5. **Why is the last panel text?** It is the catalog a student comes back to; a picture of 17 tiles at once would be too small to read.

**Left out on purpose:**
- **Animation and the tire-curve plot** (`fcn_VD_plotTireCurves`): not time histories.
- **Fast mode (−1):** the plot functions draw nothing in fast mode (B002), so there is nothing to show.

## Try this
- In the settings, set `brakeTorque = -3000;`: the wheel slip and longitudinal tire force tiles grow; do any wheels lock?
- Set `patchFriction = 0.2;`: watch the friction tile, then the wheel slips over the patch.

## Where it is tested
Each plotting function has its own test script beside it in `Functions/VD_plot` (`script_test_fcn_VD_plotTimeYawRate`, ...). The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo (W051).~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Move the legends off the data.~~ Done in the panel form (W109, W093).

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the summary names the panels. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; five panels of tiles and a catalog; legends moved off the data or removed (W093); the picture is the new last panel, `..._lastPanel.png` (L024).
- 2026-12-23, Claude (W147): solid lines only (the four wheels by color and width); the picture redrawn, and the panels' numbers and wheel order from the same run.

## Sources
- `DemoScripts/script_demo_VD_plotting.m` and its panels (hidden run, 2026-12-17).
