# Demo explanation: every plotting function on one run (menu item "plotting")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_plotting.m` (W051). The functions are `Functions/VD_plot/fcn_VD_plot*`; their headers give the inputs.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Seen while writing this: in several tiles the legend sits on top of the data (wheel torque, normal force, longitudinal tire force). Noted under W082; a fix would move each legend to the "best" location or outside its tile.

## 1. What it is for

**The question the demo answers:** which plotting functions are there, and how are they used together? One run is drawn by all 17 time-history plotting functions, each in a tile of one figure.

## 2. What to notice, tile by tile

![The plotting demo: one dt7dof lane change with braking over a wet patch, drawn by 17 plotting functions, one per tile: path, speeds, yaw, steering and torque, accelerations, wheel speeds and slips, slip angles, loads, tire forces, aligning moments and friction.](../Images/DemoExplanation_Plotting_lastFrame.png)

The run: a look-ahead driver takes dt7dof through the 60 m lane change at 20 m/s, braking (−1000 N·m) from 2 to 3.5 s over a wet patch; 601 steps.

1. **Where and how fast.** `fcn_VD_plotTrajectory([X Y], axes)`, with the dashed reference path added to the same axes; the speed falls from 20.0 to 15.5 m/s while braking.
2. **How it turned, and what the driver did.** Yaw rate up to 4.6°/s and yaw angle; steering up to 1.0°; the brake torque, split over the four wheels (more at the front).
3. **What the body felt, and the wheels.** Longitudinal acceleration down to −2.4 m/s² while braking; lateral acceleration up to 1.3 m/s²; wheel speeds; wheel slip down to −0.015 while braking. Four-wheel signals have four lines, FL FR RL RR.
4. **The tires.** Slip angles up to 0.83°; loads from about 2.1 to 4.8 kN (the fronts load up under braking, the outside wheels in the turn); the longitudinal and lateral forces and aligning moments they make; and the friction under each wheel, 0.75, dropping to 0.50 on the wet patch, front wheels first, then rear.

**What to take away:** every `fcn_VD_plot*` function takes, as its last input, either a figure number (its own figure, as before) or an axes handle (a tile, as here): `fcn_VD_plotTimeYawRate(timeHistory, vehicle.r, yawRateAxes)`, where `vehicle = fcn_VD_statesToStruct(states, 'dt7dof')` names each state, so no column number has to be remembered. So any set of them can be combined into one figure.

## 3. Design questions and choices

1. **Why one figure with tiles?** To show the whole catalog at once, and the axes-handle input that makes it possible (W051).
2. **Why braking over a wet patch, during a lane change?** So every signal moves: without braking the torque, slip and longitudinal tiles would be flat; without the patch the friction tile would be.
3. **Why dt7dof?** It is the only model that produces all 17 signals.

**Left out on purpose:**
- **Animation and the tire-curve plot** (`fcn_VD_plotTireCurves`): not time histories.
- **Fast mode (−1):** the plot functions draw nothing in fast mode (B002), so there is nothing to show.

## Plan
1. ~~The demo (W051).~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. Move the legends off the data (seen 2026-12-11; small).

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.

## Sources
- `DemoScripts/script_demo_VD_plotting.m` and its printed story (run 2026-12-11).
