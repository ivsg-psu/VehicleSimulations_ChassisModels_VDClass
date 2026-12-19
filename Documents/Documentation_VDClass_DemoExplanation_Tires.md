# Demo: the tire models side by side, on the same slips and loads

*`DemoScripts/script_demo_VD_tires.m` (menu: "Tires"); it shows `fcn_VD_st2dofTireForcesLinear` (the linear tire, st2dof) and `fcn_VD_st5dofTireForcesBrush` (the brush tire, st5dof and dt7dof), then the five tire models of the tire library, `fcn_VD_tireModel`, held to the same physics anchors (W076, D205 (d)). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The tire models are explained in `Documentation_VDClass_TireModels.md` and `Documentation_VDClass_TireAnchors.md` (the anchors, and which each model meets).*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user, 2026-12-17)** Three new panels (7, 8, 9 of 10) show the tire library: the five models held to the same anchors, their aligning moments, and the load rule; the summary (panel 10) now shows the five. To look at: whether the library panels read well after the per-axle story of panels 1 to 6 (they are per tire, per newton of load).
- **(Claude to user, 2026-12-19, unattended)** Every number below rerun with the tires of D209, D210 and D217 (8 per rad front, peak 0.16 rad); the last-panel picture redrawn. Nothing in the demo's code changed.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_tires
```
To open it at a panel, for example braking while turning:
```matlab
demoStartPanel = 5; script_demo_VD_tires
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
The tire is the Prius front axle (both front tires as one, as st2dof treats it): load 8.2 kN, cornering stiffness 65 kN/rad (1.14 kN per degree; 8 per rad per newton of load, D210). Left: lateral force against slip angle; right: braking while turning, on the friction circle. (Numbers from the demo's own narration, hidden run 2026-12-19 2:25 AM.)

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 10 | The goal; the empty axes | Where does the linear tire stop being right? |
| 2 of 10 | The setup: the front axle's load and cornering stiffness | Every tire model gets the same slips and load. |
| 3 of 10 | 1. The linear tire (dashed) | A straight line: at 20° it asks for 22.8 kN, 2.8 times the axle's load. No road can push that hard. |
| 4 of 10, steps 1 and 2 | 2. The brush tire on a dry road (friction 1.0), then a wet one (0.5) | The same slope at small angles, then it levels off at friction × load: 8.2 kN at about 21° (dry, just past the plot's 20°), 4.1 kN from about 11° (wet); the full slide is at tan(angle) = 3 × friction × load / stiffness. The wet curve leaves the line much sooner. |
| 5 of 10 | 3. Braking at a fixed 4° slip angle (right) | As the wheel slip grows from 0 to 30 %, the braking force grows to 8.0 kN and the lateral force falls from 3.8 kN (dot) to 1.9 kN: only 49 % is kept. The total stays inside the friction circle (dotted, radius friction × load). |
| 6 of 10 | 4. Where the linear tire is within 10 % of the dry brush tire (shaded) | Only below about 2.3° (0.040 rad) of slip angle. |
| 7 of 10, steps 1 to 5 | 5. The tire library: one front tire (4.1 kN, friction 0.75), its lateral force per newton of load, one model per step (linear, saturated linear, Dugoff, Magic Formula, brush), with the anchors as black targets | All five start on the same slope and end near the same sliding line, yet bend over in very different places; only the Magic Formula passes through the peak target. |
| 8 of 10 | 6. Their aligning moments (right), with the zero-crossing targets | The same trail at small slip; the Magic Formula comes back through zero on time, the brush tire late, and the three fixed-trail models never. |
| 9 of 10 | 7. The load rule (right): the Magic Formula at 2.0, 4.1 and 5.7 kN, per newton of load | Up to the static load the slope per newton stays 8.0 per rad (rounding into the drop there, D217); at the rated load it falls to 6.40: a heavier tire grips less per newton. |
| 10 of 10 | Summary, with the five models | The linear tire is fine for gentle driving; near the limit, use st5dof or dt7dof. Given the same anchors, the five models still differ: that is modeling error. |

## The idea
Each tire model takes slips and a load and gives forces. The brush tire, as a student would type it, for one slip angle on both axles:
```matlab
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleBrush = fcn_VD_brushModelParameters(testCase.VehicleParameters, FigNum=-1);   % per axle
axleLoads = vehicleBrush.m*9.81*[vehicleBrush.b; vehicleBrush.a]/vehicleBrush.L;      % [front; rear], N
slipAngle = 4*pi/180;                                                                 % rad
tireForces = fcn_VD_st5dofTireForcesBrush([slipAngle; slipAngle], [0; 0], axleLoads, [1; 1], vehicleBrush);
% tireForces(1,:) is the front axle's [longitudinal lateral] force, N
```

## The last panel
![The Tires demo's last panel: the five library tire models (linear, saturated linear, Dugoff, Magic Formula, brush) for one Prius front tire, lateral force per newton of load against slip angle with the anchor targets (left), and their aligning moments with the zero-crossing targets (right).](../Images/DemoExplanation_Tires_lastPanel.png)

**What to take away:** the linear tire is fine for gentle driving, and wrong near the limit, on a slippery road, or when braking and turning at once; and tire models given the same physics still differ in where they bend over, peak and slide.

The library tire, as a student would type it (one front tire, the Prius's tire parameters):
```matlab
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);
tireSlips = [4*pi/180 0];   % [slip angle (rad), slip ratio]
tireForces = fcn_VD_tireModel('magicFormula', tireSlips, 4086, 0.75, vehicleParameters.TireFront);
% tireForces is [Fx Fy Mz]: N, N, N-m
```

## Design questions and choices
1. **Why ISO signs (a positive slip angle gives a negative force)?** Every VDClass model uses ISO body axes (README C1, C2; D105); the curves slope down for that reason.
2. **Why the front axle, per axle not per wheel?** st2dof treats each axle as one tire; dividing by the load would give per-wheel values too.
3. **Why 10 % for "right"?** A plain, round threshold, close to the error budget Sean uses for tire models (about 10 %, W092).
4. **Why 4° for the braking panel?** Large enough to make a clear lateral force, small enough that the tire is not already sliding.
5. **Why are dry and wet two steps of one panel?** So the reader can step between them and see the wet curve bend away sooner.

6. **Why do panels 7 to 10 show one tire, per newton of load, at friction 0.75?** They show the tire library as the anchors define it (one tire, D198's sliding friction), so the curves line up with the anchor targets; the earlier panels keep their per-axle, friction 1.0 story.

**Left out on purpose:**
- **Braking on the library models:** the friction circle stays the brush tire's (panel 5); the library's combined slip is tested in `script_test_fcn_VD_tireModel`.
- **Load transfer:** the load is a static load; panel 9 shows only the load rule.

## Try this
- Set `frictionCoefficients = [1.0 0.3];` (ice-like): the second curve levels off near 2.5 kN, from a few degrees.
- Set `combinedSlipAngleDegrees = 8;`: braking now takes the lateral force down from a larger start.

## Where it is tested
The tires: `script_test_fcn_VD_st2dofTireForcesLinear`, `script_test_fcn_VD_st5dofTireForcesBrush`, `script_test_fcn_VD_tireModel`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put; PASS 2026-12-17 and 2026-12-19, 10 panels, 15 steps).

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Wrap the story lines so they fit the figure.~~ Done by the panel form (W109, D158).

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; panel table, how to run it, the idea, try this; the brush tire's dry and wet curves are two steps of one panel; the left legend moved off the curves (W093); the picture is the new last panel, `..._lastPanel.png` (L024).
- 2026-12-17, Claude (W076, D205 (d)): panels 7 to 9, the tire library held to the anchors, its moments, the load rule; the summary shows the five models; the last-panel picture redrawn.
- 2026-12-19 2:28 AM, Claude (W132, card #1, unattended): the numbers of panels 2 to 6 and 9 rerun with the tires of D209/D210/D217 (they still showed 10.2 per rad); the last-panel picture redrawn. Panel check PASS (10 panels, 15 steps).

## Sources
- `DemoScripts/script_demo_VD_tires.m` and its panels (hidden runs, 2026-12-17 and 2026-12-19 2:25 AM, `scratch\claudeRun_card1_tires.m` in Claude's work folder).
