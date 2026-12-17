# Demo: the tire models side by side, on the same slips and loads

*`DemoScripts/script_demo_VD_tires.m` (menu: "Tires"); it shows `fcn_VD_st2dofTireForcesLinear` (the linear tire, st2dof) and `fcn_VD_st5dofTireForcesBrush` (the brush tire, st5dof and dt7dof). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The tire models are explained in `Documentation_VDClass_TireCurves.md` and `Documentation_VDClass_TireModels.md`; the newer three-panel comparison of every tire model is a separate demo, planned in `Documentation_VDClass_DemoExplanation_TireCurves.md` (W076, D117).*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** The legend of the left plot moved to its lower left, where no curve runs, and its entries are shorter; the function names are in the narration instead (W093). Nothing to decide.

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
The tire is the Prius front axle (both front tires as one, as st2dof treats it): load 8.2 kN, cornering stiffness 83 kN/rad (1.45 kN per degree). Left: lateral force against slip angle; right: braking while turning, on the friction circle.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal; the empty axes | Where does the linear tire stop being right? |
| 2 of 7 | The setup: the front axle's load and cornering stiffness | Every tire model gets the same slips and load. |
| 3 of 7 | 1. The linear tire (dashed) | A straight line: at 20° it asks for 29 kN, 3.6 times the axle's load. No road can push that hard. |
| 4 of 7, steps 1 and 2 | 2. The brush tire on a dry road (friction 1.0), then a wet one (0.5) | The same slope at small angles, then it levels off at friction × load: 8.2 kN from about 16° (dry), 4.1 kN from about 8° (wet). The wet curve leaves the line much sooner. |
| 5 of 7 | 3. Braking at a fixed 4° slip angle (right) | As the wheel slip grows from 0 to 30 %, the braking force grows to 8.0 kN and the lateral force falls from 4.6 kN (dot) to 1.9 kN: only 41 % is kept. The total stays inside the friction circle (dotted, radius friction × load). |
| 6 of 7 | 4. Where the linear tire is within 10 % of the dry brush tire (shaded) | Only below about 1.8° of slip angle. |
| 7 of 7 | Summary | The linear tire is fine for gentle driving; near the limit, on a slippery road, or braking while turning, use st5dof or dt7dof. |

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
![The Tires demo's last panel: lateral force on the Prius front axle against slip angle for the linear tire and the brush tire at friction 1.0 and 0.5, with the range where the linear tire is within 10 % shaded (left); braking at 4 degrees of slip angle on the friction circle (right).](../Images/DemoExplanation_Tires_lastPanel.png)

**What to take away:** the linear tire is fine for gentle driving, and wrong near the limit, on a slippery road, or when braking and turning at once.

## Design questions and choices
1. **Why ISO signs (a positive slip angle gives a negative force)?** Every VDClass model uses ISO body axes (README C1, C2; D105); the curves slope down for that reason.
2. **Why the front axle, per axle not per wheel?** st2dof treats each axle as one tire; dividing by the load would give per-wheel values too.
3. **Why 10 % for "right"?** A plain, round threshold, close to the error budget Sean uses for tire models (about 10 %, W092).
4. **Why 4° for the braking panel?** Large enough to make a clear lateral force, small enough that the tire is not already sliding.
5. **Why are dry and wet two steps of one panel?** So the reader can step between them and see the wet curve bend away sooner.

**Left out on purpose:**
- **The aligning moment and the Magic Formula:** in the newer three-panel comparison demo (W076).
- **Load transfer:** the load is the static axle load; load-sensitive tires are W092's subject.

## Try this
- Set `frictionCoefficients = [1.0 0.3];` (ice-like): the second curve levels off near 2.5 kN, from a few degrees.
- Set `combinedSlipAngleDegrees = 8;`: braking now takes the lateral force down from a larger start.

## Where it is tested
The tires: `script_test_fcn_VD_st2dofTireForcesLinear`, `script_test_fcn_VD_st5dofTireForcesBrush`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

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

## Sources
- `DemoScripts/script_demo_VD_tires.m` and its panels (hidden run, 2026-12-17).
