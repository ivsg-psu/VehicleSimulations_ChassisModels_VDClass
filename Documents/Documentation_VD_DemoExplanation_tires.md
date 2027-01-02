# Demo: the tire models side by side, on the same slips and loads

*`DemoScripts/script_demo_VD_tires.m` (menu: "The tire models side by side on the same slips and loads"); it shows the five tire models of the tire library, `fcn_VD_tireModel` (linear, saturated linear, Dugoff, Magic Formula, brush), held to the same physics anchors. The linear tire is the one in st2dof; the brush tire is the one in st5dof and dt7dof. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The tire models are explained in `Documentation_VDClass_TireModels.md` and `Documentation_VDClass_TireAnchors.md` (the anchors, and which each model meets).*

**Status:** 2026-12-21, Sean Brennan (drafted with Claude). Rewritten for the demo's new story (D243 to D249), reviewed by Sean panel by panel in the figure.

## Review now
(none)

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_tires
```
To open it at a panel, for example braking while turning:
```matlab
demoStartPanel = 4; script_demo_VD_tires
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
The tire is one front tire of the Prius at its static load, 4.1 kN. Every force is per newton of load (normalized), and the aligning moment is per newton of load and per meter of contact patch, so neither has a unit. Units: slip angles in rad, wheel slip in percent.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 9 | The goal: a tire turns slip into a lateral force, a longitudinal force and an aligning moment. A sketch of each on top; the linear tire below as a placeholder | The signs in each sketch, and the dot on the plot below it: the same slip in both. Where does the linear tire stop being right? |
| 2 of 9 | The linear tire | Three straight lines: at 0.4 rad the lateral force is 3.2 times the load, and braking at 30% slip gives 5.4 times. No road can push that hard. |
| 3 of 9, steps 1 and 2 | The brush tire on a dry road (friction 1.0), then a wet one (0.5) | It follows the linear tire at small slip, then peaks and falls back toward friction × load as it slides faster. In cornering it peaks at 1.10 × load at 0.330 rad dry, and at 0.57 × load at 0.188 rad wet. |
| 4 of 9, steps 1 to 5 | Braking while turning: the slip angle held at 0.07 rad (4°), the wheel braked to a full lock, one model per step | The linear tire runs straight out of the friction circle. Saturated linear stays on the peak circle; Dugoff bends along a curve of its own; the Magic Formula touches the peak circle, then falls back toward sliding; the brush tire does nearly the same, with 12% of its lateral force left at a locked wheel. |
| 5 of 9 | Where the linear tire is close enough: lateral force (left) and the same forces on the friction circle (right) | Green on both sides: the linear tire is within 10% of the dry brush tire only below about 0.046 rad (2.6°). Near zero slip the friction circle does not matter. |
| 6 of 9, steps 1 to 6 | The anchors alone, each with its meaning; then the five models, one per step | An anchor is a number every tire should show. The Magic Formula meets them all; the brush tire meets the peak in braking, but in cornering its peak is lower and later; Dugoff rises toward sliding and has no peak. |
| 7 of 9 | The longitudinal force alone, from a locked wheel (−100%) to one spinning at twice its speed (+100%) | The models that know sliding settle near 0.75, the sliding force: the peak is a small-slip effect. Saturated linear holds its peak. |
| 8 of 9 | How long each model takes, per tire, on a log scale: the library call for 4 tires (filled circle), the equations alone for the same 4 tires (open circle) and for 1,000,000 tires at once (diamond) | Most of a library call is the MATLAB code around the equations, not the equations. The times are measured when the demo starts, on the reader's computer, so they are rough sizes and change from run to run. |
| 9 of 9 | Summary: every model's lateral force, longitudinal force and aligning moment, no anchors | The linear tire is right only at small slip; near the limit, use st5dof or dt7dof. Even with the same anchors, there are variations between the models that illustrate their differences. |

## The idea
Each tire model takes slips and a load and gives forces. As a student would type it (one front tire, the Prius's tire parameters):
```matlab
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);
tireSlips = [4*pi/180 0];   % [slip angle (rad), slip ratio]
tireForces = fcn_VD_tireModel('magicFormula', tireSlips, 4086, 0.75, vehicleParameters.TireFront);
% tireForces is [Fx Fy Mz]: N, N, N-m
```
Change `'magicFormula'` to `'linear'`, `'saturatedLinear'`, `'dugoff'` or `'brush'` for the others.

## The last panel
![The Tires demo's last panel: the five tire models for one Prius front tire, side by side: lateral force against slip angle, longitudinal force against wheel slip, and aligning moment against slip angle, each per newton of load.](../Images/DemoExplanation_tires_lastPanel.png)

**What to take away:** the linear tire is fine for gentle driving, and wrong near the limit, on a slippery road, or when braking and turning at once. Even with the same anchors, there are variations between the models that illustrate their differences.

## Design questions and choices
1. **Why ISO signs (a positive slip angle gives a negative force)?** Every VDClass model uses ISO body axes (README C1, C2; D105); the lateral curves slope down for that reason.
2. **Why one tire, per newton of load?** The curves of different loads and frictions then line up with each other and with the anchors.
3. **Why 10% for "close enough"?** A plain, round threshold, close to the error budget Sean uses for tire models (about 10%, W092).
4. **Why 0.07 rad (4°) for the braking panel?** Large enough to make a clear lateral force, small enough that the tire is not already sliding.
5. **Why brake to a locked wheel?** At 30% slip the Magic Formula and the brush tire are only partway back to sliding; the full range shows where each model ends (D248).
6. **Why does the brush tire miss the peak in cornering?** Its friction falls as it slides faster, and is set so the braking peak meets its anchor. The tire is softer sideways, so in cornering it peaks at a larger slip, where the friction has fallen further (TireAnchors 6.9).
7. **Why is the brush tire here not exactly the one in st5dof and dt7dof?** The force equations are the same code. The vehicles use one constant friction, so their brush tire has no peak.
8. **How are the two slips combined in the Magic Formula?** By Bakker's 1989 method, as printed in Svendenius's 2003 thesis, pp. 48-49 (TireAnchors 6.10).
9. **Why time the models live?** Stored times would belong to one computer and go out of date with the code (Sean, Q331 A). The equations alone come from `fcn_VD_tireEquationsAlone`, a second copy written for speed; its test holds it to the library's forces. It covers the Magic Formula and the brush tire only.

**Left out on purpose:**
- **Load sensitivity:** it is not a comparison of tire models (Sean, Q314); see `Documentation_VDClass_TireAnchors.md`, section 1.
- **Load transfer:** the load is a static load.

## Try this
- Set `frictionCoefficients = [1.0 0.3];` (ice-like): panel 3's second curve bends away from the straight line even sooner.
- Set `combinedSlipAngle = 0.14;`: in panel 4 braking now takes the lateral force down from a larger start.

## Where it is tested
The tires: `script_test_fcn_VD_tireModel`, `script_test_fcn_VD_tireBrush`, `script_test_fcn_VD_tireDugoff`, `script_test_fcn_VD_tireMeasureAnchors`; the sketches: `script_test_fcn_VD_plotTireSlipSketches`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20012. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put; PASS 2026-12-22, 9 panels, 19 steps).

## Plan
(none open)

## Tests for the user
(none)

## Open questions
(none)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number as the figure counts it, and the summary names the panels. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; panel table, how to run it, the idea, try this; the picture is the new last panel, `..._lastPanel.png` (L024).
- 2026-12-17, Claude (W076, D205 (d)): panels 7 to 9, the tire library held to the anchors, its moments, the load rule.
- 2026-12-19 2:28 AM, Claude (W132, card #1, unattended): the numbers rerun with the tires of D209/D210/D217; the last-panel picture redrawn.
- 2026-12-21, Claude (D243 to D249): rewritten for the demo's new story, one tire per newton of load, 8 panels; the load-rule panel dropped (Q314); the last-panel picture redrawn.
- 2026-12-22, Claude (Q321): the brush tire's friction falls with sliding speed, and the Magic Formula's direction with both slips is corrected; panels 3, 4 and 6, questions 5 to 8, the last-panel picture.
- 2026-12-22, Claude (W143, Q331 A): new panel 8, the runtimes; the summary is now panel 9; question 9; the last-panel picture.

## Sources
- `DemoScripts/script_demo_VD_tires.m` and its panels (hidden run, 2026-12-21 8:15 PM).
