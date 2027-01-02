# Demo: a work zone shifts traffic onto a gravel shoulder: do pavement-tuned drivers cope?

*`DemoScripts/script_demo_VD_workZoneGravel.m` (menu: "A work zone shifts traffic onto a gravel shoulder: do pavement-tuned drivers cope?"); it shows `fcn_VD_dt7dofRK4` with a look-ahead steering controller and a road whose friction changes from place to place (`fcn_VD_fillStandardRoadSurface`). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. Its design doc, `Documents/Documentation_VDClass_DemoWorkZoneGravel.md`, walks through every step with a picture (its sections 4 and 4.1) and lists every design choice (its section 7); this file is the short version and points there.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** In the panel form the figure is smaller than the old 1500 x 1000 window: the road map and its two charts share the plot area, with the legends at the right. Whether that is still readable is Sean's call (W109 review file).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_workZoneGravel
```
It simulates every run first, about 170 closed-loop dt7dof runs (a few minutes; it prints a count every 20 runs), then plays. To open it at a panel, for example the answer:
```matlab
demoStartPanel = 12; script_demo_VD_workZoneGravel
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed. The two drives (panels 3 and 7) are animations: blue ticks on the progress bar mark the taper corners and the tuned car's worst moment, and a click near one lands on it.

## Panel by panel
The question (Sean, 2026-12-08): "for a controller that is fairly well tuned on pavement, does it have difficulty due to the gravel transition (without retuning the gains, of course)?" Each panel's narration is a claim, and the figure under it is the evidence (assertion-evidence, design doc section 2). The road map is on top; under it, how far each car is from its path (signed: up toward the cones, down toward the shoulder edge) and how much of its grip it uses. Units: speeds in mph, distances in m, and gains in rad/m, as in the figure; friction and friction use are ratios, without a unit. The steps named in the table are those of the design doc; the figure shows only the panels' numbers.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 13 | The goal; step 1, the work zone | 45 mph; cones shift the lane one lane width over an 82.3 m taper, the MUTCD minimum. |
| 2 of 13 | Step 2, the two drivers at one place, each with its look-ahead point | The tuned one steers by a point 5 m ahead, the gentle one by a point 15 m ahead; both were tuned on a paved shoulder and are never retuned. |
| 3 of 13 | Step 3 driven: both cars on gravel, true scale, a camera following (animation) | Both stay close to their path on the standard taper. |
| 4 of 13 | Step 3's charts along the road | Farthest from the path: tuned 0.05 m, gentle 0.12 m; a tire leaves the lane at 0.96 m. This panel teaches how to read the stack. |
| 5 of 13 | Step 4: the taper shortened one length at a time, tuned driver, paved vs gravel shoulder | On a paved shoulder it copes all the way to 20.6 m (0.55 m); on gravel it leaves its lane at 20.6 m (1.30 m, friction use 1.12). |
| 6 of 13 | Step 5: tuned vs gentle on gravel, shortest taper circled | The gentle driver, on the same gravel, stays in its lane (0.90 m against the tuned driver's 1.30 m). |
| 7 of 13 | Step 6 driven: the shortest taper (animation) | The tuned car swings wide just past the end of a taper; the gentle car stays closer. |
| 8 of 13 | Step 6's charts | Cause, then effect: the tuned car's friction use passes the limit, and its error peaks a few meters later (both circled). |
| 9 of 13 | Step 7: one 20 m gravel patch moved along a paved road, tuned driver, one run per place | It pushes the tuned driver over the line, on both sides (up to 1.40 m toward the shoulder, 1.38 m toward the cones); the cone-side crossings come with the patch at a taper's corner (X 95 m, and 280–290 m). One cone-side crossing (patch at the start of the first taper) is beside the cones, about 0.20 m from one; the others are past the last cone (design doc 7.14). |
| 10 of 13 | Step 8: the same patch, gentle driver | It stays in its lane (at most 0.91 m): it had grip to spare, so the patch cost it grip (friction use 0.41 to 0.72), not path. |
| 11 of 13 | Step 9: gravel also softens the tires (cornering stiffness scaled with friction, D090) | Even the gentle driver leaves its lane toward the shoulder on the shortest taper (about 1.34 m). |
| 12 of 13 | Step 10: what it means, by taper length | On standard tapers both drivers handle gravel; tapers shorter than 30 m (shaded) push them out, toward the shoulder edge, never toward the cones (the taper cases; the patch of panel 9 is the exception, named on screen). Gray lines: earlier steps, named in the legend. |
| 13 of 13 | Summary, on step 10's figure | A driver tuned on pavement is fine on gravel until the road asks for more grip than gravel has. |

## The idea
Two look-ahead steering controllers, tuned once on pavement, drive dt7dof through the same work zone on roads whose friction changes from place to place; each case is one closed-loop run, and the claims are computed from the runs. One run, as a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=20.6, FigNum=-1);
road = fcn_VD_fillStandardRoadSurface('gravelShoulder', HighFriction=0.75, ShoulderFriction=0.40, ...
    LaneWidth=pathInfo.LaneWidth, ReferencePath=[-50 1.5*pathInfo.LaneWidth; 1000 1.5*pathInfo.LaneWidth]);
driver = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
    struct('LookAheadDistance', 5, 'ProportionalGain', 0.56, 'MaxSteeringAngle', 30*pi/180));
[states, time] = fcn_VD_dt7dofRK4([20.1 0 0 0 0 0], 0.01, [0 25], [0 0 0; 25 0 0], vehicleParameters, ...
    SteeringController=driver, RoadSurface=road, FigNum=1);
```
(The demo also holds the speed with a speed controller, `TorqueController`.)

## The last panel
![The work-zone demo's last panel: how far the two worst cases go from their path, and their peak friction use, against taper length, with tapers shorter than 30 m shaded.](../Images/DemoExplanation_workZoneGravel_lastPanel.png)

**What to take away:** the driver that kept a margin (the gentle one) copes; how much margin is needed depends on the tire model, which is why VDClass's tire work matters (W092).

## Design questions and choices
All in the design doc: assertion-evidence (section 2), the figure (section 3), the steps and their layouts (section 4), what Claude changed in Sean's outline (section 7). The main ones:
1. **Why signed error?** Leaving toward the shoulder is forgiving; a cone that is hit flies into the work zone, where people work (D100).
2. **Why two lines per chart?** A short claim needs a before-and-after (D097).
3. **Why are the numbers in the narration computed?** So changing a setting can never leave a false claim on the figure.
4. **Why simulate everything first?** The panel form draws only from finished results, so the reader can step back to any panel; the runs take a few minutes, and the count is printed.
5. **Why are the drives animations with marks?** Each frame is 0.25 s of driving; the marks let a reader jump to the taper corners and to the worst moment without playing the whole drive.

**Left out on purpose:** retuning the drivers (the question is about drivers that are *not* retuned); traffic; speed changes.

## Try this
- Change `workZoneSpeed` to `55*0.44704`: the MUTCD taper gets longer.
- Add a third driver between the two: look-ahead 0.5 s, gain 0.1 (`lookAheadTimes`, `proportionalGains`).

## Where it is tested
The demo's runs and claims: `script_test_fcn_VD_demoRunExample`, TEST 20017 (the study's numbers, and the claim of step 10). The panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo (W061).~~ Built 2026-12-08.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Panel form (W109).~~ 2026-12-17.
4. Later: replace the design doc's storyboard pictures with the built demo's own panels (the design doc says so; not done yet).

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the summary names the panels. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), summarizing the design doc's steps.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; panel table, how to run it, the idea, try this; the picture is now the demo's own last panel, `..._lastPanel.png` (L024), not the design doc's storyboard.

- 2026-12-19 2:53 AM, Claude (W132, card #1, unattended batch): the panel numbers rerun with D209's tires (from the demo's own narration and stored runs); panel 9's new finding, a cone-side crossing beside the cones; the last-panel picture redrawn (30 m shading). Panel check PASS.
- 2026-12-22 9:40 AM, Claude (D257, Q328 A): the demo's step 10 and summary name the patch exception; the gentle driver's note has its line's color; the gray lines are in the legend; the last-panel picture redrawn. Panel check PASS.
- 2026-12-23, Claude (W147): solid lines only; the picture redrawn.

## Sources
- `Documents/Documentation_VDClass_DemoWorkZoneGravel.md` (the design doc, sections 1–4).
- `DemoScripts/script_demo_VD_workZoneGravel.m` and its panels (hidden runs, 2026-12-17 and 2026-12-19).
