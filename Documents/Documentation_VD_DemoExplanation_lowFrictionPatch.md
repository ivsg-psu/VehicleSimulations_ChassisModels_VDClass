# Demo: driving over low-friction patches

*`DemoScripts/script_demo_VD_lowFrictionPatch.m` (menu: "Driving over low-friction patches"); it shows `fcn_VD_fillStandardRoadSurface` and the `RoadSurface` option of `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4`. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. How it was built, its results history and the sweep behind its brake torques are in the technical doc, `Documents/Documentation_VDClass_DemoLowFrictionPatch.md`; the road-surface design is `Documentation_VDClass_RoadSurface.md`.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** Panel 2 is new: the three patched roads drawn as maps before any car drives on them. Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_lowFrictionPatch
```
It opens at once, from stored results (`demoRecompute = true` first runs everything again). To open it at a panel, for example split μ:
```matlab
demoStartPanel = 5; script_demo_VD_lowFrictionPatch
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
Units: speeds in mph or m/s, distances in m, brake torques in N·m (written N-m in the figure), and angles in deg, as in the figure; friction (μ) is a ratio, without a unit.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal, and what panels 2 to 5 show, as a list | Friction changes from place to place; the models look it up under each wheel at every step. |
| 2 of 6 | The roads by name, and the three patched roads of this demo as maps, shaded by friction (ice almost white) | `road = fcn_VD_fillStandardRoadSurface(name)`, names dry, icePatch, lanePatch, splitMu, gravelShoulder; give it to a model as `RoadSurface=road`. |
| 3 of 6 | Braking 2500 N·m from 55 mph across an ice patch 30 to 50 m ahead: speed (left), the friction under dt7dof's left wheels and whether a wheel is locked (right) | On a dry road the car stops in 52.4 m. On the ice the wheels lock (30.1 to 51.7 m), the car barely slows there, and the stop takes 68.3 m. st5dof and dt7dof agree. The front left wheel reaches the ice first, the rear left about a wheelbase later. |
| 4 of 6 | A closed-loop lane change (dt7dof) over a friction 0.30 patch in the right lane, with and without braking | Without braking the driver still makes it, but strays up to 1.03 m off the lane (0.68 m on a dry road). Braking 2500 N·m on the patch locks the wheels: 2.80 m off, and the run ends at Y = 4.01 m, past the lane's center. |
| 5 of 6 | Split μ: braking 2000 N·m from 20 m/s with the left wheels on friction 0.10, drawn true to scale (red ticks: the heading every 0.5 s) | With no steering the car turns 97° right and spins. A driver holding the lane needs at most 4.8° of steering and stays within 0.69 m. |
| 6 of 6 | Summary, on the split-μ map | Friction is a property of the road, place by place, not of the vehicle. |

## The idea
A road is a structure that a model takes as `RoadSurface`; the model looks up the friction under each wheel at every step. Braking across an ice patch, as a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
road = fcn_VD_fillStandardRoadSurface('icePatch', PatchStart=80, PatchLength=20);   % ice from station 80 to 100 m
speedStart = 55*0.44704;                                                           % m/s
brakeInputs = [0 0 -2500; 30 0 -2500];                                             % [t steer totalTorque], N-m
[states, ~, ~, results] = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
    RoadSurface=road, FigNum=-1);
results.StopDistance                  % m
results.FrictionAtWheels              % the friction under each wheel, every step
```

## The last panel
![The low-friction-patch demo's last panel: split-mu braking from 20 m/s with the left wheels on friction 0.10, with no steering (red, with heading ticks) and with a driver holding the lane (blue).](../Images/DemoExplanation_lowFrictionPatch_lastPanel.png)

**What to take away:** the same braking that is safe on one stretch locks the wheels on the next. A driver can handle split friction with small steering, if they steer.

## Design questions and choices
1. **Why is the road separate from the vehicle?** Friction is not a tire property (Sean, 2026-12-09, W092): the same car meets different roads. The road surface is its own input.
2. **Why 2000 N·m in panel 5?** The sweep in the technical doc (section 5.3) picked the torque that spins the car without steering but leaves a driver able to hold it.
3. **Why the patch in the right lane only (panel 4)?** So the car is on the patch while it starts the lane change, when it needs the most grip, and off it afterwards.
4. **Why is the split-μ map so flat?** It is drawn true to scale, so the heading ticks show real angles; it takes the full width, with its legend underneath.
5. **Why are the legends beside the maps?** So no legend covers the road or a path (W093).

**Left out on purpose:**
- **Friction that changes with speed or time:** the friction is fixed in place.
- **Gravel shoulder:** used by the work-zone demo (`Documentation_VD_DemoExplanation_workZoneGravel.md`).
- **The printed tables:** their numbers are in each panel's narration.

## Try this
- In the settings, set `lanePatchFriction = 0.15;`: does the lane change still work without braking?
- Set `splitBrakeTorque = 3000;`: even full steering (30°) can no longer hold the lane (technical doc, section 5.3).

## Where it is tested
The roads: `script_test_fcn_VD_fillStandardRoadSurface`, `script_test_fcn_VD_roadSurface`; the models: `script_test_fcn_VD_st5dofRK4`, `script_test_fcn_VD_dt7dofRK4`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo (W048).~~ Done 2026-12-05.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the summary names the panels. The picture is redrawn; no result has changed.
- 2026-12-23, Claude (L041): opens at once, from stored results.
- 2026-12-11, Claude: first write (W082, D114), from the demo's printed tables and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; one panel per step, plus the three road maps (panel 2); the printed tables moved into the narration; legends moved off the maps; the picture is the new last panel, `..._lastPanel.png` (L024).
- 2026-12-23, Claude (W147): solid lines only (the lane to follow is a wide white line); the picture redrawn, and the panels' numbers from the same run (they were from before the tire parameters changed).

## Sources
- `DemoScripts/script_demo_VD_lowFrictionPatch.m` and its panels (hidden run, 2026-12-17).
- `Documents/Documentation_VDClass_DemoLowFrictionPatch.md` (the technical doc).
