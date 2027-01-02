# Demo: braking and swerving with st5dof and dt7dof

*`DemoScripts/script_demo_VD_brakeAndSwerve.m` (menu: "Braking and swerving with st5dof and dt7dof"); it shows `fcn_VD_brushModelParameters`, `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4`, with `fcn_VD_st2dofRK4` as the linear-tire reference. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. How it was built, its results history and the reasons behind each step are in the technical doc, `Documents/Documentation_VDClass_DemoBrakeAndSwerve.md`; this file points there instead of repeating it.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** Each step now has a full panel of its own; the tables the demo used to print (parameters, stopping distances) are drawn in the panels instead. Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_brakeAndSwerve
```
It opens at once, from stored results (`demoRecompute = true` first runs everything again). To open it at a panel, for example the lane change while braking:
```matlab
demoStartPanel = 6; script_demo_VD_brakeAndSwerve
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
Units: speeds in mph or m/s, distances in m, brake torques in N·m (written N-m in the figure; the plot in kN-m), and angles in rad and deg, as in the figure.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal, and what panels 2 to 6 show, as a list | What can the brush-tire models show that st2dof cannot? |
| 2 of 7 | The brush-tire parameters, as a table | `fcn_VD_brushModelParameters` works them out from the sidewall (P195/65R15), the pressures and the axle loads: about 33 / 30 kN/rad of cornering stiffness per wheel, front / rear. The road's friction comes from its own table (dry 0.75, wet 0.45, ice 0.07), not from the vehicle. |
| 3 of 7 | Stopping distance against brake torque, from 55 mph, dry; each point labeled with its peak deceleration | More torque stops shorter, 125 m at 1000 N·m, until about 4000 N·m; past that the wheels lock and more torque no longer helps: 40 m, close to the textbook U²/(2μg) = 41 m. st5dof and dt7dof lie on top of each other. |
| 4 of 7 | One sine of steering, open loop, at 0.5°, 1.5° and 3° | At 0.5° all three models end about 1.5 m over; at 3° st2dof ends 9.4 m over and the brush-tire models about 8.6 m. Not a lane change: open-loop steering does not land on a lane (technical doc, section 3). |
| 5 of 7 | Split μ: heading while braking 4000 N·m from 20 m/s, left wheels dry, right on ice (dt7dof) | Nobody steers, yet within 1.4 s the car has turned 88° left and spun. Only a model with a wheel on each side can show this. |
| 6 of 7, steps 1 and 2 | A closed-loop lane change while braking 0, 2500 and 6000 N·m: the dry road, then the wet one | Dry: with no braking or 2500 N·m the car changes lanes; at 6000 N·m the wheels lock and it slides straight on (0.04 m over). Wet: even 2500 N·m locks the wheels. Each step's line gives the end, the farthest from the lane and the stopping distance. |
| 7 of 7 | Summary: both roads | Braking uses the grip steering needs; a locked wheel cannot steer at all (why cars have ABS). |

## The idea
Both brush-tire models take one total brake torque (split front and rear by the load on each axle) and a road friction. A straight stop from 55 mph, as a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
speedStart = 55*0.44704;                                  % m/s
brakeInputs = [0 0 -3000; 30 0 -3000];                    % [t steer totalTorque], N-m
[~, ~, ~, results] = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
    FrictionCoefficient=fcn_VD_roadFrictionCoefficient('dry'), FigNum=-1);
results.StopDistance                                      % m
```

## The last panel
![The brake-and-swerve demo's last panel: a closed-loop lane change while braking 0, 2500 and 6000 N-m, on a dry road (left) and a wet road (right).](../Images/DemoExplanation_brakeAndSwerve_lastPanel.png)

**What to take away:** braking uses the grip that steering needs; a locked wheel cannot steer at all, which is why cars have ABS. A linear-tire model cannot show any of this.

## Design questions and choices
1. **Why one total brake torque, split front and rear by the load on each axle?** The "ideal" split (D053) keeps the comparison about the tires, not about brake balance.
2. **Why is panel 4 open loop, and not a lane change?** It shows where the linear tire stops being right; a closed loop would hide the difference by correcting it (D063; technical doc, section 3).
3. **Why dry and wet side by side in panel 6?** The same driver and the same brake torque succeed on one and fail on the other: the friction, not the driver, decides. They are two steps of one panel, so the reader sees the dry road first.
4. **Why are the tables drawn in the figure?** A demo prints only its "computing" line (Templates rule 8); the numbers the old printed tables gave are in the panels: the parameter table, and the peak deceleration beside each stopping distance.

**Left out on purpose:**
- **ABS:** the demo shows why it is needed; modeling it is a separate piece of work.
- **The other steering controllers:** compared in the technical doc, section 4.4 (W047).
- **The road friction table** (`fcn_VD_roadFrictionCoefficient('list')`): no longer printed; type it to see every road.

## Try this
- In the settings, set `swerveBrakeTorques = [0 2500 4000];`: does 4000 N·m still change lanes on the dry road?
- Set `laneChangeLength = 40;`: a sharper lane change needs more grip, so braking fails sooner.

## Where it is tested
The models: `script_test_fcn_VD_st5dofRK4`, `script_test_fcn_VD_dt7dofRK4`, `script_test_fcn_VD_brushModelParameters`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the summary names the panel. The picture is redrawn; no result has changed.
- 2026-12-23, Claude (L041): opens at once, from stored results.
- 2026-12-11, Claude: first write (W082, D114), from the demo's printed tables and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; one panel per step, the lane change dry then wet as two steps; the printed tables moved into the panels; the picture is the new last panel, `..._lastPanel.png` (L024).
- 2026-12-23, Claude (W147): solid lines only (the lane to follow is wide grey under the paths); the picture redrawn, and the panels' numbers from the same run (they were from before the tire parameters changed).

## Sources
- `DemoScripts/script_demo_VD_brakeAndSwerve.m` and its panels (hidden run, 2026-12-17).
- `Documents/Documentation_VDClass_DemoBrakeAndSwerve.md` (the technical doc).
