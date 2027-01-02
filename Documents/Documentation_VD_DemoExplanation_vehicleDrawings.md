# Demo: the vehicle drawings, and the functions that draw them

*`DemoScripts/script_demo_VD_vehicleDrawings.m` (menu: "The vehicle drawings side by side, and the functions that draw them"); it shows `fcn_VD_plotVehicleStickFigure`, `fcn_VD_plotVehicleStickFigureSide`, `fcn_VD_plotSpringPoints` and `fcn_VD_plotDamperPoints` (W185, D325). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. Every input of each function is in its header: type `help fcn_VD_plotVehicleStickFigure`.*

**Status:** 2026-12-28, Sean Brennan (drafted with Claude). Approved (T025, D328).

## Review now
(nothing)

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_vehicleDrawings
```
To open it at panel 3:
```matlab
demoStartPanel = 3; script_demo_VD_vehicleDrawings
```

## The image

![The vehicle drawings side by side. From above: point mass, kinematic bicycle, st2dof, st5dof and dt7dof. From the side: a bicycle braking and a four-wheel car on a bump. On the right, the spring and the damper by themselves.](../Images/README_vehicleDrawings.png)

It is also in the README, and as a file for slides: `Images/README_vehicleDrawings.png`.

## Draw your own
From the repo's root folder, after `script_demo_VD` has been run once:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
myStates = struct('X',0, 'Y',0, 'Phi',0.3, 'SteeringAngles',[0.1 0]);
myLook = struct('BodyType',"doubleTrack");
fcn_VD_plotVehicleStickFigure(vehicleParameters, myStates, PlotDetails=myLook, FigNum=1);
fcn_VD_plotVehicleStickFigureSide(vehicleParameters, struct('BodyPitch',0.04), FigNum=2);
```
1. The first input is the vehicle's dimensions, the second its states at one moment, `PlotDetails` how to draw it.
2. `BodyType` chooses the vehicle: `"pointMass"`, `"singleTrack"` (a bicycle) or `"doubleTrack"` (four wheels). The side view has no point mass.
3. `SlipDisplay` adds what the tires do: `"travelLine"`, `"forceArrow"` or `"both"`. It needs `SlipAngles` or `TireForces` in the states.
4. To animate, keep the function's first output and hand it back as `PlotDetails.Handles` at every step: the same drawing then moves.

## Panel by panel
Units: distances in m, forces in N and angles in rad.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 3 | The drawings side by side, with its function and options | Each model is drawn with only what it has: the point mass has no wheels, the kinematic bicycle's wheels point where they travel, st2dof adds slip and cornering forces, st5dof drive and brake forces, dt7dof two more wheels |
| 2 of 3 | dt7dof's drawing, large, with each part named in its own color | The gap between a wheel and the thin line through it is the slip angle |
| 3 of 3 | The five lines above, and the two drawings they make | The same lines are printed in the Command Window, to copy |

## The last panel
![The vehicle drawings demo's last panel: the five lines to type, and below them the two drawings they make, a four-wheel car seen from above, turned by 0.3 rad and steering, and a car seen from the side with its nose pitched down.](../Images/DemoExplanation_vehicleDrawings_lastPanel.png)

## Design questions and choices
1. **Why a demo of its own, and why first?** Sean asked for one image that shows the models next to each other, as the first panel of Demo 1 or as a new demo (D325). It is a new one, first in the menu, because the later demos use these drawings, and because the image is then found at once. Every other demo's number went up by one.
2. **Are these simulated?** No: the angles and forces are examples, chosen so that every part shows. Wheel angles are drawn five times larger than they are.
3. **Why do st2dof, st5dof and the kinematic bicycle use the same body?** They are all single-track models: one wheel per axle. What differs is what their tires do.

**Left out on purpose:** the views from the front and the rear (not built yet); the older `fcn_VD_plotStickFigure2DOFBicycleModel`, which only the parking code still uses (for new code, take `fcn_VD_plotVehicleStickFigure`); and the car drawn on a map, which belongs to the PlotRoad library (`fcn_VD_plotDriveOnMap`).

## Where it is tested
The functions: `script_test_fcn_VD_plotVehicleStickFigure`, `script_test_fcn_VD_plotVehicleStickFigureSide`, `script_test_fcn_VD_plotSpringPoints`, `script_test_fcn_VD_plotDamperPoints`. The demo, and the five lines: `script_test_fcn_VD_demoRunExample`, TEST case 20029. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number. The picture of the last panel is new.
- 2026-12-28, Claude: T025: "Yes, use it" (D328).
- 2026-12-28, Claude: first write (W185).
