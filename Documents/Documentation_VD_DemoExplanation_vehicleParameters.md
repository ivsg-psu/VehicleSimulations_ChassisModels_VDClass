# Demo: what a vehicle's parameters are, and the window to change them

*`DemoScripts/script_demo_VD_vehicleParameters.m` (menu: "What a vehicle's parameters are, and the window to change them"); it shows the Prius file, `fcn_VD_st2dofRK4` and the window `fcn_VD_vehicleParameterWindow` (W127, W205). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. What each value means: `fcn_VD_vehicleParameterTemplate`. Why the Prius has the values it has: `README.md`, "Vehicle and road parameters".*

**Status:** 2027-01-01, Sean Brennan (drafted with Claude). Built from an approved mock-up (`Documentation_VDClass_Review_VehicleParametersDemo.md`); the demo is approved too (T048b, D394).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_vehicleParameters
```
To open it at a panel, give its number:
```matlab
demoStartPanel = 6; script_demo_VD_vehicleParameters
```
Each animation plays once, and a still panel stays 3 seconds. To read a panel in detail, pause (space bar).

## Panel by panel
Units: lengths in m (a tire's sizes in mm), masses in kg, forces in N, angles in degrees (deg), speeds in m/s, yaw rates in deg/s and times in s, as in the figure.

### Panel 1: what a vehicle file is, and who reads it
![Left: the six groups of values in the Prius file, each with an example. Right: models, tires, speed plans and drawings, which read the file](../Images/DemoExplanation_vehicleParameters_panel1.png)

The groups are the steps of the window on panel 6.

### Panel 2: the lengths and the center of mass
![The Prius to scale, from the side and from above, with its lengths and the center of mass](../Images/DemoExplanation_vehicleParameters_panel2.png)

### Panel 3: the closer axle carries more
![The center of mass on its way back, the load on each axle as an arrow, and both loads against its place](../Images/DemoExplanation_vehicleParameters_panel3.png)

Notice the arrows under the wheels: one grows by what the other loses. The black mark stays where the file has the center of mass.

### Panel 4: the tires
![Left: what the size marking 195/65R15 means, on a tire drawn to scale. Right: side force of each axle against slip angle](../Images/DemoExplanation_vehicleParameters_panel4.png)

The cornering coefficient is the tire's stiffness divided by its load. The rear tires have the higher coefficient, and still push less: they carry less.

### Panel 5: what one value does to the motion
![Three cars with the same steering, their paths and their yaw rates, after 2.4 s](../Images/DemoExplanation_vehicleParameters_panel5.png)

| Car | Yaw rate after 0.2 s | Largest yaw rate | Yaw rate at 4 s | Moved to the left in 4 s |
|---|---|---|---|---|
| As in the file | 4.79 deg/s | 5.82 deg/s | 5.13 deg/s | 16.0 m |
| Center of mass 0.3 m farther back | 4.91 deg/s | 5.86 deg/s | 5.13 deg/s | 16.0 m |
| Rear cornering coefficient 8 per rad, not 11 | 5.26 deg/s | 9.26 deg/s | 9.26 deg/s | 24.6 m |

**Why the center of mass hardly matters here:** in a steady turn, each axle carries a share of the side force in proportion to its load. In this model its stiffness is in proportion to its load too. So the slip angles are the same wherever the center of mass is. Only the first second differs.

### Panel 6: main points, and the window
![The look of the parameter window, three main points, and the button that opens the window](../Images/DemoExplanation_vehicleParameters_lastPanel.png)

## The window
1. **It works on a copy.** The button copies the Prius file to the computer's temporary folder and opens the window on that copy, so the file in `Data` is never changed. Save writes to the copy, and the window then says where it is.
2. **Seven steps, one group each:** Vehicle, Masses, Lengths and CG, Inertia, Tires and steering, Engine, Check and save. The list on the left jumps to any step; Back and Next walk through them.
3. **Each step's table** gives the field, its value and its units; the selected field's meaning is in the box below. A value outside the allowed range, or text where a number is needed, is refused: the old value stays, and the message line says why.
4. **The drawing redraws as values change, to scale.** The selected field's dimension is thick and orange; click any dimension to select its row. Every arrow points in a positive direction (forward, up, left).

   ![Step 3, lengths and CG: the car from the side and from above, to scale; the CG distance from the rear axle is selected (orange)](../Images/DemoExplanation_vehicleParameters_lengthsStep.png)

   ![Step 5, tires and steering: the front tire from the front and from the side, with its steering axis, to scale](../Images/DemoExplanation_vehicleParameters_tireStep.png)

5. **Check and save** lists every change, values worked out from the fields, and warnings where fields disagree. The Prius file as it is gives one: torque x speed / 5252 gives 104 hp at peak power, against the file's 134 hp (probably the hybrid's combined power, not the engine alone).
6. **Save rebuilds the tire structures** (`TireFront`, `TireRear`) from the new values first, so a changed cornering coefficient reaches the tire models.

For your own vehicle, give the window your own file:
```matlab
vehicleParameters = fcn_VD_vehicleParameterWindow('myVehicle.mat');
```
It returns the values when you close it.

## Design questions and choices
1. **Why panels before the window?** Sean's choice (Q461): the window alone shows 46 values without saying what they do.
2. **Why change two values in panel 5?** Together they show that some values matter a lot for a turn and others hardly at all.
3. **Why does the window open only by the button?** Nothing should open over the demo by itself (Q469 A).
4. **Why does the demo not wait for the window?** It would stand still until the window is closed. The price: the demo never gets the values. Only what is saved reaches the copy.
5. **Why a new copy at every start?** A window from an earlier start may still be open. With one shared copy, a Save there would write over the new one. Closing that window instead could lose values not saved yet. The copy is made at the first press of the button, so a demo that only plays leaves no file. Copies stay in the temporary folder.
6. **Why the simplest model with tires?** Apart from the yaw inertia, it uses only values that the panels explain.
7. **Why steps by group, a table and a drawing in the window?** Sean's choice among fifteen sketched layouts (D185). A student meets the numbers a group at a time and sees what each one measures.
8. **Why checks at the end?** Each field can be inside its own range while the fields disagree with each other. Only the whole set shows that.
9. **One list of fields:** the window, the demo and the older command-window menu (`fcn_VD_getStudentVehicle`) read the same template, so a field added there appears in all.

**The weakest point:** in panel 5, tire stiffness grows in proportion to load. A real tire's grows more slowly as the load rises, so there the center of mass would matter more.

**Left out on purpose:** the tire structures themselves, which are rebuilt on save and not shown in the window.

## Making the window's picture again
Panel 6 loads `Images/DemoExplanation_vehicleParameters_window.png`. Today's picture is redrawn from the window's own title, steps, table and drawing; the box with the field's meaning is left out. To replace it with a true picture after the window changes, run this from the repo root, with MATLAB on the screen:
```matlab
[~, windowFigure] = fcn_VD_vehicleParameterWindow(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), Step=3, Wait=false);
windowActions = getappdata(windowFigure, 'windowActions');
windowActions.selectField('DistancesCGFromRearAxle');
drawnow; pause(2);
exportapp(windowFigure, fullfile('Images','DemoExplanation_vehicleParameters_window.png'));
delete(windowFigure);
```

## Try this
- Set `massMovedBack = 0.6;`: do the turns in panel 5 still agree?
- Set `otherRearCoefficient = 14;`: does the car turn more or less than the one in the file?

## Where it is tested
The window: `script_test_fcn_VD_vehicleParameterWindow`. The demo: `script_test_fcn_VD_demoRunExample`.

## Tests for the user
- T007 (2026-12-18): Sean tried the window. "Kingpin" and "caster" were renamed "kingpin inclination angle" and "caster angle"; the checks at the end liked ("Warnings were thrown when I tried to give unrealistic values! Very nice."); two mass checks added.

## Open questions
(none)

## Change log
- 2027-01-01, Claude: rewritten for the demo with panels (W205, Q461 A), from the approved mock-up. The warning about the axle masses is gone, since the file was corrected (D212).
- 2026-12-23, Claude (W147): the two pictures of the window redrawn with solid lines.
- 2026-12-18, Claude: rewritten for the stepped window (W127, D185); T007's results.
- 2026-12-11, Claude: first write (W082, D114), from the script and the function's header.
