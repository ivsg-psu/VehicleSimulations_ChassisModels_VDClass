# Mock-up: the vehicle's parameters, a few panels and then the window (W205)

## Review now

Nothing to review here any more: this mock-up was approved and is built, as `DemoScripts/script_demo_VD_vehicleParameters.m`. Its page, `Documentation_VD_DemoExplanation_vehicleParameters.md`, replaces this one. This page is kept as the record of how the demo came about; it describes the plan, not the built demo.

Before, this demo only opened the parameter window. Sean chose "a few panels, then the window" (Q461 A). This page shows six panels, one picture each.

The three questions. Sean approved the mock-up as a whole, and it was built with the recommended answers, A for each:

- **Q467. Build the demo as shown?**
  - A: Yes, as shown (recommended)
  - B: Yes, with changes that Sean names
  - C: Not yet; a second mock-up first
- **Q468. Which values should panel 5 change?** Moving the center of mass back by 0.3 m hardly changes the turn in this model. Section 5 says why.
  - A: Both, as shown: the center of mass, which hardly matters here, and the rear tires, which matter a lot (recommended)
  - B: Only the rear tires
  - C: Only the center of mass, with each axle's tire stiffness kept as it was. The car then turns 2.7 times as fast, but three values of the file change, not one
- **Q469. How does the window open on the last panel?**
  - A: Only when the reader presses the button (recommended)
  - B: By itself when the demo reaches the last panel; the button opens it again

All numbers come from the 2013 Prius file and the library's own functions.

## 1. What a vehicle file is, and who uses it

![Left: the six groups of values in the Prius file, each with an example. Right: models, tires, speed plans and drawings, which read the file](../Images/DemoReview_VehicleParameters_panel1.png)

Text of the panel:

> Panel 1 (goal): see what describes a car in this library, and what one value does to its motion.
> A vehicle file holds 46 values in six groups. Models, tires, speed plans and drawings all read the same file.
> CG is the center of gravity, here the same point as the center of mass.

Still, 3 seconds.

## 2. Lengths and the center of mass

![The Prius to scale, from the side and from above, with its length, wheelbase, height, width, front track and the place of the center of mass](../Images/DemoReview_VehicleParameters_panel2.png)

> Panel 2: the lengths, drawn to scale. The front axle is blue and the rear axle is orange, here and in the next panels.
> The center of mass is 1.63 m ahead of the rear axle and 1.07 m behind the front axle. It is closer to the front.

Still, 3 seconds.

## 3. Mass, and the load on each axle

![Top: the weight at the center of mass and the load on each axle. Bottom: the two loads against the place of the center of mass](../Images/DemoReview_VehicleParameters_panel3.png)

> Panel 3: the closer axle carries more. The front axle carries 8173 N, 60% of the weight.
> With the center of mass 0.3 m farther back, the two axles carry almost the same: 6669 N in front, 6869 N in the rear.

This panel moves: the center of mass slides back by 0.3 m, the arrows change length, and a dot runs along each line of the plot. It plays once, in about 3 seconds.

## 4. The tires

![Left: what the size marking 195/65R15 means, on a tire drawn to scale. Right: side force of each axle against slip angle](../Images/DemoReview_VehicleParameters_panel4.png)

> Panel 4: left, the size marking gives the tire's width, sidewall and rim, and so its radius: 317 mm.
> Right, the slip angle is the angle between where a tire points and where it goes. The side force grows with it.
> How steeply is the cornering coefficient times the load: 1141 N per degree in front, 1030 N per degree in the rear.

Still, 3 seconds.

## 5. What one value does to the motion

![Top: the paths of three cars with the same steering. Bottom: their yaw rates](../Images/DemoReview_VehicleParameters_panel5.png)

> Panel 5: 1 degree of steering at 25 m/s, for three cars. Each differs from the file in one value at most.
> Center of mass 0.3 m farther back: almost the same turn. Each axle's stiffness follows its load, so they shift together.
> Rear tires with 8 instead of 11 per rad: the car turns 80% faster, 9.3 instead of 5.1 deg/s.

This panel moves: the cars drive for 4 seconds, in real time, and the yaw rates grow with them. It plays once.

Why the center of mass hardly matters here: in a steady turn, each axle carries a share of the side force in proportion to its load. Its stiffness is in proportion to its load too. So the slip angles stay the same wherever the center of mass is. Only the first second differs: by 3.5% after 0.1 s, and by 0.2% after 1 s.

| Car | Yaw rate after 0.2 s | Largest yaw rate | Yaw rate at 4 s | Moved to the left in 4 s |
|---|---|---|---|---|
| As in the file | 4.79 deg/s | 5.82 deg/s | 5.13 deg/s | 16.0 m |
| Center of mass 0.3 m farther back | 4.91 deg/s | 5.86 deg/s | 5.13 deg/s | 16.0 m |
| Rear cornering coefficient 8 per rad, not 11 | 5.26 deg/s | 9.26 deg/s | 9.26 deg/s | 24.6 m |
| For Q468, choice C: farther back, stiffness of each axle kept | 6.34 deg/s | 14.0 deg/s | 14.0 deg/s | 33.3 m |

## 6. Main points, and the window

![The look of the parameter window, three main points, and a button that opens the window](../Images/DemoReview_VehicleParameters_panel6.png)

> Panel 6 (main points): press the button to see and change all 46 values, one group at a time.
> The window draws what each value means, refuses values out of range, and at the end lists the changes and warns of conflicts.
> It works on a copy of the file, so nothing in the library changes.

Still. The demo waits here, as every demo does at its end.

The picture of the window is redrawn from the window's own title, steps, table and drawing, made hidden. It is not a screenshot: MATLAB cannot take one in a hidden run. The box that explains the selected field is left out, and the table's names are shortened. The demo would keep one picture, so the panel appears at once.

## How the button opens the window

- **The button** is a control of the panel, with the Tag `demoPanels_panelControl`. The panel's drawing function makes it once. The player keeps it while the panel stays, and deletes it when the panel changes.
- **No blocking:** the button's callback calls `fcn_VD_vehicleParameterWindow(demoVehicleFile, Wait=false)`. The window opens and the callback returns at once. With the default, `Wait=true`, the player would stand still until the window is closed.
- **Not inside a drawing:** the player's state says when a step is being drawn (`IsRendering`). A click at that moment is tried again 0.2 s later, by a one-time timer.
- **One window only:** a second press brings the open window to the front.
- **Hidden run:** the callback first asks whether MATLAB runs with `-batch` or the demo's figure is hidden, and then returns without opening anything. This must be in the callback, since this kind of window is not hidden by `-batch`.
- **After the demo is closed,** an open window stays open and still works. The demo's last lines, which print the values, would read them from the copy.
- **Weakest point:** without waiting, the demo never receives the values. Only what the reader saves in the window reaches the copy. And if the demo is started again while an old window is open, a Save there overwrites the new copy.

## Design questions and choices

1. **Why six panels?** One for the file, one each for lengths, loads and tires, one for what a value does, and one for the window. The window shows inertia and engine; the panels do not.
2. **Why the simplest model with tires (`fcn_VD_st2dofRK4`)?** It uses only values that the panels have explained, besides the yaw inertia, and its runs take no time to load.
3. **Why 25 m/s and 1 degree?** The side acceleration stays at 2.2 and 4.0 m/s^2, where side force in proportion to slip angle is a fair description of a tire on a dry road.
4. **Why is the side view not the library's own drawing?** `fcn_VD_plotVehicleStickFigureSide` lifts the body to show the springs, so its heights are not to scale. The view from above is the library's own.

## What was checked, and how

- **Numbers:** computed by the script `claudeRun_W205_mock.m` in Claude's scratch folder, from the Prius file, `fcn_VD_st2dofTireForcesLinear` and `fcn_VD_st2dofRK4`. The last row of the table in section 5 is from `claudeRun_W205_probe.m`.
- **Loads:** the 60.4% on the front axle agrees with the axle masses in the file, 833.1 and 546.9 kg.
- **The 46 values:** counted from the window's own six groups; every one is in the file.
- **The button:** tried in the real player, in a hidden run (`claudeRun_W205_button.m`). A press opened nothing. With the hidden-run check switched off and the window made hidden, a press while the demo played made one window in 1.0 s. The player went on to its end, a second press made no second window, and the button went away with its panel.

What was not checked:

- **On screen:** how the button looks and feels, and whether the window comes to the front.
- **The retry** for a click while a step is being drawn: written, but no click in the trial came at such a moment.
- **The space bar** after the button was clicked: it may press the button again, besides playing or pausing.
- **Room:** these pictures are drawn without the player's text and buttons. The demo needs a figure larger than the usual 760 x 720 pixels (the player's option `FigureSize`).

When the demo is built, these must change with it:

- **The test of the demo list** (`script_test_fcn_VD_demoRunExample`, case 20002) expects this demo to be marked interactive.
- **The explanation page** still names two warnings for the Prius file. There is one now: the axle masses were corrected.

## Open questions

- None.

## Change log

- 2027-01-01, Claude: built (W205). New since this page: all three cars are drawn in panel 5, and each start of the demo has its own copy of the file
- 2027-01-01 10:30 PM, Sean: "mock up looks great. Let's build it". **Q467** (build it? A, as shown), **Q468** (which values in panel 5? A, both) and **Q469** (how does the window open? A, only by the button) are closed
- 2027-01-01, Claude: first mock-up (W205)
