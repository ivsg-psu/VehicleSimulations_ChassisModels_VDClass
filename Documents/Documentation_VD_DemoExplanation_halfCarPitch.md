# Demo: a half-car with 4 degrees of freedom: heave, pitch, two wheels

*`DemoScripts/script_demo_VD_halfCarPitch.m` (menu: "A half-car with 4 degrees of freedom: heave, pitch, two wheels"); it shows `fcn_VD_suspensionHalfCarPitch`, beside `fcn_VD_suspensionQuarterCarFlexibleTire` in panel 6, and draws the car with `fcn_VD_plotVehicleStickFigureSide` (W187, D341). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The model and what follows it: `Documentation_VDClass_SuspensionModels.md`, section 2.1.*

**Status:** 2026-12-30, Sean Brennan (drafted with Claude). Approved (T030b, D343), then changed for 39 kg wheels, and approved again on 2026-12-31 (T032, D356).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_halfCarPitch
```
To open it at panel 4:
```matlab
demoStartPanel = 4; script_demo_VD_halfCarPitch
```
All animations play in real time. The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed: the minus sign gives slow motion, down to a quarter of real time.

## Panel by panel
Units: speeds in m/s, distances in m, heave in cm, other small motions in mm, angles in degrees (deg), forces in kN and masses in kg, as in the figure.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The model, on a level road, in its four motions one after the other: body heave, body pitch, front wheel, rear wheel | This is the model with 4 degrees of freedom and 8 states, in every panel. Each corner is the quarter-car with 2 degrees of freedom, on a flexible tire |
| 2 of 7 | A speed bump, 8 cm high and 1 m long, at 10 m/s. Below: heave and pitch, over the distance the front wheel has driven past the start of the bump. Gray: a wheel is on the bump, first the front one, then the rear one | The nose goes up first. The rear wheel meets the bump 0.27 s later, and the nose dips more than it rose, since the front is already coming down as the rear goes up |
| 3 of 7 | The same bump at 5, 10 and 20 m/s: heave, pitch and the force on the front tire, over the distance, so the bump is at one place for all speeds | Faster, the body heaves less: 4.3, 3.0 and 2.8 cm. Pitch is largest near 10 m/s: 1.7, 2.0 and 1.4 degrees. But the tire is pushed harder: 8.4, 11.9 and 15.5 kN, where it carries 4.0 kN at rest. After the top of the bump it leaves the ground (0 kN) at all three speeds |
| 4 of 7 | Four waves, one per row, with 1, 1.5, 2 and 2.5 of them between the wheels: the car at left, its heave and pitch at right. 1.6 waves pass each wheel per second in all four | Whole numbers of waves put both wheels at the same height: the car only heaves, 3.3 cm each way. Halves put one wheel up as the other is down: it only pitches, 1.4 degrees each way. It repeats with every added wave |
| 5 of 7 | Three cars at 5 m/s on top of each other, that differ only in pitch inertia. Their motion is drawn 4 times larger. Below: the body above the front and above the rear axle | In the yellow part only the front wheel has met the bump. With inertia mass x a x b, the rear stands still. With half of that it first goes down, with twice that up, by up to 23 and 19 mm |
| 6 of 7 | A car with inertia mass x a x b at 10 m/s, with a square where the body of a separate quarter-car would be above each wheel | They are the same, within 0.001 mm. That is the point: with this inertia, each suspension can be designed on its own |
| 7 of 7 | The main points, with their numbers | |

![Panel 3: heave, pitch and force on the front tire over the distance, at three speeds. Heave is smaller at higher speed, pitch is largest at 10 m/s; the force peak on the bump is larger, and is followed by 0 kN, the tire in the air.](../Images/DemoExplanation_halfCarPitch_speeds.png)

![Panel 4: four rows, each a car on waves and its heave and pitch over 5 s. With 1 and 2 waves heave is a wave and pitch a flat line; with 1.5 and 2.5 it is the other way around.](../Images/DemoExplanation_halfCarPitch_waves.png)

![Panel 5 with only the front wheel on the bump: three outlines of the body. With half the inertia the rear is lowest, with twice the inertia highest. Below, the height above the rear axle: flat in the yellow part only with inertia mass x a x b.](../Images/DemoExplanation_halfCarPitch_inertia.png)

## The idea
The springs, dampers, tires and road are the quarter-car's, for two wheels. New is the body: one stiff piece on two springs.

    height of the body above the front axle = z - a x pitch;   above the rear axle = z + b x pitch
    half the body's mass   x its acceleration        = front force + rear force - weight
    half the pitch inertia x its pitch acceleration  = - a x front force + b x rear force

with a and b the distances from the center of mass to the front and rear axle, and pitch positive nose down.

**When does the rear feel the front?** A push F at the front axle lifts the center of mass with F/m and turns the nose up with a F/I. At the rear axle the two add up to

    F x (1/m - a x b/I)

This is 0 when I = m x a x b. With a larger inertia the body turns less, and the rear goes up with the front. With a smaller one it turns more, and the rear goes down.

As a student would type it:
```matlab
road = [0 0; 3 0; 3.01 0.05; 3.3 0.05; 3.31 0; 40 0];                 % [station height] of the road's corners
times = (0:0.005:3)';
[states, results] = fcn_VD_suspensionHalfCarPitch(road, 10, times, FigNum=1);           % 10 m/s
fcn_VD_suspensionHalfCarPitch(road, 10, times, PitchInertia=612*1.07*1.63, FigNum=2);   % the ends do not feel each other
```

## Design questions and choices
1. **Where do the numbers come from?** The axle distances are the 2013 Prius', from its vehicle file. The body's mass is twice the quarter-car's 306 kg (D320, an estimate). The pitch inertia, 750 kg m² for half the body, is half of the whole car's 1700, reduced by the body's share of the mass: an estimate, since the inertia of the body alone is not published.
2. **Why no braking?** Sean (D341): a half-car is wrong in braking and accelerating without the pivot arms. That comes after the suspension works at steady speed for both half-cars (pitch and roll) and for the four-wheel car.
3. **Do front and rear have the same springs?** The same frequency, 1.5 Hz, and damping ratio, 0.45; the front carries more of the body, so its spring is stiffer. Real cars often tune the rear a little faster, which is left out.
4. **Why are the waves counted between the wheels?** Sean asked for in step and out of step, and that it repeats. With 1, 1.5, 2 and 2.5 **waves in one wheelbase** (wave lengths of 2.7, 1.8, 1.35 and 1.08 m) it does; waves longer than two wheelbases never put the wheels in step again (Q425 A, Sean).
5. **Why the same number of waves per second in panel 4?** So that only the distance between the wheels matters. At one speed, shorter waves would also shake the car faster, and it would follow them less.
6. **How does the tire meet the road?** With one point on a road that a circle of the tire's size has smoothed (D337).
7. **Why is the motion drawn larger?** Pitch of one or two degrees is hard to see. The road is drawn with the same factor. The numbers and curves are not enlarged.
8. **Why does panel 4 use another car?** Its center of mass is midway between the wheels. The Prius' is 0.28 m ahead of that point, so when it pitches, its center of mass also goes up and down: 0.8 cm each way at half waves, which would hide that the wheels excite only pitch.
9. **Why does a faster hit push harder but heave the body less?** The wheel has to rise the same 8 cm in less time, so the tire is squeezed more. That push is over sooner, before the body can follow. It holds from 5 to 20 m/s for this bump; heave hardly changes from 15 to 25 m/s. Pitch does not follow it: it is largest near 10 m/s (with the 20 kg wheels of the first version it fell from 5 m/s on). Above 10 m/s both get smaller. Whether something breaks is not modeled, only the force.
10. **Which pitch inertia do panels 2 and 3 use?** The estimate, 0.70 x mass x a x b. Sean (T030): the measured pitch inertias of production cars lie close to mass x a x b. If so, the estimate is low; it is checked when those data are added (W192).
11. **How does it keep real time?** The drawing is moved from frame to frame, not made anew (`fcn_VD_demoPanels`, field `InPlace`). On a slow computer frames are left out, so the motion never falls behind.

**Left out on purpose:** braking and accelerating, roll and the other side of the car, and the push along the road that a tire feels at an edge.

## Try this
- Set `inertiaFactors = [0.7 1 1.4];`: smaller differences, and the rear moves less.
- Set `bumpSpeeds = [2 10 20];`: at 2 m/s the wheels climb the bump one after the other, and panel 3 shows the largest pitch and the smallest force of all.
- Set `waveFrequency = 0.5;`: slow waves; the body then follows the wheels closely.

A changed setting makes the demo compute its runs again, about 10 s, and rewrites `Data/demoData_halfCarPitch.mat`. Set it back afterward.

## Where it is tested
The model: `script_test_fcn_VD_suspensionHalfCarPitch` (each end against the quarter-car at inertia mass x a x b, waves against the exact steady solution, the step size on the rubber stops) and `script_test_fcn_VD_suspensionHalfCarDerivatives` (against the equations by hand, and in the air). The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20031. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, the axes' units are in square brackets, and the summary names the panels. The pictures are redrawn; no result has changed.
- 2027-01-01 01:18, Claude: the bump drives play three times instead of five, and the still panels 3 and 7 stay 3 seconds instead of 14; pause to read them (Sean, L044).
- 2026-12-31 07:46, Claude: panel 6 no longer says that each suspension can be designed on its own, which it does not show (Q436 A, L042). Sean approved the demo with the 39 kg wheels (T032, D356).
- 2026-12-30 16:33, Claude: panel 7 no longer speaks of damage, or of designing each suspension as a quarter-car, which no panel shows (Q435 A, L042). Waits for Sean's look (T032).
- 2026-12-30, Claude: wheels of 39 kg, not 20 (Q430 A, D348, W193). Panel 3 and the summary no longer say that a faster hit makes the car pitch less: with the heavier wheel, pitch is largest near 10 m/s. Waits for Sean's look (T032).
- 2026-12-29 22:27, Sean: approved (T030b, D343).
- 2026-12-29, Claude: reworked from Sean's notes (T030, D342): the model is named, real time, panel 3 with forces over distance, panel 4 in rows, panel 5 with three inertias laid over each other, panel 6 with mass x a x b, new panel 7.
- 2026-12-29, Claude: first write (W187; Q423, Q424, D341).
