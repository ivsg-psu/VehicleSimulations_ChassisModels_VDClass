# Demo: a half-car with 4 degrees of freedom: heave, roll, two wheels

*`DemoScripts/script_demo_VD_halfCarRoll.m` (menu: "A half-car with 4 degrees of freedom: heave, roll, two wheels"); it shows `fcn_VD_suspensionHalfCarRoll` and draws the car with `fcn_VD_plotVehicleStickFigureRear` (W191). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The model: `Documentation_VDClass_SuspensionModels.md`, section 2.2. The same car from its side: `Documentation_VDClass_DemoExplanation_HalfCarPitch.md`.*

**Status:** 2026-12-29, Sean Brennan (drafted with Claude). Approved (T031, D345), then a sentence taken out of panel 6 and of panel 5, and approved again on 2026-12-31 (T034, D357). Panel 5 is to move to a demo of its own (W196).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_halfCarRoll
```
To open it at panel 4:
```matlab
demoStartPanel = 4; script_demo_VD_halfCarRoll
```
All animations play in real time. The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed: the minus sign gives slow motion, down to a quarter of real time.

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The model, seen from the rear on a level road, in its four motions one after the other: body heave, body roll, left wheel, right wheel | 4 degrees of freedom and 8 states, as in the half-car that pitches. Only the view differs: left and right instead of front and rear |
| 2 of 6 | A bump, 8 cm high and 1 m long, under the right wheel only, at 10 m/s. Right: the force on each tire. Below: heave and roll, over the distance. Gray: the wheel is on the bump | The body heaves and rolls at once, up to 3.2 degrees, right side up. The right tire pushes with up to 10.9 kN, where it carries 3.4 kN at rest, and then leaves the ground (0 kN). The left tire's force changes too, although its road is level |
| 3 of 6 | Waves on both sides alike, on alternating sides, and on the right side only: the car at left, its heave and roll at right. 1.6 waves pass each wheel per second | Alike: only heave, 3.3 cm each way. Alternating: only roll, 2.1 degrees each way. One side: both, each half as much |
| 4 of 6 | Three cars over the bump at the right, on top of each other, that differ only in roll inertia. Their motion is drawn 3 times larger. Below: the body above the left and above the right wheel | With inertia mass x (half track)², the left side stands still. With half of that it first goes down, with twice that up, by up to 17 and 11 mm |
| 5 of 6 | The green car of panel 4, without an anti-roll bar, and with bars half as stiff and as stiff as one of its springs | The bar joins the two sides: the left side now moves up to 11 and 20 mm. The car rolls more, not less: 2.4 and 2.7 degrees instead of 2.0 |
| 6 of 6 | The main points, with their numbers | |

![Panel 3: three rows, each a car on waves and its heave and roll over 5 s. Alike on both sides, heave is a wave and roll a flat line; alternating, the other way around; at the right side only, both are waves, half as high.](../Images/DemoExplanation_HalfCarRoll_waves.png)

![Panel 4 with the right wheel just past the bump: three outlines of the body. Below left, the height above the left wheel: flat only with inertia mass x (half track) squared.](../Images/DemoExplanation_HalfCarRoll_inertia.png)

![Panel 5: three outlines of the body. Below left, the height above the left wheel: flat without a bar, up and down with one, more so for the stiffer bar.](../Images/DemoExplanation_HalfCarRoll_bar.png)

## The idea
The equations are those of the half-car that pitches, with half the track h in place of the distances to the axles.

    height of the body above the left wheel = z + h x roll;   above the right wheel = z - h x roll
    half the body's mass  x its acceleration      = left force + right force - weight
    half the roll inertia x its roll acceleration = h x (left force - right force)

with roll positive right side down. A push at the right moves the left side by F x (1/m - h²/I), which is 0 when I = m x h².

**The anti-roll bar** adds a force at each side: its stiffness times how much longer the other side's spring is than its own. The two forces are opposite, so they turn the body and never lift it. When both sides move alike the bar does nothing.

As a student would type it:
```matlab
road = [0 0 0; 3 0 0; 3.5 0 0.05; 4 0 0; 50 0 0];                      % [station, height at the left, height at the right]
times = (0:0.005:3)';
[states, results] = fcn_VD_suspensionHalfCarRoll(road, 10, times, FigNum=1);          % 10 m/s
fcn_VD_suspensionHalfCarRoll(road, 10, times, AntiRollStiffness=15000, FigNum=2);     % with an anti-roll bar, N/m
```

## Design questions and choices
1. **Where do the numbers come from?** The track, 1.52 m, is the 2013 Prius', from its vehicle file. So is the whole car's roll inertia, 350 kg m²; half of it, reduced by the body's share of the mass, gives 155 for half the body: an estimate. It is 0.44 x mass x (half track)². The body's mass is that of the half-car that pitches.
2. **Which half of the car is it?** Half of the body's mass on one left and one right wheel, as if front and rear were alike. The half-car that pitches has the same mass, so the two can be compared.
3. **Why no cornering?** In a corner the tires push sideways, and how much of that push rolls the body depends on the suspension's arms (the roll center). This model has none, as the half-car that pitches has no pivot arms for braking (D341).
4. **Then why an anti-roll bar?** Sean (Q427 A): as an option that is off by default, so the four-wheel car can use it. Here it shows only what it costs: a bump on one side is felt on both.
5. **Why does the car roll more with a bar on a one-sided bump?** The bar pushes the body up at the bump and pulls it down at the other side: both turn it the same way.
6. **Why seen from the rear?** Left is then at the left, as for the driver.
7. **Which colors?** Green is the good case (Sean, D342): the car whose sides do not feel each other. It is the same car in panels 4 and 5.

**Left out on purpose:** cornering, the slope across the road under one tire, and front and rear axles that differ.

## Try this
- Set `rollInertia = 353.5;` (mass x (half track)²): in panel 2 the left tire's force no longer changes.
- Set `inertiaFactors = [0.7 1 1.4];`: smaller differences, and the left side moves less.

A changed setting makes the demo compute its runs again, about 10 s, and rewrites `Data/demoData_halfCarRoll.mat`. Set it back afterward.

## Where it is tested
The model: `script_test_fcn_VD_suspensionHalfCarRoll` (each side against the quarter-car, waves against the exact steady solution with a bar, left and right swapped, the step size on the rubber stops). The drawing: `script_test_fcn_VD_plotVehicleStickFigureRear`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20032. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2026-12-31 07:46, Claude: panel 5 no longer speaks of corners either (Q436 A, L042). Sean approved the demo (T034, D357), and asked that the anti-roll bar move to its own demo with dt14dof, so that this one keeps the same parts throughout (W196).
- 2026-12-30 16:33, Claude: panel 6 no longer says what an anti-roll bar is for in a corner, which no panel shows (Q435 A, L042). Waits for Sean's look (T034).
- 2026-12-30, Claude: wheels of 39 kg, not 20 (Q430 A, D348, W193): new numbers, the same statements.
- 2026-12-29 23:27, Sean: approved (T031, D345).
- 2026-12-29, Claude: first write (W191; Q427 A, Q428 A).
