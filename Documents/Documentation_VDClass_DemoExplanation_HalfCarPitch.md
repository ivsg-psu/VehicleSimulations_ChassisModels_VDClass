# Demo: a half-car, front and rear wheel, heave and pitch

*`DemoScripts/script_demo_VD_halfCarPitch.m` (menu: "A half-car: front and rear wheel, heave and pitch"); it shows `fcn_VD_suspensionHalfCarPitch`, beside `fcn_VD_suspensionQuarterCarFlexibleTire` in panel 6, and draws the car with `fcn_VD_plotVehicleStickFigureSide` (W187, D341). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The model and what follows it: `Documentation_VDClass_SuspensionModels.md`, section 2.1.*

**Status:** 2026-12-29, Sean Brennan (drafted with Claude). New; waits for Sean's look (T030).

## Review now
- T030: play it, `script_demo_VD_halfCarPitch`.
- Q425: panel 4's four waves (design question 4 below).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_halfCarPitch
```
To open it at panel 4:
```matlab
demoStartPanel = 4; script_demo_VD_halfCarPitch
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The parts, on a level road: half the body on its front and rear wheel. First heave, then pitch. The white dot is the center of mass | Two motions, where the quarter-car had one. In heave both springs change alike; in pitch one gets shorter as the other gets longer |
| 2 of 6, 5 times slower than real | A speed bump, 8 cm high and 1 m long, at 10 m/s. Below: heave and pitch | The nose goes up first. The rear wheel meets the bump 0.27 s later, and the nose dips more than it rose, since the front is already coming down as the rear goes up |
| 3 of 6 | The same bump at 5, 10 and 20 m/s: the car at its largest pitch, and heave and pitch over time | The pitch gets smaller with speed: 1.7, 1.6 and 1.1 degrees. At 5 m/s heave has two separate peaks, one per axle; at 20 m/s they melt into one |
| 4 of 6, slowly | Waves with 1, 1.5, 2 and 2.5 of them between the wheels. The speeds are chosen so that 1.6 waves pass each wheel per second in all four. Below: how large heave and pitch get, for these four (dots) and for all in between | Whole numbers of waves put both wheels at the same height: the car heaves 3.2 cm each way and hardly pitches. Halves put one wheel up as the other is down: it pitches 1.4 degrees and heaves little. The curves repeat with every added wave |
| 5 of 6, 5 times slower than real | Two cars at 5 m/s that differ only in pitch inertia. Below: the body above the front and above the rear axle | With inertia mass x a x b, the rear stands still until its own wheel reaches the bump. With twice that inertia, it goes up and down with the front, by up to 18 mm |
| 6 of 6, 5 times slower than real | This car, whose inertia is 0.70 x mass x a x b, with a square where the body of a separate quarter-car would be above each wheel | The rear now moves the other way than the front at first: down. The body gets up to 9 mm (front) and 12 mm (rear) away from the quarter-cars |

![Panel 2 as the nose is lowest: the bump is just behind the rear wheel, the rear of the car is up and the nose down. Below left, heave with two peaks; below right, pitch, first nose up, then further nose down.](../Images/DemoExplanation_HalfCarPitch_bump.png)

![Panel 4: four cars on waves. With 1 and 2 waves between the wheels, both wheels are at the same height; with 1.5 and 2.5, one is on a top and the other in a dip. Below, heave is largest at 1, 2 and 3 waves and pitch at 0.5, 1.5 and 2.5.](../Images/DemoExplanation_HalfCarPitch_waves.png)

![Panel 5 at its end: two cars side by side. Below right, the height of the body above the rear axle: flat until the rear tire is at the bump with inertia mass x a x b, but up and down before that with twice the inertia.](../Images/DemoExplanation_HalfCarPitch_inertia.png)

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
4. **Why are the waves counted between the wheels (Q425)?** Sean asked for waves of L, 1.5 L, 2 L and 2.5 L, with L the wheelbase, to show in step and out of step, and that it repeats. Wave lengths of L and 2 L are in step and out of step, but 1.5 L and 2.5 L are in between, and nothing repeats: a wave longer than 2 L never puts the wheels in step again. With 1, 1.5, 2 and 2.5 **waves in one wheelbase** it does what was asked, so the panel shows that: wave lengths of 2.7, 1.8, 1.35 and 1.08 m.
5. **Why the same number of waves per second in panel 4?** So that only the distance between the wheels matters. At one speed, shorter waves would also shake the car faster, and it would follow them less.
6. **How does the tire meet the road?** With one point on a road that a circle of the tire's size has smoothed (D337).
7. **Why is the motion drawn twice as large?** Pitch of one or two degrees is hard to see. The road is drawn with the same factor. The numbers and curves are not enlarged.

**Left out on purpose:** braking and accelerating, roll and the other side of the car, and the push along the road that a tire feels at an edge.

## Try this
- Set `pitchInertia = 1067;`: in panel 6 the car's curves lie on the quarter-cars'.
- Set `bumpSpeeds = [2 10 20];`: at 2 m/s the wheels climb the bump one after the other, and panel 3 shows the largest pitch of all.
- Set `waveFrequency = 0.5;`: slow waves; the body then follows the wheels closely.

A changed setting makes the demo compute its runs again, about 20 s, and rewrites `Data/demoData_halfCarPitch.mat`. Set it back afterward.

## Where it is tested
The model: `script_test_fcn_VD_suspensionHalfCarPitch` (each end against the quarter-car at inertia mass x a x b, waves against the exact steady solution, the step size on the rubber stops) and `script_test_fcn_VD_suspensionHalfCarDerivatives` (against the equations by hand, and in the air). The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20031. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2026-12-29, Claude: first write (W187; Q423, Q424, D341).
