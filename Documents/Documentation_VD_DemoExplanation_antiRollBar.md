# Demo: what anti-roll bars do, in turns and over a bump

*`DemoScripts/script_demo_VD_antiRollBar.m` (menu: "What anti-roll bars do, in turns and over a bump"); it shows `fcn_VD_dt14dofRK4` with the option `AntiRollStiffnesses` of `fcn_VD_dt14dofParameters`, and draws the car with `fcn_VD_plotVehicleStickFigureRear` (W196). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The model: `Documentation_VDClass_FourWheelSuspension.md`. The same car without bars: `Documentation_VD_DemoExplanation_dt14dofSuspension.md`.*

**Status:** 2026-12-31, Sean Brennan (drafted with Claude). Approved on 2027-01-01 (T036, D370).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_antiRollBar
```
To open it at panel 4:
```matlab
demoStartPanel = 4; script_demo_VD_antiRollBar
```
All animations play in real time. The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed: the minus sign gives slow motion, down to a quarter of real time.

## Panel by panel
Units: speeds in m/s, distances in m, angles in degrees (deg), turning in degrees per second (deg/s), forces in kN and accelerations in g (9.81 m/s^2), as in the figure.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The bar on the car, seen from the rear, in three motions one after the other. The arrows are the bar's push on the body | Both sides alike: the bar stays gray and does nothing. The body leans: the bar twists and pushes it back. One wheel goes up: the bar pushes the body up there too, and so leans it |
| 2 of 6 | A steady turn to the left at 20 m/s, 2 degrees of steering: three cars on top of each other, without bars, and with bars half as stiff and as stiff as a spring | The lean falls from 2.8 to 1.5 and 1.1 degrees. The acceleration to the left is the same, 0.32 g |
| 3 of 6 | Steering from side to side, growing to 8 degrees | The lean falls from 5.6 to 2.9 and 2.2 degrees. The lightest tire keeps 1.2, 1.3 and 1.3 kN: the bars change the lean much more than the loads |
| 4 of 6 | A sharper turn, 3 degrees, seen from above: no bar, a bar only in front, a bar only at the rear. Below: how much load has moved to the outer wheel, at each axle | The bar moves more load at its own axle, and less moves at the other. With the bar in front the car turns less (11.8 degrees per second instead of 12.4), at the rear more (17.4) |
| 5 of 6 | A bump, 8 cm high and 1 m long, under the right wheels at 10 m/s | Now the bars roll the car more: 1.5 and 1.6 degrees instead of 1.3 |
| 6 of 6 | The main points, with their numbers | Each one was shown in a panel before it |

![Panel 1: the car from the rear, leaning to its right. The red bar between the wheels is twisted; an arrow up at the right and one down at the left show its push on the body.](../Images/DemoExplanation_antiRollBar_bar.png)

![Panel 2: three outlines of the leaning body; the green one, without bars, leans most. Below, three roll curves that settle at 2.8, 1.5 and 1.1 degrees, and three curves of the acceleration that lie on top of each other.](../Images/DemoExplanation_antiRollBar_turn.png)

![Panel 4: three paths from above; the car with a bar only at the rear turns tightest. Below, the load moved to the outer wheel: at the front axle most with the front bar, at the rear axle most with the rear bar.](../Images/DemoExplanation_antiRollBar_oneAxle.png)

## The idea
A bar joins the two wheels of an axle. Its force on each side of the body is

    stiffness x (how much longer the other side's spring is than its own)

The two forces are opposite, so they turn the body and never lift it. When both sides move alike they are 0.

**Why does one bar change the turn?** In a steady turn the load that moves from the inner to the outer wheels is set, all in all, by the car's height, track and acceleration. The bars only decide how much of it moves at which axle. In panel 4, with a bar only at the rear, the inner rear tire keeps 0.8 kN and already uses all of its grip. The rear axle then has to slide more to hold its share: its slip angle grows from 3.1 to 7.3 degrees. The tail moves out, and the car turns tighter.

As a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
steering = [0 0 0; 1 0 0; 1.2 2*pi/180 0; 5 2*pi/180 0];                                       % [t steering torque]
car = fcn_VD_dt14dofParameters(vehicleParameters, AntiRollStiffnesses=[30000 20000]);          % N/m, [front rear]
[states, t] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 5], steering, car, SpeedToHold=20, FigNum=1);
```

## Design questions and choices
1. **Why a demo of its own?** Sean (T034, D357): the roll demo should keep the same parts throughout, "without one panel effectively adding something suddenly". Its panel about the bar moved here, and is run again with the four-wheel car.
2. **Which panels?** Six (Q438 A). Panel 4 was Claude's suggestion.
3. **How stiff are the bars?** Half as stiff and as stiff as one spring at the same axle (32.8 kN/m in front, 21.5 at the rear). These are choices that show the effect, not the Prius' own bars, which were not looked up.
4. **Why is the turn in panel 4 sharper?** At 2 degrees the difference is there but small: 8.8, 9.0 and 9.3 degrees per second. At 3 degrees the inner rear tire reaches the end of its grip, and the difference is easy to see.
5. **How far can the numbers be trusted?** The model's suspension pushes at the height of the ground, which puts its roll axis there. All of the lean then works on the springs and bars. A car with a higher roll axis leans less without a bar, and its bar has less to do. No measured car was compared.
6. **Why does the rolling half-car of the other demo roll more on its bump (2.0 to 2.7 degrees)?** Two things differ. The half-car has one wheel per side, so the bump lifts all of that side at once; here the front and the rear wheel meet it 0.27 s apart. And the half-car of that panel had another roll inertia. How much each of the two counts was not measured.
7. **Which colors?** Each car is known by its bars. The car without bars is green in all panels.

**Left out on purpose:** the bar's own mass, the length of its arms, and bars chosen for a real car.

## Try this
- Set `axleSteering = 2;`: the three paths of panel 4 lie much closer together.
- Set `barFactors = [0 1 3];`: how much less does the third car lean than the second?

A changed setting makes the demo compute its runs again, about half a minute, and rewrites `Data/demoData_antiRollBar.mat`. Set it back afterward.

## Where it is tested
The bar's force: `script_test_fcn_VD_suspensionAntiRollForces`; in the four-wheel car: `script_test_fcn_VD_dt14dofDerivatives`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20034. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Tests for the user
(none)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, the axes' units are in square brackets, and the summary names the panels. The pictures are redrawn; no result has changed.
- 2027-01-01 01:18, Claude: every sequence plays once, and the still panel stays 3 seconds instead of 16 (Sean, L044).
- 2026-12-31 08:35, Claude: first write (W196, D357, Q438 A).
