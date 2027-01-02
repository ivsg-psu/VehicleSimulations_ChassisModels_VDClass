# Demo: a four-wheel car on its suspension, with 14 degrees of freedom

*`DemoScripts/script_demo_VD_dt14dofSuspension.m` (menu: "A four-wheel car on its suspension, with 14 degrees of freedom"); it shows `fcn_VD_dt14dofRK4` and draws the car with `fcn_VD_plotVehicleStickFigureSide`, `...Rear` and `fcn_VD_plotVehicleStickFigure` (W156). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The model, with its free body diagrams and equations: `Documentation_VDClass_FourWheelSuspension.md`. The same car seen from one side at a time: `Documentation_VD_DemoExplanation_halfCarPitch.md` and `Documentation_VD_DemoExplanation_halfCarRoll.md`.*

**Status:** 2026-12-30, Sean Brennan (drafted with Claude). Changed after Sean's first look (T033, D351); approved on the second (T033b, D353).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_dt14dofSuspension
```
To open it at panel 5:
```matlab
demoStartPanel = 5; script_demo_VD_dt14dofSuspension
```
All animations play in real time. The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed: the minus sign gives slow motion, down to a quarter of real time.

## Panel by panel
Units: speeds in m/s, distances in m, small motions in cm, angles in degrees (deg), forces in kN and accelerations in g (9.81 m/s^2), as in the figure.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The model from its side, from the rear and from above, in its motions one after the other | 14 degrees of freedom: 3 along the ground and 4 wheel spins, as in dt7dof; new are heave, roll and pitch of the body, and each wheel up and down. It is a 21st-order model, or 24th order if its body-fixed velocities are also integrated to global coordinates (X, Y and heading) |
| 2 of 7 | A bump, 8 cm high and 1 m long, under the right wheels at 5 m/s. Below: how much longer than at rest the two right springs are, then heave, roll and pitch. Gray: a wheel is on the bump | The front spring is pressed first, by 5.2 cm; 0.54 s later (the wheelbase at 5 m/s) the rear one, by 6.2 cm. The nose goes up at the first and down at the second; both times the right side goes up |
| 3 of 7 | Four roads with waves of 2 cm, 1.6 per second under each wheel, on a car with its center of mass midway between the axles. Right: how far heave, roll and pitch each move the body at a corner, and the spring there | Each road makes one motion: heave 3.3 cm, roll 2.4 cm, pitch 3.1 cm. In the last one, warp, the body stands still and the springs work by 1.8 cm |
| 4 of 7 | Rough ground, 3 cm RMS, at 8 m/s: the loads on the four tires, and the body | Every wheel meets another height. The loads swing between 0.8 and 6.5 kN; none reaches 0 |
| 5 of 7 | Steering on a flat road at 20 m/s, from the front and from above: 2 degrees to the right, 2 to the left, then from side to side, growing to 8 degrees. True size, but for the steering angles, drawn 6 times larger in both views | In a steady turn (0.3 g) the car leans 2.8 degrees to the outside, in the last swings 5.6. No wheel lifts: the lightest tire keeps 1.2 kN |
| 6 of 7 | The same steering, beside the same car with its center of mass twice as high. A tire in the air is red | Now the inner wheels lift, by up to 8 cm, a little after the steering reverses |
| 7 of 7 | The main points, with their numbers | Each one was shown in a panel before it |

![Panel 3: four rows, each with the car from its side and from the rear, and four curves. In the first row only heave is a wave, in the second only roll, in the third only pitch; in the fourth all three are flat and only the spring moves.](../Images/DemoExplanation_dt14dofSuspension_waves.png)

![Panel 5 near its end: the car from the front, leaning, and from above with its front wheels steered. Below, steering and roll as growing waves, and the loads on the four tires, all above 0.](../Images/DemoExplanation_dt14dofSuspension_steering.png)

![Panel 6: the Prius beside a car with its center of mass at 1.10 m, whose front left wheel is off the ground and red. Below, the loads of the second car reach 0.](../Images/DemoExplanation_dt14dofSuspension_tallCar.png)

## The idea
Each tire's load comes from its spring and from the road, at every instant. dt7dof has a formula in its place, which moves load at once and knows no bump. In a steady turn the two agree, but for the lean: a leaning body's weight moves outward too.

The car's axes turn with it, so its acceleration sideways is `dV/dt + r U`. The same term rolls the body: in a steady turn `dV/dt` is 0, and `r U` alone leans the car.

As a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
steering = [0 0 0; 1 0 0; 1.2 2*pi/180 0; 5 2*pi/180 0];                                                    % [t steering torque]
[states, t] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 5], steering, vehicleParameters, SpeedToHold=20, FigNum=1);
```

## Design questions and choices
1. **Which panels?** Sean's five (Q429 B, D346). Panel 6 was added since the answer to his question, "does a wheel lift when the steering reverses?", is no for this car; the page of the model had planned a car with a higher center of mass for that case.
2. **Can the "no" be trusted?** It holds for this model at a friction of 0.75, and in trials also at 0.9 and with steering at 0.8 and 1.2 swings per second, which loads the tires less. The model's main assumption, that the suspension's arms push at the height of the ground, puts the roll axis on the ground. A car whose roll axis is higher leans less, one whose axis is lower leans more (Sean, D351). No measured Prius was compared, so the "no" is about this model.
3. **How high must the center of mass be?** With this steering, lift starts at about 0.95 m; it is too small to see until about 1.05 m. 1.10 m was chosen for the picture, not as a real vehicle. Its roll inertia was left as it is, which a real tall car would not have.
4. **Why another car in panel 3?** On the Prius, whose center of mass is nearer to the front axle, waves that lift all wheels alike also pitch it a little. Midway between the axles the motions separate.
5. **What holds the speed?** A small torque on the front wheels, since steering slows the car. The model can also brake and accelerate; the demo does not look at it, since the suspension's arms add an effect of their own there, which is studied later (D341, D351).
6. **Why from the front in panel 5?** So the wheels' steering shows (Sean). A steered wheel is drawn wider, as its side comes into view, with its rim on the side that faces the reader: that side tells right from left. The car's left is then at the right of the picture. At true size 2 degrees cannot be seen, and with 3 times the angle from above Sean "had to watch several times to notice the angles"; now both views draw 6 times the angle (T033). Panel 6 does the same.
7. **Which colors?** Heave, roll and pitch as in the half-car demos. Left tires are teal, right ones gray, the front ones darker.

**Left out on purpose:** the suspension's arms, anti-roll bars (the model has them, off by default; `script_demo_VD_antiRollBar` shows them), braking, and dt7dof beside it.

## Try this
- Set `friction = 0.9;`: the last swings lean the cars more.
- Set `tallHeight = 0.85;`: panel 6 then says that its wheels stay on the ground too.

A changed setting makes the demo compute its runs again, about 1 min, and rewrites `Data/demoData_dt14dofSuspension.mat`. Set it back afterward.

## Where it is tested
The model: `script_test_fcn_VD_dt14dofDerivatives` and `script_test_fcn_VD_dt14dofRK4`; the page of the model lists what they compare with. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20033. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, the axes' units are in square brackets, and the summary names the panels. The pictures are redrawn; no result has changed.
- 2027-01-01 01:18, Claude: the bump plays three times instead of four, and the still panel stays 3 seconds instead of 16 (Sean, L044).
- 2026-12-30 15:03, Claude: Sean's first look (T033, D351). Steering is drawn 6 times larger in panels 5 and 6, from the front too, with the rim. Panel 7 no longer speaks of what is missing; its last point is now the wheel lift with a raised center of mass. Two statements were wrong or unsupported and are out here too: that a real car leans less, and that braking and accelerating must wait for the arms.
- 2026-12-30, Claude: first write (W156; Q429 B).
