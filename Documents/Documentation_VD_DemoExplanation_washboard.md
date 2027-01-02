# Demo: a washboard road: a smoother ride, and less steering

*`DemoScripts/script_demo_VD_washboard.m` (menu: "A washboard road: a smoother ride, and less steering"); it shows `fcn_VD_dt14dofRK4`, the four-wheel car on its suspension, with the options `TireRelaxationLength` and `SteeringController`, on the road `washboard` of `fcn_VD_fillStandardRoadSurface` (W194, D356). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The model: `Documentation_VDClass_FourWheelSuspension.md`, section 3.7 for the tires.*

**Status:** 2027-01-02, Sean Brennan (drafted with Claude). Built after two rounds of mock-ups, the second approved (Q479, Q480). The demo itself waits for Sean's look.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_washboard
```
To open it at a panel, give its number:
```matlab
demoStartPanel = 4; script_demo_VD_washboard
```
Each animation plays once, and a still panel stays 3 seconds. To read a panel in detail, pause (space bar).

## Panel by panel
Units: speeds in m/s, times in s, distances in m or cm, loads in kN, sideways accelerations in m/s^2 and angles in degrees (deg), as in the figure.

### Panel 1: what's a good strategy to drive on gravel roads with washboards?
![The car from its side on a road with waves of 0.8 m; below, the height of the road over three waves](../Images/DemoExplanation_washboard_panel1.png)

### Panel 2: does driving faster result in less bounce on the driver's body?
![Top: road, front wheel and body over three waves, at 5 and at 30 m/s. Bottom: how far they move up and down, against speed](../Images/DemoExplanation_washboard_panel2.png)

Notice that the dots at the right run over the waves six times while those at the left do so once.

### Panel 3: if the body bounces less, where does the bouncing go?
![Left: the largest load on a front and a rear tire against speed. Right: the share of time each is in the air](../Images/DemoExplanation_washboard_panel3.png)

Near 10 m/s the waves pass 12 times a second, as fast as a wheel bounces on its tire. Much faster, the wheel hardly moves and the crests hit it from below.

### Panel 4: does bouncing due to washboard affect the steering required?
![From above: two curved roads with a car on each. The one on the washboard has left the road, with 18 deg of steering](../Images/DemoExplanation_washboard_panel4.png)

Notice the front wheels in the close-up: they point into the curve, and the car goes straight on. "Off the road" means 1.5 m off the middle of a road 5 m wide: the car's side is then about at the edge.

### Panel 5: how fast can the car take the curve, and does going even faster help?
![Left: steering in the 100 m curve against speed, up to the last speed at which the car holds it. Right: the hardest turn at 10, 20 and 35 m/s](../Images/DemoExplanation_washboard_panel5.png)

Notice that in a gentle turn the washboard needs a little **less** steering, not more. Panel 6 has the reason.

### Panel 6: why does the steering stop working, and does the car oversteer?
![Left: slip angles against sideways acceleration on both roads. Right: front less rear slip angle; above zero the car understeers](../Images/DemoExplanation_washboard_panel6.png)

### Panel 7: a good strategy
![Five main points with their numbers](../Images/DemoExplanation_washboard_panel7.png)

## The idea
A tire's side force comes from sidewalls that are bent sideways, and they bend as the tire rolls. On a washboard each tire loses its load on every wave. Its side force is then gone, and after landing the tire must roll to build it up again, just until the next wave. So on average it gives about half of the side force it gives on a smooth road.

As a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
road = fcn_VD_fillStandardRoadSurface('washboard', ReferencePath=[0 0; 300 0], PatchStart=10, PatchLength=280);
steering = [0 0 0; 1 0 0; 1.2 2*pi/180 0; 5 2*pi/180 0];                                     % [t steering torque]
[states, t] = fcn_VD_dt14dofRK4([0 0 0 15 0 0], 0.01, [0 4], steering, vehicleParameters, RoadSurface=road, ...
    SpeedToHold=15, TireRelaxationLength="rollingRadius", FigNum=1);
```

## What a driver sees
Sean, 2027-01-01: "Sean's experience (quite a lot) with driving on washboards is that this is a very common problem and indeed limits the speed. Tires seem to loose steering capability in real life, when on washboards."

The demo agrees with this in kind. It is a driver's experience, not a measurement, and the model was not tuned toward it: the relaxation length is the library's default.

## Understeer or oversteer?
Steering = wheelbase/radius + front slip angle - rear slip angle. The car understeers while the front slip angle is the larger. The understeer gradient is how fast that difference grows, here between 0.4 and 1.5 m/s^2:

| Speed | Smooth road | Washboard |
|---|---|---|
| 7.5 m/s | 0.25 deg per m/s^2 | -0.28 |
| 10 m/s | 0.24 | -0.11 |
| 15 m/s | 0.24 | 0.16 |
| 20 m/s | 0.24 | 0.19 |
| 25 m/s | 0.24 | 0.19 |
| 30 m/s | 0.24 | 0.16 |
| 35 m/s | 0.24 | 0.17 |

- **On the smooth road the car understeers at every speed,** as passenger cars do.
- **On the washboard it understeers a little less from 15 m/s on.** At 7.5 and 10 m/s it is slightly on the oversteer side. That is why panel 6 says "at 20 m/s".
- **At the limit the front lets go first** from 15 m/s on, so the car goes straight on.

## What the time in the air depends on
All four tires have the same stiffness up and down (200 kN/m, an estimate), but a rear tire carries 2.8 kN and a front one 4.0 kN. So the rear tire is squeezed 1.4 cm at rest and the front one 2.0 cm, and waves of 2 cm lift the rear more easily. Sean chose to keep it so (Q480 A).

| Change, straight ahead at 10 m/s | Time in the air, front and rear |
|---|---|
| as in the demo | 24% and 40% |
| rear tires softer, in proportion to their load | 24% and 28% |
| all tires 150 kN/m | 0% and 31% |
| all tires 250 kN/m | 33% and 46% |
| wheels of 30 kg instead of 39 | 19% and 40% |
| center of mass midway between the axles | 33% and 33% |

With the softer rear tires the washboard adds understeer instead: 0.89 deg per m/s^2 at 20 m/s. The hardest turn is the same, 2.4 m/s^2.

## The relaxation lengths tried
The hardest turn on the washboard, in m/s^2, with half and twice the library's default of one rolling radius:

| Speed | No relaxation | 0.16 m | 0.32 m (used) | 0.63 m | Smooth road |
|---|---|---|---|---|---|
| 10 m/s | 4.5 | 3.1 | 2.4 | 1.5 | 4.6 |
| 20 m/s | 4.5 | 3.2 | 2.4 | 1.6 | 4.6 |
| 30 m/s | 4.6 | 3.2 | 2.5 | 1.6 | 4.6 |

Without relaxation the washboard takes almost nothing. With it the loss is about a third, a half or two thirds: that it is large is sure in this model, and how large depends on the length, which is an estimate.

## Design questions and choices
1. **Why waves of 0.8 m, 2 cm up and down?** They are the library's own washboard (Q477 A). Both, Hong and Kurtze, "Corrugation of Roads" ([arXiv cond-mat/0011510](https://arxiv.org/abs/cond-mat/0011510)), give 0.5 to 1 m and an amplitude up to 50 mm for dirt roads. Claude read this through an automatic summary of the paper. Within that range the choice is an estimate. So is the friction of gravel, 0.5 (Sean, D069).
2. **Why a curve of 100 m?** It is clearly curved in a picture, and both limits fall at speeds people drive on gravel.
3. **How is the hardest turn found?** In a curve that gets sharper, slowly enough for the car to follow. It is the largest sideways acceleration, averaged over about a second, before the front slip angle passes 20 deg.
4. **Why is the loss larger here than in the approved mock-up?** The mock-up gave 61 to 69% of the smooth road's hardest turn; the demo gives 50 to 53%. The mock-up took yaw rate times speed as the sideways acceleration. That is too large while the car slides more and more, as it does on the washboard; the demo takes the acceleration itself. The curve of panels 4 and 5 agrees: 14 instead of 20 m/s is half the sideways acceleration.
5. **Does the driver matter?** Both cars have the same one, the library's `lookAheadPID`, tuned on the smooth road. A better driver might hold the washboard's curve a little faster. Panel 5's right plot hardly depends on the driver.
6. **Is slow safe?** In a run of its own at 5 m/s, where no tire leaves the road when driving straight, the car turned as hard on the washboard as on the smooth road: 4.1 m/s^2 on both. There the steering's limit of 30 deg ends the turn, not the grip.

**Left out on purpose:** braking, and how the car behaves after it has left the road.

## What was checked
| Check | Result |
|---|---|
| The demo against the second mock-up | the same limits, 14 and 20 m/s; steering at 14 m/s 1.64 and 1.65 deg; time in the air and loads within 1.5 points and 0.1 kN. The hardest turn is corrected, see above |
| Steps of 1.67 ms, as in the demo's curves, against 1 ms | the same limits; steering within 0.003 deg where the car holds the curve; hardest turn within 0.8% |
| Steps of 1 ms against 0.5 ms, in the mock-up's curves | steering 1.650 and 1.651 deg at 14 m/s |
| The side force of an axle, from the loads of a straight drive alone, without a car that turns | 0.44 to 0.53 of friction times load at large slip angles, from 10 to 35 m/s: the same half |

**What is not verified:**
- Nothing is compared with a measured car, tire or road.
- The highest speed in the curve is known to 1 m/s: whole speeds were run.
- Waves of another length or height in the curves, and waves at an angle across the road.

**The weakest point:** how a tire gets its side force back after landing. Here one length serves for every load and slip angle, and the sidewalls spring back in no time. At large slip angles the force probably returns sooner than here, so the loss may be too large. How large it is, about half, is a model's answer with estimated tires.

## Try this
- Set `relaxationLength = 0.16;`: how fast can the car now take the curve?
- Set `waveHeight = 0.01;`: does a smaller washboard still throw the car off the road in panel 4?

A changed setting makes the demo compute its runs again, about 2 and a half minutes, and rewrites `Data/demoData_washboard.mat`. Set it back afterward.

## Where it is tested
The tires and the driver: `script_test_fcn_VD_dt14dofRK4`, TEST cases 20013 to 20015, and `script_test_fcn_VD_dt14dofDerivatives`, TEST case 20011. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20041.

## Tests for the user
- **T050** (2027-01-02): play the demo from the menu. Does it play well, and are its points clear?

## Open questions
(none)

## Change log
- 2027-01-02, Claude: built (W194, Q479 A), from the second mock-up (`Documentation_VDClass_Review_WashboardDemo.md`). New since then: the close-up of each car in panel 4, the moving dots in panel 2, and the corrected hardest turn (50 to 53% instead of 61 to 69%).
