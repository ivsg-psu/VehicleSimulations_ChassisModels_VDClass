# Demo: what the height of the roll axis does, in turns and over a bump

*`DemoScripts/script_demo_VD_rollAxis.m` (menu: "What the height of the roll axis does, in turns and over a bump"); it shows `fcn_VD_dt14dofRK4` with the option `RollCenterHeights` of `fcn_VD_dt14dofParameters`, and draws the car with `fcn_VD_plotVehicleStickFigureRear` (W197). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The model: `Documentation_VDClass_FourWheelSuspension.md`, section 3.6. Its companion, with the same turns and the same bump: `Documentation_VD_DemoExplanation_antiRollBar.md`. The suspension's arms in pitch: `Documentation_VD_DemoExplanation_swingArmPitch.md`.*

**Status:** 2027-01-01, Sean Brennan (drafted with Claude). Built after two rounds of mock-ups, the second approved (T040b, D370); approved on 2027-01-01 (T042, D371).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_rollAxis
```
To open it at a panel, give its name, or its number (1 opens 1a):
```matlab
demoStartPanel = '1b'; script_demo_VD_rollAxis
```
Each animation plays once, in real time, and a still panel stays 3 seconds. To read a panel in detail, pause (space bar).

## Panel by panel
Units: speeds in m/s, distances in m, angles in degrees (deg), turning in degrees per second (deg/s), forces in kN and accelerations in g (9.81 m/s^2), as in the figure.

### Panel 1: the roll center, the roll axis and the lever
![Step a: two axles, with the roll center on the road and 0.2 m up, and the lines along which the side forces reach the body](../Images/DemoExplanation_rollAxis_panel01a.png)
![Step b: the roll axis joins both roll centers; the lever from it to the center of mass is 0.54 or 0.34 m](../Images/DemoExplanation_rollAxis_panel01b.png)

### Panel 2: steady turn, the lean at three heights
![Lean of 2.8, 2.3 and 1.9 degrees, of which 0.3 are the tires; all three cars turn alike](../Images/DemoExplanation_rollAxis_panel02.png)

The lever is 37% shorter with the axis 0.2 m up, and the lean 32% less. The difference has two parts: the tires' 0.3 degrees, which the axis hardly changes, and the weight of the leaning body, which pulls it further over whatever the axis does.

### Panel 3: steady turn, one axle only
![Raised in front the car turns less, raised at the rear it turns more](../Images/DemoExplanation_rollAxis_panel03.png)

It is the same effect as an anti-roll bar at one axle (panel 4 of that demo), but smaller here: 12.1 and 12.9 degrees per second, against 11.8 and 17.4 with bars as stiff as a spring.

### Panel 4: bump under the right wheels
![The bars roll the car a little more; the high axis pushes the tires sideways](../Images/DemoExplanation_rollAxis_panel04.png)

**A correction.** On 2026-12-31 at 9:38 AM Claude expected "almost no effect" of a high roll center on a one-sided bump. That holds for the lean only. A wheel that swings about a high center also moves sideways as it goes up, and the tire resists: up to 1.6 kN of side force instead of 0.6. So a high axis has a cost, and the demo shows it.

### Panel 5: main points
![Four main points with their numbers](../Images/DemoExplanation_rollAxis_panel05.png)

## The idea
With an axle's roll center at the height `h`, its arms push the body up by `-(h/y) Y` at each wheel: `Y` is the tire's force to the car's left, `y` the wheel's place to the left. The outer wheel's arm pushes up, the inner one's pulls down, so the springs hold less of the lean. The same arms move the tire sideways as its wheel goes up and down. Both follow from one fact: the arms only pass forces on, and do no work.

As a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
car = fcn_VD_dt14dofParameters(vehicleParameters, RollCenterHeights=[0.1 0.2]);               % m, [front rear]
steering = [0 0 0; 1 0 0; 1.2 2*pi/180 0; 5 2*pi/180 0];                                       % [t steering torque]
[states, t] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 5], steering, car, SpeedToHold=20, FigNum=1);
```

## Design questions and choices
1. **Why these heights?** 0, 0.1 and 0.2 m show the effect; they are not the Prius' own, which are not known.
2. **Why a car with bars in panel 4?** Both lean the car less in a turn, so the question is what each costs. Its bars, a quarter as stiff as a spring, leave the same 1.9 degrees.
3. **Why is the lean drawn four times larger in panel 2, and the bump twice?** At twice, the three leaning cars lie too close together to tell apart.
4. **How far can the numbers be trusted?** **Weakest point: the heights stay fixed** while the suspension moves. A real roll center moves as the car leans. Nothing was compared with a measured car. Compared with Sean's lesson 37 on roll centers, the demo agrees on what a roll center is (a side force there leans the body without loading the springs), on the axis through the front and rear centers, and on the arms' push up or down. The lesson adds that the center moves as the body rolls, which this model leaves out.

**Left out on purpose:** how the arms' layout sets the roll center's height.

## Try this
- Set `axisHeights = [0 0.27 0.54];`: how much does the body still lean with the axis as high as the center of mass? (The car with bars then no longer leans alike; `barFactor` is for that.)
- Set `bumpSpeed = 5;`: how large is the side force now?

A changed setting makes the demo compute its runs again, about half a minute, and rewrites `Data/demoData_rollAxis.mat`. Set it back afterward.

## Where it is tested
The arms' push and the sideways motion do no work: `script_test_fcn_VD_dt14dofDerivatives`, TEST case 20010. The lean in a steady turn against a calculation by hand: `script_test_fcn_VD_dt14dofRK4`, TEST case 20012. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20036.

## Tests for the user
(none)

## Open questions
(none)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the axes' units are in square brackets. The pictures are redrawn; no result has changed.
- 2027-01-01 9:26 PM, Sean: Q445 (may Claude read the lecture slides of lesson 37, to check this demo against them?) A, yes, read only (D387). Done the same evening: question 4 above has the result.
- 2027-01-01 03:10, Sean approved the demo (T042, D371).
- 2027-01-01 03:03, Claude: built (W197, D370), from the second mock-up. The lean in panel 2 is drawn four times larger, not twice. The 0.4 degrees that the trial leaned more than the first hand formula are traced: that formula had no tires; with them, and the weight of the leaning body, it agrees within 2%.
- 2027-01-01 02:29, Claude: second mock-up, after the rules of D364: panel 1 in two steps, the colored lines explained, headings, axis labels, the tires' part in gray, and only points that a plot shows.
- 2026-12-31 21:05, Claude: this page, split from `Documentation_VDClass_Review_SuspensionDemos.md` at Sean's request (D363).
- 2026-12-31 11:20, Claude: first version (D360).
