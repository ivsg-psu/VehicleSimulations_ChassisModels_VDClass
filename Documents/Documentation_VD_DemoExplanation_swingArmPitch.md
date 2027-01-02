# Demo: how the pivot of a suspension's swing arm affects pitch

*`DemoScripts/script_demo_VD_swingArmPitch.m` (menu: "How the pivot of a suspension's swing arm affects pitch"); it shows `fcn_VD_dt14dofRK4` with the options `ArmPivots` and `AxleKinds` of `fcn_VD_dt14dofParameters`, and draws the car with `fcn_VD_plotVehicleStickFigureSide` (W157). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The model: `Documentation_VDClass_FourWheelSuspension.md`, section 3.5. The roll axis has its own page: `Documentation_VD_DemoExplanation_rollAxis.md`.*

**Status:** 2027-01-01, Sean Brennan (drafted with Claude). Built as the fourth version, after three rounds of mock-ups (D360 to D366); its timing changed after Sean's first look (L044); approved on 2027-01-01 (T039e, D367).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_swingArmPitch
```
To open it at a panel, give its name, or its number (11 opens 11a):
```matlab
demoStartPanel = '11a'; script_demo_VD_swingArmPitch
```
All animations play once, in real time, but for 16b, which plays five times slower. A still panel stays 3 seconds. To read a panel in detail, pause (space bar). The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Words and colors
- **Dive, lift, squat:** the front of the body drops in braking (dive); the rear drops in acceleration (squat); an end of the body rises (lift).
- **Anti-dive, anti-lift, anti-squat:** the pivot keeps the SPRINGS of that axle from moving. At 100% the arm carries all of that axle's weight transfer in steady state.
- **Anti-pitch:** the springs give the body no pitch.
- **The tires' part,** gray in the plots: tires compress or extend under the weight transfer at any percentage, so the body still moves by a few millimeters.
- **Green** is a design that keeps an axle's springs still (100%), with orange for 50% and red for 0%. **Blue** is always the anti-pitch design of a car with one driven axle. The other colors name kinds of brakes, drives or axles, listed beside the car.

## Panel by panel
Units: distances in m, small motions in cm (the hop in mm), angles in degrees (deg), forces in kN and accelerations in g (9.81 m/s^2), as in the figure.
18 panels; panels 6, 7, 11, 15 and 16 have steps (a, b, c).

| Part | Panels | What the reader learns |
|---|---|---|
| Braking: the idea | 1, 2, 3 | why a car pitches; what an arm does; `e`, `d` and the design line |
| Braking: the designs | 4, 5, 6 | anti-dive, anti-lift, and both together: anti-pitch |
| Braking: a wrong design | 7 | brakes that differ from the design, and the arms designed again |
| Acceleration: the idea | 8, 9 | why a car pitches; which wheels drive; solid axle or independent |
| Acceleration: rear-wheel drive | 10, 11, 12 | anti-squat; anti-squat or anti-pitch; the same goal with an independent suspension |
| Acceleration: other cars | 13, 14 | front- and four-wheel drive; a different kind of axle at each end |
| Both | 15, 16 | one pivot for braking and acceleration; a short arm and wheel hop |
| Conclusions | 17, 18 | all design lines side by side; main points |

### Panel 1: braking, why a car pitches
![Weight transfer compresses the front springs and extends the rear ones](../Images/DemoExplanation_swingArmPitch_panel01.png)

### Panel 2: braking, the effect of a suspension arm
![The same wheel with its pivot on the ground, higher, and higher still](../Images/DemoExplanation_swingArmPitch_panel02.png)

### Panel 3: braking, pivot height e, pivot distance d, and the design line
![The pivot's height and distance, and the line of all pivots that work the same](../Images/DemoExplanation_swingArmPitch_panel03.png)

### Panel 4: braking, front axle, anti-dive
![Front design lines, and the front of the body at 0, 50 and 100%](../Images/DemoExplanation_swingArmPitch_panel04.png)

### Panel 5: braking, rear axle, anti-lift
![Rear design lines, twice as steep, and the rear of the body at 0, 50 and 100%](../Images/DemoExplanation_swingArmPitch_panel05.png)

### Panel 6: braking, both axles, anti-pitch
![Step a: heights and pitch; what is left at 100% is the tires' part](../Images/DemoExplanation_swingArmPitch_panel06a.png)
![Step b: the same weight transfer, through the springs or through the arms](../Images/DemoExplanation_swingArmPitch_panel06b.png)

### Panel 7: braking, brakes that differ from the design
![Step a: one set of arms, designed for 67%, with three brake splits](../Images/DemoExplanation_swingArmPitch_panel07a.png)
![Step b: brakes at 80%, with the old arms and with arms designed for 80%](../Images/DemoExplanation_swingArmPitch_panel07b.png)

### Panel 8: acceleration, why a car pitches, and which wheels can drive
![Rear-, front- and four-wheel drive pitch the same without help from the arms](../Images/DemoExplanation_swingArmPitch_panel08.png)

### Panel 9: acceleration, solid axle or independent suspension
![Where the design line starts: at the road, or at the wheel's center](../Images/DemoExplanation_swingArmPitch_panel09.png)

### Panel 10: acceleration, rear-wheel drive, solid axle, anti-squat
![Rear design lines over the whole wheelbase, and the rear of the body at 0, 50 and 100%](../Images/DemoExplanation_swingArmPitch_panel10.png)

### Panel 11: acceleration, rear-wheel drive, anti-squat or anti-pitch
![Step a: the anti-squat car alone. Its rear stays level, and it pitches](../Images/DemoExplanation_swingArmPitch_panel11a.png)
![Step b: the anti-pitch car alone. It does not pitch, and its rear rises with its front](../Images/DemoExplanation_swingArmPitch_panel11b.png)
![Step c: both cars together. Each meets its goal in one plot and misses it in the other](../Images/DemoExplanation_swingArmPitch_panel11c.png)

The three steps have the same axis limits, so the plots can be compared. The steeper anti-pitch line, `1 + rear/front spring rate`, is the rule of lesson 35. It reaches the height of the center of mass `L/(1 + kr/kf)` ahead of the rear axle. On this car that is at the center of mass itself, because its front and rear springs have the same natural frequency. It is not so on every car.

### Panel 12: acceleration, rear-wheel drive, anti-squat with a solid axle or independent
![The same pivot works for the solid axle and fails for the independent suspension](../Images/DemoExplanation_swingArmPitch_panel12.png)

### Panel 13: acceleration, rear-, front- and four-wheel drive
![Only four-wheel drive keeps both ends level](../Images/DemoExplanation_swingArmPitch_panel13.png)

### Panel 14: acceleration, four-wheel drive, a different kind of axle at each end
![Each axle follows its own rule](../Images/DemoExplanation_swingArmPitch_panel14.png)

This panel has no plots: in the model the three cars have the same ratios, so they move exactly as the four-wheel drive car of panel 13.

### Panel 15: one pivot for braking and acceleration
![Step a: designed for braking, too much in acceleration](../Images/DemoExplanation_swingArmPitch_panel15a.png)
![Step b: designed for acceleration, too little in braking](../Images/DemoExplanation_swingArmPitch_panel15b.png)
![Step c: the one place that suits both](../Images/DemoExplanation_swingArmPitch_panel15c.png)

The car plays the braking, then the acceleration, in turn. In step a the body happens to stay almost level in acceleration (0.01 degrees), since 187% is close to this car's anti-pitch line (166%). It still rises 1.2 cm at both ends.

### Panel 16: acceleration, a short arm and wheel hop
![Step a: frequency and damping of the hop down to d = 0.1 m](../Images/DemoExplanation_swingArmPitch_panel16a.png)
![Step b: the wheel after the same kick, for three arms](../Images/DemoExplanation_swingArmPitch_panel16b.png)

| Distance d | Independent | Solid axle |
|---|---|---|
| 2.5 m | 10.6 Hz, damping ratio 0.40 | 10.7 Hz, 0.41 |
| 0.8 m | 10.5 Hz, 0.40 | 10.5 Hz, 0.40 |
| 0.3 m | 10.4 Hz, 0.40 | 8.3 Hz, 0.25 |
| 0.1 m | 10.0 Hz, 0.41 | 5.1 Hz, 0.04 |

- **The model:** one driven rear wheel, its part of the body, and the arm as a stiff bar, in `fcn_INTERNAL_hopRates` of the demo's script. Unlike the four-wheel car, it lets the wheel swing forward and back as it moves up and down.
- **The drive shaft's stiffness hardly matters:** a shaft four times softer changes the solid axle's hop by at most 0.11 Hz.
- **Why it happens:** the 100% line of a solid axle starts at the road, so a close pivot is also a low one: 2 cm above the road at d = 0.1 m. The wheel's center then swings about three times as far forward and back as it moves up and down. Without the mass of that swing, the model gives 7.1 Hz and 0.17, so the swing explains a large part, not all.
- **Limits:** small motions, no housing inertia, dampers chosen for a damping ratio of 0.45 of the body. At d = 0.1 m the arm stands nearly upright, and the wheel can rise only about 17 mm before the arm passes the vertical.

### Panel 17: all design lines side by side
![Seven cases with their 100% lines and ratios](../Images/DemoExplanation_swingArmPitch_panel17.png)

Two of its lines are not in an earlier panel. The anti-pitch line for front-wheel drive was run (pitch 0.07 degrees, the tires' part). Anti-pitch for an independent rear axle has the same ratio as the solid axle's of panel 11, so in the model it is the same run.

### Panel 18: main points
![Six main points with their numbers](../Images/DemoExplanation_swingArmPitch_panel18.png)

## The idea
An arm pushes the body up, or pulls it down, by the tire's force along the car times the ratio of its design line:

| | Line starts at | Ratio | 100%, front axle | 100%, rear axle |
|---|---|---|---|---|
| Braking, brakes at the wheels | the road | `e/d` | `h/(p L)` | `h/((1-p) L)` |
| Acceleration, solid axle | the road | `e/d` | `h/(p L)` | `h/((1-p) L)` |
| Acceleration, independent | the wheel's center | `(e - r)/d` | `h/(p L)` | `h/((1-p) L)` |

The symbols are those of lessons 34 to 36: pivot at height `e` and distance `d` from the axle, wheel radius `r`, wheelbase `L`, height `h` of the center of mass. `p` is the front axle's share of the braking or driving force: 2/3 in braking, 1 for front-wheel drive, 0 for rear-wheel drive, 1/2 for four-wheel drive. Anti-pitch with one driven axle: multiply by `1 + kr/kf` (rear-wheel drive) or `1 + kf/kr` (front-wheel drive). The lessons' formulas are pictures that Claude could not read as text, so Sean should compare the table.

As a student would type it, with a front pivot 1.5 m behind the axle and a rear pivot 1.4 m ahead of it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
car = fcn_VD_dt14dofParameters(vehicleParameters, ArmPivots=[1.5 0.45; 1.4 0.84], AxleKinds="independent");     % [d e] front; rear, m
braking = [0 0 0 0 0 0; 0.5 0 0 0 0 0; 0.7 0 -700 -350 -350 -700; 9 0 -700 -350 -350 -700];                    % [t steering, torques FL RL RR FR]
[states, t] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 2.5], braking, car, FigNum=1);
```

## Design questions and choices
1. **How are the arms given to the model?** As the place of each axle's pivot, its `d` and `e` (Q441 A, built on Claude's recommendation). One pivot then serves braking and acceleration, as in panel 15. Percentages would be simpler to type, but can describe arms that cannot exist.
2. **Why are anti-squat and anti-pitch shown one at a time, then together?** In the third mock-up three cars lay over each other in every plot. Sean: "The middle plot seems to imply an anti-squat setup, but the right plot seems to imply an anti-pitch setup. Both cannot be true at the same time, yet there's one set of plots." (D366)
3. **Why 2/3 of the brakes in front?** Sean: "An assumed braking distribution of 2/3 for a 1/3 rear is pretty typical for this type of design work" (D361). The demo names it as an assumption.
4. **Why does 100% still move the body?** The tires carry all of the weight transfer, and compress. The gray curves show their part.
5. **How far can the numbers be trusted?**
   - **Weakest point: the ratios stay fixed** while the suspension moves. Real ones change with travel, most of all with a short arm.
   - A solid axle has its own design line, but its two wheels still move up and down on their own. Driving straight on a level road, that makes no difference.
   - The Prius is a hybrid. When its motor brakes, through the half-shafts, its front line starts at the wheel's center, not at the road (lesson 36). The demo has friction brakes only.
   - None of the Prius' own arm geometry is known. Nothing was compared with a measured car.

**Left out on purpose:** motors in the wheels, or in the middle of the car, that drive and brake (W199); what the arms do in a turn (W197).

## Try this
- Set `frontBrakeShare = 0.8;`: where do the two lines of panel 6a meet now? (Some texts name 2/3, and stay as they are.)
- Set `accelerationInG = 0.4;`: does the anti-squat line of panel 10 move?

A changed setting makes the demo compute its runs again, about half a minute, and rewrites `Data/demoData_swingArmPitch.mat`. Set it back afterward.

## Where it is tested
The arms' forces, against the work they do in a small turn about their pivot: `script_test_fcn_VD_dt14dofDerivatives`, TEST case 20009. A whole braking, against the weight transfer by hand: `script_test_fcn_VD_dt14dofRK4`, TEST case 20011. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20035.

## Tests for the user
(none)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the axes' units are in square brackets. The pictures are redrawn; no result has changed.
- 2027-01-01 01:26, Sean approved the demo (T039e, D367).
- 2027-01-01 00:58, Claude: every sequence plays once and a still panel stays 3 seconds, instead of five times and 20 seconds (L044, T039d; Sean stopped at panel 3: "The panels are taking way too long to review due to inappropriate pause lengths").
- 2027-01-01, Claude: built (W157, D366), the fourth version. Panel 11 has three steps, and blue now always means anti-pitch with one driven axle. Panels 15 and 16b move. The table of Sean's comments on the second version, and what was done with each, is in this page as of commit `14f8116`. Q441: A.
- 2026-12-31 22:23, Claude: third version, 18 panels, after Sean's comments (D364). The hop panel's model was corrected: the second version's left out the change of the tire's force when the shaft winds up, and the wheel's own spin, and showed a solid axle hopping faster with a short arm. Q444 (one demo or two): one. Q446 (may Claude write to this page): A.
- 2026-12-31 21:05, Claude: this page, split from `Documentation_VDClass_Review_SuspensionDemos.md` at Sean's request (D363).
- 2026-12-31 11:46, Claude: second version, 14 panels, after Sean's comments and lessons 34 to 36 (D361, D362). Q440, rear-wheel drive in the demo: yes (D361). Q443, reading Sean's slides: A (D362). A web search found the contact-patch construction for anti-dive, but no source for the brake split's part; lesson 36 has it.
- 2026-12-31 11:20, Claude: first version, six panels (D360).
