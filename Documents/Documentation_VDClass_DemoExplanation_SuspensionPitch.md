# Demo: How the pivot of a suspension's swing arm affects pitch

*A mock-up for review (W157): pictures of each panel, drawn before anything is built. Once the demo is built, this page becomes its explanation (D114). The model: `Documentation_VDClass_FourWheelSuspension.md`. The roll axis has its own demo and page: `Documentation_VDClass_DemoExplanation_SuspensionRollAxis.md`.*

**Status:** mock-up, third version, 2026-12-31, Claude for Sean Brennan, after Sean's comments of 10:08 PM (D364). Waits for Sean's review (T039c).

**Review now:** the order of the panels (section 1), then the text inside each picture (section 2). Section 3 says what was done with each comment.

## 1. The order
One demo, 18 panels; panels 6, 7, 15 and 16 have steps (a, b, c). Each heading starts with Braking or Acceleration.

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

**Words, the same in every panel**
- **Dive, lift, squat:** the front of the body drops in braking (dive); the rear drops in acceleration (squat); an end of the body rises (lift).
- **Anti-dive, anti-lift, anti-squat:** the pivot keeps the SPRINGS of that axle from moving. At 100% the arm carries all of that axle's weight transfer in steady state.
- **Anti-pitch:** the springs give the body no pitch.
- **The tires' part,** gray in the plots: tires compress or extend under the weight transfer at any percentage, so the body still moves by a few millimeters.
- **Colors:** green 100%, orange 50%, red 0%. Where the curves are kinds of car or of design, the list beside the car names them.

## 2. The panels

### Panel 1: braking, why a car pitches
![Weight transfer compresses the front springs and extends the rear ones](../Images/DemoExplanation_SuspensionPitch_panel01.png)

### Panel 2: braking, the effect of a suspension arm
![The same wheel with its pivot on the ground, higher, and higher still](../Images/DemoExplanation_SuspensionPitch_panel02.png)

### Panel 3: braking, pivot height e, pivot distance d, and the design line
![The pivot's height and distance, and the line of all pivots that work the same](../Images/DemoExplanation_SuspensionPitch_panel03.png)

### Panel 4: braking, front axle, anti-dive
![Front design lines, and the front of the body at 0, 50 and 100%](../Images/DemoExplanation_SuspensionPitch_panel04.png)

### Panel 5: braking, rear axle, anti-lift
![Rear design lines, twice as steep, and the rear of the body at 0, 50 and 100%](../Images/DemoExplanation_SuspensionPitch_panel05.png)

### Panel 6: braking, both axles, anti-pitch
![Step a: heights and pitch; what is left at 100% is the tires' part](../Images/DemoExplanation_SuspensionPitch_panel06a.png)
![Step b: the same weight transfer, through the springs or through the arms](../Images/DemoExplanation_SuspensionPitch_panel06b.png)

### Panel 7: braking, brakes that differ from the design
![Step a: one set of arms, designed for 67%, with three brake splits](../Images/DemoExplanation_SuspensionPitch_panel07a.png)
![Step b: brakes at 80%, with the old arms and with arms designed for 80%](../Images/DemoExplanation_SuspensionPitch_panel07b.png)

### Panel 8: acceleration, why a car pitches, and which wheels can drive
![Rear-, front- and four-wheel drive pitch the same without help from the arms](../Images/DemoExplanation_SuspensionPitch_panel08.png)

### Panel 9: acceleration, solid axle or independent suspension
![Where the design line starts: at the road, or at the wheel's center](../Images/DemoExplanation_SuspensionPitch_panel09.png)

### Panel 10: acceleration, rear-wheel drive, solid axle, anti-squat
![Rear design lines over the whole wheelbase, and the rear of the body at 0, 50 and 100%](../Images/DemoExplanation_SuspensionPitch_panel10.png)

### Panel 11: acceleration, rear-wheel drive, anti-squat or anti-pitch
![Anti-squat keeps the rear level; anti-pitch lets it rise as much as the front](../Images/DemoExplanation_SuspensionPitch_panel11.png)

The steeper anti-pitch line, `1 + rear/front spring rate`, is the rule of lesson 35. The line reaches the height of the center of mass `L/(1 + kr/kf)` ahead of the rear axle. On this car that is at the center of mass itself, because its front and rear springs have the same natural frequency. It is not so on every car.

### Panel 12: acceleration, rear-wheel drive, anti-squat with a solid axle or independent
![The same pivot works for the solid axle and fails for the independent suspension](../Images/DemoExplanation_SuspensionPitch_panel12.png)

### Panel 13: acceleration, rear-, front- and four-wheel drive
![Only four-wheel drive keeps both ends level](../Images/DemoExplanation_SuspensionPitch_panel13.png)

### Panel 14: acceleration, four-wheel drive, a different kind of axle at each end
![Each axle follows its own rule](../Images/DemoExplanation_SuspensionPitch_panel14.png)

This panel has no plots: in the trial model the three cars have the same ratios, so they move exactly as the four-wheel drive car of panel 13.

### Panel 15: one pivot for braking and acceleration
![Step a: designed for braking, too much in acceleration](../Images/DemoExplanation_SuspensionPitch_panel15a.png)
![Step b: designed for acceleration, too little in braking](../Images/DemoExplanation_SuspensionPitch_panel15b.png)
![Step c: the one place that suits both](../Images/DemoExplanation_SuspensionPitch_panel15c.png)

In step a the body happens to stay almost level in acceleration (0.01 degrees), since 187% is close to this car's anti-pitch line (166%). It still rises 1.2 cm at both ends.

### Panel 16: acceleration, a short arm and wheel hop
![Step a: frequency and damping of the hop down to d = 0.1 m](../Images/DemoExplanation_SuspensionPitch_panel16a.png)
![Step b: the wheel after the same kick, for three arms](../Images/DemoExplanation_SuspensionPitch_panel16b.png)

**This replaces the second version's hop panel, which was wrong.** That one-wheel model left out the change of the tire's force when the drive shaft winds up, and the wheel's own spin. It showed a solid axle hopping FASTER with a short arm (16.6 Hz at 0.3 m). With both included, the hop gets SLOWER and loses its damping:

| Distance d | Independent | Solid axle |
|---|---|---|
| 2.5 m | 10.6 Hz, damping ratio 0.40 | 10.7 Hz, 0.41 |
| 0.8 m | 10.5 Hz, 0.40 | 10.5 Hz, 0.40 |
| 0.3 m | 10.4 Hz, 0.40 | 8.3 Hz, 0.25 |
| 0.1 m | 10.0 Hz, 0.41 | 5.1 Hz, 0.04 |

- **The drive shaft's stiffness hardly matters now:** a shaft four times softer changes the solid axle's hop by at most 0.11 Hz. No sourced value is needed.
- **Why it happens:** the 100% line of a solid axle starts at the road, so a close pivot is also a low one: 2 cm above the road at d = 0.1 m. The wheel's center then swings about three times as far forward and back as it moves up and down. Without the mass of that swing, the model gives 7.1 Hz and 0.17, so the swing explains a large part, not all.
- **Limits:** one wheel, small motions, no housing inertia, dampers chosen for a damping ratio of 0.45 of the body. At d = 0.1 m the arm stands nearly upright, and the wheel can rise only about 17 mm before the arm passes the vertical.

### Panel 17: all design lines side by side
![Seven cases with their 100% lines and ratios](../Images/DemoExplanation_SuspensionPitch_panel17.png)

Two lines in this panel are not in an earlier one. The anti-pitch line for front-wheel drive was run (pitch 0.07 degrees, the tires' part). Anti-pitch for an independent rear axle has the same ratio as the solid axle's of panel 11, so in the trial model it is the same run.

### Panel 18: main points
![Six main points with their numbers](../Images/DemoExplanation_SuspensionPitch_panel18.png)

## 3. Sean's comments and what was done (2026-12-31, 10:08 PM)

| Comment | Now |
|---|---|
| The demo's name covers both, above panels about one | New name; every heading says Braking or Acceleration |
| Panel 2's wording; the colored line looks like a part of the car | Sean's wording, lightly edited; the lines are out of panel 2 and explained in panel 3 as a drawing aid |
| "Squash" | Compress and extend, everywhere |
| Define e, d, 100% and the line in a panel of its own, and keep using them | Panel 3; the ratios are given in panels 4 to 14 and 17 |
| 2/3 against 0.30, 1/3 against 0.60 | Worked out in the text: 0.54/1.80 and 0.54/0.90; 2/3 is named as an assumption |
| 100%, yet 0.4 cm | The tires' part is drawn in gray and named |
| Missing axis labels | Every axis has its quantity and unit |
| Anti-pitch without a pitch plot | Pitch is plotted in panels 1, 6a, 8, 11 and 13 |
| Brake split: unused lines | Only the lines in use are drawn (7a); arms designed for the actual brakes follow (7b) |
| Tire loads belong to panel 5 | They are step b of the anti-pitch panel (6b) |
| Introduce acceleration, driven axles and kinds of axle first | Panels 8 and 9 |
| Anti-squat and anti-pitch cannot both be had | This is panel 11's heading and first point |
| Panels 8 to 10: which goal, which axle | Each heading names the drive, the axle and the goal |
| Front-, rear-, four-wheel drive by their usual names | Everywhere |
| Different axles front and rear | Panel 14 |
| One pivot: fix one goal, look at the other | 15a, 15b, then 15c |
| Stopping and speeding up | Braking and acceleration, everywhere |
| Hop: arms down to 10 cm, and what hop looks like | 16a and 16b; Sean's guess holds: the damping falls to a tenth |
| A panel of all design lines before the end | Panel 17 |
| In-wheel motors, and motors that brake through the shafts | A later demo (W199, someday) |

## 4. The trial model and the design lines
One term is added to dt14dof. `X` is a tire's force along the car, `s` the ratio of its axle's design line:

    push of the arm on the body, up      A_i = s_i X_i          (the same, down, on the wheel)

The symbols are those of lessons 34 to 36: pivot at height `e` and distance `d` from the axle, wheel radius `r`, wheelbase `L`, height `h` of the center of mass.

| | Line starts at | Ratio | 100%, front axle | 100%, rear axle |
|---|---|---|---|---|
| Braking, brakes at the wheels | the road | `e/d` | `h/(p L)` | `h/((1-p) L)` |
| Acceleration, solid axle | the road | `e/d` | `h/(p L)` | `h/((1-p) L)` |
| Acceleration, independent | the wheel's center | `(e - r)/d` | `h/(p L)` | `h/((1-p) L)` |

`p` is the front axle's share of the braking or driving force: 2/3 in braking, 1 for front-wheel drive, 0 for rear-wheel drive, 1/2 for four-wheel drive. Anti-pitch with one driven axle: multiply by `1 + kr/kf` (rear-wheel drive) or `1 + kf/kr` (front-wheel drive). The lessons' formulas are pictures that Claude could not read as text, so Sean should compare the table.

**Checked**
- With all arms at zero, the trial equals the library's model exactly, in a turn.
- At 100% in braking, the body moves 0.33 cm in front and 0.39 cm at the rear; the tires alone give 0.33 cm at each.
- The weight transfer to the front axle is 1.38, 1.36 and 1.33 kN at 0, 50 and 100%; by hand, `m ax h/L`, 1.32.
- The one-wheel hop model gives the plain quarter-car's frequencies with no force along the road (1.4 and 10.6 Hz).

**Assumed, not checked**
- **Weakest point: the ratios stay fixed** while the suspension moves. Real ones change with travel, most of all with a short arm.
- A solid axle is drawn and given its own line, but moves as two separate wheels. Driving straight on a level road, that makes no difference.
- The small forward and backward motion of a wheel as it goes up and down is left out of the four-wheel car; panel 16's one-wheel model has it.
- The Prius is a hybrid. When its motor brakes, through the half-shafts, its front line starts at the wheel's center, not at the road (lesson 36). The mock-up has friction brakes only (W199).
- None of the Prius' own arm geometry is known. Nothing was compared with a measured car.

## 5. Plan
After Sean's review: the arms go into dt14dof as an option that is off by default, first in MATLAB with tests, then in Simulink; then this demo is built (W157). In the built demo, panel 16b moves.

## Tests for the user
- **T039c, this mock-up:** is the order right, and is each panel's text clear on its own? Name panels and steps, for example "7b: ...".

## Open questions
- **Q441** How are the arms given to the model?
  - (A) As the place of each axle's pivot, height and distance; the percentages are computed from it (recommended). It is the `e` and `d` of the lessons, and one pivot then serves braking and acceleration, as in panel 15.
  - (B) As percentages, one per axle for braking and one for acceleration: simpler to type, but they can describe arms that cannot exist.

## Change log
- 2026-12-31 22:23, Claude: third version, 18 panels, after Sean's comments (D364); section 3 lists them. The hop panel's model was corrected. Q444 (one demo or two): one, from Sean's words that one name should cover the sections on braking and on acceleration. Q446 (may Claude write to this page): A. T039b: "Needs changes", done here. The second version's pictures: commit `0ea60c8`.
- 2026-12-31 21:05, Claude: this page, split from `Documentation_VDClass_Review_SuspensionDemos.md` at Sean's request (D363).
- 2026-12-31 11:46, Claude: second version, 14 panels, after Sean's comments and lessons 34 to 36 (D361, D362). Q440, rear-wheel drive in the demo: yes (D361). Q443, reading Sean's slides: A (D362). A web search found the contact-patch construction for anti-dive, but no source for the brake split's part; lesson 36 has it.
- 2026-12-31 11:20, Claude: first version, six panels (D360).
