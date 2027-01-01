# Demo: suspension arms in pitch (anti-dive, anti-lift, anti-squat, anti-pitch)

*A mock-up for review (W157): pictures of each panel, drawn before anything is built. Once the demo is built, this page becomes its explanation (D114). The model: `Documentation_VDClass_FourWheelSuspension.md`. The roll axis has its own demo and page: `Documentation_VDClass_DemoExplanation_SuspensionRollAxis.md`.*

**Status:** mock-up, second version, 2026-12-31, Claude for Sean Brennan. Under review (T039b): Sean said "Needs changes" and is adding comments on the panels.

## 1. The panels
Fourteen panels, from simple to complex. **The numbers are computed**, with a trial copy of dt14dof that has the arms' forces added; the library's model is unchanged.

| Panels | Step |
|---|---|
| 1, 2 | why a car pitches, and what an arm does |
| 3, 4, 5 | braking: front axle, rear axle, both |
| 6, 7 | the brake split, and what the arms do not change |
| 8, 9 | accelerating: one driven solid axle |
| 10, 11 | solid axle or half-shafts; which wheels drive |
| 12, 13 | one pivot for both jobs, and the price of a short arm |
| 14 | the main points |

**In all panels:** green is 100%, orange 50%, red 0%. Where the curves are kinds of car, not percentages, green is the one that holds the body best. Every text starts with its topic. The brakes are split 2/3 front, 1/3 rear, except where panel 6 changes the split.

### Panel 1: pitch in braking
![Load moves to the front axle, the nose drops and the tail rises](../Images/DemoReview_Arms_panel1.png)

### Panel 2: suspension arms
![The line from the road to the pivot, at 0, 50 and 100%](../Images/DemoReview_Arms_panel2.png)

### Panel 3: anti-dive
![The front design lines, and the nose that no longer drops](../Images/DemoReview_Arms_panel3.png)

### Panel 4: anti-lift
![The rear design lines, twice as steep, and the tail that no longer rises](../Images/DemoReview_Arms_panel4.png)

### Panel 5: anti-pitch
![Both 100% lines meet at one point](../Images/DemoReview_Arms_panel5.png)

### Panel 6: brake split
![The point moves with the split](../Images/DemoReview_Arms_panel6.png)

### Panel 7: tire loads
![The loads are the same in all three stops; the part through the springs differs](../Images/DemoReview_Arms_panel7.png)

### Panel 8: anti-squat
![The design lines of a solid rear axle](../Images/DemoReview_Arms_panel8.png)

### Panel 9: anti-squat or anti-pitch
![Two different lines](../Images/DemoReview_Arms_panel9.png)

The anti-pitch point falls on the center of mass itself. Lesson 35 gives its place as `L/(1 + kr/kf)` ahead of the rear axle, about `L/2` when both spring rates are alike. This car's front and rear springs have the same natural frequency, and then the point is exactly the center of mass.

### Panel 10: solid axle or independent suspension
![The line starts at the road or at the wheel's center](../Images/DemoReview_Arms_panel10.png)

### Panel 11: which wheels drive
![The lines of front, four-wheel and rear drive](../Images/DemoReview_Arms_panel11.png)

### Panel 12: one pivot for two jobs
![The brake line and the drive line cross 0.8 m ahead of the rear axle](../Images/DemoReview_Arms_panel12.png)

### Panel 13: short arms and wheel hop
![Frequency and damping against the arm's length](../Images/DemoReview_Arms_panel13.png)

**Does the hop fall out? In part** (Sean's question, 2026-12-31 11:42 AM). This panel comes from a model of one rear wheel, by its natural frequencies, not from the four-wheel car:

| Arm | Half-shafts, braking | Solid axle, soft drive shaft | Solid axle, stiff drive shaft |
|---|---|---|---|
| 2.5 m | 9.6 Hz | 10.6 Hz | 10.7 Hz |
| 1.4 m | 9.9 Hz | 10.6 Hz | 10.9 Hz |
| 0.8 m | 10.4 Hz | 10.8 Hz | 11.6 Hz |
| 0.3 m | 9.7 Hz | 12.3 Hz | 16.6 Hz |

- With a solid axle the housing turns with the arm and winds up the drive shaft. That adds a stiffness of (shaft stiffness)/d², so it grows fast as the arm gets short, and the hop is damped less.
- With half-shafts the hop hardly changes, and no case is unstable. So the "short arms hop" of lesson 36 shows here for solid axles only.
- **The shaft's stiffness, 5000 and 20000 N m/rad per wheel, is assumed.** The panel needs a sourced value before it is built.

### Panel 14: main points
![Six main points with their numbers](../Images/DemoReview_Arms_panel14.png)

## 2. The trial model and the design lines
One term is added to dt14dof. `X` is a tire's force along the car, `s` the slope of its axle's design line:

    push of the arm on the body, up      A_i = s_i X_i          (the same, down, on the wheel)

The symbols are those of lessons 34 to 36: pivot at height `e` and distance `d` from the axle, wheel radius `r`, wheelbase `L`, height `hc` of the center of mass.

| | Line starts at | Slope of the line | 100%, front axle | 100%, rear axle |
|---|---|---|---|---|
| Braking, brakes at the wheels | the road contact | `e/d` | `hc/(p L)` | `hc/((1-p) L)` |
| Accelerating, solid axle | the road contact | `e/d` | `hc/(p L)` | `hc/((1-p) L)` |
| Accelerating, half-shafts | the wheel's center | `(e - r)/d` | `hc/(p L)` | `hc/((1-p) L)` |

`p` is the front axle's share of the braking or driving force: 2/3 in braking, 1 for front drive, 0 for rear drive, 1/2 for four-wheel drive. The table says the same as the words of lesson 36 ("if either axle is solid, replace r by zero"; braking "similar to solid axle behavior"; lines "connect to wheel center for independent suspensions"). The lessons' formulas are pictures that Claude could not read as text, so Sean should compare them.

**Checked**
- With all arms at zero, the trial equals the library's model exactly, in a turn.
- At 100% anti-pitch in a stop, the front springs carry none of the extra load (0.00 kN), and 0.2 degrees of pitch are left, about what the tires' own squash gives.
- The load moved to the front axle is 1.38, 1.36 and 1.33 kN at 0, 50 and 100%; load transfer by hand, `m ax hc/L`, gives 1.32.
- With the anti-pitch line of lesson 35, 0.07 degrees of pitch are left when accelerating, against 0.29 with full anti-squat.

**Assumed, not checked**
- **Weakest point: the slopes stay fixed** while the suspension moves. Real ones change with travel, most of all with a short arm.
- A solid axle is drawn and given its own line, but moves as two separate wheels. Driving straight on a level road, that makes no difference.
- The small forward and backward motion of a tire as its wheel goes up and down is left out of the four-wheel car; panel 13's one-wheel model has it.
- The Prius is a hybrid. When its motor brakes, through the half-shafts, its front line starts at the wheel's center, not at the road (lesson 36 makes this point). The mock-up has friction brakes only.
- None of the Prius' own arm geometry is known. Nothing was compared with a measured car.

## 3. Plan
After Sean's review: the arms go into dt14dof as an option that is off by default, first in MATLAB with tests, then in Simulink; then this demo is built (W157).

## Tests for the user
- **T039b, this mock-up:** is the order of the panels right, and are the design lines the ones of the lessons? Sean, 2026-12-31 9:02 PM: "Needs changes"; the comments follow.

## Open questions
- **Q441** How are the arms given to the model?
  - (A) As the place of each axle's pivot, height and distance; the percentages are computed from it (recommended). It is the `e` and `d` of the lessons, and one pivot then serves braking and driving, as in panel 12.
  - (B) As percentages, one per axle for braking and one for driving: simpler to type, but they can describe arms that cannot exist.
- **Q444** Should the 14 panels be one demo or two?
  - (A) Two, braking (panels 1 to 7) and accelerating (panels 8 to 13), each with its own main points (recommended). Each stays about as long as Demo 13, and each then gets its own page (D363).
  - (B) One demo of 14 panels.

## Change log
- 2026-12-31 21:05, Claude: this page, split from `Documentation_VDClass_Review_SuspensionDemos.md` at Sean's request (D363). The pictures and numbers are the same; each panel has its own heading.
- 2026-12-31 11:46, Claude: second version, 14 panels, after Sean's comments and lessons 34 to 36 (D361, D362). New then: the colors, the topic first, the design lines under the car, rear braking on its own, the brake split, solid axle and half-shafts, the three kinds of drive, short arms. Q440, rear drive in the demo: yes (D361). Q443, reading Sean's slides: A (D362). A web search found the contact-patch construction for anti-dive, but no source for the brake split's part; lesson 36 has it.
- 2026-12-31 11:20, Claude: first version, six panels (D360).
