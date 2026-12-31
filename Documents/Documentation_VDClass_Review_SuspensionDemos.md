# Review: suspension demos and the scrolling menu, in one sequence

*Everything that waits for Sean's look, in the order to look at it (D360). Three parts can be played now, two are mock-ups: pictures of each panel, drawn before anything is built.*

**Status:** for review, 2026-12-31, Claude for Sean Brennan. Section 2 is the second version, after Sean's comments and his lessons 34 to 36 (D361, D362). When both new demos are built, their explanation pages replace this page.

## Review now
| Step | What | How | Test |
|---|---|---|---|
| 1 | The menu scrolls | run `script_demo_VD` | T038 |
| 2 | Demo 14, anti-roll bars (`script_demo_VD_antiRollBar`) | from the menu | T036 |
| 3 | Demo 12, the half-car that rolls (`script_demo_VD_halfCarRoll`), panels 4 and 5 | from the menu | T037 |
| 4 | Mock-up, second version: the suspension's arms when braking and accelerating | section 2 | T039b |
| 5 | Mock-up: the roll axis | section 3 | T040 |

## 1. The menu scrolls (W195), built
With 32 demos the menu was 1286 pixels high. It now shows 20 at once, or fewer on a small screen, and is 878 pixels high. The list moves with the bar, the mouse wheel, the arrow keys, Page Up, Page Down, Home and End. It opens at the next demo not yet shown, and stays where it is after a demo, unless the next one is just out of view.

![The menu, scrolled down by six demos](../Images/DemoReview_Menu.png)

Once more than six demos have been shown, the status line counts them ("25 of 40 demos shown") instead of naming each.

## 2. Mock-up: the suspension's arms when braking and accelerating (W157)
Fourteen panels, from simple to complex. **The numbers are computed**, with a trial copy of dt14dof that has the arms' forces added; the library's model is unchanged.

**What changed after Sean's comments**
- Green is 100%, orange 50%, red 0%. Where the curves are kinds of car, not percentages, green is still the one that holds the body best.
- Every text starts with its topic. The brakes are split 2/3 front, 1/3 rear.
- The design lines are drawn under the car, in every panel that has them.
- New: rear braking on its own, the brake split, solid axle and half-shafts, front, rear and four-wheel drive, short arms.
- From lesson 35: full anti-squat and full anti-pitch are different lines (panel 9). From lesson 36: braking and accelerating want different pivots (panel 12).

| Panels | Step |
|---|---|
| 1, 2 | why a car pitches, and what an arm does |
| 3, 4, 5 | braking: front axle, rear axle, both |
| 6, 7 | the brake split, and what the arms do not change |
| 8, 9 | accelerating: one driven solid axle |
| 10, 11 | solid axle or half-shafts; which wheels drive |
| 12, 13 | one pivot for both jobs, and the price of a short arm |
| 14 | the main points |

### 2.1 Braking
![Panel 1, pitch in braking: load moves to the front axle, the nose drops and the tail rises](../Images/DemoReview_Arms_panel1.png)
![Panel 2, suspension arms: the line from the road to the pivot, at 0, 50 and 100%](../Images/DemoReview_Arms_panel2.png)
![Panel 3, anti-dive: the front design lines, and the nose that no longer drops](../Images/DemoReview_Arms_panel3.png)
![Panel 4, anti-lift: the rear design lines, twice as steep, and the tail that no longer rises](../Images/DemoReview_Arms_panel4.png)
![Panel 5, anti-pitch: both 100% lines meet at one point](../Images/DemoReview_Arms_panel5.png)
![Panel 6, brake split: the point moves with the split](../Images/DemoReview_Arms_panel6.png)
![Panel 7, tire loads: the same in all three stops; the part through the springs differs](../Images/DemoReview_Arms_panel7.png)

### 2.2 Accelerating
![Panel 8, anti-squat: the design lines of a solid rear axle](../Images/DemoReview_Arms_panel8.png)
![Panel 9, anti-squat or anti-pitch: two different lines](../Images/DemoReview_Arms_panel9.png)
![Panel 10, solid axle or independent suspension: the line starts at the road or at the wheel's center](../Images/DemoReview_Arms_panel10.png)
![Panel 11, which wheels drive: the lines of front, four-wheel and rear drive](../Images/DemoReview_Arms_panel11.png)

In panel 9 the anti-pitch point falls on the center of mass itself. Lesson 35 gives its place as `L/(1 + kr/kf)` ahead of the rear axle, about `L/2` when both spring rates are alike. This car's front and rear springs have the same natural frequency, and then the point is exactly the center of mass.

### 2.3 Both jobs, and the short arm
![Panel 12, one pivot for two jobs: the brake line and the drive line cross 0.8 m ahead of the rear axle](../Images/DemoReview_Arms_panel12.png)
![Panel 13, short arms and wheel hop: frequency and damping against the arm's length](../Images/DemoReview_Arms_panel13.png)
![Panel 14: six main points with their numbers](../Images/DemoReview_Arms_panel14.png)

**Does the hop fall out? In part** (Sean, 11:42 AM). Panel 13 comes from a model of one rear wheel, by its natural frequencies, not from the four-wheel car:

| Arm | Half-shafts, braking | Solid axle, soft drive shaft | Solid axle, stiff drive shaft |
|---|---|---|---|
| 2.5 m | 9.6 Hz | 10.6 Hz | 10.7 Hz |
| 1.4 m | 9.9 Hz | 10.6 Hz | 10.9 Hz |
| 0.8 m | 10.4 Hz | 10.8 Hz | 11.6 Hz |
| 0.3 m | 9.7 Hz | 12.3 Hz | 16.6 Hz |

- With a solid axle the housing turns with the arm and winds up the drive shaft. That adds a stiffness of (shaft stiffness)/d², so it grows fast as the arm gets short, and the hop is damped less.
- With half-shafts the hop hardly changes, and no case is unstable. So the "short arms hop" of lesson 36 shows here for solid axles only.
- **The shaft's stiffness, 5000 and 20000 N m/rad per wheel, is assumed.** The panel needs a sourced value before it is built.

## 3. Mock-up: the roll axis (W197)
Five panels, beside Demo 14, with the same turns and the same bump. The texts now start with their topic.

![Panel 1, roll center and roll axis: the lever from the center of mass, 0.54 m with the center on the ground and 0.34 m with it 0.2 m up](../Images/DemoReview_RollAxis_panel1.png)
![Panel 2, lean in a turn: 2.8, 2.3 and 1.9 degrees; all three cars turn alike](../Images/DemoReview_RollAxis_panel2.png)
![Panel 3, front and rear: raised in front the car turns less, raised at the rear it turns more](../Images/DemoReview_RollAxis_panel3.png)
![Panel 4, bump at one side: the bars roll the car a little more; the high axis pushes the tires sideways](../Images/DemoReview_RollAxis_panel4.png)
![Panel 5: four main points with their numbers](../Images/DemoReview_RollAxis_panel5.png)

**A correction.** On 2026-12-31 at 9:38 AM Claude expected "almost no effect" of a high roll center on a one-sided bump. That holds for the lean only. A wheel that swings about a high center also moves sideways as it goes up, and the tire resists: up to 1.6 kN of side force instead of 0.6, and the nose swings at up to 2.1 degrees per second instead of 0.6. So a high axis has a cost, and the demo can show it.

## 4. The trial model behind the mock-ups
Two terms are added to dt14dof, one along and one across. `X` and `Y` are a tire's forces along the car and to its left, `y` the wheel's place to the left, `h` the height of its axle's roll center, `E` the suspension's change of length.

    push of the arms on the body, up      A_i = s_i X_i - (h/y_i) Y_i          (the same, down, on the wheel)
    sideways speed of the tire's contact        - (h/y_i) Ė_i

The second line follows from the first: the arms do no work. The slope `s` is the design line's, with the symbols of lessons 34 to 36 (pivot at height `e` and distance `d` from the axle, wheel radius `r`, wheelbase `L`, height `hc` of the center of mass):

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
- Raising the roll axis lowers the lean as the hand formula says; the trial leans 0.4 degrees more at every height, which Claude puts down to the tires' squash (not computed).
- A quarter of the time step changes the bump's roll by less than 0.001 degrees.

**Assumed, not checked**
- **Weakest point: the slopes and heights stay fixed** while the suspension moves. Real ones change with travel, most of all with a short arm, and a real roll center moves as the car leans.
- A solid axle is drawn and given its own line, but moves as two separate wheels. Driving straight on a level road, that makes no difference.
- The small forward and backward motion of a tire as its wheel goes up and down is left out of the four-wheel car; panel 13's one-wheel model has it.
- The Prius is a hybrid. When its motor brakes, through the half-shafts, its front line starts at the wheel's center, not at the road (lesson 36 makes this point). The mock-up has friction brakes only.
- None of the Prius' own arm geometry is known. Nothing was compared with a measured car.

## 5. Plan
After Sean's review: the arms and the roll centers go into dt14dof as options that are off by default, first in MATLAB with tests, then in Simulink; then the demos (W157, then W197, D359).

## Tests for the user
- **T038, the menu:** is 20 rows the right size, and does scrolling feel right?
- **T036, Demo 14:** panel 1: is it clear what the bar is? Panel 4: is it clear why the paths differ?
- **T037, Demo 12:** do its last two panels still read well without the bar?
- **T039b, arms mock-up, second version:** is the order right, and are the design lines the ones of the lessons?
- **T040, roll axis mock-up:** are these the right five panels, and is the roll center clear in panel 1?

## Open questions
- **Q441** How are the arms given to the model?
  - (A) As the place of each axle's pivot, height and distance; the percentages are computed from it (recommended). It is the `e` and `d` of the lessons, and one pivot then serves braking and driving, as in panel 12.
  - (B) As percentages, one per axle for braking and one for driving: simpler to type, but they can describe arms that cannot exist.
- **Q442** The menu runs a demo as soon as one digit is typed, so typing 14 starts Demo 1. This was so before, for every demo above 9. Should Claude change it?
  - (A) Yes: with more than 9 demos, type the number, then Enter (recommended).
  - (B) No: demos above 9 are chosen by a click.
- **Q444** Should the 14 panels be one demo or two?
  - (A) Two, braking (panels 1 to 7) and accelerating (panels 8 to 13), each with its own main points (recommended). Each stays about as long as Demo 13.
  - (B) One demo of 14 panels.
- **Q445** May Claude also read the lecture slides of lesson 37 (roll centers and bump steer), to check the roll axis mock-up the same way? Q443 covered only anti-dive and anti-squat.
  - (A) Yes, the `.pptx` in that folder only, read only (recommended).
  - (B) No.

## Change log
- 2026-12-31 11:46, Claude: section 2 redrawn, 14 panels (D361, D362). Q440, rear drive in the demo: yes, Sean asked for front, four-wheel and rear drive (D361). Q443, reading Sean's slides: A, folder names listed, then only the lectures on this topic read (D362). Sources looked at besides the lessons: a web search found the contact-patch construction for anti-dive, but no source for the brake split's part; lesson 36 has it.
- 2026-12-31 11:20, Claude: first write (D360).
