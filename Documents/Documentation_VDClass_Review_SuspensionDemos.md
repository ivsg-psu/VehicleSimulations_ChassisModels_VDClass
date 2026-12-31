# Review: suspension demos and the scrolling menu, in one sequence

*Everything that waits for Sean's look, in the order to look at it (D360). Two parts can be played now, two are mock-ups: pictures of each panel, drawn before anything is built.*

**Status:** for review, 2026-12-31, Claude for Sean Brennan. When both new demos are built, their explanation pages replace this page.

## Review now
| Step | What | How | Test |
|---|---|---|---|
| 1 | The menu scrolls | run `script_demo_VD` | T038 |
| 2 | Demo 14, anti-roll bars (`script_demo_VD_antiRollBar`) | from the menu | T036 |
| 3 | Demo 12, the half-car that rolls (`script_demo_VD_halfCarRoll`), panels 4 and 5 | from the menu | T037 |
| 4 | Mock-up: the suspension's arms when braking and accelerating | section 2 | T039 |
| 5 | Mock-up: the roll axis | section 3 | T040 |

## 1. The menu scrolls (W195), built
With 32 demos the menu was 1286 pixels high. It now shows 20 at once, or fewer on a small screen, and is 878 pixels high. The list moves with the bar, the mouse wheel, the arrow keys, Page Up, Page Down, Home and End. It opens at the next demo not yet shown, and stays where it is after a demo, unless the next one is just out of view.

![The menu, scrolled down by six demos](../Images/DemoReview_Menu.png)

Once more than six demos have been shown, the status line counts them ("25 of 40 demos shown") instead of naming each.

## 2. Mock-up: the suspension's arms when braking and accelerating (W157)
Six panels. **The numbers are computed**, with a trial copy of dt14dof that has the arms' forces added; the library's model is unchanged. In the demo, panels 1 to 5 move.

**Panel 1. What an arm does.**
![Panel 1: a braked front wheel on an arm, with the pivot on the ground, higher, and higher still; the push on the body grows](../Images/DemoReview_Arms_panel1.png)

**Panel 2. The same stop with arms at 0, 50 and 100%.**
![Panel 2: three cars in the same stop; the body pitches 1.3, 0.7 and 0.2 degrees](../Images/DemoReview_Arms_panel2.png)

**Panel 3. One axle at a time.** This is where anti-dive and anti-pitch part.
![Panel 3: arms only in front hold the nose, only at the rear hold the tail, both hold the body level](../Images/DemoReview_Arms_panel3.png)

**Panel 4. Accelerating.** The Prius drives its front wheels, so its arms cannot give it anti-squat. The mock-up shows the same car with rear drive for that (Q440).
![Panel 4: with front drive the tail squats whatever the arms do; with rear drive the arms hold it](../Images/DemoReview_Arms_panel4.png)

**Panel 5. What the arms do not change.**
![Panel 5: the load on the front tires rises alike in all three stops; the part through the springs differs](../Images/DemoReview_Arms_panel5.png)

**Panel 6. The main points.**
![Panel 6: four main points with their numbers](../Images/DemoReview_Arms_panel6.png)

## 3. Mock-up: the roll axis (W197)
Five panels, beside Demo 14, with the same turns and the same bump.

**Panel 1. What a roll center and the roll axis are.**
![Panel 1: the lever from the center of mass to the roll center, 0.54 m with the center on the ground and 0.34 m with it 0.2 m up; below, the roll axis from the side](../Images/DemoReview_RollAxis_panel1.png)

**Panel 2. A steady turn with the axis at three heights.**
![Panel 2: the body leans 2.8, 2.3 and 1.9 degrees; all three cars turn alike](../Images/DemoReview_RollAxis_panel2.png)

**Panel 3. Raised at one axle only.**
![Panel 3: raised in front the car turns less, raised at the rear it turns more](../Images/DemoReview_RollAxis_panel3.png)

**Panel 4. The bump at one side, against anti-roll bars** that lean the car alike in the turn.
![Panel 4: the bars roll the car a little more over the bump; the high axis pushes the tires sideways](../Images/DemoReview_RollAxis_panel4.png)

**A correction.** On 2026-12-31 at 9:38 AM Claude expected "almost no effect" of a high roll center on a one-sided bump. That holds for the lean only. A wheel that swings about a high center also moves sideways as it goes up, and the tire resists: up to 1.6 kN of side force instead of 0.6, and the nose swings at up to 2.1 degrees per second instead of 0.6. So a high axis has a cost, and the demo can show it.

**Panel 5. The main points.**
![Panel 5: four main points with their numbers](../Images/DemoReview_RollAxis_panel5.png)

## 4. The trial model behind the mock-ups
Two terms are added to dt14dof, one along and one across. `X` and `Y` are a tire's forces along the car and to its left, `y` the wheel's place to the left, `h` the height of its axle's roll center, `e` the suspension's change of length.

    push of the arms on the body, up      A_i = s_i X_i - (h/y_i) Y_i          (the same, down, on the wheel)
    sideways speed of the tire's contact        - (h/y_i) ė_i

`s` is the slope of the line from the road contact to the pivot. The second line follows from the first: the arms do no work. The lift of the body in a turn ("jacking") comes out of the first line; it is under 0.1 cm here.

**Checked**
- With all arms at zero, the trial equals the library's model exactly, in a turn.
- At 100% in a stop, the front springs carry none of the extra load (0.00 kN), and 0.2 degrees of pitch are left, about what the tires' own squash gives.
- The load moved to the front axle is 1.38, 1.36 and 1.33 kN at 0, 50 and 100%; load transfer by hand, `m ax h/L`, gives 1.32.
- Raising the axis lowers the lean as the hand formula says; the trial leans 0.4 degrees more at every height, which Claude puts down to the tires' squash (not computed).
- A quarter of the time step changes the bump's roll by less than 0.001 degrees.

**Assumed, not checked**
- **Weakest point: the slopes and heights stay fixed** while the suspension moves. Real ones change with travel, and a real roll center moves as the car leans.
- The brakes are split 70% front, 30% rear. With that split, 100% anti-lift needs a slope of 0.67 at the rear: a pivot 0.9 m up at 1.4 m from the wheel. That is a teaching extreme, not a real layout.
- The small forward and backward motion of a tire as its wheel goes up and down is left out; only the sideways one is in.
- None of the Prius' own arm geometry is known. Nothing was compared with a measured car.

## 5. Plan
After Sean's review: the arms and the roll centers go into dt14dof as options that are off by default, first in MATLAB with tests, then in Simulink; then both demos (W157, then W197, D359).

## Tests for the user
- **T038, the menu:** is 20 rows the right size, and does scrolling feel right?
- **T036, Demo 14:** panel 1: is it clear what the bar is? Panel 4: is it clear why the paths differ?
- **T037, Demo 12:** do its last two panels still read well without the bar?
- **T039, arms mock-up:** are these the right six panels, and is panel 1 clear?
- **T040, roll axis mock-up:** are these the right five panels, and is the roll center clear in panel 1?

## Open questions
- **Q440** Panel 4 of the arms demo: may it show the same car with rear drive, since the Prius' front drive cannot show anti-squat?
  - (A) Yes, front and rear drive side by side, as in the mock-up (recommended).
  - (B) Front drive only: the demo then shows no anti-squat.
- **Q441** How are the arms given to the model?
  - (A) As the place of each axle's pivot, height and distance; the percentages are computed from it (recommended). One pivot then serves braking and driving, which give different percentages, as on a real car.
  - (B) As percentages, one per axle for braking and one for driving: simpler to type, but they can describe arms that cannot exist.
- **Q442** The menu runs a demo as soon as one digit is typed, so typing 14 starts Demo 1. This was so before, for every demo above 9. Should Claude change it?
  - (A) Yes: with more than 9 demos, type the number, then Enter (recommended).
  - (B) No: demos above 9 are chosen by a click.

## Change log
- 2026-12-31 11:20, Claude: first write (D360).
