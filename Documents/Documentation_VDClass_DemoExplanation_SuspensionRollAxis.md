# Demo: the roll axis, in turns and over a bump

*A mock-up for review (W197): pictures of each panel, drawn before anything is built. Once the demo is built, this page becomes its explanation (D114). The model: `Documentation_VDClass_FourWheelSuspension.md`. Its companion, with the same turns and the same bump: the anti-roll bar demo, `Documentation_VDClass_DemoExplanation_AntiRollBar.md`. The suspension's arms in pitch have their own demo and page: `Documentation_VDClass_DemoExplanation_SuspensionPitch.md`.*

**Status:** mock-up, second version, 2027-01-01, Claude for Sean Brennan, with the wording rules Sean gave for the pitch demo (D364). Waits for Sean's look (T040b).

## 1. The panels
Five panels; the first has two steps. **The numbers are computed**, with a trial copy of dt14dof that has one roll center height per axle added; the library's model is unchanged. Every panel has a heading that names the maneuver, and every plot has its quantity and unit.

### Panel 1: the roll center, the roll axis and the lever
![Step a: two axles, with the roll center on the ground and 0.2 m up, and the lines along which the side forces reach the body](../Images/DemoExplanation_SuspensionRollAxis_panel01a.png)
![Step b: the roll axis joins both roll centers; the lever from it to the center of mass is 0.54 or 0.34 m](../Images/DemoExplanation_SuspensionRollAxis_panel01b.png)

### Panel 2: steady turn, the lean at three heights
![Lean of 2.8, 2.3 and 1.9 degrees, of which 0.3 are the tires; all three cars turn alike](../Images/DemoExplanation_SuspensionRollAxis_panel02.png)

### Panel 3: steady turn, one axle only
![Raised in front the car turns less, raised at the rear it turns more](../Images/DemoExplanation_SuspensionRollAxis_panel03.png)

### Panel 4: bump under the right wheels
![The bars roll the car a little more; the high axis pushes the tires sideways](../Images/DemoExplanation_SuspensionRollAxis_panel04.png)

**A correction.** On 2026-12-31 at 9:38 AM Claude expected "almost no effect" of a high roll center on a one-sided bump. That holds for the lean only. A wheel that swings about a high center also moves sideways as it goes up, and the tire resists: up to 1.6 kN of side force instead of 0.6, and the nose swings at up to 2.1 degrees per second instead of 0.6. So a high axis has a cost, and the demo can show it.

### Panel 5: main points
![Four main points with their numbers](../Images/DemoExplanation_SuspensionRollAxis_panel05.png)

## 2. The trial model
Two terms are added to dt14dof. `Y` is a tire's force to the car's left, `y` the wheel's place to the left, `h` the height of its axle's roll center, `E` the suspension's change of length.

    push of the arms on the body, up            A_i = -(h/y_i) Y_i          (the same, down, on the wheel)
    sideways speed of the tire's contact        - (h/y_i) Ė_i

The second line follows from the first: the arms do no work.

**Checked**
- With both heights at zero, the trial equals the library's model exactly, in a turn.
- Raising the roll axis lowers the lean as the hand formula says; the trial leans 0.4 degrees more at every height. Of that, 0.27 degrees are the tires compressing (computed, gray in panel 2); the rest has not been traced.
- A quarter of the time step changes the bump's roll by less than 0.001 degrees.

**Assumed, not checked**
- **Weakest point: the heights stay fixed** while the suspension moves. A real roll center moves as the car leans.
- None of the Prius' own arm geometry is known. Nothing was compared with a measured car.

## 3. Plan
After Sean's review, and after the demo of the arms in pitch (D359): the roll centers go into dt14dof as an option that is off by default, first in MATLAB with tests, then in Simulink; then this demo is built (W197).

## Tests for the user
- **T040b, this mock-up:** are these the right five panels, and is the roll center clear in panel 1a?

## Open questions
- **Q445** May Claude also read the lecture slides of lesson 37 (roll centers and bump steer), to check this mock-up against them? Q443 covered only anti-dive and anti-squat.
  - (A) Yes, the `.pptx` in that folder only, read only (recommended).
  - (B) No.

## Change log
- 2027-01-01 02:29, Claude: second version, after the rules of D364: panel 1 in two steps, the colored lines explained, headings, axis labels, the tires' part in gray, and only points that a plot shows (the nose's swing over the bump is out of panel 5).
- 2026-12-31 21:05, Claude: this page, split from `Documentation_VDClass_Review_SuspensionDemos.md` at Sean's request (D363). The pictures and numbers are the same; each panel has its own heading.
- 2026-12-31 11:46, Claude: the texts start with their topic (D361).
- 2026-12-31 11:20, Claude: first version (D360).
