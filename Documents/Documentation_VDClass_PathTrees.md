# Design: a tree of paths, moved by matrices (W159, stage 1)

*Words: a **path tree** is the set of paths a car can follow in the next 2 s, one per steering command, all from the same start. A **place** is a position and heading on the map. **Moving** a tree means turning and shifting it to a place with one matrix, without simulating again. **Already turning** means the car is in a steady turn when the tree starts, given in g of sideways acceleration.*

**Status:** DESIGN, 2026-12-23, Claude. A proposal with mockup pictures for the design talk with Sean. No library or demo code is changed.

## Review now

- **(Claude to user)** The three pictures in section 3, which would replace the one picture of panel 7 ("5. Placing") in Demo 22, and questions Q377 to Q379 below.

## 1. What stage 1 has to show

Sean (D283): "The goal is to show that the transformation method is much faster than recalculating the trajectories over and over. And at least for small angles, the approximation error is quite small."

Demo 22 already shows two times. It does not show an error, and its comparison simulates one place at a time, which is not the fastest way to simulate.

## 2. What was measured

Setup: the 2013 Prius at 55 mph, friction 0.75, 21 steering commands, 2 s ahead in steps of 0.01 s.

### 2.1 Moving the tree adds no error of its own
A tree moved by a matrix was compared with the same tree simulated again from that place, for 1 to 1000 places along a 150 m bend. The largest difference was 3E-12 m (kinematic bicycle). The st2dof model, starting straight, gave 5E-13 m at one place.

So with exact matrices the heading angle can be any size. There are two places where an error does come in:

| Source | Size |
|---|---|
| The car is already turning, but the tree was made for a car going straight | st2dof: 0.17 m at 0.1 g, 0.37 m at 0.2 g, 0.84 m at 0.4 g, 1.89 m at 0.75 g. The kinematic bicycle has it too: 0.14, 0.29 and 0.64 m at 0.1, 0.2 and 0.4 g |
| Small-angle matrices (1 for the cosine, the angle for the sine) in place of exact ones | 0.06 m at 0.05 rad, 0.25 m at 0.1 rad, 0.98 m at 0.2 rad |

The second source is avoidable: exact matrices need only one sine and one cosine per place.

**The present demo has the first error and does not say so.** Its bend is 150 m in radius, which is 0.41 g at 55 mph. A tree made for a car going straight is 0.87 m off there with st2dof.

### 2.2 A few stored trees remove most of that error
Store four trees, for a car already turning at 0, 0.25, 0.5 and 0.75 g. For a turn in between, blend the two nearest in a straight line, then move the result. The largest error is then 0.021 m. Making the four trees takes about 10 ms, once. Turns the other way are the mirror image (not run).

### 2.3 Time
Milliseconds on this computer, st2dof, mean of two runs:

| Places | Simulated, one place at a time | Simulated, all places in one call | One tree, moved | Four trees, blended and moved |
|---|---|---|---|---|
| 1 | 2.0 | 1.9 | 0.03 | 0.09 |
| 10 | 19 | 5.4 | 0.24 | 0.96 |
| 100 | 179 | 40 | 1.3 | 7.9 |
| 1000 | 1806 | 673 | 7.8 | 66 |

Against the fastest way to simulate, one moved tree is about 20 to 90 times faster, and four blended trees about 5 to 20 times. Against simulating one place at a time, at 1000 places, they are about 230 and 27 times faster. The moved trees give positions only, not headings; a heading is one addition per point.

## 3. The proposed panel, in three steps

The settings stand in the same place in every step. Blue is always the moved tree, red is simulated again, green is the four stored trees.

**Step 1: what moving does.** The blue edge was made once; the red edge was simulated again at each place. The gap is at most 0.87 m, 49 m ahead.

![Mockup of step 1: the edge of one tree at three places along a 150 m bend, moved by a matrix (blue) and simulated again with the car already turning (red)](../Images/PathTrees_movedAlongBend.png)

**Step 2: how long it takes.**

![Mockup of step 2: time against the number of places, for simulating again (two ways), one moved tree, and four stored trees blended and moved](../Images/PathTrees_time.png)

**Step 3: how wrong it is.**

![Mockup of step 3: largest position error against how hard the car is already turning, for one moved tree and for four stored trees](../Images/PathTrees_error.png)

In the demo, step 2 would stop at 100 places: 1000 places take about 2 s to simulate one at a time, and a demo has to open quickly (L041).

## 4. The weakest points

1. **The error is measured against st2dof, whose tires are linear.** Near the grip limit real tires give less force. *What would show it matters:* the same comparison with st5dof and its brush tires, starting at 0.5 g. Not run.
2. **The car is in a steady turn at the start.** In the middle of a swerve, sideways velocity and yaw rate do not go together, so one number no longer picks the tree. This matters if a new tree starts partway through a maneuver. Not measured.
3. **One speed.** Each speed needs its own set of trees. The blend between speeds was not tested.

**For the later stages.** The steering limit comes from the kinematic formula. With it, the widest st2dof path uses only 0.42 g of the 0.75 available, and reaches 6.4 m sideways where the kinematic bicycle reaches 13.8 m. A point of no return built on that tree would come too early. Stage 2 has to set the limit by sideways acceleration, as Sean's friction margin does (D284).

## 5. The two functions that make matrices

- `fcn_VD_maneuverEnvelopesPlace` moves a whole tree to one place. Its TO-DO already lists many places at once.
- `fcn_VD_convertTrajectoryToRelativeTransform` answers another question: one 4x4 matrix per time step of one path. For one path of 201 steps it took 13 ms, against about 2 ms to simulate all 21 paths. Nearly all of that is a self-check in `fcn_VD_createTransformMatrix` (line 182, `if 1==1`), which builds every matrix two more ways on every call, also in fast mode. The same lines without it ran about 30 times faster (one timing) and gave the same matrix.
- `fcn_VD_rotateReachabilityTree` (A1.6) is an old copy of the second one, still with bug B017. Its unfinished test is the last one that fails in the suite.

## 6. Plan

1. The design talk: Q377 to Q379.
2. `fcn_VD_maneuverEnvelopesPlace` takes many places; `fcn_VD_maneuverEnvelopesSimulate` can start in a steady turn; if Q378 is A, a function for the stored trees. Each with its test: moved equals simulated to 1E-9 m, blended within 0.03 m.
3. Panel 7 of Demo 22 with the three steps, and its explanation file.
4. The self-check in `fcn_VD_createTransformMatrix` moves out of fast mode (W164).
5. Sean looks at the demo item before any merge request (D269).

## Tests for the user

(none yet; one after step 3 of the plan)

## Open questions

- **Q377.** Which error should the new panel of Demo 22 show? **A** *Recommended*: the car is already turning when the tree starts (the mockup). **B**: small-angle matrices against exact ones, over the heading angle. **C**: both, as four steps.

- **Q378.** What should the library keep for one speed? **A** *Recommended*: a few trees for different present turns, blended (error 0.021 m, 5 to 20 times faster than simulating). **B**: one tree made for a car going straight (20 to 90 times faster, 0.87 m off on the demo's bend).

- **Q379.** What happens to the old copy `fcn_VD_rotateReachabilityTree` and its failing test? **A** *Recommended*: both go to `Archive/`, and the two working functions stay, since they answer different questions. **B**: they stay until all five stages are done.

## Change log

- 2026-12-23, Claude: first draft, with measurements and mockup pictures (W159, card #1).

## Sources

- Sean's words: D283, D284. Stages: `Documentation_VDClass_ManeuverEnvelopes.md` section 7.7.
- Measurements: `Project_VDClass\scratch\claudeRun_W159_stage1.m` (sections 2.1 and 5), `claudeRun_W159_mockup.m` (2.2, 2.3 and the pictures), `claudeRun_W159_publish.m` (the self-check). The scratch copy of the st2dof equations gives exactly the library's paths; a car held in a steady turn stays on its circle to within 3 mm.
