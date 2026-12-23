# Design: a tree of paths, moved by matrices (W159, stage 1)

*Words: a **path tree** is the set of paths a car can follow in the next 2 s, one per steering command, all from the same start. A **place** is a position and heading on the map. **Moving** a tree means turning and shifting it to a place with one matrix, without simulating again. **Already turning** means the car is in a steady turn when the tree starts, given in g of sideways acceleration.*

**Status:** 2026-12-23, Claude. The table of corrections (sections 2.5 and 2.6) is BUILT, as three functions with tests (section 7). The method, its flow chart, step pictures and the obstacle trial are in `Documentation_VDClass_ManeuverTrees.md`, which is the demo's story from here on (D298); this file keeps the studies behind it.

## Review now

- **(Claude to user)** The three pictures in section 3, which would replace the one picture of panel 7 ("5. Placing") in Demo 22. Now in `Documentation_VDClass_ManeuverTrees.md`.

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

### 2.4 Is the error the same for every path? (Sean, 2026-12-23, 6:35 AM)
Sean: "Sean suspects that the transverse offset for each of these is going to be nearly identical. If that's the case, then these offset corrections might actually be a interpolated matrix where the interpolate values are the road curvature."

The error of each path was split into station (along the path) and transverse (to its left), on the 150 m bend at 55 mph, 2 s ahead.

| Case | Transverse offset over the 21 paths | Same for all? |
|---|---|---|
| The three places on the bend | identical to 5E-14 m | yes |
| Steering turns at 0.52 rad/s, as in the demo | 0.32 to 0.86 m (station -0.14 to 0.06 m) | no |
| Steering jumps to its target | 0.176 to 0.177 m | yes |
| Swerve counted from the road's own steering, in road coordinates | -0.01 to 0.09 m | nearly, and near zero |

![Transverse offset at 2 s of each of the 21 paths, for the three cases of the table](../Images/PathTrees_offsetByPath.png)

**Why.** The idea is right for the part that comes from the turn itself: the leftover sideways velocity and yaw rate fade in the same way whatever the driver does next, so that part is one number per curvature. The rest comes from the steering-rate limit. From a left bend, the wheels need longer to reach a target on the right than one on the left, so each path gets its own extra offset.

**Corrections tried.** Largest position error over all paths and times, up to 0.375 g, and up to 0.75 g:

| Correction | 35 mph | 55 mph | 75 mph |
|---|---|---|---|
| None | 1.88 / 4.35 m | 0.78 / 1.89 m | 0.34 / 0.54 m |
| Curvature only, the part all paths share | 1.33 / 3.26 m | 0.62 / 1.58 m | 0.39 / 1.03 m |
| Curvature, plus the steering time of each path (a formula) | 0.13 / 0.48 m | 0.05 / 0.16 m | 0.04 / 0.13 m |
| Swerves counted from the road's steering, in road coordinates, station corrected by curvature | 0.47 / 1.22 m | 0.09 / 0.28 m | 0.07 / 0.20 m |

- The third row needs two curves over time for each speed, learned here from one curvature (0.2 g) and used at all others.
- The last row learns nothing. Its only correction is to the station: curvature times the area between the path and the lane, because a car on the inside of a bend gets ahead. This is a correction that depends on road curvature alone, as Sean proposed.
- The last row compares a different set of maneuvers: "0.02 rad more than the road needs" in place of "0.02 rad". That is how a lane change on a bend is described, and it matches Sean's friction margin (D284). The margin itself was not applied here: at 0.75 g the paths ask for more grip than there is, which the linear tires of st2dof allow.

### 2.5 One correction per path point, looked up by curvature (Sean, 2026-12-23, 6:41 AM)
Sean: "This will result in a matrix of corrections, one for each path. [...] For each path-point (each having a different arc) there will be a unique offset."

Tested, and it works. For each of the 21 paths and 201 points, a station and a transverse offset are stored at a few curvatures up to 0.75 g. For a bend in between, the two nearest are blended in a straight line and added to the base tree. The table was then checked against 75 newly simulated trees, none at a stored curvature.

![Transverse offset along five of the 21 paths, on the 150 m bend at 55 mph](../Images/PathTrees_correctionTable.png)

*The straight and full-left curves nearly coincide.*

Largest position error over all paths, points and tested curvatures:

| Correction | 35 mph | 55 mph | 75 mph |
|---|---|---|---|
| None (section 2.4) | 4.35 m | 1.89 m | 0.54 m |
| Table, 1 stored curvature | 0.332 m | 0.179 m | 0.133 m |
| Table, 2 stored curvatures | 0.085 m | 0.046 m | 0.034 m |
| **Table, 3 stored curvatures** | **0.039 m** | **0.021 m** | **0.017 m** |
| Table, 5 stored curvatures | 0.014 m | 0.008 m | 0.006 m |
| One matrix (a turn and a shift) for each path | 0.67 m | 0.50 m | 0.36 m |

- **It has to be per point, not one matrix per path.** In the first 10 m or so the offset goes the other way before it grows, so a single turn and shift cannot fit a whole path.
- **Each offset is its own, but they are not in order from right to left.** On the 150 m bend at 2 s: 0.86 (full right), 0.65, 0.43 (straight), 0.32, 0.44 m (full left).
- **A right bend needs no table of its own.** It is the mirror image of the left bend (to 5E-15 m).
- **This is the same calculation as the "four stored trees, blended" of section 2.2:** the base tree plus three tables of offsets. The times of section 2.3 for four trees apply.
- **Size:** three curvatures are about 25 000 numbers (0.2 MB) for each speed.

### 2.6 The same table with st5dof and its brush tires (Sean, 2026-12-23, 6:52 AM)
Sections 2.4 and 2.5 use st2dof, whose tires are linear. The same check was run with st5dof, solved by the library's own `fcn_VD_st5dofRK4`, for a car already turning at up to 0.70 g (the friction is 0.75).

- **The start is a true steady turn:** the steering, sideways velocity, wheel speeds and drive torque that hold the speed on the bend. The torque is then kept through the maneuver. Held at 0.70 g for 2 s, the car stays on its circle to within 6 mm.
- **Two sets of paths:** the 21 of the demo, and 11 that steer further (0.058 rad in place of 0.033 rad at 55 mph).

**The table of section 2.5 holds up to about 0.5 g, but not near the grip limit.** Three stored turns, evenly spaced in curvature, 10 test turns, worst of the two sets:

| Speed | No correction | Table, up to 0.5 g | Table, up to 0.70 g | st2dof table, up to 0.70 g |
|---|---|---|---|---|
| 35 mph | 4.90 m | 0.07 m | 0.38 m | 0.03 m |
| 55 mph | 3.09 m | 0.08 m | 0.47 m | 0.02 m |
| 75 mph | 4.10 m | 0.11 m | 0.47 m | 0.01 m |

**Why:** near the limit a little more curvature needs a lot more steering, so the last step of an evenly spaced table is too wide.

**The remedy is where the stored turns are placed, not a different method.** Space them evenly in the steering that holds the bend, which puts them closer together near the limit (at 55 mph: 0.24, 0.44, 0.58, 0.67 and 0.70 g). Largest error up to 0.70 g, 20 test turns, both sets:

| Stored turns | Looked up by | 35 mph | 55 mph | 75 mph |
|---|---|---|---|---|
| 5, even in curvature | curvature | 0.25 m | 0.33 m | 0.37 m |
| **5, even in steering** | curvature | 0.11 m | 0.08 m | 0.12 m |
| **5, even in steering** | the steering that holds the bend | 0.04 m | 0.05 m | 0.08 m |
| 7, even in steering | curvature | 0.07 m | 0.04 m | 0.06 m |
| 7, even in steering | the steering that holds the bend | 0.02 m | 0.03 m | 0.04 m |

The steering that holds the bend is itself a function of curvature (at a given speed and friction), so the last form is still a correction found from road curvature.

**Not covered:** friction other than 0.75, a car whose turn is not steady, and braking or driving during the maneuver. A table belongs to one speed and one friction.

**Cost:** one st5dof tree of 21 paths takes roughly 0.5 s (from the run times, not timed on its own), so a table is computed once and stored.

## 3. The proposed panel, in three steps

The settings stand in the same place in every step. Blue is always the moved tree, red is simulated again, green is the four stored trees.

**Step 1: what moving does.** The blue edge was made once; the red edge was simulated again at each place. The gap is at most 0.87 m, 49 m ahead.

![Mockup of step 1: the edge of one tree at three places along a 150 m bend, moved by a matrix (blue) and simulated again with the car already turning (red)](../Images/PathTrees_movedAlongBend.png)

**Step 2: how long it takes.**

![Mockup of step 2: time against the number of places, for simulating again (two ways), one moved tree, and four stored trees blended and moved](../Images/PathTrees_time.png)

**Step 3: how wrong it is.**

![Mockup of step 3: largest position error against how hard the car is already turning, for one moved tree and for four stored trees](../Images/PathTrees_error.png)

In the demo, step 2 would stop at 100 places: 1000 places take about 2 s to simulate one at a time, and a demo has to open quickly (L041).

*On hold: Sean wants the error understood first (section 2.4); the pictures change with the answer to Q377, and to st5dof.*

## 4. The weakest points

1. **Linear tires hide the hard part.** Checked with st5dof (section 2.6): it matters above about 0.5 g, and closer stored turns near the limit fix most of it. st5dof's tires are themselves a model, not compared with measured tire data.
2. **The car is in a steady turn at the start.** In the middle of a swerve, sideways velocity and yaw rate do not go together, so one number no longer picks the tree. This matters if a new tree starts partway through a maneuver. Not measured.
3. **One speed and one friction.** Each pair needs its own set of trees. Blending between speeds or frictions was not tested.

**For the later stages.** The steering limit comes from the kinematic formula. With it, the widest st2dof path uses only 0.42 g of the 0.75 available, and reaches 6.4 m sideways where the kinematic bicycle reaches 13.8 m. A point of no return built on that tree would come too early. Stage 2 has to set the limit by sideways acceleration, as Sean's friction margin does (D284). `fcn_VD_maneuverEnvelopesCapability` can already do part of this with `Model="st2dof"`; Demo 22 does not use it.

## 5. The two functions that make matrices

- `fcn_VD_maneuverEnvelopesPlace` moves a whole tree to one place. Its TO-DO already lists many places at once.
- `fcn_VD_convertTrajectoryToRelativeTransform` answers another question: one 4x4 matrix per time step of one path. For one path of 201 steps it took 13 ms, against about 2 ms to simulate all 21 paths. Nearly all of that is a self-check in `fcn_VD_createTransformMatrix` (line 182, `if 1==1`), which builds every matrix two more ways on every call, also in fast mode. The same lines without it ran about 30 times faster (one timing) and gave the same matrix.
- `fcn_VD_rotateReachabilityTree` (A1.6) is an old copy of the second one, still with bug B017. Its unfinished test is the last one that fails in the suite.

## 6. Plan

1. The design talk: Q377 and Q379.
2. `fcn_VD_maneuverEnvelopesPlace` takes many places; the table of corrections (D296, D297), built (section 7).
3. Panel 7 of Demo 22 with the three steps, and its explanation file.
4. The self-check in `fcn_VD_createTransformMatrix` moves out of fast mode (W164).
5. Sean looks at the demo item before any merge request (D269).

## 7. What is built

All in `Functions/ManeuverEnvelopes/`, each with its test script:

| Function | What it does |
|---|---|
| `fcn_VD_maneuverEnvelopesSteadyTurn` | The steering, sideways velocity, wheel speeds and torque that hold st5dof in a turn of a given curvature; an error when the tires cannot |
| `fcn_VD_maneuverEnvelopesTurnTable` | Makes the table once, for one speed and one friction: the paths of a car going straight, and the correction of every path point at five turns, spaced evenly in steering, up to 0.93 of the grip |
| `fcn_VD_maneuverEnvelopesCorrectForCurve` | The paths for any curvature inside the table, left or right; an error outside it |

Tested at 55 mph, halfway between the stored turns, against st5dof simulated again: at most 0.061 m off for five of the 21 paths, 7.0 m without the correction. Looking up and placing all 21 paths took about 0.5 ms; simulating one path took about 30 ms. (The first version, the same morning, laid the paths out by the car's nose: 0.044 m and 2.9 m. They now follow the road, which is what a planner knows.) The tests of the new functions run at 55 mph only; 35 and 75 mph are covered by the scratch study of section 2.6.

Not built yet: many places in one call (plan step 2), the panel (step 3), and W164 (step 4).

## Tests for the user

(none yet; one after step 3 of the plan)

## Open questions

- **Q379.** What happens to the old copy `fcn_VD_rotateReachabilityTree` and its failing test? **A** *Recommended*: both go to `Archive/`, and the two working functions stay, since they answer different questions. **B**: they stay until all five stages are done.

## Change log

- 2026-12-23, Claude: first draft, with measurements and mockup pictures (W159, card #1).

- 2026-12-23, Claude: section 2.4 (station and transverse offsets, corrections from curvature), on Sean's question of 6:35 AM. Q378 (a few blended trees, or one tree) is replaced by Q380, unanswered.

- 2026-12-23, Claude: section 2.5 (a table of offsets per path point), on Sean's idea of 6:41 AM. Q380 is replaced by Q381, unanswered; Claude's recommendation moves from road coordinates to the table, which is about four times as accurate and does not depend on the model being linear.

- 2026-12-23, Claude: section 2.6 (st5dof), on Sean's request of 6:52 AM. Q381 closed as A, the table (D296). Q382 added. Section 4 corrected: the capability function already has an st2dof limit.

- 2026-12-23, Claude: section 7, the three functions. Q382 closed: "st5dof, five turns" (Sean, 7:01 AM, D297).

- 2026-12-23, Claude: the table's paths follow the road, not the car's nose (section 7). Q377 closed without an answer of its own: the demo tells the method step by step instead of one error panel (D298). Section 3's mockups are superseded.

## Sources

- Sean's words: D283, D284. Stages: `Documentation_VDClass_ManeuverEnvelopes.md` section 7.7.
- Measurements: `Project_VDClass\scratch\claudeRun_W159_stage1.m` (sections 2.1 and 5), `claudeRun_W159_mockup.m` (2.2, 2.3 and the pictures), `claudeRun_W159_publish.m` (the self-check), `claudeRun_W159_offsets.m` and `claudeRun_W159_offsets2.m` (2.4), `claudeRun_W159_offsets3.m` (2.5), `claudeRun_W159_st5dof.m` and `claudeRun_W159_st5dofSpacing.m` (2.6). The scratch copy of the st2dof equations gives exactly the library's paths; a car held in a steady turn stays on its circle to within 3 mm.
