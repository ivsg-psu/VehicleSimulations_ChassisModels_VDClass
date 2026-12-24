# Design: maneuver envelopes (the first demo of the two-way signal flow)

*Words: a **primitive** is one short motion the vehicle can make from its present state (a steering command held or ramped for a few seconds). A **maneuver envelope** is the set of all places (poses, and the area swept on the way) the vehicle can reach with the primitives, at one speed. **Vehicle frame**: x forward, y left, origin at the CG, at the start of the primitive. **World frame**: the map's ENU X, Y.*

**Status:** DESIGN, 2026-12-04 04:02, Claude (from Sean's 03:37 and 04:01 messages, D039, D040). Nothing built.

## Review now

- **(Claude to user)** Sections 2 to 4: the demo's steps and the signals each one shows. Section 6: what exists and what is missing. **New (12:23): section 7, the point of no return** (vehicle as one point, obstacle grown by the vehicle's size; D041 to D043). Questions Q043, Q044, Q048 answered 13:03 (D044); none open.

## 1. What it is for

VDClass is the lowest level of vehicle simulation: rapid, explainable prediction of vehicle motion, tied to the vehicle's physical properties, easy to reach into (D039). Planners above it (obstacle avoidance, pothole avoidance, comfort, fuel use) will not call a solver step by step. They need **mappings**: fast, parallel and, where needed, invertible, between "what the vehicle can do from here" and "what is around it" (D040). The maneuver envelope is the first such mapping. This demo shows:

1. **The solver is plain and vectorizable.** The same four RK4 lines integrate 1 state vector or a million (a matrix with one column per primitive), which Simulink cannot do easily (D040).
2. **The envelope is an UPWARD signal.** It is computed from the vehicle's physical limits (steering angle, steering rate, friction) and handed up to whoever plans motions, instead of planners discovering the limits by failing (the sharp-corner lesson, D037).
3. **Transforms replace re-simulation.** For a kinematic model at one speed, motion does not depend on where the vehicle is or which way it points. So the envelope is computed ONCE in the vehicle frame and placed anywhere by one matrix multiply (the existing transform functions).
4. **The inverse map.** An obstacle or a sharp corner in the world frame is moved INTO the vehicle frame by the inverse transform, and the primitives it blocks are read off: "obstacle → which maneuvers are unsafe".
5. **Cost of each block.** Each step reports its compute time and how it scales (one of the block properties Sean named: speed, parallel vs serial).

Not the aim: ranking controllers, or more accurate physics than a 3D simulator (D039, D040).

## 2. The demo, step by step

| Step | What it does | Signal shown (origin → destination, direction) | Existing code |
|---|---|---|---|
| 1. Capabilities | From the vehicle's parameters and the speed: largest steering angle, largest steering rate, friction limit; so largest curvature (min of tan(δmax)/L and μg/U²) and largest curvature rate (about δ̇max/(L·U)). | vehicle parameters → capability (UP to planners) | none (new small function, section 6) |
| 2. Primitives | A family of steering commands within the capabilities: constant steering arcs AND rate-limited ramps from the present steering (from straight, a primitive cannot jump to full lock). | capability → primitive set | `fcn_VD_steeringFillTestCase` (shapes), `fcn_VD_steeringApplyRateLimit` |
| 3. Vectorized prediction | All primitives integrated in ONE RK4 run, states as an n x K matrix; timed for K = 10, 1 000, 100 000; same answer as the existing one-at-a-time tree. | primitive set → predicted motions (chassis as a prediction service) | `fcn_VD_simulateRungeKutta` (n x 1 only today), `fcn_VD_forwardReachabilityTreeRK4` (loops one model call per steering value) |
| 4. Envelope | The end poses and swept area of all primitives, in the vehicle frame, at one speed; a small set of speeds gives a family of envelopes. | predicted motions → envelope (UP) | `fcn_VD_convertTrajectoryToRelativeTransform` |
| 5. Placing it | The vehicle at several poses along a standard path; the envelope placed at each by one transform per pose (no re-simulation), timed against re-simulating. | envelope + pose → envelope in the world | `fcn_VD_createTransformMatrix` |
| 6. The inverse map | An obstacle (a box) and the sharp corner, moved into the vehicle frame by the inverse transform; each primitive marked safe / blocked; the result plotted as a safe set. | obstacle (sideways, from the world) → blocked primitives (UP to the planner) | `fcn_VD_createTransformMatrix` (inverse of a homogeneous transform) |
| 6b. Point of no return | The 10 in highway test obstacle, grown by the vehicle's size into a "grown obstacle"; the vehicle reduced to one point; along a path, the last pose from which at least one primitive still misses the grown obstacle (section 7). | obstacle + vehicle size → grown obstacle → point of no return (UP to the planner and to emergency braking) | `fcn_VD_computePredictiveSafetySpeedProfile` (braking along one path, point vehicle) |
| 7. Make it yours | Another vehicle (the envelope changes with wheelbase and limits), another speed, a moving obstacle (time as a signal). | | |

## 3. Where the shortcut holds, and where it does not

- **Holds:** kinematic point mass and kinematic bicycle at a given speed: their equations do not contain X, Y or the heading except through the motion itself, so a motion from any pose is the vehicle-frame motion turned and moved (a rigid transform).
- **First model (D044, Q043 A):** the kinematic bicycle.
- **Second case (D044):** st2dof in the usual highway assumption, starting with lateral velocity 0 and yaw rate 0 (Sean 13:03: "a typical assumption when doing that on the highway is that the lateral velocity and yaw rate are 0"). With that start fixed, the st2dof envelope again depends only on speed and present steering, so the transform shortcut holds for it too, and the two envelopes can be compared side by side: the difference is what tire forces add.
- **Needs a family:** anything that changes the motion other than pose: speed, the present steering angle (a ramp starts from it), for st2dof the present lateral velocity and yaw rate. The envelope is then looked up from a small table indexed by those (the "physical representation" Sean asks for: few numbers, each physical).
- **Breaks:** friction or grade that changes with place (the road, W030): then the envelope must be re-checked against the road under it. The demo says so and leaves it for W030.

## 4. Signals this adds to the top-level diagram

1. **Capability** (chassis/vehicle → driver and maneuvers, UP).
2. **Envelope** (chassis as predictor → maneuvers/planner, UP).
3. **Obstacle / road features** (world → planner, SIDEWAYS), and **blocked primitives** (planner's own output).
4. **Chosen primitive** (planner → driver as a short reference path, DOWN): this is the existing reference-path arrow, now with a source.
5. **Block metadata** (every block): compute time per call, how it scales with K, whether it is pure (can run in parallel).

The diagram is redrawn with these after Sean agrees this note (the current SVGs stay until then).

## 5. Code tests (each new function gets its own test script)

1. Vectorized RK4 with K columns gives, column by column, the same result as K single runs (to 1E-12).
2. Envelope placed by transform equals the envelope re-simulated from that pose (kinematic bicycle, to 1E-9).
3. Inverse map: a point moved world → vehicle → world comes back to itself (1E-12); a primitive through the box is marked blocked, one clear of it is not.
4. Capability: matches hand calculation for the Prius at 6, 20, 30 m/s.

## 6. What exists and what is missing (read 2026-12-04 04:01)

- `fcn_VD_simulateRungeKutta`: the RK4 lines are already size-agnostic, but its interface takes `initialStates` as n x 1 and stores N x n; a K-column mode is missing.
- `fcn_VD_forwardReachabilityTreeRK4`: a `for` loop over steering values, one model call each, constant steering only (no rate-limited start); output stacked with NaN gaps. It is the serial reference the vectorized version is checked and timed against.
- Kinematic bicycle derivative: needs a form that takes an n x K matrix (column per primitive).
- `fcn_VD_convertTrajectoryToRelativeTransform`, `fcn_VD_createTransformMatrix`: exist, 4x4 homogeneous; a cell array per trajectory (fine for the demo; a stacked 3-D array would be faster for K large, later).
- Capability function: missing.
- `fcn_VD_computePredictiveSafetySpeedProfile` (SpeedPlannerCodes, 2026-07-10, J. Rodriguez; header read 12:23): finds where ONE predicted path first meets a boundary or obstacle, and the friction-limited braking needed to stop there (`sCollision`, `sBrakingStart`, `brakingDistance`, `is_stopping_feasible`). It treats the vehicle as a point and does not grow the obstacle. It is the **braking half** of the point of no return; the envelope gives the **steering half** (section 7).
- Vehicle body size: the student-vehicle structure (`fcn_VD_getStudentVehicle`, `fcn_VD_processParameters`) already has `DistancesWidth`, `DistancesFrontOverhang`, `DistancesRearOverhang`, `DistancesWheelbase`, `DistancesCGFromRearAxle`, `DistancesLength`, with Prius values saved (section 7.3). The models' own parameter structures use `a`, `b`, `L` instead; the new functions take the body sizes as their own inputs (D044). The help text for the front overhang says "from the center of the rear axle", a wording slip (B004).
- `fcn_VD_simulateRungeKutta` callers (listed 13:05, for Q044 A): `fcn_VD_kinematicPointMassModelRK4`, `fcn_VD_kinematicBicycleModelRK4`, `fcn_VD_st2dofRK4`, `fcn_VD_FirstOrderEngineModelRK4`, `fcn_VD_body2GlobalCoordinateRK4`, and its own test script. Their tests are run before and after the change.

## 7. The point of no return (D041 to D043)

*Words: the **grown obstacle** is the obstacle enlarged by the vehicle's size, so that the vehicle can be treated as a single point (formally, a Minkowski sum: the set of reference-point positions at which the vehicle's box would touch the obstacle). A pose is **past the point of no return** when every primitive from it reaches the grown obstacle.*

### 7.1 Why one point is enough
Checking a moving box against obstacles means tracking four corners and every edge crossing. Growing the obstacle once by the vehicle's size turns this into "is this point inside this rectangle?", which is one comparison per point and vectorizes over all K primitives and all N time steps at once (Sean, 11:49: "simply checking whether or not a single point representing the entire vehicle intersects dilated representations of the surrounding obstacles").

### 7.2 How much to grow it (D042)
With the reference point at the CG, travel mostly forward, and the vehicle's heading at the start of the primitive:
- **Sideways:** by half the vehicle's width on each side (the total growth is one vehicle width).
- **Along the direction of travel:** NOT symmetric. Toward the oncoming vehicle, by the distance from the CG to the front bumper (a + front overhang); beyond the obstacle, by the distance from the CG to the rear bumper (b + rear overhang).
- **Heading change ignored:** the growth is fixed in the frame of the starting heading. Sean (12:09): "Especially for the high speeds that matter, the change in orientation has only a very small effect on the apparent size of the obstacle." The error it causes is measured by a code test (7.5), not assumed.

### 7.3 The first obstacle: the 10 in highway test cube (D043)
A 10 in (0.254 m) square in plan view; height ignored. For the 2013 Prius in `Data/vehicleParameters_2013ToyotaPriusFour.mat` (read 13:05: `DistancesWidth` 1.745, `DistancesWheelbase` 2.700, `DistancesFrontOverhang` 0.924, `DistancesRearOverhang` 0.856, `DistancesCGFromRearAxle` 1.630, `DistancesLength` 4.48 m; so CG to front axle a = 1.070, CG to front bumper 1.994, CG to rear bumper 2.486 m):

| Direction | Cube | Grown | Growth factor |
|---|---|---|---|
| Sideways | 0.254 m | 0.254 + 1.745 = 1.999 m (centered: 0.127 + 0.8725 each side) | about 7.9 |
| Along travel | 0.254 m | 0.254 + 4.48 = 4.734 m (off center: 0.127 + 1.994 = 2.121 m on the near side, 0.127 + 2.486 = 2.613 m on the far side) | about 18.6 |

The new functions take width and the bumper distances as inputs (D044: "you can pass in these to the function itself and just guess some defaults"); the defaults are the Prius values above.

The demo plots the cube, the vehicle's box at the moment of contact from several sides, and the grown obstacle traced by the reference point, so the different growth in each direction is plain to see (D043: "the dilation in each direction is very obviously quite different and noticeable").

### 7.4 Finding the point of no return
1. Choose poses along a path toward the cube (the lane-change path at 20 to 30 m/s first: there the heading changes little over a primitive, as 7.2 assumes; the 7 m corner at about 6 m/s turns 90 degrees and is shown later as the case where the assumption fails).
2. At each pose, move the grown obstacle into the vehicle frame with the inverse transform (section 2, step 6).
3. Check every point of every primitive in the stored envelope against the grown rectangle: one vectorized test, K x N points.
4. The pose is safe if at least one primitive never enters the rectangle. The **point of no return** is the first pose along the path where all K are blocked.
5. Three versions, shown side by side: **steering only** (the envelope at constant speed), **braking only** (along the path, via `fcn_VD_computePredictiveSafetySpeedProfile`), and **both** (the later of the two). Which one comes last, and how that changes with speed and friction, is the lesson.

### 7.5 Code tests
1. Grown-rectangle test against an exact box-outline check (the vehicle's four corners and edges against the cube) for every primitive: they agree for straight primitives; for turning ones, the largest disagreement is reported per scenario (expected centimeters at highway speed, large in the 7 m corner).
2. Grown size: matches hand calculation from width, a, b and overhangs (to 1E-12), and is off center by (b + rear overhang) - (a + front overhang).
3. Point of no return, straight-line braking only: equals the textbook stopping distance U^2/(2 mu g) plus the CG-to-front-bumper distance.

### 7.6 The no-maneuver zone (W049)
The point of no return (7.4) answers the question for one path. The **no-maneuver zone** answers it for every start position at once: it is the set of places where a car driving straight ahead at speed U can no longer avoid the obstacle, neither by steering (every maneuver of the envelope hits the grown obstacle) nor by braking straight ahead at the friction limit. `fcn_VD_maneuverEnvelopesNoManeuverZone` computes it.

![The no-maneuver zone at 55 mph (24.6 m/s), friction 0.75, 41 maneuvers, behind the 10 in cube at X = 80 m: start positions in green can still steer around it; in red, nothing works; the red outline is pointed toward the approaching car](../Images/ManeuverEnvelopes_noManeuverZone.png)

*The vertical scale is stretched so the zone's shape shows; the zone is about 1.5 m wide and 18 m long. Made by `scratch\claudeRun_W049_zoneFigure.m`, with the setup of the DEMO case in `script_test_fcn_VD_maneuverEnvelopesNoManeuverZone`.*

**How it is found without new simulations.** The envelope is simulated once, in the vehicle frame (section 2). Every start in the grid has the same heading (straight along +X), so moving the car by (x0, y0) is the same as moving the grown obstacle by (−x0, −y0). The obstacle is grown once (7.2), then shifted for each start, and the same vectorized point-in-rectangle check (7.4 step 3) runs at each start. No rotation and no new simulation are needed for each start.

**What the picture says** (55 mph, friction 0.75, the Prius, the 10 in cube at X = 80 m):
1. **Steering, not braking, sets the zone at highway speed.** Braking straight ahead needs 41.1 m (U²/2μg), so braking already fails over a large area; steering still gets around the cube until about 13 m before the grown obstacle's near edge (the zone starts at X = 64.5 m on the centerline; the grown obstacle starts at 77.9 m). Every start in the zone is one where steering fails; braking fails at about three times as many starts.
2. **The zone is pointed toward the approaching car.** A car lined up with the cube's center needs the most sideways movement to miss it, so it runs out of options first; a car a little to one side needs less, and keeps its options longer.
3. **It is narrower than the grown obstacle's width** only because the grid of start positions is coarse (0.25 m); the zone cannot be wider than the grown box (a test checks this).
4. **Slower, the zone is shorter.** At 35 mph (15.6 m/s), braking needs only 16.6 m and the zone starts at X = 69.0 m on the centerline, 4.5 m later than at 55 mph (a test checks that the slower zone is shorter).

**What it assumes, and what is left out** (the function's TO-DO):
- The car starts driving straight, with no lateral velocity and no yaw rate. A car already turning needs its own envelope for each start state.
- Steering and braking are tried separately, as in 7.4's "either". Braking and steering at once (st5dof envelopes) can only shrink the zone.
- The obstacle's growth is fixed in the starting heading (7.2).

**Code tests** (`script_test_fcn_VD_maneuverEnvelopesNoManeuverZone`): each row of the zone equals the point of no return along a straight path at that Y (`fcn_VD_maneuverEnvelopesPointOfNoReturn`); a start whose CG is already inside the grown obstacle is in the zone; far to the side, nothing is blocked; the zone is no wider than the grown box; the slower zone is shorter; bad inputs stop with an error; fast mode gives the same answer.

### 7.7 Lane changes, curved roads and many boxes (W159, D283; built)
Sean's stages (2026-12-23, 1:39 AM; his words in D283), and what exists on 2026-12-23. The built parts are described in `Documentation_VDClass_ManeuverTrees.md` and shown in `script_demo_VD_lastMomentSwerve`. *ST coordinates: S is the distance along the road, T the distance to its left (README C9).*

| Stage | What it shows | Today |
|---|---|---|
| 1 | A tree of paths, moved by matrices, is much faster than simulating again, with a small error | done: `fcn_VD_maneuverEnvelopesTurnTable` and `...CorrectForCurve`; the errors and times are in `Documentation_VDClass_PathTrees.md` |
| 2 | The same with lane changes on a straight road, not only turns of constant radius | done: `fcn_VD_maneuverEnvelopesSwerveTable` and `...SwervePaths` |
| 3 | The lane changes laid out in ST coordinates, then put on a winding road | done: `fcn_VD_maneuverEnvelopesKeepOutZone` takes the curvature along the road and looks up its mean over each swerve (`Documentation_VDClass_ManeuverTrees.md` part 5) |
| 4 | The point of no return in front of one box (10 cm to each side), as a function of box and vehicle width | done for one object of any width, at every place in the lane: `fcn_VD_maneuverEnvelopesKeepOutZone`; no map over vehicle widths |
| 5 | Any object as a set of boxes, whose zones together bound where the car must not be | done: `fcn_VD_maneuverEnvelopesKeepOutZone` takes several boxes; `Documentation_VDClass_ManeuverTrees.md` part 4, and the demo `script_demo_VD_severalObjects` |

**Agreed with Sean (D284, 2026-12-23), and Claude's notes**
1. **Stage 3, a friction margin for the curve.** Turning and moving a path is exact when the motion does not depend on the place (section 3); bending it along a road is not, because the curve itself uses friction. Sean's rule: build the tree with the road's friction minus the largest friction demand of staying in the lane. With 0.9 and 0.2, the tree uses at most 0.7 g (6.87 m/s^2). At 25 m/s, 0.2 g is a curve of 319 m radius.
   - *Note:* subtracting is exact for a swerve toward the inside of the curve. Toward the outside, and for braking (0.88 g by the friction circle), more is left. So the rule is safe everywhere: it only makes the point of no return come a little early. A swerve pushes first one way and then the other, so it needs the margin on both sides in any case.
2. **Stage 5, one direction at a time, and a shift up the road.** Sean's rule, for **road recovery** only (swerves back toward the middle of the lane, mostly to the left): place the maneuver at its latest start for box A. If it hits a box B, shift it up the road until it does not, and repeat until it hits nothing. That station is one point of the boundary. Intentional road departure can be done the same way later.
   - *The shift needs no search.* The swerve climbs steadily, so it clears box B when it reaches B's left edge just as it reaches B's near edge: start = (B's near station) - (the distance the swerve needs to move that far left).
   - *It ends.* A box passed on its left stays passed when the start moves further up the road, so there are at most as many shifts as boxes.
   - *One case a shift cannot fix:* the swerve ends inside box B's width. Then another end offset has to be tried; if none is free, the car can only stop. So the tree is a set of swerves with different end offsets.
   - *Tested* (`Project_VDClass/scratch/claudeRun_W159_shift.m`: 60 random scenes of 1 to 6 boxes, 12 end offsets, straight road, 25 m/s, 0.7 g): the same start as brute force in all 720 cases, within its 0.1 m grid, with 1.4 shifts on average and 4 at most; 0.4 ms per scene against 37 ms for a simple brute force. Laying the boxes' separate answers over each other was too late in 5 of the 60 scenes.
   - *How far to look:* Sean's rule is at least the stopping distance (35 m at 25 m/s and 0.9; 45 m at 0.7). Claude's note: count it from the END of the swerve, not the start. A 3.5 m swerve is itself 36 m long, and a wall just beyond it must still leave room to stop.
3. **Where the reachability function fits:** `fcn_VD_convertTrajectoryToRelativeTransform` (and A1.6, its copy) should give the matrices of stage 1, since bug B017 was fixed on 2026-12-23 (A1.6 still has it); `fcn_VD_maneuverEnvelopesPlace` does the same with one rotation and one shift. One of the two should stay.

## 8. Plan

1. Sean agrees this note (Q043, Q044, Q048: answered 13:03, D044).
2. Code: K-column mode for the solver (or a sibling, Q044), vectorized kinematic bicycle derivative, capability function, envelope and inverse-map helpers; each with its test.
3. The demo script, hidden runs, then the diagram redrawn with section 4's signals.
4. `script_demo_VD_steeringControllers.m` becomes a small "where the controller plugs in" demo (the closed loop on a path that passed the capability check); its ranking steps come out (D039).

## Tests for the user

Key: see `Documentation_VDClass_template.md`.

(none yet; after the demo runs, one T-step: is each step's picture clear to a first-time user.)

## Open questions

Key: see `Documentation_VDClass_template.md`.

### Question list

(none open)

## Change log
- 2026-12-23 7:53 PM, Claude: section 7.7, the stages built today marked as done (W159, D305).
- 2026-12-23 02:09, Claude: section 7.7, Sean's friction margin and shift rule (D284), with a test of the shift.
- 2026-12-23 01:41, Claude: section 7.7, Sean's next stages (D283, W159).

- 2026-12-04 04:02, Claude: first draft, from Sean's 03:37 reframing (D039: show where blocks connect and what signals they pass, including UPWARD constraints) and 04:01 (D040: maneuver envelopes, transforms and the plainly exposed, vectorizable RK solver are the heart of the repo; "pick something that we can do well").
- 2026-12-04 12:23, Claude: added step 6b and section 7 (point of no return), from Sean's 11:49, 12:09 and 12:21 messages (D041 to D043); Plan renumbered 7 → 8; Q048 added. Q047 (may Claude add this step; is the file closed) answered by Sean 12:23: "Question 047, A, yes."
- 2026-12-04 13:05, Claude: Q043, Q044, Q048 closed (D044, Sean 13:03); section 3, section 6, section 7.3 and the Plan updated with the answers and the saved Prius sizes. The questions as asked:
  - **Q043.** Which model does the first envelope use? A *Recommended*: kinematic bicycle (the transform shortcut is exact; envelope indexed only by speed and present steering). B: st2dof (more physical, but needs a table over lateral velocity and yaw rate too). **Answer:** "option A of using the kinematic bicycle model is a good start. That said, option B is a good one, and a typical assumption when doing that on the highway is that the lateral velocity and yaw rate are 0. So it would be good to do that particular case as well."
  - **Q044.** How should the solver take many trajectories at once? A *Recommended*: extend `fcn_VD_simulateRungeKutta` so `initialStates` may be n x K (K = 1 as today; output N x n x K); callers listed and tested first. B: a new sibling function. **Answer:** "I agree. And this extension should be documented as well in the README. So let's go with option A."
  - **Q048.** How are body width and length added? A *Recommended*: `Width`, `FrontOverhang`, `RearOverhang`. B: `Width` and `Length` only. **Answer:** use the existing fields (front and rear overhang from each axle to its bumper, overall width); "you can pass in these to the function itself and just guess some defaults." Claude found them as `Distances...` fields in the student-vehicle structure, with Prius values saved.

- 2026-12-17 3:07 PM, Claude: section 7.6 (the no-maneuver zone, W049, card #7) added after Sean's DONE EDITING (D182, Q209 A), with its figure `Images/ManeuverEnvelopes_noManeuverZone.png`; nothing else changed.

## Sources

- Decisions D037 to D040 in `Documents/Claude/decisions.md`.
- Decisions D041 to D044 (point of no return, grown obstacle, 10 in cube; model, solver and body-size answers).
- `Data/vehicleParameters_2013ToyotaPriusFour.mat` (body sizes, read 13:05 by a hidden MATLAB run).
- Code read: `fcn_VD_computePredictiveSafetySpeedProfile.m` (header, 12:23), `fcn_VD_forwardReachabilityTreeRK4.m`, `fcn_VD_simulateRungeKutta.m`, `fcn_VD_convertTrajectoryToRelativeTransform.m` (headers and main loops).
