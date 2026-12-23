# Design: suspension models, from one wheel to the whole car

*Parked until the slate is clear (D279), then next (D278). Three steps: one wheel on a moving road (W155); a suspension at every wheel of the four-wheel car (W156); the suspension's kinematics, which give anti-dive and anti-squat (W157).*

*Words: the **body** (sprung mass) is what the springs carry; a **wheel** here includes the hub and brake that move with it (unsprung mass). **Heave** is the body moving straight up and down. **Lift-off** is a tire leaving the road: it can push, never pull. **Wheel hop** is the wheel bouncing between road and spring, near 10 Hz on a car.*

**Status:** PARKED PLAN, 2026-12-23 00:03, Claude. Nothing is built. Needs Sean's answer to Q358 before step 2; step 1 does not depend on it.

## Review now
1. **Q358, how many degrees of freedom the whole-car model has** (section 3). Claude's count does not come to 15.
2. The demos each step will show (sections 2 to 4), since nothing merges before Sean has approved them (D269).

## 1. Why, and what is asked
Sean, 2026-12-23: "a range of suspension models (2DOF base-excited suspension example, e.g. one wheel, that includes lift-off testing; and a suspension at each wheel - this adds 8 states, 2 for each tire, and thus produces a 15DOF model)", then "a combined suspension with kinematics so that anti-dive, anti-pitch, and anti-squat behavior can be included within the 15dof model". The standard maneuvers (W153) follow, once there are "dynamic load transfer effects and terrain-aware response".

Today dt7dof moves load between its tires at once, from the last step's acceleration: no body motion, no bounce, no road height. What already helps:
- `fcn_VD_roadSurface` gives the height and the slope of the ground under each tire.
- The vehicle file has fields for the roll and pitch inertias (`Ixx`, `Iyy`).
- Missing from the vehicle file: wheel mass, spring and damper rates, anti-roll bars, the tire's vertical stiffness, suspension travel. Each needs a value with a source, or a mark as estimated.

## 2. Step 1: one wheel on a moving road (W155)
**States (4):** height and vertical speed of the body, height and vertical speed of the wheel. **Input:** the road's height under the tire, over time.

    body mass  x body acceleration  = - spring x (body - wheel) - damper x (their speeds)
    wheel mass x wheel acceleration = + the same two forces + tire force - static load
    tire force = the larger of 0 and [static load + tire stiffness x (road - wheel)]

Heights are measured from rest. The "larger of 0" is lift-off: the tire's force cannot be negative.

**Checks that do not depend on our own code**
- At rest, the tire force is the weight, and nothing moves.
- The two natural frequencies equal those of the equations' matrix; for a car, near 1 Hz (body) and 10 Hz (wheel hop).
- The response to a sine road equals the closed-form solution, while the tire stays on the road.
- In the air, the center of mass of body and wheel falls at exactly g, whatever the spring does between them.
- Landing: halving the time step does not change the answer.
- MATLAB and Simulink agree within 1E-6, lift-off included.

**Demo (proposed)**
1. The wheel and body over a bump, animated beside a plot of their heights.
2. Road waves from slow to fast: where the body follows, where it floats, where the wheel hops.
3. Lift-off: the same bump taken faster until the tire leaves the road; tire force against time, resting at zero while it flies.

## 3. Step 2: a suspension at every wheel (W156)
**Q358, the count.** dt7dof has 7 degrees of freedom: forward, sideways, yaw, and 4 wheel spins. Counting what a suspension adds:

| What moves | Degrees of freedom | States |
|---|---|---|
| the 4 wheels up and down | 4 | 8 |
| the body: heave, pitch, roll | 3 | 6 |
| **total with dt7dof** | **14** | 14 more than dt7dof |

Sean's "8 states, 2 for each tire" is the first row, and 7 + 8 = 15 adds states to degrees of freedom. The second row is missing from it: without heave, pitch and roll the body cannot dive or squat, which step 3 needs. So Claude reads the goal as a **14-degree-of-freedom** model (a common size for a full-car model; from Claude's memory, not checked against a source).
- (A, recommended) 14 degrees of freedom, named `dt14dof`: both rows.
- (B) Another count that Sean has in mind for 15, for example with the steering as one more degree of freedom; Sean says which.

**How it joins what exists:** the tire, the road, the steering actuator, tire relaxation and anti-lock brakes are reused as they are. Only the tires' vertical loads change: they come from the springs and the road instead of the load-transfer formula.

**Checks**
- With very stiff springs it gives dt7dof's motion.
- In a steady turn or steady braking, the loads equal the load-transfer formula.
- All four wheels on the same road, no steering: each corner behaves like step 1.
- Hard cornering: the inner tire's load reaches zero and stays there.

**Demo (proposed):** the same lane change in dt7dof and in the new model, with the four tire loads; braking (the nose dips); one wheel over a bump in a turn; the low-friction demo's roads driven again (W124).

## 4. Step 3: kinematics (W157)
The suspension's arms pass part of a tire's braking, driving and cornering force straight into the body, around the springs. One number per axle and direction says how much: 0% leaves all of it to the springs, 100% anti-dive keeps the nose level.

**Checks:** at 100% the body does not pitch under steady braking; the total load moved between the axles is the same at every percentage, because only its path changes; at 0% it is step 2 exactly.

**Demo (proposed):** the same stop at 0, 50 and 100% anti-dive; the same for squat when accelerating.

## 5. Order and size
Step 1, its demo, Sean's review, merge; then step 2 the same way; then step 3. Each step is its own branch. MATLAB first in each, Simulink after it matches the checks (L032).

## Open questions
- **Q358:** (A) 14 degrees of freedom, or (B) another count that Sean names.

## Change log
- 2026-12-23 00:03, Claude: first write (D278).
