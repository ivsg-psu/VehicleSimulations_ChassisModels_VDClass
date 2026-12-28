# Design: suspension models, from one wheel to the whole car

*Parked until the slate is clear (D279), then next (D278). Three steps: one wheel on a moving road (W155); a suspension at every wheel of the four-wheel car (W156); the suspension's kinematics, which give anti-dive and anti-squat (W157).*

*Words: the **body** (sprung mass) is what the springs carry; a **wheel** here includes the hub and brake that move with it (unsprung mass). **Heave** is the body moving straight up and down. **Lift-off** is a tire leaving the road: it can push, never pull. **Wheel hop** is the wheel bouncing between road and spring, near 10 Hz on a car.*

**Status:** PARKED PLAN, 2026-12-23 00:03, Claude; updated 2026-12-28. Built so far: the simplest member of the family, a quarter-car on a rigid tire (`fcn_VD_suspensionQuarterCarRigidTire`, 2 states, D320), and the same with a tire that flies and limited travel (`fcn_VD_suspensionQuarterCarAirborne`, 4 states, D323), and step 1 itself in MATLAB (`fcn_VD_suspensionQuarterCarFlexibleTire`, 4 states with the tire's own spring, D326), with a round tire and a pivot arm as options. Still open in step 1: Simulink. Between steps 1 and 2 comes a half-car, front and rear axle, with a study of the pivot arm (W187). Q358 is answered (15, D317); Q407 comes up before step 2; step 1 does not depend on it.

## Review now
1. **Q407, what the body's heave, roll and pitch follow from** (section 3). Sean answered the count (Q358): 15.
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
- With a very stiff tire, the body moves as in the rigid-tire quarter-car (`fcn_VD_suspensionQuarterCarRigidTire`).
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
**The count: 15 (Sean, 2026-12-24, D317).** In Sean's words: "Heave / roll / pitch are all captured by suspension behavior and so shouldn't be counted. Each suspension component added to a tire adds 2 DOF per tire (a tire's vertical position and velocity)". As states, the numbers the solver carries besides the car's place on the map:

| What moves | States |
|---|---|
| dt7dof: forward, sideways and yaw speed, and 4 wheel spins | 7 |
| the 4 wheels up and down: a height and a speed each | 8 |
| **total** | **15** |

Counted strictly, a height and its speed are one degree of freedom and two states, so these 15 are states.

**Q407, asked before step 2 is built:** the springs and dampers need the body's height at each corner, so the model needs a rule for heave, roll and pitch.
- (A) They follow at once from the four spring forces and the car's acceleration, by equilibrium. 15 states, as Sean counts; the body then has no bounce or roll motion of its own (near 1 Hz on a car).
- (B) The body moves by its own mass and inertias: 6 more states, 21 in all.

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
- **Q407:** heave, roll and pitch (A) by equilibrium, 15 states, or (B) with the body's own motion, 21 states (section 3).

## Change log
- 2026-12-23 00:03, Claude: first write (D278).
