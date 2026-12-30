# Design: suspension models, from one wheel to the whole car

*Parked until the slate is clear (D279), then next (D278). Three steps: one wheel on a moving road (W155); a suspension at every wheel of the four-wheel car (W156); the suspension's kinematics, which give anti-dive and anti-squat (W157).*

*Words: the **body** (sprung mass) is what the springs carry; a **wheel** here includes the hub and brake that move with it (unsprung mass). **Heave** is the body moving straight up and down. **Lift-off** is a tire leaving the road: it can push, never pull. **Wheel hop** is the wheel bouncing between road and spring, near 10 Hz on a car.*

**Status:** IN WORK (D332); plan of 2026-12-23, updated 2026-12-29: the forces are now shared functions for any number of wheels, and the quarter-car uses them (section 1.1). Built so far: the simplest member of the family, a quarter-car on a rigid tire (`fcn_VD_suspensionQuarterCarRigidTire`, 2 states, D320), and the same with a tire that flies and limited travel (`fcn_VD_suspensionQuarterCarAirborne`, 4 states, D323), and step 1 itself in MATLAB (`fcn_VD_suspensionQuarterCarFlexibleTire`, 4 states with the tire's own spring, D326), with a round tire and a pivot arm as options. Still open in step 1: Simulink. Between steps 1 and 2 come two half-cars at steady speed: front and rear axle, which pitches (built, section 2.1, W187), and left and right wheel, which rolls (built, section 2.2, W191). Braking, accelerating and the pivot arm wait until the four-wheel car works at steady speed (D341). Q358 is answered (15, D317); Q407 comes up before step 2; step 1 does not depend on it.

## Review now
1. **Q407, what the body's heave, roll and pitch follow from** (section 3). Sean answered the count (Q358): 15.
2. The four-wheel car's demo has Sean's five panels (section 3.1, D346).
3. The demos each step will show (sections 2 to 4), since nothing merges before Sean has approved them (D269).

## 1. Why, and what is asked
Sean, 2026-12-23: "a range of suspension models (2DOF base-excited suspension example, e.g. one wheel, that includes lift-off testing; and a suspension at each wheel - this adds 8 states, 2 for each tire, and thus produces a 15DOF model)", then "a combined suspension with kinematics so that anti-dive, anti-pitch, and anti-squat behavior can be included within the 15dof model". The standard maneuvers (W153) follow, once there are "dynamic load transfer effects and terrain-aware response".

Today dt7dof moves load between its tires at once, from the last step's acceleration: no body motion, no bounce, no road height. What already helps:
- `fcn_VD_roadSurface` gives the height and the slope of the ground under each tire.
- The vehicle file has fields for the roll and pitch inertias (`Ixx`, `Iyy`).
- Missing from the vehicle file: wheel mass, spring and damper rates, anti-roll bars, the tire's vertical stiffness, suspension travel. Each needs a value with a source, or a mark as estimated.

### 1.1 The functions every model shares (W190, D336)
A model of a car on springs has two kinds of parts. The **forces** are the same for a quarter-car, a half-car and a four-wheel car; there are just more of them. The **body equation**, what those forces push on, is each model's own.

| Shared part, for any number of wheels at once | Function |
|---|---|
| The springs, dampers, wheels and tires, one row per wheel | `fcn_VD_fillSuspensionCorners` |
| The road's height under each tire, and how fast it changes as the tire drives on | `fcn_VD_suspensionRoadMotion` |
| Spring, damper and rubber stops | `fcn_VD_suspensionForces` |
| A bar between left and right wheel | `fcn_VD_suspensionAntiRollForces` |
| The road's push on the tire, never a pull | `fcn_VD_suspensionTireForces` |
| Each wheel's acceleration | `fcn_VD_suspensionWheelAccelerations` |

| Model | Its body equation |
|---|---|
| Quarter-car | `bodyAcceleration = suspensionForce/bodyMass - g` |
| Half-car (`fcn_VD_suspensionHalfCarDerivatives`) | the same with two forces, and one for pitch (or for roll, seen from the rear) |
| Four wheels | the same with four forces, one for pitch and one for roll |

The quarter-car is the simplest place to see this: `fcn_VD_suspensionQuarterCarDerivatives` calls the shared functions and adds that one line, for a rigid tire (2 states) or one that can be compressed (4 states). DEMO case 10001 in its test drives a whole quarter-car over a speed bump in a few lines.

**The road is a separate item**, a structure with a grid of heights along and across the road (`Documentation_VDClass_RoadSurface.md`). Driving over other ground changes only that structure.

**One contact point on a smoothed road** (Q420 A, D337). A single point below the wheel feels a square edge at full height, and gives a far too large force. `fcn_VD_roadSurfaceTireEnvelope` rolls a circle of the tire's size over the road once, before the drive; one point on that road comes close to a round tire:

![A 5 cm deep pothole at 20 m/s. Above: the road, and the road smoothed by the tire's circle. Below: the normal force of a round tire, of one point on the road as it is, and of one point on the smoothed road](../Images/SuspensionModels_tireOnPothole.png)

The peak force in this pothole is 6.5 kN with the round tire and with the smoothed road, and 21.7 kN with one point on the road as it is. Differences from the round tire at 20 m/s (RMS, as a share of the force's own variation):

| Road | One point, road as it is | One point, smoothed road | Body, largest difference, smoothed |
|---|---|---|---|
| Step up, 5 cm | 72% | 12% | 0.4 mm |
| Pothole, 0.5 m long, 5 cm deep | 98% | 4% | 0.04 mm |
| Bump, 0.3 m long, 5 cm high | 68% | 10% | 0.5 mm |
| Rough road, 1 cm RMS, waves of 0.5 to 20 m | 2% | 2% | 0.01 mm |

What is left out: the circle is rigid, it rolls along the road only (not across), a smoothed road belongs to one tire radius, and the push backward and forward that a round tire feels at an edge is missing. None of these forces has been compared with a measured tire.

**Checked:** the quarter-cars give the same answers as before the split, to rounding (largest difference of any state 2E-14, over 13 runs: potholes, a ramp into the air, a pivot arm, a round tire, rough road). Four wheels in one call equal four calls, exactly.

**Time step** (Q422, D338): both quarter-cars take steps of at most 1 ms inside, whatever times are asked for (`InternalStep`). What sets the step is how short the road's edges are, more than the car's frequencies (1.5 Hz body, 16 Hz wheel). Largest errors at 5 to 40 m/s, against steps of 0.05 ms (2 states) and 0.1 ms (4 states), over a 5 cm pothole, a 15 cm hole that reaches the stops, and rough ground:

| Model | Body | Tire force, RMS, share of the force at rest |
|---|---|---|
| Rigid tire, 2 states | 0.11 mm | |
| Flexible tire, smoothed road | 0.05 mm | 0.2% |
| Round tire, also on a pivot arm | 0.03 mm | 0.07% |
| Flexible tire, one point on square edges | 0.7 mm | 2.5% (0.6% with 0.25 ms) |

With the rigid tire, the road's speed goes straight into the damper, and a step that jumped over an edge used to miss that push: a 5 cm pothole at 20 m/s was 3 mm off with 1 ms steps and 178 mm with 10 ms. The solver now follows `w = zDot - (c/m)*zr` in place of the body's speed, which needs only the road's height.

**Speed:** one simulated second takes about 0.08 s (it was 0.41 s) with one contact point and 0.03 s with a rigid tire. The road lookup reads the grid of heights directly (`fcn_VD_roadSurfaceGridHeights`), and takes no longer on a road with 100,000 lines than on one with 10. Smoothing 100 m of rough ground takes 0.9 s, since a quarter-car now smooths only the line it drives on; a half-car or four-wheel car should smooth its road once, before its runs.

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

### 2.1 Between steps 1 and 2: the half-car that pitches (W187), built
`fcn_VD_suspensionHalfCarPitch`, with its equations in `fcn_VD_suspensionHalfCarDerivatives`, which serve the roll half-car too (only the arms differ). One side of the car, seen from the side: half of the body on its front and rear wheel. The body moves up and down (heave) and turns nose up or down (pitch).

**States (8):** the body's height and speed, its pitch and pitch rate, and a height and a speed for each wheel. Pitch is positive nose down (README C2).

**What is new is only the body equation.** The springs, tires, wheels and road come from section 1.1, with two rows, front and rear:

    height of the body above the front wheel = z - a x pitch;   above the rear wheel = z + b x pitch
    half the body's mass    x its acceleration       = front force + rear force - weight
    half the pitch inertia  x its pitch acceleration = - a x front force + b x rear force

with a and b the distances from the center of mass to the front and rear axle. The rear wheel meets the same road one wheelbase later.

**Inputs:** the road and a constant speed. Braking and accelerating are left out: without the pivot arm effects a half-car is wrong in them (Sean, Q423 B, D341).

**Values, 2013 Prius:** wheelbase 2.7 m, a = 1.07 m, b = 1.63 m, from the vehicle file. The pitch inertia is 750 kg m² for half the body: half of the whole car's 1700, times the body's share of the mass (an estimate; the body's own is not published). Front and rear springs both keep 1.5 Hz.

**When the ends do not feel each other** (Sean, Q424): with inertia `mass x a x b`, a push at the front does not move the rear at all. This car has 70% of that. More makes the rear follow the front, less makes it go the other way.

| What | Result |
|---|---|
| Natural frequencies (scratch prototype, a = 1.10 m) | heave 1.5 Hz, pitch 1.8 Hz, wheels 16 Hz |
| 8 cm speed bump at 5, 10 and 20 m/s | largest pitch 1.7, 1.6 and 1.1 degrees; largest force on the front tire 7.6, 10.6 and 14.1 kN (3.8 at rest) |
| This car against two separate quarter-cars, that bump at 10 m/s | up to 9 mm apart in front, 12 mm in the rear |
| One simulated second | 0.11 s |

**Checked**
- With inertia `mass x a x b`, each end moves as a quarter-car: within 1E-9 m in front and 6E-7 m in the rear.
- On a level road nothing moves, and the two tire forces add up to the weight.
- Waves with 1, 1.5, 2 and 2.5 of them between the wheels: the steady motion equals the closed-form answer of the linear equations, within 2E-5 (m, rad).
- In the air, the center of mass falls at exactly g and the angular momentum does not change.
- On the rubber stops at 20 m/s, 1 ms steps give the same as 0.2 ms, within 0.2 mm.

**Demo:** `script_demo_VD_halfCarPitch`, seven panels, explained in `Documentation_VDClass_DemoExplanation_HalfCarPitch.md`.

**What comes next, in Sean's order (D341):** the roll half-car (built, section 2.2), the four-wheel car at steady speed (section 3), and only then braking, accelerating and the pivot arms (D326, section 4). Simulink follows MATLAB (L032).

### 2.2 The half-car that rolls (W191), built
`fcn_VD_suspensionHalfCarRoll`. Seen from the rear: half of the body's mass on a left and a right wheel. The body moves up and down (heave) and leans (roll). 4 degrees of freedom, 8 states, as in section 2.1, and the same equations (`fcn_VD_suspensionHalfCarDerivatives`): only the arms differ, half the track to each side, and roll is positive right side down. Both half-cars are driven by one function, `fcn_VD_suspensionHalfCarSimulate`; the pitching one gives the same answers as before, to the last bit.

**Inputs:** a road whose height differs from left to right (the grid of `fcn_VD_roadSurface`, one line per wheel), and a constant speed, straight ahead. Cornering is left out for the reason braking is (D341): how much of the tires' side force rolls the body depends on the suspension's arms (the roll center).

**Values, 2013 Prius, from the vehicle file:** half the track is 0.76 m. The whole car's roll inertia is given as 350 kg m², so about 155 for half the body by its share of the mass. That is 0.44 x mass x (half track)², an estimate of the same kind as the pitch inertia.

**An anti-roll bar** (Q427 A: an option, off by default) is a spring between the two sides: it pushes only when one suspension is shorter than the other. It makes roll stiffer and leaves heave alone. The right wheel over the 8 cm bump at 10 m/s, inertia mass x (half track)²:

| Anti-roll bar | Largest roll | The left side of the body moves |
|---|---|---|
| none | 1.7 degrees | 0 mm |
| half as stiff as a spring | 2.1 degrees | up to 10 mm |
| as stiff as a spring | 2.4 degrees | up to 18 mm |

On a one-sided bump the bar makes things worse: it carries the bump to the other side. What it is for, less roll in a corner, this model cannot show.

**Checked**
- With inertia mass x (half track)² and no bar, each side moves as a quarter-car, within 1E-9 m on the road as it is. On a smoothed road within 0.2 mm, since smoothing two lines at once leaves out other grid lines than one at a time.
- The same bump on both sides gives no roll, with or without a bar; opposite waves give no heave; left and right swapped give the mirrored motion.
- On waves, with a bar, the steady motion equals the solution of the linear equations written out by hand, within 2E-5 (m, rad).
- On the rubber stops at 20 m/s, 1 ms steps give the same as 0.2 ms, within 0.2 mm and 5E-4 rad.

**Demo:** `script_demo_VD_halfCarRoll`, six panels (Q428 A), explained in `Documentation_VDClass_DemoExplanation_HalfCarRoll.md`.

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

Claude, 2026-12-28: (A) works with springs alone. With dampers the forces also depend on how fast the body moves, so heave, roll and pitch each need a state again: 18, not 15.

**Tested 2026-12-29** (scratch, `claudeRun_W156_probe.m`): a four-wheel car with springs and dampers over an 8 cm bump at 10 m/s, the front wheels first, then the rear ones

| | (A) equilibrium | (B) own mass |
|---|---|---|
| How much the springs change length | 0.0 cm | 5.6 cm |
| Largest heave of the body | 8.5 cm | 2.5 cm |
| Largest acceleration of the body, up or down | 372 m/s² | 11 m/s² |
| Largest force on a front tire | 16.2 kN | 10.8 kN |

With (A) the suspension does nothing on such a road. A body in equilibrium is always carried by the same forces, so its springs never change length, and it copies the wheels. All models built so far (quarter-cars and both half-cars) use (B). In degrees of freedom, (B) joined to dt7dof has 14: 3 in the plane, 4 wheel spins, heave, roll, pitch and 4 wheels up and down. Claude recommends (B).

### 3.1 The four-wheel car at steady speed: an outline, not built
Sean (Q429 B, D346): the demo also steers, so steering and the tires' side forces come in now; braking and accelerating wait (D341). The part that moves up and down is described here, how it joins dt7dof in section 3.2. With (B) of Q407 it has 7 degrees of freedom (heave, roll, pitch, 4 wheels), 14 states.

**Reused as they are:** all shared functions of section 1.1, for four wheels, in the order FL, RL, RR, FR (README C5); the anti-roll bar, one per axle; the road as a separate grid of heights (`fcn_VD_roadSurface`), with a line for each wheel. New are the body equation, three lines instead of two, and a function to drive it.

**Values, 2013 Prius:** body 1224 kg; pitch inertia 1508 and roll inertia 310 kg m², the vehicle file's 1700 and 350 times the body's share of the mass: estimates, as for the half-cars.

**Tried in scratch:**
- Four wheels have four ways to move: all alike (only heave), left against right (only roll), front against rear (only pitch), and **diagonals against each other: the body stays still and only the springs work**. That last one, called warp, no smaller model has.
- Four corners cannot all be separate, whatever the inertias. With roll inertia mass x (half track)² and pitch inertia mass x a x b, a push at the front left still moves the other three corners, one of them the other way. The rule of the half-cars holds for front against rear and for left against right, not for one corner alone.

**Demo**, Sean's panels (D346), in real time
1. The model with its motions.
2. A bump under the right wheels at lower speeds: the suspension's deflection in front, then in the rear, and the body's motion with it.
3. Road patterns that isolate one motion of the body: pure heave, pure roll, pure pitch, and warp, where only the springs move.
4. Rough ground from the road grid: all four tires at once, and the body's motion.
5. Steering on a flat road, seen from the front so the wheels' steering shows: constant to the right, constant to the left, then a sine of growing amplitude that excites roll. The question: does a wheel lift when the steering reverses?

**A first estimate for panel 5:** in a steady turn the inner wheels lift at a sideways acceleration of g x half track / height of the center of mass, about 9.81 x 0.76 / 0.54 = 13.8 m/s², or 1.4 g. Tires on dry asphalt give about 1 g or less, so a steady turn does not lift a wheel of this car; only the roll swinging past its steady angle could. If none lifts, a higher center of mass (a loaded roof, an SUV) would show it.

**How side forces roll the body:** without suspension arms, all of it goes through the springs (roll center on the ground, the 0% of section 4). Real arms carry part of it directly, so this car rolls more than a real one. To be said in the demo.

**Checks:** left and right alike, it is the half-car that pitches; front and rear alike, the half-car that rolls; the four ways against the exact steady solution; mirrored left to right, the mirrored motion; on level ground nothing moves.

### 3.2 Then joined to dt7dof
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
- 2026-12-30 09:46, Claude: section 3.1, Q429 answered: B, Sean's five panels, with steering (D346).
- 2026-12-29 23:27, Claude: section 3, a test of Q407; section 3.1, the outline of the four-wheel car at steady speed (W156).
- 2026-12-29, Claude: section 2.2, the half-car that rolls, outlined and then built (W191). Q427, an anti-roll bar: A, an option that is off by default. Q428, its demo: A, the six panels outlined. The outline's numbers for the bar came from a first try on the unsmoothed road (1.6, 1.9 and 2.2 degrees; 0, 9 and 16 mm).
- 2026-12-29, Claude: section 2.1, the half-car that pitches, outlined and then built (W187). Q423, its inputs: B, the road only. Q424, its demo: no braking, four waves, and a panel on the pitch inertia (D341).
- 2026-12-29 15:07, Claude: section 1.1, the shared functions, built (W190; Q418 A, D336) and the smoothed road (Q420 A, D337).
- 2026-12-23 00:03, Claude: first write (D278).
