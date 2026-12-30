# Design: the four-wheel car on its suspension, and its demo

*One rigid body on four springs, dampers, wheels and tires, that drives, steers, heaves, rolls and pitches (W156). This page holds the model's states, free body diagrams, equations and demo. The shared suspension functions and the smaller models are in `Documentation_VDClass_SuspensionModels.md`; the road is in `Documentation_VDClass_RoadSurface.md`.*

*Words: a **state** is one number the solver carries. A **degree of freedom** is one independent way to move; it usually has two states, a position and a speed. The **wheel** here is everything that moves with it: tire, rim, hub, brake.*

**Status:** DESIGN, 2026-12-30, Sean Brennan (drafted with Claude). Not built yet.

## Review now
1. **Section 1**, Sean's list of states, with Claude's comments. The total, 24, is right.
2. **Section 2**, the free body diagrams.
3. **Q430** (the wheels' mass) and **Q431** (the model's name), under "Open questions".

## 1. The states
Sean's list (2026-12-30 10:04, D347): 21 states, and 3 more from integrating the car's place on the map. **The count of 24 is right**, and it settles Q407: the body moves by its own mass and inertias (B).

| Part | States | How many | Sean's items |
|---|---|---|---|
| Body, along the ground | longitudinal, lateral and yaw velocity `U`, `V`, `r` | 3 | 1, 2, 3 |
| Body, place on the map | `X`, `Y`, yaw angle `Phi` | 3 | the 3 "from integration" |
| Body, up and down, roll, pitch | height `z`, roll `φ`, pitch `θ`, and the rate of each | 6 | 16 to 21 |
| Wheels, spinning | `omegaFL`, `omegaRL`, `omegaRR`, `omegaFR` | 4 | 4 to 7 |
| Wheels, up and down | the height of each wheel and its rate | 8 | 8 to 15 |
| **Total** | | **24** | |

Sean's grouping holds too: 12 for the rigid body, 4 for the spins, 8 for the four wheels up and down.

**Claude's comments on the list**
1. **24 states, but 14 degrees of freedom.** The body has 6, the spins 4, the wheels up and down 4. Each has a position and a speed, which would make 28. The 4 spin angles are left out, since no force depends on them: 24.
2. **Items 8 to 11 mix two different speeds.** The list says "tire compression velocity" for tires 1 and 2, and "suspension velocity" for tires 3 and 4. Neither is the state. The state is the same for all four: the wheel's own vertical velocity, the rate of items 12 to 15. The other two follow from it (figure below):
   - tire compression velocity = rate of the road's height - the wheel's velocity
   - suspension velocity = the body's velocity above the wheel - the wheel's velocity
3. **Sean's note is right:** position and velocity at the top of each suspension follow from the body's states, with no states of their own: `z + y·φ - x·θ`.
4. **`U` and `V` are not the rates of `X` and `Y`.** They are measured along the car, `X` and `Y` on the map; the yaw angle turns one into the other. They still count as one pair each.
5. **Steady speed.** `U` stays a state. The driver holds it with a small torque on the driven wheels, since steering slows the car. That torque is an input, not a state.
6. **Not counted, because they are options:** the steering actuator's own state, and the 4 lagged tire forces of a tire with a relaxation length.

![One corner: the road's height is given, the wheel's height and its rate are the two states, and the body's height above the wheel follows from heave, roll and pitch. The spring's length change and the tire's compression are differences between them.](../Images/FourWheelSuspension_corner.png)

**The order in the code** (README C4 and C5): `[X Y Phi | U V r | omegaFL omegaRL omegaRR omegaFR | z zDot roll rollRate pitch pitchRate | zFL zFLDot zRL zRLDot zRR zRRDot zFR zFRDot]`. Sean's tire 1 is the front left, 2 the rear left, 3 the rear right, 4 the front right.

## 2. Free body diagrams
Axes: x forward, y to the left, z up. Signs: roll positive right side down, pitch positive nose down, yaw positive to the left (README C1, C2). Each arrow is drawn in its positive direction, unless the figure names a turn or braking.

### 2.1 One wheel
![One wheel from the rear and from its right side. The road pushes up with N and sideways with F_y, and forward with F_x. The suspension pushes down with S, the arms hold the wheel with R and M, and gravity pulls.](../Images/FourWheelSuspension_wheelForces.png)

| Force on the wheel | From | How it is found |
|---|---|---|
| `N` | the road, up | the tire's own spring and damper; never below 0 |
| `Fx`, `Fy` | the road, along and across the wheel | the brush tire, as in dt7dof, with this `N` |
| `S` | spring, damper, rubber stops and anti-roll bar, down | the change in the suspension's length, and its rate |
| `Rx`, `Ry`, `M` | the suspension's arms | they carry the wheel along with the body; they drop out of the equations |
| `T` | drive and brake torque | an input |

### 2.2 The body
![The body from the rear in a left turn: spring forces up at both sides, its weight at the center of mass, and the arms' side force at the height of the ground, which rolls the right side down.](../Images/FourWheelSuspension_bodyRear.png)

![The body from its right side: the front and rear springs push up at the distances a and b from the center of mass, and braking pulls back at the height of the ground, which pushes the nose down.](../Images/FourWheelSuspension_bodySide.png)

**Where the arms push is the model's main assumption.** Real arms push the body somewhere between the ground and its center of mass (the roll center). This model has no arms, so the push acts at the height of the ground, and all of the rolling moment goes through the springs. The car therefore rolls more than a real one. The arms come in step 3 (W157).

### 2.3 The whole car from above
![The whole car from above: the tires' forces along and across each wheel, the front wheels steered, and the velocities U, V and the yaw rate r.](../Images/FourWheelSuspension_carFromAbove.png)

This part is dt7dof as it is.

## 3. Equations
`m` is the whole car's mass and `h_c` the height of its center of mass; `m_b`, `h_b` the body's, `m_t` one wheel's. `x_i`, `y_i` say where wheel i is. `Fx_i`, `Fy_i` are here already turned from the wheel's direction to the car's. `ax = dU/dt - r V` and `ay = dV/dt + r U` are the accelerations of the point on the ground below the car.

| Motion | Equation |
|---|---|
| Along | `m ax + m h_c d²θ/dt² = Σ Fx_i` |
| Across | `m ay - m h_c d²φ/dt² = Σ Fy_i` |
| Yaw | `Izz dr/dt = Σ (x_i Fy_i - y_i Fx_i)` |
| Heave | `m_b d²z/dt² = Σ S_i - m_b g` |
| Roll | `Jx d²φ/dt² = m h_c ay + m g h_c φ + Σ y_i S_i` |
| Pitch | `Jy d²θ/dt² = - m h_c ax + m g h_c θ - Σ x_i S_i` |
| Wheel i, up and down | `m_t d²z_i/dt² = N_i - S_i - m_t g` |
| Wheel i, spin | `Iw dω_i/dt = T_i - R Fx_i` |

with the inertias about an axis on the ground, `Jx = Ixx,b + m_b h_b² + 4 m_t R²`, and `Jy` the same with `Iyy,b`.

**How to read them**
- **Springs, dampers, tires and wheels** are the shared functions, for four wheels at once. **Along, across, yaw and spin** are dt7dof's, plus one term each where a rolling or pitching body moves its mass. **Heave, roll and pitch** are new.
- **`m g h_c φ`: a leaning car leans further**, because its weight moves to the outside. The half-cars left this out. It is 13% of the springs' and tires' stiffness against roll, so it matters for a wheel lift.
- **Across and roll are solved together**, two equations with two unknowns, since each holds the other's acceleration. The same for along and pitch.
- **Loads:** in a steady turn the tires' loads add up to dt7dof's load-transfer formula, plus that lean.

**Checked before building** (scratch, `claudeRun_W156_equations.m`): the equations up and down, across and along against a second derivation from the car's energies, with exact sines and cosines. The difference shrinks 60 to 500 times each time the motion shrinks 10 times, as it should when only small-angle terms are left out. Not in that check: yaw, spin, dampers and tire forces.

**Left out:** products of two rates (such as roll rate x yaw rate), the wheels' spin as gyroscopes and its reaction on pitch, tire forces from camber, and the wheels' steering inertia.

## 4. Values, 2013 Prius

| Value | Number | Source |
|---|---|---|
| Whole car: mass, height of the center of mass | 1380 kg, 0.540 m | vehicle file |
| Distances a and b, track | 1.07 m, 1.63 m, 1.52 m | vehicle file |
| Body mass | 1224 kg | Sean (D320), from a search summary: an estimate |
| Body, roll and pitch inertia | 310 and 1508 kg m² | the vehicle file's 350 and 1700 times the body's share of the mass: estimates |
| Yaw inertia | 1800 kg m² | vehicle file |
| Springs and dampers | 1.5 Hz, damping ratio 0.45 | Sean (D319) |
| Tire, up and down | 200 kN/m, damping ratio 0.04 | Sean (D326) |
| Wheel mass | **20 kg or 39 kg** | Q430 |

## 5. What the small tests showed
- **Q407, the body in equilibrium or with its own mass:** in equilibrium the springs never change length on a bump under both sides, and the suspension does nothing. The table is in `Documentation_VDClass_SuspensionModels.md`, section 3.
- **Four ways to move:** all wheels alike (only heave), left against right (only roll), front against rear (only pitch), and diagonals against each other, **warp**: the body stays still and only the springs work. No smaller model has it.
- **Four corners cannot all be separate.** With roll inertia mass x (half track)² and pitch inertia mass x a x b, a push at the front left still moves the other three corners. The half-cars' rule holds for front against rear and for left against right, not for one corner alone.

## 6. The demo
Sean's panels (Q429 B, D346), in real time:
1. The model with its motions.
2. A bump at lower speed under the right side: the suspension's deflection in front, then in the rear, and the body's motion with it.
3. Road patterns that isolate one motion of the body: pure heave, pure roll, pure pitch, and warp.
4. Rough ground from the road grid: all four tires at once, and the body's motion.
5. Steering on a flat road, seen from the front so the wheels' steering shows: constant to the right, constant to the left, then a sine of growing amplitude that excites roll. The question: does a wheel lift when the steering reverses?

**What to expect in panel 5, by hand:** the inner wheels lift at a steady sideways acceleration of 1.4 g for a car that does not lean, and 1.2 g with this car's lean. Tires on dry asphalt give about 1 g or less (general knowledge, not looked up). So a steady turn should not lift a wheel; roll that swings past its steady angle might. If none lifts, a car with a higher center of mass can show it.

**Pure motions are only pure on a car with its center of mass midway between the axles**, as in the half-car's demo; panel 3 then uses such a car. And with tires that hold the road sideways, a rolling body also pushes them sideways, which the half-car that rolls does not have.

## Plan
1. The model in MATLAB: its derivatives, then a function to drive it, each with its test.
2. The demo, Sean's look.
3. The same in Simulink (L032).
4. Braking and accelerating (D341), then the suspension's arms (W157).

**Reused as they are:** the tire, the road, the steering actuator, tire relaxation and the anti-lock brakes. Only the tires' loads change: they come from the springs and the road instead of the load-transfer formula.

**Ideas for later demos** (from the first plan): the same lane change in dt7dof and in this model, with the four loads; braking, where the nose dips; one wheel over a bump in a turn; the low-friction demo's roads driven again (W124).

**Tests to build**
- On level ground, straight ahead, nothing moves.
- Without steering and side forces, and without the lean term: left and right alike it is the half-car that pitches; front and rear alike, the half-car that rolls.
- With very stiff springs it gives dt7dof's path and speeds.
- In a steady turn, the loads are the load-transfer formula plus the lean.
- The four ways to move, against the exact steady solution; mirrored steering and road give the mirrored motion.
- The inner tire's load reaches 0 and stays there.

## Tests for the user
(none yet)

## Open questions
**Q430.** What does one wheel weigh, everything that moves with it included? The body's 1224 kg and four wheels of 20 kg add up to 1304 kg, 76 kg less than the vehicle file's 1380.
- (A) 39 kg: the car then weighs 1380 kg, and it fits the 38 to 42 kg (front) and 32 to 40 kg (rear) in the summary Sean attached for D320. The front wheels hop at 12 Hz instead of 17. The approved quarter-car and half-cars keep 20 kg. *Recommended*
- (B) 20 kg, as in the smaller models, with the 76 kg added to the body.

**Q431.** What is the model called? By README C4 a name counts degrees of freedom without the place on the map.
- (A) `dt14dof`, double track, 14 degrees of freedom: dt7dof's 7, plus heave, roll, pitch and 4 wheels up and down. *Recommended*
- (B) Another name, which Sean gives; the earlier notes say "the 15 dof model".

## Change log
- 2026-12-30, Claude: first write, from Sean's list of states and his request for free body diagrams (D347; closes Q407: B). The outline came from `Documentation_VDClass_SuspensionModels.md`, section 3.1. The first estimate of the wheel lift there, 1.4 g, left out the lean; with it, 1.2 g.
