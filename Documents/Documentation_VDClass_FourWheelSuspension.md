# Design: dt14dof, the four-wheel car on its suspension, and its demo

*One rigid body on four springs, dampers, wheels and tires, that drives, steers, heaves, rolls and pitches (W156). This page holds the model's states, free body diagrams, equations and demo. The shared suspension functions and the smaller models are in `Documentation_VDClass_SuspensionModels.md`; the road is in `Documentation_VDClass_RoadSurface.md`.*

*Words: a **state** is one number the solver carries. The **order** of a model is how many states it has. A **degree of freedom** is one independent way to move. Section 1.1 says how the two differ. The **wheel** here is everything that moves with it: tire, rim, hub, brake.*

**Status:** BUILT in MATLAB, 2026-12-30, Sean Brennan (drafted with Claude): `fcn_VD_dt14dofParameters`, `fcn_VD_dt14dofDerivatives` and `fcn_VD_dt14dofRK4` in `Functions/dt14dof_MATLAB/`, and the demo `script_demo_VD_dt14dofSuspension`, approved by Sean (T033b, D353). BUILT in Simulink the same day: `fcn_VD_dt14dofSimulink` and `mdl_VD_dt14dofModel` in `Functions/dt14dof_Simulink/`; its demo panel approved by Sean (T035, D354).

## Review now
(nothing waits for Sean here)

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
1. **24 is the model's order**, and the length of the vector the Runge-Kutta solver steps. In mechanics it has 14 degrees of freedom; section 1.1 has both counts.
2. **Items 8 to 11 mix two different speeds.** The list says "tire compression velocity" for tires 1 and 2, and "suspension velocity" for tires 3 and 4. Neither is the state. The state is the same for all four: the wheel's own vertical velocity, the rate of items 12 to 15. The other two follow from it (figure in section 2.1):
   - tire compression velocity = rate of the road's height - the wheel's velocity
   - suspension velocity = the body's velocity above the wheel - the wheel's velocity
3. **Sean's note is right:** position and velocity at the top of each suspension follow from the body's states, with no states of their own: `z + y·φ - x·θ`.
4. **`U` and `V` are not the rates of `X` and `Y`.** They are measured along the car, `X` and `Y` on the map; the yaw angle turns one into the other. They still count as one pair each.
5. **Steady speed.** `U` stays a state. The driver holds it with a small torque on the driven wheels, since steering slows the car. That torque is an input, not a state.
6. **Not counted, because they are options:** the steering actuator's own state, and the 4 lagged tire forces of a tire with a relaxation length.

**The sequence in the code** (README C4 and C5): `[X Y Phi | U V r | omegaFL omegaRL omegaRR omegaFR | z zDot roll rollRate pitch pitchRate | zFL zFLDot zRL zRLDot zRR zRRDot zFR zFRDot]`. Sean's tire 1 is the front left, 2 the rear left, 3 the rear right, 4 the front right.

### 1.1 Order and degrees of freedom
Sean (2026-12-30): degrees of freedom "correspond to the dimension of the state space, which in turn is equal to the size of the vector that is used in the Runga Kutta solver"; "perhaps 'order' is better to use than 'degrees of freedom' to clarify?" **Claude: yes. "Order" is the exact word for that number, and it is the one to use with students of differential equations.**

- **Order** = number of states = number of first-order differential equations = length of the solver's vector.
- **Degrees of freedom**, in mechanics = number of independent ways to move = number of independent velocities. A spring does not change this number. A mass on a spring has 1 degree of freedom, and its equation, `m x'' + c x' + k x = 0`, is 2nd order.

**Where the two seemed to be the same.** A spring makes a force depend on a position. Without one, the position has no say in the motion: a sliding mass with friction, `m v' = -c v`, is 1st order, and its position is only an integral on the side. dt7dof has no springs, so its 7 degrees of freedom and its 7 speeds are the same number, once its place on the map is left out. With springs, each position is a state of its own, and the two counts part. That is Sean's point about springs: they raise the order, not the degrees of freedom.

| Model | Degrees of freedom | Order, without the place on the map | With `X`, `Y`, `Phi`: the solver's vector |
|---|---|---|---|
| Quarter-car, rigid tire | 1 | 2 | (no map) |
| Quarter-car, flexible tire | 2 | 4 | (no map) |
| Half-car, pitch or roll | 4 | 8 | (no map) |
| st2dof | 2 | 2 | 5 |
| st5dof | 5 | 5 | 8 |
| dt7dof | 7 | 7 | 10 |
| **This car** | **14** | **21** | **24** |

The names st2dof, st5dof and dt7dof fit both readings, as long as the place on the map is left out (README C4). Counted as the solver's vector they would be 5, 8 and 10. This model's name counts degrees of freedom, as theirs do: **dt14dof** (Sean, Q432 A, D349). Every text that names a model gives its order too: "dt14dof, order 21 (24 if its body-fixed velocities are also integrated to global position and heading)" (reworded by Sean, D351).

## 2. Free body diagrams and equations
Axes: x forward, y to the left, z up. Signs: roll `φ` positive right side down, pitch `θ` positive nose down, yaw positive to the left (README C1, C2). Each arrow is drawn in its positive direction, unless the figure names a turn or braking. All heights are measured from rest. A dot is a rate: `ė = de/dt`.

**Which masses there are:** the body, and four wheels. The wheels' mass is not part of the body's. The equations of each stand alone first; section 3 puts them together.

### 2.1 What is connected to what
![One corner, not a free body diagram. From the road up: the tire's spring and damper side by side, the wheel, the suspension's spring and damper side by side, the body. The road's height is given, the wheel's height and its rate are two states, the body's height above the wheel follows from heave, roll and pitch.](../Images/FourWheelSuspension_corner.png)

    height of the body above wheel i     z_b,i = z + y_i φ - x_i θ
    length change of the suspension      e_i   = z_b,i - z_t,i
    compression of the tire, from rest   q_i   = z_r,i - z_t,i

### 2.2 One wheel, up and down
![Three pieces cut apart: the body at corner i, the wheel, and the road. The suspension's spring and damper push the body up and the wheel down with the same forces. The tire's spring and damper push the wheel up and the road down. The wheel's weight pulls it down.](../Images/FourWheelSuspension_wheelUpDown.png)

    suspension   S_i = S_0,i - k_i e_i - c_i ė_i   + rubber stops + anti-roll bar
    tire         N_i = N_0,i + k_t q_i + c_t q̇_i,  or 0 where that is negative: the tire is in the air
    wheel        m_t z̈_t,i = N_i - S_i - m_t g

`S_0,i` and `N_0,i` are the forces at rest: the body's share of weight, and that plus the wheel's. **The tire's damper is small but not zero:** `c_t` is 223 N s/m, a damping ratio of 0.04, beside about 3100 N s/m in a front suspension damper. The code has had it since the first flexible tire (D326); only the first drawing left it out.

### 2.3 One wheel, its rotation
![One wheel from its right side. The torque T turns it forward. The road pushes forward at the ground, a radius R below the center, which turns it backward. The hub's forces, the weight and the road's upward push pass through the center.](../Images/FourWheelSuspension_wheelSpin.png)

    spin   I_w ω̇_i = T_i - R F_x,i

`T_i` is drive (+) or brake (-) torque, an input. `F_x,i` comes from the brush tire: it depends on how much faster or slower the tire turns than it rolls, and on `N_i`. Rolling resistance would move `N_i` a little ahead of the center; it is an option in dt7dof, off here.

### 2.4 One wheel, along the ground
![One wheel from the rear and from above. The road pushes it sideways with F_y and along with F_x, both turned by the steering angle. The suspension's arms hold it back with A_y, A_x and a moment M.](../Images/FourWheelSuspension_wheelSideways.png)

The tire's forces, turned from the wheel's direction to the car's by the steering angle `δ_i`:

    X_i = F_x,i cos δ_i - F_y,i sin δ_i
    Y_i = F_x,i sin δ_i + F_y,i cos δ_i

The arms (`A`) make the wheel move along the ground with the body, and lean with it:

    along    m_t (ax + R θ̈) = X_i - A_x,i
    across   m_t (ay - R φ̈) = Y_i - A_y,i
    moment   M_i = m_t R (ay - R φ̈) + m_t g R φ          (roll; the same with ax and θ for pitch)

`ax = U̇ - r V` and `ay = V̇ + r U` are the accelerations of the point on the ground below the car. The wheel's center is `R` above it.

### 2.5 The body, from the rear
![The body alone, from the rear in a left turn: the spring and damper forces up at both sides, its weight at its center of mass, the arms' side force at the height of the ground, and the arms' moment. The last two roll the right side down.](../Images/FourWheelSuspension_bodyRear.png)

    across   m_b (ay - h_b φ̈) = Σ A_y,i
    heave    m_b z̈ = Σ S_i - m_b g
    roll     I_xx φ̈ = Σ y_i S_i + h_b Σ A_y,i + Σ M_i + m_b g h_b φ

The last term is the lean: a leaning body's center of mass moves sideways by `h_b φ` over the wheels that carry it, which leans it further.

**Where the arms push is the model's main assumption.** Real arms push the body somewhere between the ground and its center of mass (the roll center). This model has no arms, so the push acts at the height of the ground, and all of the rolling moment goes through the springs, as if the roll axis lay on the ground. Whether a given real car leans less or more depends on its own roll axis: less if it is higher than this one, more if it is lower, as with a poor suspension setup (Sean, D351). What the arms do in braking and acceleration is in section 3.5; the height of the roll axis is in section 3.6.

### 2.6 The body, from its side
![The body alone, from its right side: the front and rear spring and damper forces push up at the distances a and b from the center of mass, its weight, and in braking the arms pull back at the height of the ground, which pushes the nose down.](../Images/FourWheelSuspension_bodySide.png)

    along    m_b (ax + h_b θ̈) = Σ A_x,i
    pitch    I_yy θ̈ = - Σ x_i S_i - h_b Σ A_x,i - Σ M_i + m_b g h_b θ

(here `M_i` is the arms' moment in pitch)

### 2.7 The body, from above
![The body alone, from above, without its wheels: the arms push it along and across at the four corners. The velocities U and V and the yaw rate r are marked at the center of mass.](../Images/FourWheelSuspension_bodyFromAbove.png)

    yaw   I_zz ṙ = Σ (x_i Y_i - y_i X_i)

`I_zz` is the whole car's, wheels included, so the tires' forces stand here, not the arms'.

## 3. The equations the solver uses
The arms' forces are not wanted, so they are taken out: add each wheel's equation along the ground to the body's, and the `A` and `M` cancel. What is left has the whole car's mass `m = m_b + 4 m_t` and the height `h_c` of its center of mass, `m h_c = m_b h_b + 4 m_t R`.

| Motion | Equation | From |
|---|---|---|
| Along | `m (U̇ - r V) + m h_c θ̈ = Σ X_i` | 2.4 + 2.6 |
| Across | `m (V̇ + r U) - m h_c φ̈ = Σ Y_i` | 2.4 + 2.5 |
| Yaw | `I_zz ṙ = Σ (x_i Y_i - y_i X_i)` | 2.7 |
| Heave | `m_b z̈ = Σ S_i - m_b g` | 2.5 |
| Roll | `J_x φ̈ = m h_c (V̇ + r U) + m g h_c φ + Σ y_i S_i` | 2.4 + 2.5 |
| Pitch | `J_y θ̈ = - m h_c (U̇ - r V) + m g h_c θ - Σ x_i S_i` | 2.4 + 2.6 |
| Wheel i, up and down (4) | `m_t z̈_t,i = N_i - S_i - m_t g` | 2.2 |
| Wheel i, spin (4) | `I_w ω̇_i = T_i - R F_x,i` | 2.3 |

with the inertias about an axis on the ground, `J_x = I_xx + m_b h_b² + 4 m_t R²`, and `J_y` the same with `I_yy`. **14 equations, one per degree of freedom.** Seven of them (heave, roll, pitch, four wheels up and down) hold a position too, so they count twice: order 21. The place on the map adds three first-order ones, `Ẋ = U cos Φ - V sin Φ`, `Ẏ = U sin Φ + V cos Φ`, `Φ̇ = r`: 24.

### 3.1 The car's frame turns: the terms `- r V` and `+ r U`
`U` and `V` are measured along the car, and the car's axes turn with the yaw rate `r`. Newton's law holds in a frame that does not turn, so the accelerations are not `U̇` and `V̇` alone:

    ax = U̇ - r V          ay = V̇ + r U

These are the same terms as in the other models. Without roll and pitch, the first two rows become

    U̇ = Σ X_i / m + r V          V̇ = Σ Y_i / m - r U

The second is st2dof's equation (`fcn_VD_st2dofDerivatives`: forces over mass, less `U*r`), and both are dt7dof's (`fcn_VD_wheelsStateEquation`). The terms stand in the **roll and pitch** rows too: in a steady turn `V̇ = 0`, and it is `m h_c r U` that leans the car. The first version of this section had only `ax` and `ay`, defined in section 2.4, so the terms could not be seen here (Sean, 2026-12-30 10:52).

**As the solver solves them:** the unknown rates on the left, everything known on the right.

    [  m       -m h_c ] [ V̇ ]   [ Σ Y_i - m r U                                ]
    [ -m h_c    J_x   ] [ φ̈ ] = [ m h_c r U + m g h_c φ + Σ y_i S_i            ]

    [  m        m h_c ] [ U̇ ]   [ Σ X_i + m r V                                ]
    [  m h_c    J_y   ] [ θ̈ ] = [ m h_c r V + m g h_c θ - Σ x_i S_i            ]

**Checked** (scratch, `claudeRun_W156_frame.m`) against accelerations from the car's energies, written in the fixed map frame, with yaw: `U` = 20 m/s, `V` = -0.5 m/s, `r` = 0.4 rad/s, no tire forces. Largest difference of any acceleration (m/s², rad/s²):

| Size of the roll, pitch and up-and-down motion | Section 3 | The same without the turning terms |
|---|---|---|
| Large (roll 6 degrees, 0.5 rad/s) | 0.28 | 8.2 |
| A tenth of that | 0.021 | 8.0 |
| A hundredth | 0.0021 | 8.0 |

**What is still left out:** the center of mass moves sideways as the body rolls, and that motion is turned by the yaw too. It adds small products to the accelerations of the mass at the height `h_c`:

    along    + h_c (2 r φ̇ + ṙ φ - r² θ)
    across   + h_c (2 r θ̇ + ṙ θ + r² φ)

With the large motion above, the largest is `2 h_c r φ̇` = 0.2 m/s², along the car. They shrink with the motion, as the table shows. They are easy to add if a test needs them.

### 3.2 Notes
**How to read them**
- **Springs, dampers, tires and wheels** are the shared functions, for four wheels at once. **Along, across, yaw and spin** are dt7dof's, plus one term where a rolling or pitching body moves its mass. **Heave, roll and pitch** are new.
- **`m g h_c φ`** is 13% of the springs' and tires' stiffness against roll, so it matters for a wheel lift. The half-cars left it out.
- **Across and roll are solved together**, two equations with two unknowns, since each holds the other's acceleration. The same for along and pitch.
- **Loads:** in a steady turn the tires' loads are dt7dof's load-transfer formula, plus the lean.

**Checked before building** (scratch, `claudeRun_W156_equations.m`): along, across, heave, roll, pitch and the wheels up and down, against a second derivation from the car's energies, with exact sines and cosines. The difference shrinks 60 to 500 times each time the motion shrinks 10 times, as it should when only small-angle terms are left out. Not in that check: yaw (section 3.1 has it), spin, dampers and tire forces.

**Left out:** products of two rates (such as roll rate x yaw rate; section 3.1 has their sizes), the wheels' spin as gyroscopes and the torque's reaction on the body, tire forces from camber, and the wheels' inertia against steering. The body's center of mass is taken to be right below or above the whole car's, although four equal wheels would shift it by a few cm.

### 3.3 The finished code against other answers
All of these are kept tests: `script_test_fcn_VD_dt14dofDerivatives` (D) and `script_test_fcn_VD_dt14dofRK4` (R).

| Checked against | Found |
|---|---|
| The car's energies in the fixed map frame, with yaw (D) | the body: section 3.1's table again, 0.28, 0.021 and 0.0021. The wheels up and down: 2.3, 0.022 and 0.0002 m/s², since a body that leans 6 degrees comes 3 mm lower, which the small-angle equations leave out |
| dt7dof, suspension at rest, with steering, torques and slip (D) | equal within 1E-9 |
| st2dof at small slips, each wheel rolling at its own speed (D) | within 1% |
| Both half-cars, with an anti-roll bar (D) | equal within 1E-9 |
| A mirrored car, road and steering (D, R) | the mirrored motion |
| dt7dof, with very stiff springs and tires, 79 m with a turn of 0.04 rad (R) | paths within 8 cm, yaw rates within 1% |
| The load-transfer formula plus the lean, in a steady turn of 3.5 m/s² (R) | 3016.1 N m both |
| Heave, roll, pitch and warp on waves, two equations each by hand (R) | within 0.3% of the wave's height |
| Steps of 0.25 ms instead of 1 ms, over a bump in a turn (R) | 0.05 mm |

**Not compared with any measured car.** One simulated second takes about 0.5 s.

**Two differences from dt7dof to know:** the place on the map comes first in the states (README C4), last in dt7dof; and drag and rolling resistance are left out.

### 3.4 The same model in Simulink
`fcn_VD_dt14dofSimulink` takes the same call as `fcn_VD_dt14dofRK4` and gives the same results, so changing one name changes the tool. It runs `mdl_VD_dt14dofModel`, which has one sheet per motion of section 3. This is the sheet that solves across and roll together:

![One sheet of the Simulink model. The forces' sum less m r U makes the force row. r U plus g times roll, times m hc, plus the springs' moment makes the moment row. Both rows are solved together for the rate of V and the roll acceleration.](../Images/FourWheelSuspension_simulinkAcrossAndRoll.png)

**Compared** (`script_compare_dt14dof_MATvsSIM`): twelve drives that together use the springs, rubber stops, anti-roll bars, lifted wheels, a bump, a road that goes north, a patch of low friction, locked wheels, an early stop, the swing arms of section 3.5 in braking and while driving in a turn, and the roll axis of section 3.6. The largest difference of any state is 2E-12, of any load or force 1E-10 N; the tolerance is 1E-6.

**What this comparison cannot find,** since both versions share it:
- the equations of section 3 themselves: both follow them, so an error in the derivation would be in both (section 3.3 checks those);
- the starting states, the car's parameters, and the road's heights and friction, which Simulink gets from the same MATLAB functions (README B4).

**One difference:** Simulink's step is fixed for the whole run, while `fcn_VD_dt14dofRK4` shortens its steps for a slow car. The Simulink function warns when the car became too slow for its step, and says which `InternalStep` to use.

### 3.5 The swing arms, in braking and acceleration
An option, off by default: `ArmPivots=[d e; d e]` of `fcn_VD_dt14dofParameters`, the place of the front and of the rear axle's pivot, and `AxleKinds`. Seen from the side, each wheel hangs on a stiff arm that swings about its pivot, at the distance `d` from the axle, toward the middle of the car, and the height `e` above the road. The arm adds one force at each wheel, up on the body and down on the wheel:

    front    A_i = - s_i X_i          rear    A_i = + s_i X_i

`X_i` is the tire's force along the car (section 2.4). `A_i` joins `S_i` in the heave, roll, pitch and wheel equations of section 3; nothing else changes. The ratio `s`:

| The tire's force | Ratio `s` | Why |
|---|---|---|
| Braking (backward), brakes at the wheels | `e/d` | the brake holds on to the arm, so wheel and arm turn about the pivot as one piece, and the force acts at the road |
| Driving (forward), solid axle | `e/d` | the gears sit in the axle, which holds their torque: the same |
| Driving, independent suspension | `(e - r)/d` | a shaft from the body turns the wheel, so the arm feels no torque: the force acts at the wheel's center, `r` above the road |

**Where `s` comes from:** turn the arm by a tiny angle. The point where the force acts moves along the car by `dx`, and the wheel moves up by `dz`. A stiff arm loses no energy, so the force times `dx` is the arm's push times `dz`; the geometry gives `dx/dz = s`.

**Checked:** that energy balance, with the points turned by numbers instead of by formula, for both axles and kinds, braked and driven (`script_test_fcn_VD_dt14dofDerivatives`, 20009). Braking at 0.5 g with the pivots for 100%: the arms carry the weight transfer `m ax h_c/L` within 3%, and the springs change by less than 1 mm (`script_test_fcn_VD_dt14dofRK4`, 20011). Without pivots, the results are exactly those from before.

**Left out:** the ratio stays fixed while the suspension moves; a wheel's small motion forward and back as it goes up and down; brakes that act through the shafts, such as a hybrid's motor. What the arms do in a turn is in section 3.6.

**In Simulink** the arms are one sheet, "Suspension Arms", in the equations of motion; the ratios come from the same car structure. Both versions agree (section 3.4).

The demo: `script_demo_VD_swingArmPitch`, explained in `Documentation_VD_DemoExplanation_swingArmPitch.md`.

### 3.6 The roll axis, in turns and over bumps
An option, 0 by default: `RollCenterHeights=[front rear]` of `fcn_VD_dt14dofParameters`, the height `h` of each axle's roll center above the road. Seen from the rear, an axle's arms pass each tire's side force `Y_i` to the body along the line from the tire's contact to the roll center. That adds to the arms' force of section 3.5, up on the body and down on the wheel:

    push of the arms                     A_i = - (h / y_i) Y_i
    sideways speed of the contact        v_i = - (h / y_i) ė_i          (ė: how fast the suspension gets longer)

The second line follows from the first: the arms only pass forces on, so `A_i ė_i = Y_i v_i`. The sideways speed adds `v_i / U` to the tire's slip angle. With both heights at 0, nothing changes.

**Checked:** the arms do no work, and a side force and its push have no moment about the roll center (`script_test_fcn_VD_dt14dofDerivatives`, 20010). In a steady turn, the springs' lean is `m (ay (h_c - h) + g h_c φ) / Σ k_i y_i²` within 2%, at three heights (`script_test_fcn_VD_dt14dofRK4`, 20012). MATLAB and Simulink agree, over a bump in a turn, and braking in a turn with swing arms too (section 3.4).

**Left out:** the height stays fixed, while a real roll center moves as the car leans.

The demo: `script_demo_VD_rollAxis`, explained in `Documentation_VD_DemoExplanation_rollAxis.md`.

### 3.7 Tires that must roll to build up their side force
An option, off by default: `TireRelaxationLength` of `fcn_VD_dt14dofRK4`, with the same name and meaning as in dt7dof: `"rollingRadius"` (0.32 m, an estimate) or a number of meters. Each side force `F` is then a state of its own, four more in the solver's vector:

    dF/dt = (rolling speed / σ) (F_steady - F)
    |F|  ≤  sqrt((friction · N)² - F_x²)

`F_steady` is the brush tire's force for the slip and load of this instant. The background is in `Documentation_VDClass_TireRelaxation.md`.

**A tire that leaves the road and lands again.** dt7dof never needed this choice, since its wheels hardly ever lift.
- **The choice:** the force stored is the one on the ground, and the road can never hold more than friction times the load of this instant. In the air that is 0. What a tire lost does not come back with its load: after landing it must roll to build it up again.
- **The reason:** the side force is the push of sidewalls that are bent sideways. Where the road cannot hold that push, the tread slips and the sidewalls spring back. They bend again only as the tire rolls at a slip angle.
- **The other way,** to store the slip angle the tire feels, would give a tire that lands its full side force at once, which the option is there to avoid.
- **What it simplifies:** the sidewalls spring back in no time, one length serves for every load and slip angle, and the forces along the wheel follow at once. For a tire that slides much, force probably builds up sooner than here, so this option may take too much grip away at large slip angles.

**Checked:** a steady turn on level ground ends the same with and without the option; the force on the ground equals `fcn_VD_tireRelaxation` applied to the steady one; no side force in the air, and never more than the friction circle allows; half the time step changes the yaw rate by 0.6% on a washboard at 35 m/s (`script_test_fcn_VD_dt14dofRK4`, 20013 and 20014; `script_test_fcn_VD_dt14dofDerivatives`, 20011). Without the option, seven runs and 200 calls of the derivatives are the same as before, bit for bit.

**A driver, too:** `SteeringController` of `fcn_VD_dt14dofRK4` lets a controller of `fcn_VD_controllerDriverPath` steer along a path, as in dt7dof (test 20015).

**Not in Simulink:** no Simulink model of this library has a relaxation length, dt7dof's neither.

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
| Wheel mass, each | 39 kg; the wheel hops at 12 Hz | Sean (Q430 A, D348); the quarter-car and half-cars use it too |
| Tire damping, from the ratio | 223 N s/m | follows from the rows above |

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

**What came out:** no wheel lifts. In the last swings, 8 degrees each way at 20 m/s and friction 0.75, the car leans 5.6 degrees and its lightest tire keeps 1.2 kN. With the center of mass at 0.95 m the first tire just reaches 0; at 1.10 m the inner wheels rise 8 cm (panel 6, added for this).

**Pure motions are only pure on a car with its center of mass midway between the axles**, as in the half-car's demo; panel 3 then uses such a car. And with tires that hold the road sideways, a rolling body also pushes them sideways, which the half-car that rolls does not have.

## Plan
1. The model in MATLAB: its derivatives, then a function to drive it, each with its test. **Done 2026-12-30.**
2. The demo. **Approved 2026-12-30 (T033b, D353).**
3. The same in Simulink (L032). **Built 2026-12-30, approved 2026-12-31 (T035, D354).**
4. A demo of the anti-roll bars, `script_demo_VD_antiRollBar` (W196, D357), explained in `Documentation_VD_DemoExplanation_antiRollBar.md`. **Built 2026-12-31, approved 2027-01-01 (T036, D370).**
5. The suspension's arms in braking and acceleration (W157, D341; section 3.5), and their demo, `script_demo_VD_swingArmPitch`. **Built and approved 2027-01-01 (T039e, D367); in Simulink the same day.**
6. The height of the roll axis (W197; section 3.6), and its demo, `script_demo_VD_rollAxis`. **Built 2027-01-01, in MATLAB and Simulink, approved the same day (T042, D371).**

**Reused as they are:** the tire and the road. Only the tires' loads change: they come from the springs and the road instead of the load-transfer formula. The tires' relaxation length and the steering controllers work here too (section 3.7). The steering actuator, torque controller and anti-lock brakes of `fcn_VD_brushVehicleRK4` are not joined to `fcn_VD_dt14dofRK4` yet.

**Ideas for later demos** (from the first plan): the same lane change in dt7dof and in this model, with the four loads; braking, where the nose dips; one wheel over a bump in a turn; the low-friction demo's roads driven again (W124).

**The tests that were planned are built;** section 3.3 lists what they found.

## Tests for the user
(none)

## Open questions
(none)

## Change log
- 2027-01-01, Claude: section 3.7 is new: tires with a relaxation length, and a driver (W194, Q476 A).
- 2027-01-01 03:06, Claude: section 3.6 is new: the roll axis (W197, D370).
- 2027-01-01 01:31, Claude: the swing arms are in Simulink too (sections 3.4, 3.5); their demo is approved (T039e, D367).
- 2027-01-01 00:25, Claude: section 3.5 is new: the swing arms (W157, D366, Q441 A).
- 2026-12-31 08:36, Claude: the plan has the demo of the anti-roll bars (W196).
- 2026-12-31 07:46, Claude: Sean approved the model in Simulink (T035, D354).
- 2026-12-30 22:36, Claude: the demo is approved (T033b, D353). Section 3.4 is new: the model in Simulink (L032).
- 2026-12-30 11:23, Claude: built, with its tests and demo (W156). Section 3.3 is new; the list of planned tests is out, since they exist.
- 2026-12-30 10:52, Claude: section 3.1 is new and section 3 has the turning frame's terms, `- r V` and `+ r U`, written out. Sean: "These do not match the body-fixed equation form in the st2dof, for example, which account for the non-Newtonian frame." They were hidden in `ax` and `ay`.
- 2026-12-30 10:50, Claude: Q432, the model's name: A, `dt14dof` (D349). The other choice was a name by order, `dt21order`.
- 2026-12-30 10:42, Claude: Sean's notes of 10:32: "the damping of the tire (to the ground) is missing", the view with the wheels attached "is confusing because the wheel mass is not associated with the body mass", and "the free body diagram of the tire's rotation is also missing". All right; section 2 has a diagram and its equations per mass now, and section 3 says how they combine. Section 1.1, order and degrees of freedom, is new. Q430: A, 39 kg (D348).
- 2026-12-30, Claude: first write, from Sean's list of states and his request for free body diagrams (D347; closes Q407: B). The outline came from `Documentation_VDClass_SuspensionModels.md`, section 3.1. The first estimate of the wheel lift there, 1.4 g, left out the lean; with it, 1.2 g.
