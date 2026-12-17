# The model ladder: the five vehicle models side by side

*A reference for students and new users comparing VDClass's five vehicle models: what each one keeps track of, what it needs, what it assumes, what it adds over the one below it, and where a student can trip when moving between them. Written from the code (2026-12-17); each function's help header has the details. Parameter values and their sources are in `README.md`, "Vehicle and road parameters"; this file points there rather than repeating them.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W075, unattended run D157). For Sean to read.

## Review now
- **(Claude to user)** Section 4 lists the mismatches a student can trip on; is anything missing that you see students trip on?

## 1. The ladder at a glance

![The five models drawn as stick figures: a point mass, a kinematic bicycle, st2dof, st5dof and dt7dof, each showing only what its model has](../Images/DemoModelLadderAnimated_stickFigures.png)

| Rung | States (`fcn_VD_getStateNames`) | Inputs | Speed | Tires | Run it with |
|---|---|---|---|---|---|
| 1. kinematicPointMass | X, Y, Phi | yaw rate | held constant | none | `fcn_VD_kinematicPointMassRK4` |
| 2. kinematicBicycle | X, Y, Phi | front steering | held constant | none: wheels roll where they point | `fcn_VD_kinematicBicycleRK4` |
| 3. st2dof | V, r, X, Y, Phi | front steering | held constant (U is an input) | linear, lateral only, one per axle | `fcn_VD_st2dofRK4` |
| 4. st5dof | U, V, r, omegaFront, omegaRear, X, Y, Phi | front steering, wheel torque | a state: it can brake, stop, spin out | brush, combined slip, friction-limited, one per axle | `fcn_VD_st5dofRK4` |
| 5. dt7dof | U, V, r, omegaFL, omegaFR, omegaRL, omegaRR, X, Y, Phi | front steering, wheel torque (split per wheel) | a state | brush, one per wheel, each with its own load | `fcn_VD_dt7dofRK4` |

One call runs any rung on the same inputs and gives back the same fields: `fcn_VD_simulateModel(modelName, inputsVsTime, vehicleParameters, speed, ...)`. Its output's `Parameters.Uses`, `.Ignores` and `.Derives` say, for each rung, which inputs and parameters it takes, which it ignores, and which it works out from the standard structure. That is where a mismatch between rungs shows (section 4).

## 2. Each rung, and what it adds over the one below

### 2.1 Kinematic point mass
- **What it is:** a dot moving at a constant speed U and turning at a yaw rate r it is given: X' = U cos Phi, Y' = U sin Phi, Phi' = r.
- **Parameters:** none but the speed.
- **Assumes:** the vehicle goes wherever it points, with no size, no mass, no tires.
- **Use it for:** routes and timing at a scale where the vehicle is a point (a map, a schedule).

### 2.2 Kinematic bicycle
- **Adds:** steering. One rule turns a steering angle into the yaw rate: r = U tan(delta) / L, with L the wheelbase (`DistancesWheelbase`).
- **Assumes:** the wheels roll exactly where they point (no slip), so the path does not depend on speed. Given the yaw rate this rule makes, the point mass drives the same path (the two lie within round-off of each other: 10^-16 m in the still model-ladder demo).
- **Use it for:** low speeds (parking, the corner at 6 m/s): at 5 m/s it ends a lane change within about 0.02 m of st2dof.

### 2.3 st2dof (single track, 2 degrees of freedom)
- **Adds:** mass m, yaw inertia Izz, the CG's place (a, b), and a tire on each axle that pushes sideways only when it slips: Fy = -Ca alpha (`fcn_VD_st2dofTireForcesLinear`).
- **Parameters:** `Mass`, `Izz`, `DistancesWheelbase`, `DistancesCGFromRearAxle`, `TireFrontCorneringCoefficient`, `TireRearCorneringCoefficient` (cornering stiffness = coefficient x static axle load).
- **Assumes:** constant speed; small slip angles (the linear tire never saturates); no longitudinal tire force.
- **What it changes:** the vehicle turns later and less. On the same 3 degree lane change at 20 m/s, its yaw rate peaks about 0.08 s later and at about 71% of the kinematic peak, and it ends about 3.2 m short sideways.

### 2.4 st5dof (single track, 5 degrees of freedom)
- **Adds:** the forward speed U and each axle's wheel spin as states, wheel torque as an input, and a brush tire with friction: force grows with slip and then levels off at mu x load, and longitudinal and lateral force share that limit (the friction circle). Load moves from rear to front under braking.
- **Parameters:** the st2dof ones plus the brush-tire values `fcn_VD_brushModelParameters` works out (wheel inertia `Iw`, rolling radius `Re`, longitudinal stiffness `Cx`, CG height `h_cg`; README, "Tires and wheels"), friction mu, and optionally drag and rolling resistance.
- **What it changes:** the tires' drag in a turn slows the vehicle (on the single-sine steer, from 20 to 18.75 m/s); it can brake, lock its wheels, stop or spin out; past the friction limit it slides where st2dof would not.

### 2.5 dt7dof (double track, 7 degrees of freedom)
- **Adds:** four wheels, each with its own spin, load and tire force, and load moving side to side in a turn as well as front to back.
- **Parameters:** the st5dof ones plus the track widths (`DistancesFrontTrack`, `DistancesRearTrack`).
- **What it changes:** the outer wheels carry more load in a bend and push harder (the stick figure's arrows show it); one wheel can sit on ice while the others grip (split-mu); braking is split per wheel.

## 3. All five on one road

![All five models on the winding road with the same driver: each model's road-wheel steering along the road; the tire models steer more for the same bends](../Images/DemoExplanation_ModelLadderAnimated_lastPanel.png)

Driven by the same path-following driver on the same winding road at 20 m/s (demo `script_demo_VD_modelLadderAnimated`, 2026-12-17), every model stays within 1 m of its road, but they get there differently:

| Rung | Largest distance from the road | Peak steering | Speed |
|---|---|---|---|
| kinematicPointMass | 0.98 m | 2.4 deg | 20 m/s, held |
| kinematicBicycle | 0.98 m | 2.4 deg | 20 m/s, held |
| st2dof | 0.44 m | 3.5 deg | 20 m/s, held |
| st5dof | 0.31 m | 4.4 deg | 19.80 to 20 m/s (a speed controller) |
| dt7dof | 0.59 m | 5.5 deg | 19.77 to 20 m/s (a speed controller) |

The tire models need more steering for the same bend because a tire must slip before it pushes. (Why the kinematic models stray farthest is not checked. Claude's guess: the one driver setting, chosen on dt7dof in Workflow 3a, cuts the corners of a model with no lag; the same setting drives all five on purpose, D149.)

## 4. Mismatches a student can trip on
1. **Speed: an input or a state.** The first three rungs hold U constant; st5dof and dt7dof start at it and let the tires change it. A torque given to the first three is ignored, and `fcn_VD_simulateModel` says so in `Parameters.Ignores`. To compare the rungs on a winding road, hold the upper rungs' speed (`HoldSpeed=true`): without it they fell 25 m behind in 40 s.
2. **Linear tire versus brush tire.** st2dof's cornering stiffness and the brush tire's agree at small slip by design (Ca = coefficient x static load, D052). The linear tire stays right only below about 1.8 degrees of slip on a dry road (the tires demo), and it never levels off.
3. **Per axle versus per wheel.** The single-track models lump both wheels of an axle into one, with twice the wheel's stiffness and inertia (README, "Tires and wheels"). `fcn_VD_simulateModel` gives every model's per-wheel values in README C5's order, FL RL RR FR, splitting an axle's value evenly between its two wheels.
4. **Wheel order inside dt7dof.** dt7dof's own states and outputs list the wheels FL FR RL RR, not C5's FL RL RR FR (VDCore W066, D108; card "The dt7dof model's wheels follow the C5 order"). `fcn_VD_simulateModel` reorders them; code that reads dt7dof's states directly must use the names from `fcn_VD_statesToStruct` (`omegaFL`, ...), never column numbers.
5. **The CG's place.** The parameter file's axle masses put the CG at 1.50 m from the rear axle, its `DistancesCGFromRearAxle` at 1.63 m; the models use 1.63 m (bug B005, D055).
6. **The point mass has no heading of its own.** Its Phi is the integral of the yaw rate it is given; with steering, it is given the bicycle's yaw rate, so the two are the same model said two ways.

## 5. Choosing a rung
- **Is the vehicle a point at this scale?** Use the point mass (routes, schedules).
- **Low speed, or a path's shape only?** The kinematic bicycle.
- **Highway speeds, moderate steering, constant speed?** st2dof: the smallest model with tires and inertia; it has a state-space form (`fcn_VD_st2dofStateSpace`) for control design.
- **Braking, accelerating, or near the friction limit?** st5dof.
- **Side-to-side load, one wheel on a different surface, per-wheel braking?** dt7dof.

## Plan
1. ~~This draft (W075).~~ 2026-12-17.
2. Sean reads it.

## Tests for the user
(none: a document to read)

## Open questions

### Question list
- (none)

## Change log
- 2026-12-17, Claude (W075, unattended run D157): first write, from the code, `README.md`, the demos' explanation files and the animated ladder's run.

## Sources
- The functions named above (help headers and code), `fcn_VD_getStateNames` (the state lists), `README.md` "Functions" and "Vehicle and road parameters".
- `Documentation_VDClass_DemoExplanation_ModelLadder.md` (the 3 degree lane change), `..._Tires.md` (the linear tire's range), `..._ModelLadderAnimated.md` (the winding road), `Documentation_VDClass_DemoModelLadderAnimated.md` section 2 (the single-sine end speeds).
