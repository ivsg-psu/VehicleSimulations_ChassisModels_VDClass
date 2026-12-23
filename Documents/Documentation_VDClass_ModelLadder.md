# The model ladder: the five vehicle models side by side

*A reference for students and new users comparing VDClass's five vehicle models: what each one keeps track of, what it needs, what it assumes, what it adds over the simpler one, and where a student can trip when moving between them. Written from the code (2026-12-17); each function's help header has the details. Parameter values and their sources are in `README.md`, "Vehicle and road parameters"; this file points there rather than repeating them.*

**Status:** DRAFT 2, 2026-12-17, Sean Brennan (drafted with Claude, W075). Redone after Sean's review (D174): a picture beside every idea, and only statements that hold for any use of a model. For Sean to read again.

**Why "ladder":** an informal name in this repo, not a term from the literature. The five models are ordered from the simplest to the most detailed, and each adds something to the one before it, like the steps of a ladder. Textbooks speak of a *hierarchy of vehicle models* or of models of *increasing fidelity*; this file says "model" and "the simpler model" instead of "rung".

## Review now
- **(Claude to user)** Sections 2, 4 and 5 are redone as D174 asked. Do the pictures sit close enough to their words now? Is the flowchart in section 5 the one a student should trace?

## 1. The five models at a glance

![The five models drawn as stick figures: a point mass, a kinematic bicycle, st2dof, st5dof and dt7dof, each showing only what its model has](../Images/DemoModelLadderAnimated_stickFigures.png)

| Model | States (`fcn_VD_getStateNames`) | Inputs | Speed | Tires | Run it with |
|---|---|---|---|---|---|
| 1. kinematicPointMass | X, Y, Phi | yaw rate | a parameter, held constant | none | `fcn_VD_kinematicPointMassRK4` |
| 2. kinematicBicycle | X, Y, Phi | front steering | a parameter, held constant | none: wheels roll where they point | `fcn_VD_kinematicBicycleRK4` |
| 3. st2dof | V, r, X, Y, Phi | front steering | a parameter, held constant | linear, lateral only, one per axle | `fcn_VD_st2dofRK4` |
| 4. st5dof | U, V, r, omegaFront, omegaRear, X, Y, Phi | front steering, wheel torque | a state: it can brake, stop, spin out | brush, combined slip, friction-limited, one per axle | `fcn_VD_st5dofRK4` |
| 5. dt7dof | U, V, r, omegaFL, omegaFR, omegaRL, omegaRR, X, Y, Phi | front steering, wheel torque (per wheel) | a state | brush, one per wheel, each with its own load | `fcn_VD_dt7dofRK4` |

One call runs any of the five on the same inputs and gives back the same fields: `fcn_VD_simulateModel(modelName, inputsVsTime, vehicleParameters, speed, ...)`. Its output's `Parameters.Uses`, `.Ignores` and `.Derives` say, for each model, which inputs and parameters it takes, which it ignores, and which it works out from the standard structure. That is where a mismatch between models shows (section 4).

## 2. Each model, and what it adds over the simpler one

*Each picture shows what its model keeps track of, drawn by `fcn_VD_plotVehicleStickFigure` with illustrative values (a car turning left, braking lightly where the model can brake; angles drawn 2x). They are not results of a simulation.*

### 2.1 Kinematic point mass

![The point mass: a dot with a line along its direction of travel; the body outline is drawn at a fixed heading only to give a sense of size](../Images/ModelLadder_stickFigure_kinematicPointMass.png)

- **What it is:** a dot moving at a constant speed U and turning at a yaw rate r it is given: X' = U cos Phi, Y' = U sin Phi, Phi' = r.
- **Parameters:** none but the speed.
- **Assumes:** the vehicle goes wherever it points, with no size, no mass, no tires. Its "heading" is only its direction of travel.
- **Use it for:** questions where the vehicle is a point: routes, travel times, traffic.

### 2.2 Kinematic bicycle

![The kinematic bicycle: a body, one front and one rear wheel on its center line, the front wheel steered; each wheel's direction of travel lies exactly along it](../Images/ModelLadder_stickFigure_kinematicBicycle.png)

- **Adds:** a length and steering. One rule turns a steering angle into the yaw rate: r = U tan(delta) / L, with L the wheelbase (`DistancesWheelbase`).
- **Assumes:** the wheels roll exactly where they point (no slip), so the path it drives depends only on the steering, not on the speed. Given the yaw rate this rule makes, the point mass drives the same path.
- **Use it for:** low speeds, where the tires barely slip (parking, maneuvering), and for planning a path's shape.

### 2.3 st2dof (single track, 2 degrees of freedom)

![st2dof: the same single track, now each wheel's direction of travel differs from where it points (the slip), and each axle's tire pushes sideways](../Images/ModelLadder_stickFigure_st2dof.png)

- **Adds:** mass m, yaw inertia Izz, the CG's place (a, b), and a tire on each axle that pushes sideways only when it slips: Fy = -Ca alpha (`fcn_VD_st2dofTireForcesLinear`).
- **Parameters:** `Mass`, `Izz`, `DistancesWheelbase`, `DistancesCGFromRearAxle`, `TireFrontCorneringCoefficient`, `TireRearCorneringCoefficient` (cornering stiffness = coefficient x static axle load).
- **Assumes:** constant speed; small slip angles (the linear tire never levels off); no force along the wheel.
- **What it changes:** a tire must slip before it pushes, so the vehicle answers the steering later and less than the kinematic models do, and more so at higher speed. It is the smallest model with inertia, and it has a state-space form (`fcn_VD_st2dofStateSpace`) for control design.

### 2.4 st5dof (single track, 5 degrees of freedom)

![st5dof: the single track again, each axle's tire now pushing along the wheel (here braking, red) as well as across it (purple)](../Images/ModelLadder_stickFigure_st5dof.png)

- **Adds:** the forward speed U and each axle's wheel spin as states, wheel torque as an input, and a brush tire with friction: force grows with slip and then levels off at mu x load, and the forces along and across the wheel share that limit (the friction circle). Load moves from rear to front under braking.
- **Parameters:** the st2dof ones plus the brush-tire values `fcn_VD_brushModelParameters` works out (wheel inertia `Iw`, rolling radius `Re`, longitudinal stiffness `Cx`, CG height `h_cg`; README, "Tires and wheels"), friction mu, and optionally drag and rolling resistance.
- **What it changes:** the speed is no longer given: the tires' forces change it, so cornering slows the vehicle unless torque makes up for it. It can brake, lock its wheels, stop or spin out; past the friction limit it slides where st2dof would not.

### 2.5 dt7dof (double track, 7 degrees of freedom)

![dt7dof: four wheels, the front two steered, each with its own forces; in a left turn the outer (right) wheels carry more load and push harder](../Images/ModelLadder_stickFigure_dt7dof.png)

- **Adds:** four wheels, each with its own spin, load and tire force, and load moving side to side in a turn as well as front to back.
- **Parameters:** the st5dof ones plus the track widths (`DistancesFrontTrack`, `DistancesRearTrack`).
- **What it changes:** the outer wheels carry more load in a bend and push harder; one wheel can sit on ice while the others grip (split friction); braking and drive can be split per wheel.

## 3. All five on one road

![All five models on the winding road with the same driver: each model's road-wheel steering along the road; the tire models steer more for the same bends](../Images/DemoExplanation_ModelLadderAnimated_lastPanel.png)

The menu demo `script_demo_VD_modelLadderAnimated` drives all five, with the same driver and the same speed plan, on one road made of four zones: gentle bends, tighter bends, a bend that dry grip allows only after braking, and an icy downgrade no real vehicle can make. What it shows, in general terms:
- Where no tire is near its grip, the five models nearly agree.
- In tighter bends the models with tires steer more, and their lateral acceleration overshoots more, than the kinematic models for the same curve.
- Only st5dof and dt7dof know grip: they must brake for the danger bend, and they slide off the ice. The three models with no grip limit drive through the ice as if it were dry, which is wrong; the demo marks where a real vehicle would have slid.

The demo's explanation file, `Documentation_VDClass_DemoExplanation_ModelLadderAnimated.md`, gives that run's numbers.

## 4. Mismatches a student can trip on

### 4.1 Speed: a parameter or a state

![Two block diagrams. Top, st2dof: steering in from the left, speed U and the vehicle parameters dotted in from the top, the states out on the right. Bottom, st5dof: steering and wheel torque in from the left, only the vehicle parameters from the top, and the speed U out on the right among the states; a speed controller, dashed, can turn a desired speed into torque](../Images/ModelLadder_speedParameterVsState.svg)

Inputs enter from the left and change during the run; parameters (dotted, from the top) are fixed for the run; states leave on the right. The first three models take the speed U as a parameter: it never changes. st5dof and dt7dof start at the given speed and let the tires change it; to drive them at a chosen speed, a speed controller turns the desired speed into wheel torque. A torque given to the first three is ignored, and `fcn_VD_simulateModel` says so in `Parameters.Ignores`. To compare all five at one speed, hold the upper two models' speed (`HoldSpeed=true`) or give them a speed plan (`SpeedProfile`).

### 4.2 The linear tire and the brush tire

![The front axle's lateral force against slip angle on a dry road: the linear tire's straight line and the brush tire's curve agree at small slip; the brush tire then levels off at mu times the load, while the linear line keeps rising](../Images/ModelLadder_tireCurves.png)

st2dof's cornering stiffness and the brush tire's agree at small slip by design (Ca = coefficient x static load, D052). The linear tire is right only while the tire is far from its grip; past that it promises force the road cannot give, and it never levels off. The tires demo (menu demo 11) finds where the two part, for a dry and a wet road.

### 4.3 Per axle or per wheel

![st5dof beside dt7dof: a single track with one tire per axle, and a double track with one tire per wheel, each wheel's forces drawn on it](../Images/ModelLadder_axleVsWheel.png)

The single-track models lump both wheels of an axle into one, with twice the wheel's stiffness and inertia (README, "Tires and wheels"). `fcn_VD_simulateModel` gives every model's per-wheel values in README C5's order, FL RL RR FR, splitting an axle's value evenly between its two wheels.

### 4.4 Two wheel orders

![Two cars from above, front up, wheels numbered. Left, README C5: 1 front left, 2 rear left, 3 rear right, 4 front right, counterclockwise. Right, dt7dof's own states: 1 front left, 2 front right, 3 rear left, 4 rear right, like reading a page](../Images/ModelLadder_wheelOrders.svg)

dt7dof's own states and outputs list the wheels FL FR RL RR, not C5's FL RL RR FR (VDCore W066, D108; card "The dt7dof model's wheels follow the C5 order"). `fcn_VD_simulateModel` reorders them; code that reads dt7dof's states directly must use the names from `fcn_VD_statesToStruct` (`omegaFL`, ...), never column numbers.

### 4.5 Two places for the CG

![A side view of a car, wheelbase to scale: the CG where DistancesCGFromRearAxle puts it, 1.63 m ahead of the rear axle, which the models use; and where the axle masses put it, 1.50 m; each distance drawn from the rear axle with its arrow in the positive direction, rearward](../Images/ModelLadder_cgPlace.png)

*The car is a hatchback rendered in IVSG's CarMesh3D repo from a free-use mesh, scaled so its wheelbase is the parameter file's 2.70 m; the CG height is drawn for illustration only. Made by `scratch\claudeRun_W075_cgSideView.m` (D180).*

The parameter file gives the CG's place twice, and the two disagree: its axle masses put the CG 1.50 m ahead of the rear axle, its `DistancesCGFromRearAxle` 1.63 m. The models use 1.63 m (bug B005, D055). A student who computes axle loads from the masses gets a different front-rear split from the models'.

### 4.6 The point mass has no heading of its own

![A point mass beside a single track: the dot has only a direction of travel (its body outline drawn at a fixed heading for scale), while the single track's long axis is its heading, which may differ from where it travels](../Images/ModelLadder_pointMassVsSingleTrack.png)

A point mass's Phi is only the direction it travels, the integral of the yaw rate it is given; it has no body that could point elsewhere. A single track has a long axis, its heading, and once its tires slip it can point away from where it travels (the side-slip angle). Given the kinematic bicycle's yaw rate, the point mass drives the bicycle's path: the two are the same model said two ways.

## 5. Choosing a model

![A flowchart of four questions, asked from the top: yes goes right to a model, no goes down to the next question. Is the vehicle a point at this scale: point mass. Low speed or only the path's shape: kinematic bicycle. Constant speed and tires well within their grip: st2dof. Side-to-side load, one wheel on another surface, or per-wheel braking: dt7dof; otherwise st5dof](../Images/ModelLadder_chooseModel.svg)

Trace it from the top; the first "yes" names the model. When in doubt, run the next more detailed model as well: if the two agree for the question asked, the simpler one is enough.

## Plan
1. ~~First draft (W075).~~ 2026-12-17.
2. ~~Sean's review (D174).~~ 2026-12-17 11:41 AM.
3. ~~Second draft: pictures beside every idea, general statements only, "rung" reworded, a flowchart.~~ 2026-12-17.
4. Sean reads it again.

## Tests for the user
(none: a document to read)

## Open questions

### Question list
- (none)

## Change log
- 2026-12-17, Claude (W075, unattended run D157): first write, from the code, `README.md`, the demos' explanation files and the animated ladder's run.
- 2026-12-17, Sean's review (D174, 11:41 AM): a stick figure in each model's subsection; no example-bound numbers; block diagrams for speed as input or parameter; comparative diagrams for section 4; "rung" explained or reworded; section 5 as a flowchart.
- 2026-12-17, Claude (W075, unattended batch D176): second draft as D174 asked. Section 2: one picture per model; the example-bound numbers (the lane-change and parking figures) removed. Section 3: the old table of one run's numbers replaced by what the demo shows in general (its numbers stay in its explanation file). Section 4: a picture beside each item, items made subsections 4.1 to 4.6. Section 5: a flowchart. "Rung" replaced by "model", with "ladder" explained at the top. New images: `ModelLadder_*.png` (made by `scratch\claudeRun_W075_docFigures.m`) and `ModelLadder_*.svg` (drawn by hand in the README's diagram style).
- 2026-12-23, Claude (W147): the pictures of the models and of the tire curves redrawn with solid lines; the tire curves use today's tire parameters.

## Sources
- The functions named above (help headers and code), `fcn_VD_getStateNames` (the state lists), `README.md` "Functions" and "Vehicle and road parameters" (the CG's two places, B005).
- `Documentation_VDClass_DemoExplanation_ModelLadderAnimated.md` (the four-zone road), `..._Tires.md` (where the linear tire parts from the brush tire).
- The stick figures and tire curves: `fcn_VD_plotVehicleStickFigure`, `fcn_VD_st2dofTireForcesLinear`, `fcn_VD_st5dofTireForcesBrush` (front axle, mu 0.75), called as the tires demo calls them.
