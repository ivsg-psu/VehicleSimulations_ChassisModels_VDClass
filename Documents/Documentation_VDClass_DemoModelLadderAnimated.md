# Design: the animated model ladder demo (W070)

**Status:** DESIGN, partly BUILT (the run helper and the animation engine, 2026-12-11, W071, W073; the stick figures, 2026-12-14, W072, section 4.3.1). Sean reviewed the first GIF on 2026-12-11 at 1:25 PM (section 4). Next comes the maneuver and its timing (W095), then the stick figures (W072). Since 2026-12-12 these come first in the work queue (D139).

## Review now

Nothing waits. Sean's review is recorded in section 4, and the next steps are in section 5.

## 1. What it is for

The animated model ladder (W070, one of the two demo threads, D108) is a menu demo. It shows the five rungs driving the same maneuver in stacked lanes, from the point mass to dt7dof, so a student sees what each step up the ladder adds. It needs four pieces, built in this order (D128):

| Piece | Item | State |
|---|---|---|
| Run any rung on the same inputs, one structure out | W071 | Built: `fcn_VD_simulateModel` (section 2) |
| The animation engine: lanes, pan, slide, fade, GIF | W073 | Built: `fcn_VD_plotAnimateLanes` (section 3); Sean: "exactly the right style" (section 4) |
| A maneuver that sets the lower rungs apart, with the slides timed to it | W095 | Next (section 4.2) |
| A stick figure for each rung, drawn on its point | W072 | After W095 (section 4.3) |

## 2. One call, any rung (W071)

`fcn_VD_simulateModel(modelName, inputsVsTime, vehicleParameters, speed)` runs any of the five rungs on one input set. The rungs are `kinematicPointMass`, `kinematicBicycle`, `st2dof`, `st5dof` and `dt7dof`. The input set is `[t steering]` or `[t steering totalWheelTorque]`.

Every rung returns the same fields:
- `Time`, `X`, `Y`, `Phi`, `U`, `V`, `r`;
- `SteeringAngles` (front, rear);
- `WheelTorques` and `SlipAngles`, four wheels each; `NaN` where a rung has no tires;
- the model's own states;
- `Parameters.Uses`, `.Ignores`, `.Derives`.

That last field is where a mismatch between rungs shows. For example:
- the point mass has no steering, so it **derives** a yaw rate from it, `speed × tan(steering) / wheelbase`;
- the three constant-speed rungs **ignore** the wheel torque and the friction, and say so when a torque was given;
- st5dof and dt7dof list, by name, every brush-model value they **derive** from the standard structure.

On the single-sine steer at 20 m/s, over 4.5 s, the five end at:

| Rung | Y at the end (m) | Speed at the end (m/s) |
|---|---|---|
| kinematicPointMass | 10.959 | 20.00 |
| kinematicBicycle | 10.959 | 20.00 |
| st2dof | 7.790 | 20.00 |
| st5dof | 7.146 | 18.75 |
| dt7dof | 7.131 | 18.75 |

The tires' slip takes away about a third of the sideways motion, from the kinematic bicycle to st2dof. The tires' drag in the turn slows the two upper rungs by 1.25 m/s; the constant-speed rungs cannot show that. Source: `scratch\claudeRun_W073_gif.m`, run 2026-12-11.

## 3. The animation engine (W073)

`fcn_VD_plotAnimateLanes(laneRuns)` takes any runs that have `Time`, `X`, `Y` and `Phi`, so it knows nothing about models. It:
- stacks one lane per run, bottom first, each run's sideways spread centered in its lane;
- pans the camera left to right at a uniform speed. A vehicle at that speed stays two thirds of the way across, so its trace shows behind it;
- fits `LanesShown` lanes in the window. With more lanes, the view slides up one lane at a time, at evenly spaced moments. The lowest lane fades out as it slides off the bottom, and the next one fades in at the top;
- draws each vehicle with the caller's drawing function, where W072's drawings will plug in, or else with a dot and a heading line;
- writes a GIF (`GifFile`), in a hidden figure and under `matlab -batch`.

The five rungs of section 2, three lanes at a time:

![The five rungs on one sine steer at 20 m/s, three lanes at a time: the camera pans right, and the view slides up a lane twice](../Images/DemoModelLadderAnimated_lanes.gif)

## 4. Sean's review of the first GIF (2026-12-11 1:25 PM)

**(User to Claude)** Sean, in the chat, 2026-12-11 1:25 PM:

> This is exactly the right style that Sean was thinking. The main difference would be to keep some more focus on the kinematic model before it disappears, and to overlay onto each of the points a corresponding stick figure representation of the vehicle that is illustrative of the model being used. We can work through those stick figures later, as this is a medium to low priority item. And there's some high priority items ahead right now. A minor tweak would be to do maneuvers that are not just a lane change, For example, more of right and left motion but with a general steady climb upwards so that the model's that are of low order slowly disappear. For example, the point mass model is only seen and tested against the others for straight line driving, which is a bit trivial. Sean suggested order in terms of addressing this is to get the maneuvers set up with the timing and then next overlay the vehicle simplified representations according to each model.

**(Claude to user)** What this changes:

### 4.1 What stays

The style of section 3 stays: stacked lanes, a uniform pan, lanes sliding up and fading, traces and a GIF. The engine needs no change of design. The new maneuver and timing (4.2) and the drawings (4.3) plug into its existing options.

### 4.2 The maneuver and its timing (W095, first)

- **Right and left, with a steady climb.** The maneuver is right and left motion on a general steady climb upward, instead of a single lane change, so the lower-order rungs slowly drop away. The single sine tests the point mass against the others almost only in straight-line driving, which Sean calls "a bit trivial".
- **More time on the kinematic model.** The view lingers longer on the kinematic rungs before they leave. Today's slides come at evenly spaced moments (section 3).
- Claude's reading, to check with Sean when W095 starts:
  - "steady climb upwards" could mean the path drifting steadily to one side, so the window follows it up. It could also mean the weave growing steadily harder, so the low-order rungs fall behind the others. The two can be combined.
  - "Timing" is when each slide happens. One choice is to time each slide to when that rung's path visibly leaves the dt7dof path, not by the clock. `fcn_VD_plotAnimateLanes` would then take the slide times as an option.

### 4.3 The stick figures (W072, after W095)

- Each lane's point gets a stick figure of the vehicle that shows what that model has, following Sean's earlier description (work queue W072):
  - the point mass: a dot with a fixed-heading box;
  - the kinematic bicycle: a bicycle whose front wheel points along the path;
  - st2dof: wheels at slip angles to the path;
  - st5dof: speed changes, with wheels colored by torque;
  - dt7dof: four wheels.
- They plug into the engine's `DrawFunctions` option, which the test already covers with a box (section 3).
- First in the work queue since 2026-12-12 (D139), and since 2026-12-14 before W095 (D141); the drawings are meant for all the demos, not only this one.

#### 4.3.1 Built: `fcn_VD_plotVehicleStickFigure` (2026-12-14)

The call was agreed before any code (D142 to D144). Three inputs: the vehicle's constants (the standard vehicle parameters), its states at one moment (field names as in `fcn_VD_simulateModel`), and the plot details (one structure). Both calling forms work: `PlotDetails=..., FigNum=...` or by position. It calls nothing else of VDClass's, so it can move to the 2D vehicle-drawing repo. No demo and not the animation engine were changed (D142).

Each model draws only what it has. A kinematic model has no slip and no forces, so it cannot draw force arrows; asking for them is an error that says so. Its travel lines, with slip angles of 0, lie exactly along its wheels.

What each model shows, chosen with Sean over five review rounds (D148, D150 to D153):
- kinematicPointMass: a dot, its outline at a fixed heading (it has none of its own), and a line along its direction of travel.
- kinematicBicycle: the front wheel turned; its travel lines lie exactly along its wheels (no slip).
- st2dof: the travel lines sit off the wheels (the slip), and purple arrows show the lateral tire forces; it has no forward or backward force.
- st5dof and dt7dof: also the forward and backward tire forces, green when a wheel drives ("go") and red when it brakes ("stop"). dt7dof's four wheels each carry half of st5dof's axle.
- Every arrow on one scale, 1 m = 1000 N (D151).
- Wheels plain gray: coloring them by torque as well as coloring the arrows made the picture harder to read, not easier (Sean, 2026-12-14 11:27 PM: "made it clear that the issue was combining tire colors with force colors, which made understanding worse, not better"). The torque colors remain as an option, `WheelColors="torque"`.

![The five models at one moment of a left turn: braking (top row) and accelerating with front-wheel drive (bottom row). Wheel angles drawn 5x. Green arrows drive, red arrows brake, purple arrows are the lateral tire forces, all at 1 m = 1000 N; wheels plain gray](../Images/DemoModelLadderAnimated_stickFigures.png)

The sample states are set by hand, not taken from a run: `fcn_VD_simulateModel` does not yet give out tire forces (W107 covers its wheel order; the forces would be a further change). At the animated ladder's view the details show only when the view is about 15 m wide (D145 ← Q163 A).

Checks (`script_test_fcn_VD_plotVehicleStickFigure`, PASS, run hidden 2026-12-14 11:27 PM): the body and wheel corners of a vehicle with round numbers, by hand; a quarter turn and a move; wheel angles drawn at the gain, per axle or per wheel; travel lines at the wheel angle plus slip, and along the wheels for zero slip; force arrows turned with the wheel as drawn, as two components or one total; drive, brake and lateral arrows each in its own color, and a wheel switching from drive to brake while animating; plain wheels by default, the torque colors and their blend as an option; the point mass's outline that keeps its heading; handles passed back move the same objects and draw nothing new; drawing into a given axes; both calling forms equal, both at once an error; nine kinds of bad input refused with their own message. Code Analyzer: 0 messages. Speed: about 1.5 ms per frame updating a drawing, 0.15 ms in fast mode.

### 4.4 The other look settings (defaults stand)

None of these were raised in the review. They stay as they are until Sean says otherwise:
- pan speed: the mean speed;
- vehicles two thirds of the way across;
- lane spacing: 1.25 × the widest spread;
- 3 lanes shown at once;
- 1 s per slide;
- MATLAB's default line colors.

## 5. Plan

1. W095: the maneuver (right and left on a steady climb), and slides timed so the kinematic rungs stay in view longer. Check section 4.2's reading with Sean first.
2. W072: one stick figure per rung, starting from `fcn_VD_plotStickFigure2DOFBicycleModel`, drawn through `DrawFunctions`, with a comparison sheet for Sean's look.
3. W070: the menu demo `script_demo_VD_modelLadderAnimated`, built from these pieces, with its explanation doc (D114).

## Tests for the user

The code tests below check the details. What is left for a person is the look: the first GIF was judged in section 4, and the next GIF comes after W095.
- `script_test_fcn_VD_simulateModel` (PASS, 2026-12-11) checks that:
  - all five rungs return the same fields and sizes;
  - each rung equals its own solver called directly;
  - the point mass lies on the kinematic bicycle;
  - the constant-speed rungs list torque and friction as ignored;
  - st5dof and dt7dof slow under braking, and less on ice.
- `script_test_fcn_VD_plotAnimateLanes` (PASS, 2026-12-11, hidden) checks:
  - the slides, the fades and the uniform pan;
  - that caller drawings are moved and faded;
  - that a run that ends early holds its last pose;
  - that the GIF has one image per frame;
  - that nothing is left open in fast mode.

## Open questions

### Question list

(none)

## Change log

- 2026-12-11 4:01 AM, Claude: first write, with W071 and W073 built during the overnight batch (Sean 2:38 AM: unattended items for one morning merge).
- 2026-12-11 1:30 PM, Claude: Sean's review of the first GIF recorded in section 4, in his words (1:25 PM: "exactly the right style"). The build order is set as D128: the maneuver and its timing (W095), then the stick figures (W072). The file was renamed from `Documentation_VDClass_ModelLadderAnimation.md` to the demo-doc name, as Sean asked ("rename the file according to the template suggestions to indicate that this is going to be associated with a demo"). The new name follows the other demo design files (`Documentation_VDClass_DemoBrakeAndSwerve.md` and others).

- 2026-12-14 10:30 AM, Claude: W072's drawing function built and tested (section 4.3.1), with the comparison sheet `Images/DemoModelLadderAnimated_stickFigures.png`; order changed to W072 before W095 (D141).
- 2026-12-23, Claude (W147): the picture of the five drawings redrawn with solid lines.

## Sources

- `Documents/Claude/work_queue.md`: W070 to W073, from Sean's two demo threads, 2026-12-08 11:51 PM (D108).
- `DemoScripts/script_demo_VD_modelLadder.m`: the static ladder this animates.
