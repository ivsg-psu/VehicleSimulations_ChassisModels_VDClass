# Design: the animated model ladder

**Status:** DESIGN, partly BUILT (the run helper and the animation engine), 2026-12-11, Claude (W071, W073).

## Review now

**(Claude to user)** The GIF in section 3, and the five look settings in section 4. Each setting has a default, so nothing is blocked; a word on any of them changes it.

## 1. What it is for

The animated model ladder (W070, one of the two demo threads, D108) shows the five rungs driving the same maneuver in stacked lanes, from the point mass to dt7dof, so a student sees what each step up the ladder adds. It needs three pieces:

| Piece | Item | State |
|---|---|---|
| Run any rung on the same inputs, one structure out | W071 | Built: `fcn_VD_simulateModel` (section 2) |
| A drawing for each rung (point, bicycle, four wheels) | W072 | Not started: after the engine's look (section 4) |
| The animation engine: lanes, pan, slide, fade, GIF | W073 | Built: `fcn_VD_plotAnimateLanes` (section 3); its look is Sean's |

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

![The five rungs on one sine steer at 20 m/s, three lanes at a time: the camera pans right, and the view slides up a lane twice](../Images/W073_modelLadderLanes.gif)

## 4. Look settings for Sean

Each is a setting with a default, so nothing is blocked.

1. **The pan**
   - 1.1 Speed: today, the mean speed of the runs.
   - 1.2 The vehicles' place in the window: today, two thirds of the way across.
2. **The lane spacing:** today, 1.25 × the widest sideways spread. A lane change's sideways motion is small next to the distance driven, so the lanes look flat. A vertical stretch, as the static ladder demo uses ("Y stretched"), may read better.
3. **The slides and fades**
   - 3.1 How many lanes show at once: 3 in the GIF.
   - 3.2 How long a slide takes: 1 s.
   - 3.3 When slides happen: today at evenly spaced moments; they could follow the story's beats instead.
4. **The colors:** today, MATLAB's default line colors. The static ladder demo's grey, orange and blue could be used instead.
5. **The drawings:** W072, once the engine's look is settled.

## 5. Plan

1. Sean's look at section 4, then the settings changed to match.
2. W072: one drawing per rung, starting from `fcn_VD_plotStickFigure2DOFBicycleModel`, with a comparison sheet for Sean's look.
3. W070: the menu demo, built from these pieces.

## Tests for the user

The code tests below check the details; the only judgment left for a person is the look in section 4.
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

## Sources

- `Documents/Claude/work_queue.md`: W070 to W073, from Sean's two demo threads, 2026-12-08 11:51 PM (D108).
- `DemoScripts/script_demo_VD_modelLadder.m`: the static ladder this animates.
