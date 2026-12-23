# Demo: driving over low-friction patches (`script_demo_VD_lowFrictionPatch.m`)

*What each step of the demo shows, why it is built the way it is, and the numbers it prints. One file like this per demo script (D063). Layout from `Documents/Documentation_VDClass_template.md`.*

**Status:** BUILT, 2026-12-05 14:02, Claude (W048; D067–D070). Not yet reviewed by Sean.

## Review now

- **(Claude to user)** The whole file is new. Figures from Claude's hidden run, in `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\`: `W048_demo_fig2.png` (step 2), `W048_demo_fig3.png` (step 3), `W048_demo_fig4.png` (step 4), `W048_demo_fig12.png` to `W048_demo_fig15.png` (the standard roads).

## 1. What it is for

A car on a road whose friction changes from place to place. The road is set up by name with `fcn_VD_fillStandardRoadSurface` (design: `Documents/Documentation_VDClass_RoadSurface.md` section 4.1), and the models `fcn_VD_dt7dofRK4` and `fcn_VD_st5dofRK4` look up the friction under each wheel every 0.01 s step (option `RoadSurface`, D067). Friction patches are boxes in station-transverse coordinates along the road's centerline (README C9), so they follow a curved road. Vehicle: the Prius (`Data/vehicleParameters_2013ToyotaPriusFour.mat`). Default frictions come from `fcn_VD_roadFrictionCoefficient`: dry 0.75, ice 0.075 (D052).

In the X-Y figures the road is drawn in colors that look like it (`fcn_VD_roadFrictionColormap`, Sean 14:03): dry pavement grey, wet blue-grey, snow white-blue, ice almost white; the lane to follow is a wide white line.

The demo covers Sean's three scenes (D068): A, braking across a patch; B, a lane change over a patch; C, split-μ braking.

## 2. The steps

| Step | What it shows | Models | Open or closed loop |
|---|---|---|---|
| 1. The roads | the standard roads, drawn (figures 12–15) | – | – |
| 2. Ice patch (scene A) | braking across an ice patch: the wheels lock on the patch, the stop is longer | st5dof, dt7dof | open (brakes only) |
| 3. Lane patch (scene B) | a lane change that starts on a slippery patch in the right lane, with and without braking | dt7dof | closed (steering controller) |
| 4. Split μ (scene C) | braking with the left wheels on ice; with no steering the car spins; a driver holding the lane stops straight | dt7dof | open, then closed |
| 5. Make it yours | what to change | – | – |

## 3. Step 2: braking across an ice patch

### 3.1 How it is built
- 2500 N-m on all four wheels from 55 mph (24.6 m/s), from the start. On a dry road that is firm braking, below lock-up (the same torque as `script_demo_VD_brakeAndSwerve` step 4).
- An ice patch (`icePatch`, μ 0.075) across the whole road, from 30 to 50 m ahead of the car.
- Figure 2: speed against X for both models on both roads, with the patch shaded; below it, μ under the front-left and rear-left wheels of dt7dof, and whether a wheel is locked.

### 3.2 Results (2026-12-05 13:58)

| Model | Road | Stopped in (m) | Wheels locked (X, m) |
|---|---|---|---|
| st5dof | dry | 52.4 | none |
| st5dof | icePatch | 68.2 | 30.0 to 51.7 |
| dt7dof | dry | 52.4 | none |
| dt7dof | icePatch | 68.2 | 30.0 to 51.7 |

### 3.3 What to see in it
1. The patch adds about 16 m to the stop, although it is only 20 m long.
2. The wheels lock as soon as the front reaches the ice, and stay locked until the CG is about 1.7 m past the patch's end. Off the patch, the wheels spin up again and the car brakes on dry road.
3. The two models give the same numbers: in straight braking dt7dof's left and right sides do the same thing, so it reduces to st5dof. Their curves in figure 2 lie on top of each other.
4. Lower plot: the front wheels reach the ice first, the rear wheels a wheelbase later. The lookup is per wheel, from where each wheel is.

## 4. Step 3: a lane change over a slippery patch in the right lane

### 4.1 How it is built
- The driver is the same steering controller as `script_demo_VD_brakeAndSwerve` step 4 (`stateFeedback`: look-ahead 5 m, Kp 0.05 rad/m, heading gain 0.5, steering limit 30°). It follows a one-lane change 50 m long, from X = 50 m to X = 100 m.
- A wet, slippery patch (μ 0.30) covers the right lane only (`lanePatch`), from X = 40 to 75 m: the lane the car starts in, where the steering for the lane change is needed most. As the car moves left, its left wheels leave the patch first.
- The brakes come on at X = 50 m, where the lane change starts: 0 or 2500 N-m.
- "Farthest off" is the largest distance of the CG from the lane to follow.

### 4.2 Results (dt7dof, 2026-12-05 13:58)

| Road | Brake (N-m) | Ends left (m) | Farthest off (m) | Wheels lock? |
|---|---|---|---|---|
| dry | 0 | 3.66 | 0.52 | no |
| dry | 2500 | 3.66 | 0.40 | no |
| lanePatch | 0 | 3.66 | 0.91 | no |
| lanePatch | 2500 | 4.13 | 2.79 | yes |

### 4.3 What to see in it
These are observations; causes are labeled guesses (L007).
1. Without braking, the patch costs the controller some tracking (0.91 m off, against 0.52 m dry), but the car still ends one lane over.
2. Braking on the patch locks the wheels. While they are locked the car slides on and does not turn; the lane change starts late, near X = 75 m, where the patch ends. The controller, now far behind, steers hard, and the car overshoots by about half a lane; it stops there, near X = 108 m, at the top of the overshoot (ends 4.13 m left, 2.79 m off at worst). *Guess:* the overshoot comes from the large steering built up while the wheels were locked; a check of the steering history would show it.
3. The same brake on a dry road keeps the wheels rolling and the car on its lane: friction under the wheels, not the brake torque alone, decides whether the car can steer.

## 5. Step 4: split-μ braking

### 5.1 How it is built
- Straight braking from 20 m/s, 2000 N-m on all four wheels. The car is centered on the line between ice (left, μ 0.10) and dry road (right): `splitMu` with `LowFriction=0.1`.
- First with no steering, then with a driver (the step 3 controller) following a straight path along the car's lane.
- Unlike `script_demo_VD_brakeAndSwerve` step 5, which fixes each wheel's friction, here the friction is looked up from where each wheel is, so a wheel that crosses the line gets the other side's friction.

### 5.2 Results (2026-12-05 13:58)

| Case | Heading at the end (deg; negative is right) | Sideways | How it ended | Most steering (deg) |
|---|---|---|---|---|
| no steering | −96.0 | ends Y = −1.89 m | spun out | 0 |
| driver holds the lane | −1.0 | at most 0.48 m from the lane | stopped | 3.0 |

### 5.3 Why 2000 N-m: the sweep
The brake torque was chosen from a sweep (`C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\claudeRun_W048_splitSweep.m`, rerun 2026-12-05 14:00 with dry 0.75). Ice side μ 0.1, 10 s. "Held" uses the demo's gains (Kp 0.05, heading 0.5); "stiffer" uses Kp 0.2, heading 1.5. Each cell: heading at the end (deg), the largest sideways distance (m; for open loop, Y at the end), how it ended, the most steering (deg).

| Torque (N-m) | Speed (m/s) | Open loop | Held | Held, stiffer gains |
|---|---|---|---|---|
| 1000 | 20 | −5.1°, Y −5.97, stopped | −0.4°, 0.16, end of time, 0.9° | −0.4°, 0.02, end of time, 1.1° |
| 1500 | 20 | −106.6°, Y −4.63, spun out | −0.7°, 0.32, stopped, 1.9° | −0.7°, 0.04, stopped, 2.1° |
| **2000** | **20** | **−96.0°, Y −1.89, spun out** | **−1.0°, 0.48, stopped, 3.0°** | −1.1°, 0.05, stopped, 3.2° |
| 2500 | 20 | −92.8°, Y −1.01, spun out | −94.5°, 0.93, spun out, 30.0° | −1.4°, 0.07, stopped, 4.5° |
| 3000 | 20 | −88.9°, Y −0.38, spun out | −91.7°, 0.35, spun out, 30.0° | −88.0°, 0.36, spun out, 30.0° |
| 1000 | 25 | −5.5°, Y −10.15, end of time | −0.4°, 0.18, end of time, 1.0° | −0.4°, 0.02, end of time, 1.1° |
| 1500 | 25 | −100.6°, Y −3.63, spun out | −0.7°, 0.36, end of time, 2.0° | −0.7°, 0.04, end of time, 2.3° |
| 2000 | 25 | −95.2°, Y −1.87, spun out | −1.1°, 0.62, stopped, 4.3° | −1.1°, 0.06, stopped, 3.4° |
| 2500 | 25 | −91.6°, Y −1.05, spun out | −93.9°, 1.06, spun out, 30.0° | −1.4°, 0.09, stopped, 4.8° |
| 3000 | 25 | −90.3°, Y −0.45, spun out | −91.2°, 0.43, spun out, 30.0° | −87.8°, 0.41, spun out, 30.0° |

2000 N-m at 20 m/s is the largest torque where the open loop spins and the demo's own gains still save the car, so the step shows both outcomes with one controller.

### 5.4 What to see in it
1. With no steering the car turns toward the grippy (right) side and spins: the right tires pull back harder than the left.
2. A few degrees of steering against the turn are enough to stop straight, if the driver reacts at once.
3. Above about 2500 N-m even full steering (30°) does not save it with these gains; stiffer gains hold up to 2500 N-m. *Guess:* at high brake torque the right tires are near their friction limit and have little grip left for the sideways force the steering asks of them.

## 6. Plan
1. Sean reviews the figures and sections 3–5.
2. The demo's entry in the demo menu (W033).
3. Maybe a step with the friction estimator crossing a patch (Q067 D, not chosen yet).

## Tests for the user

Code tests that cover this demo (no person needed): `script_test_fcn_VD_dt7dofRK4` tests 20008 (a constant road equals `FrictionCoefficient`), 20009 (the split-μ road equals per-wheel friction), 20010 (braking across an ice patch); `script_test_fcn_VD_st5dofRK4` tests 20008 and 20009; `script_test_fcn_VD_roadSurface`; `script_test_fcn_VD_fillStandardRoadSurface`.

T-steps: none yet. Whether the figures teach the point is Sean's call (Review now).

## Open questions

### Question list

(none)

## Change log

- 2026-12-23, Claude (W147): the lane to follow is a solid line, as every line in the demos.
- 2026-12-05 14:08, Claude: figures recolored with the road friction colors (Sean's ASIDE 14:03).
- 2026-12-05 14:02, Claude: file written (W048).

## Sources

- Sean's decisions D067–D070 (2026-12-05 13:23–13:43).
- `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\claudeRun_W048_demo.m`, `claudeRun_W048_splitSweep.m` (Claude's hidden runs, 2026-12-05).
