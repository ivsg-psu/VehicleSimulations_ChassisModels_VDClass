# Demo: braking, swerving, and both (`script_demo_VD_brakeAndSwerve.m`)

*What each step of the demo shows, why it is built the way it is, and the numbers it prints. One file like this per demo script (Sean, 2026-12-04 21:47, D063). Layout from `Documents/Documentation_VDClass_template.md`.*

**Status:** BUILT, 2026-12-04 21:55, Claude (steps 3 and 4 reworked after Sean's review; W045). Not yet reviewed by Sean.

## Review now

- **(Claude to user)** Section 3 (why the open-loop "lane changes" did not change lanes, with Sean's words and Claude's) and section 4 (the closed-loop results). Figures from Claude's hidden run: `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W045_brakeAndSwerve_fig03.png` and `..._fig04.png`.
- **(Claude to user)** Section 4.4 (new, 2026-12-05): the same lane change with the other three controllers. Figures: `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W047_controllers_paths.png` and `..._steering.png`.

## 1. What it is for

Braking, swerving, and both at once, with the vehicle models that let the speed change: st5dof (single track, brush tires) and dt7dof (double track, brush tires). The st2dof model, which holds the speed constant, is the reference for small steering. Vehicle: the Prius (`Data/vehicleParameters_2013ToyotaPriusFour.mat`) at 55 mph (24.6 m/s). Friction: dry 0.75, wet 0.45 (`fcn_VD_roadFrictionCoefficient`, D052).

## 2. The steps

| Step | What it shows | Models | Open or closed loop |
|---|---|---|---|
| 1. Parameters | where the brush-tire numbers come from | – | – |
| 2. Braking | stopping distance against brake torque; the textbook U²/(2μg) | st5dof, dt7dof | open (brakes only) |
| 3. Swerving | where the linear tire model stops being right | st2dof, st5dof, dt7dof | **open**, on purpose (section 3) |
| 4. Both | a lane change while braking; locked wheels cannot steer | dt7dof | **closed** (section 4) |
| 5. Split μ | braking with the left wheels on dry road and the right on ice | dt7dof | open (brakes only) |

Steps 1, 2 and 5 have no notes here yet beyond this table; they get notes when each is next reviewed (Plan).

## 3. Step 3: why it is open loop, and why it is not a lane change

### 3.1 What went wrong in the first version
The first version of steps 3 and 4 gave the cars a fixed steering command: one sine of steering, 3 s long, at 0.5, 1.5 and 3 degrees, and called these "lane changes". **(User to Claude)** Sean, 2026-12-04 21:23:

> A lane change is 12 ft in offset, which is ~3.66 meters. For this "lane-change", Fig 3 shows offsets of 1.7m at left, 5m in middle, and 10m (more than 2 lanes!) at left. Fig 4 shows about 4.7m. None are lane changes.
>
> If closed-loop, e.g. with a steering model trying to track a lane-change profile WHILE braking, the expectation is that all would fall close or on an actual lane change: 3.66m, because the tracking system would adjust steering (which has to change, as it is a function of speed) to seek zero tracking error.

### 3.2 Why the open-loop "lane changes" did not change lanes
**(Claude to user)** Claude's answer of 21:25, corrected after checking it by a run at 21:50 (`C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\claudeRun_W045_explore.m`):

1. **Nothing chose the steering to move the car one lane.** The three sizes were picked to compare models, not to reach 3.66 m. In the linear range the sideways move grows in step with the steering size: 1.7, 5.1 and 10.2 m for 0.5, 1.5 and 3 degrees (st2dof), close to 1 : 3 : 6.
2. **Even the right size for one model is wrong for another.** A kinematic car (no tire slip) needs 0.654 degrees for one lane in 73.8 m (3 s) at this speed (`fcn_VD_fillStandardReferencePath` finds it). The dynamic models move less for the same steering: their tires make sideways force only with slip, and slip appears only when the car turns less than the steering asks (the mechanism of W041; L007). With brush tires, larger steering also saturates the tires, so st5dof and dt7dof move less than st2dof (step 3's real lesson).
3. **A guess that was wrong.** At 21:25 Claude also guessed that one sine of steering leaves the car pointing at an angle, so that it keeps drifting sideways after the sine ends. The run showed this is not the cause: at the end of the sine the heading is within 0.3 degrees of straight, and the car moves less than 0.1 m sideways in the 2.5 s after.

| Steering (deg) | st2dof Y at the end (m) | st5dof (m) | dt7dof (m) | dt7dof heading at the end of the sine (deg) |
|---|---|---|---|---|
| 0.5 | 1.72 | 1.66 | 1.66 | −0.02 |
| 1.5 | 5.14 | 4.84 | 4.83 | −0.10 |
| 3.0 | 10.22 | 9.34 | 9.37 | −0.30 |

### 3.3 What it teaches: open-loop commands are not a good idea
**(User to Claude)** Sean, 21:47: "it's a good illustration of why open-loop commands are not a good idea." An open-loop command is fixed ahead of time. It cannot notice that the car is slower, the road wetter or the tires different, so it cannot correct. To change lanes, a driver must steer toward the lane: closed loop.

### 3.4 So step 3 stays open loop (D063 ← Q063 A)
Its question is "with the same input, where do the models disagree?", and only the same steering for every model answers it. It is now labeled "one sine of steering, open loop (not a lane change)", with a "one lane" line on each plot.

## 4. Step 4: a closed-loop lane change while braking

### 4.1 How it is built
Its question is "can the car still change lanes while braking?", and that needs a driver trying to (D063).
- A steering controller (`fcn_VD_controllerDriverPath`, `stateFeedback`: look-ahead 5 m, Kp 0.05 rad/m, heading gain 0.5, steering limit 30 degrees) follows a one-lane change (`fcn_VD_fillStandardReferencePath('laneChange')`, 50 m long, from X = 50 m to X = 100 m). It is called once per 0.01 s step, from where the car really is, its present speed included.
- The brakes come on where the lane change starts (X = 50 m): 0, 2500 (firm, below lock-up on a dry road) and 6000 N-m (locks the wheels).
- The closed loop is the new `SteeringController` option of `fcn_VD_dt7dofRK4` and `fcn_VD_st5dofRK4` (W045); without it, both run as before.
- The gains are reasonable, not tuned. The overshoot in the unbraked runs (about 0.5 m dry, 0.7 m wet) is the controller's, not the car's.
- Lane length and brakes were chosen from a scan (`C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\claudeRun_W045_explore2.m`): with a 74 m lane change the firm brake stops the car before the lane change ends; with 50 m it stops right at the end.

### 4.2 Results (dt7dof, 2026-12-04 21:53)
"Farthest off" is the largest distance of the CG from the lane to follow. "Stopped in" is measured from the start of the run, 50 m before the lane change.

| Road | Brake (N-m) | Ends left (m) | Farthest off (m) | Wheels lock? | Stopped in (m) |
|---|---|---|---|---|---|
| dry | 0 | 3.66 | 0.52 | no | – |
| dry | 2500 | 3.66 | 0.40 | no | 99.3 |
| dry | 6000 | 0.05 | 3.31 | yes | 88.1 |
| wet | 0 | 3.66 | 0.71 | no | – |
| wet | 2500 | 0.14 | 3.55 | yes | 112.7 |
| wet | 6000 | 0.07 | 3.61 | yes | 112.7 |

### 4.3 What to see in it
1. As long as the wheels roll, the closed loop ends one lane over, braking or not: the controller changes the steering as the car slows, as Sean expected (section 3.1).
2. When the wheels lock, the car slides straight on, whatever the steering does (the controller turns the wheel up to about 11 degrees, with no effect). A tire has only so much grip, and a locked tire spends all of it on sliding. That is why cars have ABS.
3. On the wet road the same firm brake (2500 N-m) already locks the wheels, so the lane change fails there too.

Try (the demo's "Make it yours" step): a shorter lane change (40 m), a brake torque between 2500 and 6000 N-m, or another controller.

### 4.4 The same lane change with the other controllers (W047)
**(User to Claude)** Sean, 2026-12-05 09:34: "For completeness, can you please try the closed loop Lane chains with breaking with the other three controllers? I suspect that these se other controllers may not perform as well [...] Please append results to the documentation."

**(Claude to user)** The same runs as section 4.2: dt7dof, 50 m lane change, brakes on at X = 50 m. They were run with each controller in `fcn_VD_controllerDriverPath` (hidden run `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\claudeRun_W047_controllers.m`, 2026-12-05). How the gains were chosen:
- **Same gains:** every controller uses look-ahead 5 m and Kp 0.05 rad/m, like `stateFeedback`.
- **PD:** Kd = 0.02 rad/(m/s). The look-ahead point's sideways speed is about U × heading error, so at the starting speed Kd·U ≈ 0.02 × 24.6 ≈ 0.5, which is `stateFeedback`'s heading gain.
- **PID:** adds Ki = 0.01.
- **Longer look-ahead:** one more run uses `lookAheadP` with a 15 m look-ahead. The offset seen 15 m ahead is about the offset 5 m ahead plus 10 m × heading error, so it holds about the same heading term as `stateFeedback` (5 + Kh/Kp = 5 + 0.5/0.05 = 15 m).
- **Limits:** all use a steering limit of 30 degrees. None of these gains were tuned (W046).

"Off, last 1 s" is the largest distance from the lane in the run's last second (the car's final error). "Spun out" means the run ended because the car's forward speed was gone while it still slid sideways.

| Controller | Road | Brake (N-m) | Ends left (m) | Farthest off (m) | Off, last 1 s (m) | Peak steering (deg) | Wheels lock? | How it ended |
|---|---|---|---|---|---|---|---|---|
| stateFeedback (section 4.2) | dry | 0 | 3.66 | 0.52 | 0.01 | 2.6 | no | end of time |
| | dry | 2500 | 3.66 | 0.40 | 0.00 | 5.5 | no | stopped, 99.3 m |
| | wet | 0 | 3.66 | 0.71 | 0.01 | 3.1 | no | end of time |
| lookAheadP, 5 m | dry | 0 | −0.78 | 5.93 | 5.93 | 13.7 | no | **spun out** |
| | dry | 2500 | 7.22 | 3.56 | 3.56 | 15.7 | **yes** | stopped, 99.0 m |
| | wet | 0 | −0.05 | 4.21 | 3.71 | 24.2 | no | **spun out** |
| lookAheadPD | dry | 0 | 3.67 | 0.79 | 0.03 | 2.9 | no | end of time |
| | dry | 2500 | 4.35 | 0.71 | 0.71 | 3.3 | no | stopped, 99.4 m |
| | wet | 0 | 3.47 | 3.04 | 2.84 | 18.4 | no | end of time, still swinging |
| lookAheadPID | dry | 0 | 3.68 | 0.89 | 0.03 | 3.0 | no | end of time |
| | dry | 2500 | 4.37 | 0.79 | 0.79 | 3.8 | no | stopped, 99.4 m |
| | wet | 0 | −0.62 | 4.71 | 4.71 | 14.4 | no | **spun out** |
| lookAheadP, 15 m | dry | 0 | 3.66 | 0.33 | 0.00 | 1.7 | no | end of time |
| | dry | 2500 | 3.47 | 0.28 | 0.24 | 2.2 | no | stopped, 99.6 m |
| | wet | 0 | 3.66 | 0.39 | 0.01 | 1.8 | no | end of time |

The 6000 N-m runs, and wet with 2500 N-m, lock the wheels with every controller. The car then slides straight on and ends 0–0.7 m from where it started sideways, as in section 4.2, so those rows are left out above (all printed by the run). One exception: `lookAheadP` 5 m on dry with 2500 N-m is the only firm-brake dry run that locks the wheels. It asked for 15.7 degrees of steering, and with the brake on, the tires had no grip left to give.

Figures: `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W047_controllers_paths.png` shows the path for each controller (rows) on dry and wet roads (columns): blue no brake, orange 2500 N-m, red 6000 N-m, dashed the lane. `..._steering.png` shows the steering against time, dry road, 2500 N-m.

**What was seen.** These are observations; the causes are labeled guesses (L007).
1. **Sean's suspicion holds for these gains.** With the same look-ahead and Kp, only `stateFeedback` ends one lane over in every case where the wheels roll.
2. **`lookAheadP` at 5 m is unstable.** Each swing is bigger than the last, until the car spins out with no braking at all, on both roads. *Guess:* with a short look-ahead and nothing for the heading, the loop has too little damping. An eigenvalue check of the closed loop (W046) would show it.
3. **PD and PID are close to `stateFeedback` on a dry road with no brake, but not otherwise.**
   3.1 **Braking:** they overshoot by about 0.7 m and are still steering back (about −2 degrees) when the car stops, so they stop 0.7 m past the lane. *Guess:* their damping comes from the sideways speed (in m/s), and that shrinks as the car slows, so the damping fades with speed. `stateFeedback`'s heading term (in rad) does not depend on speed.
   3.2 **Wet road, no brake:** PD is still swinging after 8 s and PID spins out. The integral adds a push in the same direction after the overshoot.
4. **`lookAheadP` at 15 m is the smoothest:** the least steering and the least overshoot. But it is slow to settle: braking at 2500 N-m, it stops 0.24 m short of the lane. A longer look-ahead does the job of a heading gain.
5. **How fair this is:** each controller ran with ONE set of gains, carried over from `stateFeedback`. A different gain set could rank them differently. The ranking above is for these gains only; a fair comparison needs each controller tuned the same way first (W046: pole placement or LQR).

## 5. Plan
1. Sean reviews sections 3 and 4 and the two figures.
2. W045: work out why st5dof ends 0.24 m short of dt7dof with firm braking (Open questions).
3. Notes for steps 1, 2 and 5 when each is next reviewed.
4. The demo's entry in the demo menu (W033).

## Tests for the user

Code tests that cover this demo (no person needed): `script_test_fcn_VD_dt7dofRK4` tests 20006 (closed loop equals the st2dof closed loop within 3% of a lane) and 20007 (firm braking ends one lane over; locked wheels end within 0.5 m of straight); `script_test_fcn_VD_st5dofRK4` test 20007.

T-steps: none yet. Whether the figures teach the point is Sean's call (Review now).

## Open questions

### Question list

(none)

## Change log
- 2026-12-11 2:57 AM, Claude (W045 closed): the open note "with firm braking, st5dof ends 3.42 m over where dt7dof ends 3.66 m (test 20007); why they differ is not yet worked out" no longer holds. Measured again: st5dof 3.416 m, dt7dof 3.438 m, both stopped after 99.7 m at 0.588 g, paths within 0.055 m at the same X. The gap of 2026-12-04 went away with the tire fixes since (D119, B007). Both stop short of 3.66 m because they stop at X = 99.6 m, where the reference path itself has reached only 3.54 m. Test 20007 now checks that the two agree within 0.1 m.

- 2026-12-05 09:37, Claude: section 4.4 added (W047, Sean 09:34): the lane change while braking with the other three controller types.
- 2026-12-04 21:55, Claude: file written (D063 ← Q063 A, Sean 21:47: "Can you copy your reasoning (and mine) someplace archival, where we will explain each of the demos?"). Step 3 relabeled open loop; step 4 made closed loop.

## Sources

- Sean's review in the chat, 2026-12-04 21:23 and 21:47.
- `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\claudeRun_W045_explore.m`, `claudeRun_W045_explore2.m`, `claudeRun_W045_demo.m`, `claudeRun_W047_controllers.m` (Claude's hidden runs).
- Sean's request in the chat, 2026-12-05 09:34 (section 4.4).
