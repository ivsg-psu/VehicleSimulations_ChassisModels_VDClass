# Tires at very low speed: a test of Bernard and Clover's method (W202)

## Review now

Sean asked for a test simulation that follows the paper, to decide between it and the blending (kinematic model below 1 m/s, tire model above 2 m/s). This page gives the results. Sean chose the adapted version, as an option of the solver (D383, 2027-01-01 3:45 PM): `TireSlipStates` of `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4`, off by default. There is no demo yet.

**In short:** the paper's main idea works, and it does better than the blending in the difficult cases. As printed, it has two faults on slopes and ice. Changes to the two remove them in every case tried here.

## 1. What the paper does

J. E. Bernard and C. L. Clover, "Tire Modeling for Low-Speed and High-Speed Calculations", SAE 950311, 1995.

- **Today's tires:** slip is a speed divided by a speed, so it cannot be calculated at rest.
- **The paper:** slip and slip angle become states, with their own differential equations (its equations 16 and 26). Rolling makes them settle to the usual values, over a relaxation length: 0.91 m sideways and 0.091 m lengthways. At rest the tire holds its stretch, like a spring.
- **Damping:** such a spring swings when the car stops. The paper adds damping near zero speed, set from two natural frequencies (its Appendix A).

## 2. Three versions compared

| Name here | What it is |
|---|---|
| paper | Equations 16 and 26, with the damping of Appendix A |
| adapted | The same idea with Claude's two changes (section 5) |
| blending | The trial of the speed control mock-up, with slopes added |

All use the library's brush tire. The car is the 2013 Prius without air drag or rolling resistance. In sections 3 and 6 it is the paper's car, where four values are Claude's estimates, because the paper does not give them: the tires' lengthways stiffness, the wheels' radius and inertia, and the yaw inertia.

## 3. The paper's own first test: a stop on a 5% slope

![Speed while the car stops, without damping, with the paper's damping, and adapted](../Images/LowSpeedTires_stopOnSlope.png)

- Without damping the car swings after the stop, as in the paper. The swing is 5.0 Hz here, where formula A-16 gives 5.2 Hz. The paper's figure shows about 3.5 Hz; its tire stiffness is not given, so the two cannot be compared further.
- With damping the car stops and stays. The tires then hold 1001 N in the adapted version, exactly the car's weight along the slope. In the paper's version they still hold 1196 N at the end. The adapted car swings back a little more first (0.16 m/s against 0.09).

## 4. Natural frequencies and the time step

Sean's rule: at least 10 steps in each period of the fastest natural frequency.

| Motion at rest (Prius) | Formula | Eigenvalues of the whole car | Step for 10 per period |
|---|---|---|---|
| Sideways (A-9) | 1.6 Hz | 1.6 Hz | 63 ms |
| Lengthways, wheels locked (A-16) | 8.3 Hz | 8.3 Hz | 12 ms |
| **Wheel free to turn** (not in the paper) | 53 Hz | 50 to 57 Hz | **1.8 ms** |

**The paper's two formulas are right, but they leave out the fastest motion.** They take the wheels as locked. A wheel that can turn swings against its tire much faster, since only the wheel's own inertia moves. The same formula gives it, with the wheel's inertia / radius² (8.3 kg) in place of the car's mass on that wheel. A step chosen from the paper's formulas alone would be about 7 times too long for the rule.

![Fastest rate of the tires against speed, today and with slip as a state, and the limits for two time steps](../Images/LowSpeedTires_fastestRate.png)

- With slip as a state, the fastest rate stays at 357 per second from standstill to 40 m/s. So **one fixed step of 2 ms is enough at any speed**. Today's solver needs 0.11 ms at 1 m/s.
- Measured on a drive from rest, through a turn, to a stop (adapted version, against steps of 0.1 ms):

| Step | Steps per wheel swing | Largest error of place |
|---|---|---|
| 10 ms | 1.9 | 180 mm |
| 5 ms | 3.8 | 0.04 mm |
| 2 ms | 9.4 | 0.003 mm |
| 1 ms | 19 | less than 0.001 mm |

So 10 steps per period is a safe rule here.

## 5. Where the paper's version fails, and the two changes

### 5.1 The stretch has no limit

![Distance down a 20% slope for a car that slides sideways](../Images/LowSpeedTires_sidewaysSlide.png)

The car points across a 20% slope and slides down it sideways from 3 m/s, wheels locked, friction 0.35. By hand, it stops after 3.12 m.

- **Paper:** it reaches 3.18 m, and then creeps back **up** the slope at 0.1 m/s. While the car slides sideways, nothing unwinds the tire, so the stretch keeps growing, far past what the friction could hold. Afterwards that stretch pushes the car back.
- **Adapted:** it stops at 3.20 m, swings once, and stays at 3.16 m.
- **Blending:** it stops at once. A kinematic car cannot slide sideways.

**Change 1:** the stretch is limited to what friction can hold.

### 5.2 The damping can hold a car that should slide

![Speed of a car parked on a 10% slope when the friction falls to 0.05](../Images/LowSpeedTires_parkedOnIce.png)

The car is parked on a 10% slope. After 2 s the friction falls from 0.9 to 0.05.

- **Paper:** the car creeps at 7 mm/s, because the damping is added after the tire's friction limit.
- **Adapted:** it slides away as calculated by hand, 1.46 m/s after 3 s.

**Change 2:** the damping acts inside the tire model, so that friction limits the two together. It fades out above a sliding speed of 0.15 m/s, and it counts only the spring's own motion.

**A fault found while building it into the library:** Claude's first damping also counted what sliding undoes. When the load on a sliding tire dropped a little, the tire's force turned around, and a car on a 30% slope needed 34.8 m to stop instead of 26.6 m. The trial had smoothed the loads and so did not show it; the library's test did. All numbers and figures here are from the corrected version.

Both versions also divide differently while a wheel spins: the adapted one uses the tread's speed, as the library's tire does.

## 6. Braking into a spin on a 10% side slope (the paper's fourth test)

![Speed of a car that spins and stops on a side slope](../Images/LowSpeedTires_spinOut.png)

The paper says when its damping starts, but not when it ends, so Claude tried both ways.

- **Damping stays on:** the car is pushed back to 2.9 m/s, and comes to rest after 7.5 s. The paper's own figure also shows swings, and rest after about 7 s.
- **Damping ends above 0.15 m/s:** the car never comes to rest.
- **Adapted:** at rest after 6.3 s, after four swings that shrink from 0.8 m/s.

## 7. All the cases

| Case | By hand or library | Paper | Adapted | Blending |
|---|---|---|---|---|
| Stop on a 30% slope, friction 0.35 (near the limit) | 26.61 m | 26.67 m | 26.67 m | 26.67 m |
| The same on 40% (too steep): must not stop | keeps sliding | keeps sliding | keeps sliding | keeps sliding |
| Slide sideways down 20% | 3.12 m, stays | 3.18 m, **creeps back** | 3.20 m, rests at 3.16 m | **0 m** |
| Parked on 10%, then ice | 1.46 m/s | **0.007 m/s** | 1.46 m/s | 1.4 m/s |
| Hill: hold, roll back, drive up, stop, reverse | no number | works | works | not tried |
| Brake in a turn, flat road (third test of the paper) | no number | rest after 6.7 s | rest after 6.8 s | not tried |
| Peel out, dry, speed after 1 s | 4.52 m/s | 4.47 m/s | 4.47 m/s | 4.68 m/s |
| Peel out on ice, speed after 1 s | 0.58 m/s | 0.57 m/s | 0.57 m/s | 0.58 m/s, **wheels do not spin** |
| Steady turn, 8 to 22 m/s, yaw rate | library | within 0.1% | within 0.1% | the same model |
| Brake and turn from 20 m/s, friction 0.9 and 0.4 | library | within 2 cm after 2 s | within 2 cm after 2 s | the same model |

The blending gets the straight stops and the peel-out speed right. It misses what a kinematic model cannot have: a sideways slide, and wheels that spin.

![Peeling out on ice: tread speed and car speed, with slip as a state and with the blending](../Images/LowSpeedTires_peelOutOnIce.png)

On ice, 4000 N-m for 2 s. With slip as a state the front tread jumps to 20 m/s, where Claude's engine limit ends the torque. The spinning wheels go on pushing the car for 0.4 s after the torque stops. In the blending they turn with the car.

Steering 15 deg on ice under power, from rest: after 5 s the two cars are 0.6 m and 3 deg apart, so there the blending is not far off.

## 8. What this does not show

- **No measured data.** Everything is compared with hand calculations, the library, or the paper's figures, not with a real car at walking pace.
- **Relaxation lengths.** The paper says that it knows no data for the lengthways one (0.091 m). It sets the wheel's frequency, and so the time step. The sideways 0.91 m is soft for a Prius tire: below about 1 m/s the paper's version swings for many seconds after steering. The sideways slide was repeated with 0.317 m, and it also stopped right.
- **The adapted version is Claude's,** not published work that Claude has checked. Its extra damping when the wheels turn (a share of 0.5 for the wheel) is a choice.
- **Not tried:** uneven friction left and right, other tire models, the suspension model (dt14dof), and Simulink.

## 9. In the library

- The option: `TireSlipStates="defaults"`, or the structure from `fcn_VD_tireSlipStates("defaults")`, edited. That function also gives the natural frequencies and the longest time step.
- A negative wheel torque is then a brake: it works against the wheel's turning and holds a standing wheel. So the car can roll backward, but it cannot be driven backward.
- It does not work together with `TireRelaxationLength`, `TirePeakOverSliding` or `BrakeSubsystem`; the solver stops with an error.
- The library takes each step's loads from the step before, where the trial smoothed them over 0.02 s. So its numbers differ a little: the sideways slide, for example, ends at 3.12 m and rests at 3.08 m. The README's table has the library's numbers.
- Tests: `script_test_fcn_VD_tireSlipStates`, and cases 10003 and 20004 to 20012 of `script_test_fcn_VD_brushVehicleRK4`, for st5dof and dt7dof.

## Open questions

- None.

## Change log

- 2027-01-01 15:55, Claude: the option is in the library; corrected damping, all adapted numbers and figures made again. **Q456**, which way to handle very low speed: Sean, "Go with the adapted version, as a solver option." (D383)
- 2027-01-01, Claude: first version. Trial scripts, in Claude's scratch folder: `claude_W202_sim.m` (paper and adapted), `claude_W202_blend.m`, `claudeRun_W202_checks.m`, `claudeRun_W202_cases.m` (parts 1 to 4), `claudeRun_W202_figures.m`

## Sources

- J. E. Bernard and C. L. Clover, "Tire Modeling for Low-Speed and High-Speed Calculations", SAE Technical Paper 950311, 1995, <https://saemobilus.sae.org/papers/tire-modeling-low-speed-high-speed-calculations-950311>. Sean's copy is not in the repo.
