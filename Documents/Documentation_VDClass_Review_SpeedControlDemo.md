# Mock-up: speed control from rest, and back to rest (W200)

## Review now

Second version. It uses the solver's new option `TireSlipStates` (D383) in place of the blending, and a faster PI controller. Panel 6, wheels that spin on ice, is new. Two questions are at the end: **Q457** and **Q458**.

All drives come from the library's own functions: the 2013 Prius (`fcn_VD_dt7dofRK4`) and its speed controllers. Panels 1 and 2 use the linear equations of a turn. In the demo, drives are animated where that helps, and the car is drawn too.

## 1. Why the tire models fail near zero speed

![Left: the yaw rate after a step of steering at 20, 1 and 0.3 m/s. Right: how fast the tires react, against speed, and the limits for two time steps](../Images/DemoReview_SpeedControl_panel1.png)

- **Left:** the same 5 deg step of steering at three speeds, in steps of 0.01 s. At 20 and 1 m/s the yaw rate settles. At 0.3 m/s it runs away at once.
- **Right:** the reason. Slip is a speed divided by the wheel's speed, so the tires react faster as the car slows. Above a gray or black line, steps of that size are too long.
- **New, from Sean's feedback:** the black line, for steps of 0.001 s. With wheel spin, steps of 0.01 s are too long below 41 m/s, and steps of 0.001 s below 4 m/s.

## 2. The kinematic model works there, and only there

![Left: yaw rate of the kinematic model and of the model with tires, against speed. Right: their difference](../Images/DemoReview_SpeedControl_panel2.png)

- The kinematic wheels roll where they point, so nothing is divided by speed.
- In a steady turn with 2 deg of steering, the two differ by 0.5% at 2 m/s, 3% at 5 m/s, and 45% at 25 m/s.

## 3. One tire model that also works at rest

![Left: the fastest rate of the tires with slip from the speeds and with slip as a state. Right: yaw rate while the car speeds up from rest, against the kinematic one](../Images/DemoReview_SpeedControl_panel3.png)

- Each tire is now a spring: sliding stretches it, and rolling relaxes it. Nothing is divided by speed.
- **Left:** the fastest rate no longer grows as the car slows. Steps of 0.001 s are short enough at every speed.
- **Right:** the car speeds up from rest with 1 deg of steering. It follows the kinematic turn by itself: 4% apart at 1 m/s, 2.5% at 2 m/s. No second model is mixed in.

## 4. From rest to 25 m/s, and back to rest

![Left: the target and the car's speed. Right: the torque on all wheels](../Images/DemoReview_SpeedControl_panel4.png)

- A PI controller drives the car. The target rises and falls by 2.5 m/s each second, which the car can follow.
- The car goes 0.9 m/s over the target when the target stops rising, and then settles on it.
- It comes to rest 0.06 s after the target does. The controller keeps the brakes on, and the car stands still.

## 5. Speed controllers compared

![Left: speed minus target with the P and the PI controller. Right: the PI controller with three time constants](../Images/DemoReview_SpeedControl_panel5.png)

- **Left, P against PI:** both with a time constant of 0.5 s. P stays 1.3 to 1.4 m/s behind while the target rises, and 0.13 m/s below it at 25 m/s. PI removes both errors.
- **Right, how fast a PI controller:** the time constant sets how hard the controller reacts.

| PI time constant | Falls behind by up to | Goes over by up to | Error after 20 s |
|---|---|---|---|
| 2 s (the library's default, used in the first mock-up) | 3.9 m/s | 2.5 m/s | 1.7 m/s |
| 0.5 s | 1.0 m/s | 0.9 m/s | less than 0.01 m/s |
| 0.25 s | 0.5 m/s | 0.5 m/s | less than 0.01 m/s |

## 6. Wheels that spin on ice

![Left: the speed of the front tread with two torques. Right: the car's speed](../Images/DemoReview_SpeedControl_panel6.png)

- The car starts from rest on ice (friction 0.1). The front tires can hold 258 N-m.
- **240 N-m:** the wheels grip, and the tread moves with the car.
- **300 N-m:** the wheels spin up to 26 m/s in 3 s. The car gains only 9% more speed for 25% more torque.

## 7. Main points

1. With slip from the speeds, the tires react too fast for any time step as the car stops (panel 1).
2. Below 2 m/s a kinematic car turns almost the same as one with tires: 0.5% apart (panel 2).
3. With slip as a state, one tire model works from rest to 25 m/s and back (panels 3 and 4).
4. A P controller leaves an error, and a PI controller removes it. A shorter time constant makes it quicker (panel 5).
5. Past the tires' grip, more torque spins the wheels and hardly speeds up the car (panel 6).

## For the explanation page, not for the demo

- The model has no delay between the torque asked for and the torque at the wheels. A real car has one, so a very short time constant would work less well there than here.
- The demo would set the time constant itself. The library's default stays 2 s.
- At build time each color will stand for one thing through all panels; here green and red are used twice.

## Open questions

- **Q457:** may Claude build the speed control demo with the seven panels above? (A) Yes, as shown (recommended); (B) yes, but without panel 6, wheels that spin on ice; (C) changes first, which Sean names
- **Q458:** which time constant should the PI controller have in panel 4? (A) 0.5 s (recommended): quick, and likelier to suit a real car; (B) 0.25 s: half the error; (C) 1 s: gentler

---

*Below: how the second version came about. The first version, with the blending, is in git (commit `8a9000c`).*

## Sean's feedback (2027-01-01 12:38 PM)

- **Panel 1:** the right plot says steps of 0.01 s do not work for wheel spin below about 30 m/s, so add a line for the steps used with wheel spin. And: how is wheel spin handled at very low speed, where the kinematic model takes over? For example, a sudden hard torque at a standstill, so the wheels "peel out". One idea: keep the wheels' rotation in the model, and blend only the bicycle model's sideways dynamics with the kinematic model; the body could be like a point mass, moved by forces: "steering behavior is driven kinematically longitudinal behavior is driven by wheel slip perhaps, and body motion is driven by integrated forces".
- **Panels 2 and 3:** good. Does the switchover speed make sense? Perhaps panel 1's right plot should guide it.
- **Panel 4:** good.
- **Panel 5:** shows that PI control is needed, but its time constant is large; Sean expected much quicker tracking. Perhaps retune.
- **Not settled:** a think session, above all on ice, low friction, and tires that spin at low speed.

## Think session: Claude's side (2027-01-01 12:39 PM; nothing decided)

Numbers marked (hand) are estimates on paper, not runs.

1. **Steps.** The lines cross at about 41 m/s, so 0.01 s is too long for wheel spin at any normal speed. The solver shortens its steps already: 2.5 ms at 20 m/s, 0.24 ms at 2 m/s, 0.11 ms at 1 m/s (measured). Steps of 1 ms work down to about 4 m/s, 0.25 ms down to 1 m/s: this can set the switchover speed, and panel 2 gives the price (0.5% at 2 m/s, about 3% at 5 m/s).
2. **Peeling out** is not the difficult case: a sliding tire gives about friction times load at any speed. What fails is a wheel that nearly rolls while car and wheel are both slow. So a switch should look at the larger of the car's speed and the tread's.
3. **Three ways.** (a) Sean's hybrid: with V = b k U and r = k U (k = tan(steer)/L), one equation is left for U, pushed by the tires' forward forces. Good for peeling out straight; wrong while turning with spinning wheels, and on ice; slow rolling stays too fast to simulate. (b) The same with a check that the tires can give the side force the turn needs (at 2 m/s and full steering about 0.85 m/s^2, and ice gives about 1; hand). (c) Slip as a state: the tire is a spring wound up by sliding and unwound by rolling. One model for standstill, peeling out, ice and hills, without blending; its fastest rate stays near 200 per second (hand, relaxation length 0.3 m), but it swings at standstill unless damping is added.
4. **Others.** Bernard and Clover, SAE 950311 (1995; abstract read): slip and slip angle as states, so a simulated car can stop. Blending: a patent (US 11794775) from 0.5 to 2 m/s, a racing paper (arXiv 2609.12660) about 8 m/s. Implicit steps: Ge and others, arXiv 2011.09612. A minimum speed of 1 m/s in the denominator: arXiv 2611.08117, with a tire that is then too weak at walking pace. All but the first from search summaries, not from the papers. No source found on peeling out with a blended model.
5. **Panel 5.** The default tuning is slow, not PI control: time constant 2 s, so errors fade with about 4 s; with 0.5 s, about 1 s. The launch is limited by torque (at least 7 s to 25 m/s with 1500 N-m). The overshoot comes from the jump in the target; a target that rises as the car can follow removes most of it. The model has no engine delay, so it accepts tunings a real car would not.
6. **Claude leans** to (c) for the models with wheel spin, and to blending for st2dof, where panels 2 and 3 stay true. It would be wrong if (c) does not match today's dt7dof above 5 m/s, or does not hold a car still on a hill.

## Notes and verification: one tire model that also works at rest (2027-01-01)

Sean chose slip as a state, in place of the blending of panels 2 and 3 (D383): "Go with the adapted version, as a solver option." The solver has it now, as `TireSlipStates`. These notes go into the demo's explanation page when the demo is built.

- **The idea:** each tire is a spring that sliding stretches and rolling relaxes, after Bernard and Clover (SAE 950311, 1995). Nothing is divided by speed, so one model serves from standstill to highway speed.
- **Panels 1 and 3:** today's tires react at 1/speed, and steps of 0.01 s are too long at any normal speed. With slip as a state the fastest rate stays at 357 per second, and steps of 1.8 ms fit every speed.

![Fastest rate of the tires against speed, today and with slip as a state](../Images/LowSpeedTires_fastestRate.png)

- **The time step:** 10 steps in each period of the fastest natural frequency. The paper's formulas give 8 Hz, with the wheels locked; a wheel that can turn swings at 50 to 57 Hz, and that sets the step.
- **Why not the blending:** a kinematic car cannot slide sideways, and its wheels cannot spin. It stops a sideways slide at once, where the car should slide 3.12 m.
- **Why not the paper as printed:** after a sideways slide the car creeps back up the slope, and a parked car stays put on ice.

How the option was checked:

| Check | By hand or reference | Result |
|---|---|---|
| Locked wheels on a 30% slope from 5 m/s, friction 0.35 | stops after 26.61 m | 26.67 m, and stays |
| The same on a 40% slope | must not stop | does not stop |
| Slide sideways down a 20% bank from 3 m/s, friction 0.35 | 3.12 m | 3.12 m, rests at 3.08 m |
| Parked on a 10% slope, then ice (friction 0.05), speed after 3 s | 1.46 m/s | 1.47 m/s |
| Front wheels spinning on ice (friction 0.1), speed after 1 s | 0.58 m/s | 0.57 m/s |
| Steady turns, 8 to 22 m/s: yaw rate | the usual slip | within 0.1% |
| Braking in a turn from 20 m/s, friction 0.9 and 0.4: place after 2 s | the usual slip | 1 cm apart with short relaxation lengths; 4 to 10 cm with the defaults, whose forces build up more slowly |
| Runs without the option | the solver before the change | the same, bit for bit (16 runs) |

What is not verified:

- **No measured data.** The checks are against hand calculations, the usual slip, and the paper's figures, not against a real car at walking pace.
- **The longitudinal relaxation length (0.091 m) is the paper's guess:** its authors know of no measured one. It sets the 50 to 57 Hz of the wheels, and so the time step.
- **The sideways one (0.91 m) is the paper's value** for a passenger-car tire. It may be long for a Prius tire.
- **The changes to the paper are this library's own,** not published work that has been checked.
- **Not tried:** the suspension model (dt14dof), Simulink, and roads with different friction left and right.

All cases and figures: `Documentation_VDClass_Review_LowSpeedTires.md`.

## Change log

- 2027-01-01 16:29, Claude: second version: `TireSlipStates`, a faster PI, panel 6. **Q455**, whether to build the first version, was answered by Sean's feedback: think first
- 2027-01-01 4:26 PM, Sean: "Go for a second mock-up of the speed controller demo"
- 2027-01-01 15:55, Claude: notes and verification of slip as a state (D383)
- 2027-01-01 14:53, Claude: pointer to the test of the paper (W202)
- 2027-01-01 12:45 PM, Claude: Sean's feedback and the think session added

- 2027-01-01, Claude: first mock-up (scratch `claudeRun_W200_mock.m`)
