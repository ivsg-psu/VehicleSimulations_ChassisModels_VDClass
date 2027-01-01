# Mock-up: speed control from rest, and back to rest (W200)

## Review now

Sean chose the order of the panels (Q453 A, D380). This page shows each panel with real numbers, before anything is built. The question is at the end: **Q455**.

The pictures come from trial runs outside the library (the 2013 Prius, flat dry road). In the demo they will be animated where that helps, and the car is drawn too.

## 1. Why the tire models fail near zero speed

Goal: a car that starts from rest and stops again. The tire models cannot do that as they are.

![Left: the yaw rate after a step of steering at 20, 1 and 0.3 m/s. Right: how fast the tires react, against speed](../Images/DemoReview_SpeedControl_panel1.png)

- **Left:** the same 5 deg step of steering at three speeds, simulated in steps of 0.01 s. At 20 and 1 m/s the yaw rate settles. At 0.3 m/s it runs away at once.
- **Right:** the reason. A tire's slip is a sideways or sliding speed divided by the wheel's speed, so the slower the car, the faster the tires react. Above the gray line, steps of 0.01 s are too long. At zero speed no step is short enough.

## 2. The kinematic model works there, and only there

![Left: yaw rate of the kinematic and the dynamic model against speed. Right: their difference](../Images/DemoReview_SpeedControl_panel2.png)

- The kinematic model has no tires that slip: the wheels roll where they point. So nothing is divided by speed.
- In a steady turn with 2 deg of steering, the two models differ by 0.5% at 2 m/s (gray line), and by 45% at 25 m/s.
- So below 2 m/s the kinematic model can stand in for the dynamic one.

## 3. A smooth change from one to the other

![Left: the share of each model against speed. Right: the yaw rate while the car speeds up from rest](../Images/DemoReview_SpeedControl_panel3.png)

- **Left:** below 1 m/s only the kinematic model moves the car, above 2 m/s only the dynamic one. Between, each gives its share of every rate of change.
- **Right:** speeding up from rest with 1 deg of steering. The gray lines mark 1 and 2 m/s. The blended car stays within 3.3% of the kinematic yaw rate up to 2 m/s, and there is no jump.

## 4. From rest to 25 m/s, and back to rest

![Left: speed of the car and of a front wheel, and the target. Right: the wheel torque](../Images/DemoReview_SpeedControl_panel4.png)

- The PI controller drives the blended car. The target is 25 m/s at once, then it falls by 2.5 m/s each second.
- The drive torque is held to 1500 N-m, which the front tires can take, so the wheels do not spin.
- The car comes to rest at 41.1 s, 1.1 s after the target does, and stays there.

## 5. Two speed controllers side by side

![Left: speed with the P and the PI controller. Right: what is left of the error](../Images/DemoReview_SpeedControl_panel5.png)

- **P controller:** it settles 0.62 m/s below the target. It needs an error to ask for the torque that holds off drag and rolling resistance.
- **PI controller:** it goes 0.58 m/s over the target first, and then the error goes away: 0.07 m/s is left after 30 s.
- **Stopping:** the P controller only creeps toward rest. At 45 s the car still rolls at 0.2 m/s, where the PI controller had stopped it.

## 6. Main points

1. Near zero speed the tire models react faster than any time step can follow (panel 1).
2. Below 2 m/s the kinematic model gives nearly the same turn: 0.5% apart (panel 2).
3. Mixing the two between 1 and 2 m/s lets one car start from rest and stop (panels 3 and 4).
4. A P controller leaves an error, and a PI controller removes it, after going over the target once (panel 5).

## What is not settled

- **Grip at low speed.** A kinematic model has no limit to its grip, so the trial holds its acceleration to what the driven tires could give. This is part of the solver's new option, and it must match the tire model at 2 m/s.
- **Not tried yet:** ice, a start on a hill, hard braking between 2 and 1 m/s, and reverse. The option is tested for the first three before the demo is built. Claude suggests leaving reverse out.
- **Which controllers.** The library has two more: a planned torque, which holds a speed but cannot start a car, and one that follows a speed plan along a path. Both are left out here, to keep the demo short.

## Open questions

- **Q455** (answered by the feedback below: not yet, think first): may Claude build this demo as shown? (A) Yes, build it (recommended); (B) yes, with changes, which Sean names; (C) not yet, another mock-up first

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
- **Panel 1's right plot:** today's tires react at 1/speed, and steps of 0.01 s are too long at any normal speed. With slip as a state the fastest rate stays at 357 per second, and steps of 1.8 ms fit every speed.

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

**What this changes in the mock-up** (a second version comes next, for Sean's review):

1. Panel 1 gets the line for slip as a state.
2. Panel 2 stays: it shows where the kinematic model is good enough.
3. Panel 3 shows one tire model at rest, instead of two models mixed.
4. Panel 4 is run again with the option.
5. Panel 5 gets a faster PI controller.

## Change log

- 2027-01-01 15:55, Claude: notes and verification of slip as a state (D383)
- 2027-01-01 14:53, Claude: pointer to the test of the paper (W202)
- 2027-01-01 12:45 PM, Claude: Sean's feedback and the think session added

- 2027-01-01, Claude: first mock-up (scratch `claudeRun_W200_mock.m`)
