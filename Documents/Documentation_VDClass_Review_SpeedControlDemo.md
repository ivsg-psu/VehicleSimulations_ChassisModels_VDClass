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

- **Q455:** may Claude build this demo as shown? (A) Yes, build it (recommended); (B) yes, with changes, which Sean names; (C) not yet, another mock-up first

## Change log

- 2027-01-01, Claude: first mock-up (scratch `claudeRun_W200_mock.m`)
