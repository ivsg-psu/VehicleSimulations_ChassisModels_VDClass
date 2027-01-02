# Demo: tire relaxation length, what it is and what it does to the car

*`DemoScripts/script_demo_VD_tireRelaxation.m` (menu: "Tire relaxation length, what it is and what it does to the car"); it shows `fcn_VD_tireRelaxation` on one tire, then the option `TireRelaxationLength=` of `fcn_VD_st2dofClosedLoopRK4` (W131, D261). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The technical design is in `Documentation_VDClass_TireRelaxation.md`.*

**Status:** 2026-12-22, Sean Brennan (drafted with Claude); accepted by Sean (Q340 A).

## Review now
(none)

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_tireRelaxation
```
To open it at panel 2:
```matlab
demoStartPanel = 2; script_demo_VD_tireRelaxation
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
Units: speeds in m/s, distances in m, forces in N and times in s.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 2, steps 1 and 2 | One front tire; its slip angle steps to 0.02 rad. The tire model's force steps at once; the force on the ground follows, at 20 m/s, then 5 m/s. Left: over the distance rolled. Right: over time | On the left the two curves lie on each other: the force is 63% of the way there after 0.32 m, whatever the speed, and 99.8% after one full turn. On the right the slow tire takes 0.063 s for the 63%, the fast one 0.016 s. |
| 2 of 2, steps 1 and 2 | The same 2° steering step, turned by the 3.5 Hz steering actuator, into st2dof at 5 m/s (left column) and 20 m/s (right), without the tires' relaxation, then with it | The turn builds 25 ms later at 5 m/s and 10 ms later at 20 m/s. At 5 m/s the yaw rate passes its steady value by 7% (0% without relaxation) and settles; at 20 m/s the relaxation hardly shows. The path on the road does not change visibly. |

## The idea
A tire's carcass must deflect before the contact patch carries the full force, and it deflects by rolling. As a student would type it, on any of the three solvers:
```matlab
inputs = [0 0 0; 0.5 0 0; 0.51 2*pi/180 0; 4 2*pi/180 0];   % [t steer totalTorque]
[states, t, ~, results] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 4], inputs, vehicleParameters, ...
    TireRelaxationLength="rollingRadius");
% results.TireForcesLateral is the force on the ground, results.TireForcesLateralSteady the tire model's
```
Leave the option out and the tires answer at once, as before.

## The last panel
![The tire relaxation demo's last panel: yaw rate against time and path on the road after a 2-degree steering step, at 5 and 20 m/s, with no relaxation (thick black) and with a relaxation length of 0.32 m (thin orange).](../Images/DemoExplanation_tireRelaxation_lastPanel.png)

**What to take away:** the relaxation is over a distance, not a time, so it matters most to a slow car, and little even there.

## Design questions and choices
1. **Why one rolling radius (0.32 m)?** Most reported values are around 0.3 m (Sean's online check, 2026-12-22), and Pacejka's guideline, as quoted by Wikipedia ("Relaxation length"), is about the wheel's radius. The first version used one circumference (2 m): the slow car then swung for seconds, since the tires acted as soft springs (B016). A full turn is about where the force is complete, not where it is 63% there.
2. **Why does only the lateral force relax?** It is the usual use of a relaxation length; if the braking force relaxed too, the wheels' spin would ring at 20 to 50 Hz (Q334).
3. **Why st2dof with linear tires?** The two effects seen, the delay and the swing, are then the relaxation's alone, and the answer can be checked against the exact one (`script_test_fcn_VD_st2dofClosedLoopRK4`, TEST case 20010).
4. **Why 2°?** Small enough to be a realistic turn at 20 m/s; in a linear model any other step only scales the curves.
5. **Why is the steering turned by the actuator?** Real road wheels do not jump. With a jump, the 5 m/s overshoot would be 20% instead of 7%.
6. **Why any overshoot, if the relaxation is first order?** The relaxed force moves the car, and the car's motion sets the slip: a loop. First-order dynamics inside a loop can overshoot, though alone it cannot.

**Left out on purpose:**
- **A driver who corrects the steering** (Q336 A).
- **Hard braking in a turn.** There the relaxed force is capped at what the friction circle leaves after the braking force (Q337 A); st2dof has no friction limit, so this demo cannot show it.

## Try this
- Set `relaxationLength = 2;` (m): the slow car swings for seconds, as no real car does.
- Set `speeds = [30 10];`.

## Where it is tested
The option: TEST cases 20010 (`script_test_fcn_VD_st2dofClosedLoopRK4`), 20014 (`script_test_fcn_VD_st5dofRK4`) and 20016 (`script_test_fcn_VD_dt7dofRK4`). The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20021. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (PASS 2026-12-22, 2 panels, 4 steps).

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, and every number has a unit. The picture is redrawn; no result has changed.
- 2026-12-22, Claude: first write (W131).
- 2026-12-22, Claude (B016, Q339 A): one rolling radius in place of one circumference; the steering through the 3.5 Hz actuator; solid lines on panel 2; questions 1, 5 and 6; the picture.
- 2026-12-23, Claude (W148): "relaxation" in place of "lag", which is kept for a pure delay; the picture redrawn.
