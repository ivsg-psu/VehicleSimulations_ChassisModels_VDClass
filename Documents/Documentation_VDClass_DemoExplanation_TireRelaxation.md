# Demo: tire relaxation length, what it is and what it does to the car

*`DemoScripts/script_demo_VD_tireRelaxation.m` (menu: "Subsystems: tire relaxation length, what it is and what it does to the car", the last item); it shows `fcn_VD_tireRelaxation` on one tire, then the option `TireRelaxationLength=` of `fcn_VD_st2dofClosedLoopRK4` (W131, D261). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The technical design is in `Documentation_VDClass_TireRelaxation.md`.*

**Status:** DRAFT, 2026-12-22, Sean Brennan (drafted with Claude); waiting for Sean's review.

## Review now
- **(Claude to user)** Panel 2, at 5 m/s: with a relaxation length of one tire circumference (2.0 m), the car swings about its steady turn for seconds. That is what the equation gives with this length and linear tires. Is it a picture you want students to take away, or should the demo use a faster "slow" speed?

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

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 2, steps 1 and 2 | One front tire; its slip angle steps to 0.02 rad. The tire model's force steps at once; the force on the ground follows, at 20 m/s, then 5 m/s. Left: over the distance rolled. Right: over time | On the left the two curves lie on each other: the force is 63% of the way there after 2.0 m, whatever the speed. On the right the slow tire takes 0.40 s for it, the fast one 0.10 s. |
| 2 of 2, steps 1 and 2 | The same 2° steering step into st2dof at 5 m/s (left column) and 20 m/s (right), without the lag, then with it | The turn builds 120 ms later at 5 m/s and 70 ms later at 20 m/s. The yaw rate passes its steady value by 50% at 5 m/s (0% without the lag) and by 23% at 20 m/s (6% without). The path on the road hardly changes. |

## The idea
A tire's carcass must deflect before the contact patch carries the full force, and it deflects by rolling. As a student would type it, on any of the three solvers:
```matlab
inputs = [0 0 0; 0.5 0 0; 0.51 2*pi/180 0; 4 2*pi/180 0];   % [t steer totalTorque]
[states, t, ~, results] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 4], inputs, vehicleParameters, ...
    TireRelaxationLength="circumference");
% results.TireForcesLateral is the force on the ground, results.TireForcesLateralSteady the tire model's
```
Leave the option out and the tires answer at once, as before.

## The last panel
![The tire relaxation demo's last panel: yaw rate against time and path on the road after a 2-degree steering step, at 5 and 20 m/s, with no lag (dashed) and with a relaxation length of 2.0 m (solid).](../Images/DemoExplanation_TireRelaxation_lastPanel.png)

**What to take away:** the lag is a distance, not a time, so it matters most to a slow car, and little to where the car goes.

## Design questions and choices
1. **Why one tire circumference?** Sean's experience: 2 to 2.5 m is typical, and exact values are not required (Q335). It is an estimate, not yet checked against the literature (W144).
2. **Why does only the lateral force lag?** It is the usual use of a relaxation length; if the braking force lagged too, the wheels' spin would ring at 20 to 50 Hz (Q334).
3. **Why st2dof with linear tires?** The two effects seen, the delay and the swing, are then the lag's alone, and the answer can be checked against the exact one (`script_test_fcn_VD_st2dofClosedLoopRK4`, TEST case 20010).
4. **Why 2°?** Small enough to be a realistic turn at 20 m/s; in a linear model any other step only scales the curves.

**Left out on purpose:**
- **A driver who corrects the steering** (Q336 A).
- **Hard braking in a turn.** There the lagged force is capped at what the friction circle leaves after the braking force (Q337 A); st2dof has no friction limit, so this demo cannot show it.

## Try this
- Set `relaxationLength = 0.5;` (m): the swing at 5 m/s drops to about 28%.
- Set `speeds = [30 10];`.

## Where it is tested
The option: TEST cases 20010 (`script_test_fcn_VD_st2dofClosedLoopRK4`), 20014 (`script_test_fcn_VD_st5dofRK4`) and 20016 (`script_test_fcn_VD_dt7dofRK4`). The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20021. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (PASS 2026-12-22, 2 panels, 4 steps).

## Change log
- 2026-12-22, Claude: first write (W131).
