# Demo: tuning a driver with actuator dynamics and tire relaxation in the loop

*`DemoScripts/script_demo_VD_steeringControllerWithDynamics.m` (menu: "Steering controller example 5: tune the driver with actuator dynamics and tire relaxation in the loop"); it shows `fcn_VD_controllerDriverPathTune` with its options `SteeringSubsystem=` and `TireRelaxationLength=` (W145, W149), and the same options in `fcn_VD_st2dofClosedLoopControllerRK4` and `fcn_VD_dt7dofRK4`. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design.*

**Status:** 2026-12-22, Sean Brennan (drafted with Claude). Approved by Sean (Q351 A, D276).

## Review now
(none)

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_steeringControllerWithDynamics
```
To open it at the search:
```matlab
demoStartPanel = 2; script_demo_VD_steeringControllerWithDynamics
```

## Panel by panel
Units: forces in kN, distances in m, speeds in m/s, times in s (short delays in ms), angles in rad with degrees beside them.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 4, steps 1 to 3 | The front tires' side force in dt7dof after a 2&deg; step of the steering at 20 m/s: without either, with the actuator (3 Hz), with the tires' relaxation (0.3 m) as well | Half of the force is there after 0, 70 and 86 ms. The actuator is most of it. |
| 2 of 4, steps 1 to 3 | The search: 5 preview times by 6 gains, st2dof, the standard lane change; without the dynamics, then with both | Without them every setting settles; the best is gain 0.5, preview 0.3 s (0.040 m). With both, that driver and all high gains fail; the best is gain 0.2, preview 0.4 s (0.041 m). |
| 3 of 4, steps 1 to 3 | The two drivers in st2dof | The one tuned without the dynamics weaves with them, up to 0.48 m; the one tuned with them settles. |
| 4 of 4, steps 1 to 3 | The same two drivers, not retuned, in dt7dof | The same: 0.17 m and weaving, against 0.06 m and settled. |

## The idea
As a student would type it:
```matlab
[driver, worstError] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, ...
    {'LookAheadTime', 'ProportionalGain'}, {previewTimes, gains}, vehicleParameters, scenario, ...
    SteeringSubsystem=steeringActuator, TireRelaxationLength="rollingRadius");
```

## The last panel
![The demo's last panel: lateral offset and road-wheel angle in dt7dof for three drives. The driver tuned without the dynamics weaves when they are added; the driver tuned with them follows the path as closely as the ideal case.](../Images/DemoExplanation_steeringControllerWithDynamics_lastPanel.png)

**What to take away:** delays in the side force can make a well-tuned driver unstable, but they need not cost accuracy: put them in the loop while tuning.

## Design questions and choices
1. **Why both, and not the relaxation alone?** Alone it hardly matters at 20 m/s: only the highest gains with the longest previews fail. Added to the actuator it removes a few more settings. The demo says so in panel 1.
2. **What is "settles"?** The tuner's own tests: within 1 m all the way, and within 1 cm during the last second.
3. **Why tune on st2dof?** It is the tuner's model, and fast: the 60 drives take about 20 s. Panel 4 checks the result in a model with four tires that can slide.
4. **Is the chosen driver safe?** It sits next to a failing cell (gain 0.3 at the same preview). A careful engineer would step back from the edge; the demo takes the smallest error, as the tuner does.

**Left out on purpose:** noise and a varying speed.

## Tests for the user
1. Is the table of numbers (panel 2) readable, or would colors alone be better?
2. Is panel 4 worth its place, or does panel 3 say enough?

## Where it is tested
The options: `script_test_fcn_VD_st2dofClosedLoopControllerRK4` (20008 to 20010), `script_test_fcn_VD_controllerDriverPathTune` (20005). The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20024.

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, the tables' titles give the unit of their numbers, and the axes' units are in square brackets. The picture is redrawn; no result has changed.
- 2026-12-22, Claude: first version (W149, D272).
- 2026-12-22, Claude (D275): the results are stored in `Data/demoData_steeringControllerWithDynamics.mat`, so the demo starts at once; set `demoRecompute = true;` first to compute them again.
