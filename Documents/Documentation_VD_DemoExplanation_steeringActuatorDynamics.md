# Demo: steering actuator dynamics, and what they do to a car and its driver

*`DemoScripts/script_demo_VD_steeringActuatorDynamics.m` (menu: "Steering actuator dynamics, and what they do to a car and its driver"); it shows `fcn_VD_controllerSubsystemSteeringSecondOrder`, alone and in `fcn_VD_dt7dofRK4` through the option `SteeringSubsystem=` (W010, D175). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The technical design is in `Documentation_VDClass_SteeringSubsystem.md`.*

**Status:** 2026-12-22, Sean Brennan (drafted with Claude). Approved by Sean (Q348 A, D272).

## Review now
(none)

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_steeringActuatorDynamics
```
To open it at panel 2:
```matlab
demoStartPanel = 2; script_demo_VD_steeringActuatorDynamics
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
Units: speeds in m/s, distances in m, steering in rad and times in s.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 3, steps 1 and 2 | The road-wheel angle against time when 0.035 rad (2&deg;) is asked for: instantaneous, then through an actuator with a 3 Hz bandwidth, critically damped | The same final angle, no overshoot, 90% of the step after 0.14 s. |
| 2 of 3, steps 1 and 2 | Open loop: the same two inputs into dt7dof at 20 m/s. Yaw rate, lateral velocity, path | The same overshoot (0.17 rad/s) and the same steady turn (0.16 rad/s, 0.3 g), 0.07 s later. The paths are at most 0.4 m apart after 3 s. |
| 3 of 3, steps 1 to 3 | Closed loop: a driver looking 0.3 s ahead drives a lane change at 20 m/s. Tuned without the actuator (gain 0.7 rad/m); the same driver with it; then a gentler driver (0.2 rad/m), both ways | Without the actuator the tuned driver stays within 0.04 m. With it, the steering swings up to its 30&deg; limit and the car weaves without settling (0.12 m in the last 2 s). The gentle driver is hardly changed (0.14 m and 0.13 m). |

## The idea
As a student would type it:
```matlab
actuatorParameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");   % critically damped, no limits
actuatorParameters.NaturalFrequency = 3/sqrt(sqrt(2) - 1);                        % Hz: a bandwidth of 3 Hz
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', actuatorParameters);
```
Then give a solver `SteeringSubsystem=steeringActuator`. Leave it out and the steering is instantaneous.

## The last panel
![The steering-actuator demo's last panel: the path, the lateral offset and the road-wheel angle of a gentle driver through a lane change, without and with a 3 Hz steering actuator; the two nearly coincide.](../Images/DemoExplanation_steeringActuatorDynamics_lastPanel.png)

**What to take away:** with nobody correcting, a steering actuator only delays the car. With a driver tuned as if there were none, the same delay can make the car weave. Tune with the actuator in the loop, or leave room for it.

## Design questions and choices
1. **What is "3 Hz bandwidth"?** The frequency at which the actuator follows a sine at 71% of its size (-3 dB), the usual meaning. Critically damped, that is a natural frequency of 4.66 Hz. The library's default stays 3.5 Hz natural frequency (a 2.25 Hz bandwidth).
2. **How was the driver tuned?** About 100 pairs of preview time (0.3 to 1 s) and gain (0.02 to 1 rad/m) were run on this lane change without an actuator; the demo takes the one with the smallest worst-case error, so the case was not picked for its bad behavior. Among the settings tried with a 0.3 s preview, those with a gain of 0.5 or more weave with the actuator, and those up to 0.3 do not.
3. **Is that gain realistic?** It is high: 1 m of error asks for 40&deg;. Tuning on a model without steering dynamics favors such gains; that is the point of panel 3.
4. **Is the weaving a numerical artifact?** No: it stays at time steps of 0.01, 0.005 and 0.002 s.
5. **Why a 2&deg; step?** On dt7dof's tires, 5&deg; at 20 m/s asks for 0.64 g; 2&deg; stays at 0.3 g, well within their grip.
6. **Why not "steering lag"?** A lag usually means a pure delay: the same signal, later. An actuator also changes the signal's shape, so this is dynamics (Sean, D271).
7. **Which line is which?** Black and thick without the actuator, orange and thin on top with it, in every panel; no dotted or dashed lines (L037).

**Left out on purpose:** the slew rate (the actuator has none here); the first-order actuator; the same runs in Simulink, and tuning with the actuator in the loop, which only their tests check so far.

## Tests for the user
1. Panel 3: is the tuned driver (gain 0.7 rad/m) one Sean would call "fairly well tuned", or should it be a milder one?
2. Is step 3, the gentler driver, wanted? Sean did not ask for it; it shows that the actuator does not always matter.

## Try this
- `actuatorBandwidth = 1;`: even the gentle driver has trouble.
- `previewTime = 0.5; tunedGain = 0.15;`: a driver that does not notice the actuator.

## Where it is tested
The actuator: `script_test_fcn_VD_controllerSubsystemSteeringSecondOrder`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20020. Its panels: Claude's hidden panel check (PASS 2026-12-22, 3 panels, 7 steps).

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, and the degree axis of panel 3 is labeled. The picture is redrawn; no result has changed.
- 2026-12-21, Claude: first version, a driver in the loop on dt7dof with growing lag (8 panels).
- 2026-12-22, Claude: rebuilt on Sean's two panels.
- 2026-12-22, Claude (Q332 A): panel 2 says the lag can matter more with a driver in the loop; the last-panel picture redrawn. Closed: is "hardly changes what the car does, only when" the message? Sean: yes, with that sentence added.
- 2026-12-22, Claude (Q344, D270): rebuilt on Sean's three panels: the step, open loop on dt7dof, closed loop; 3 Hz bandwidth. The earlier version is in commit 366e5de.
- 2026-12-22, Claude (D271): renamed from "steering lag"; solid lines, one color per case; the gain and preview shown the same way in every step of panel 3.
- 2026-12-22, Claude (D275): the results are stored in `Data/demoData_steeringActuatorDynamics.mat`, so the demo starts at once; set `demoRecompute = true;` first to compute them again.
- 2026-12-23, Claude (W148): "lag" replaced in "Left out on purpose".
