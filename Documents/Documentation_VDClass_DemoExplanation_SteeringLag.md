# Demo: steering lag, what it is and what it does to the car

*`DemoScripts/script_demo_VD_steeringLag.m` (menu: "Subsystems: steering lag, what it is and what it does to the car", the last item); it shows `fcn_VD_controllerSubsystemSteeringSecondOrder`, alone and in `fcn_VD_st2dofClosedLoopRK4` through the option `SteeringSubsystem=` (W010, D175; card #3 stage 1, D241). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The technical design is in `Documentation_VDClass_SteeringSubsystem.md`.*

**Status:** 2026-12-22, Sean Brennan (drafted with Claude). Built on Sean's two panels; accepted by Sean with one added sentence (Q332 A).

## Review now
(none)

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_steeringLag
```
To open it at panel 2:
```matlab
demoStartPanel = 2; script_demo_VD_steeringLag
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 2, steps 1 to 3 | What lag means: the road-wheel angle against time, when 5° (0.087 rad) is asked for at 0.5 s. First the ideal step; then the same step through a 3.5 Hz actuator, then a 7 Hz one | All three end at the same angle, and nothing overshoots (critically damped). The 3.5 Hz actuator reaches 90% of the step after 0.18 s, the 7 Hz one after 0.09 s. |
| 2 of 2, steps 1 and 2 | The ideal step, then the 3.5 Hz one, into st2dof with linear tires, driving straight at 20 m/s | The same steady turn (0.43 rad/s), about 0.10 s later. The yaw rate peaks at 0.451 instead of 0.454 rad/s. On the road the paths are at most 1.4 m apart after 3 s. The narration warns that with a driver in the loop the same lag can matter more. |

## The idea
The actuator tracks the angle asked for, as a motor under position control does: a second-order transfer function with a steady gain of 1. Its natural frequency, damping ratio and slew rate are the user's to set. As a student would type it:
```matlab
actuatorParameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");  % 3.5 Hz, critically damped, no limits
actuatorParameters.NaturalFrequency = 7;       % Hz
actuatorParameters.DampingRatio = 1;           % 1: no overshoot
actuatorParameters.MaxSteeringRate = 0.5;      % rad/s, the slew rate
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', actuatorParameters);
```
Then give a closed-loop solver `SteeringSubsystem=steeringActuator`. It works in `fcn_VD_st2dofClosedLoopRK4`, `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4`. Leave it out and the steering is ideal.

## The last panel
![The steering-lag demo's last panel: the road-wheel angle, the yaw rate and the lateral velocity against time, and the path on the road, for an ideal 5-degree steering step (dashed) and the same step through a 3.5 Hz actuator (solid).](../Images/DemoExplanation_SteeringLag_lastPanel.png)

**What to take away:** a steering actuator like this one delays the car's motion by about a tenth of a second and changes little else, when nobody corrects the steering.

## Design questions and choices
1. **Why 3.5 Hz, critically damped?** Typical steering actuators, in Sean's experience (2026-12-22). One of the group's test vehicles has a 7 Hz actuator, which is unusual.
2. **Why st2dof with linear tires?** It answers the steering most quickly, so if the lag mattered much, it would show here (Sean).
3. **Is the turn realistic?** No: 5° at 20 m/s asks for 0.87 g, more than the 0.75 friction used elsewhere in this library. A linear tire allows it. The step is large so the curves are easy to see; in a linear model a smaller step scales everything down alike.
4. **Why is the delay about 0.10 s?** A critically damped actuator delays a slow input by 2ζ/ωn = 0.091 s at 3.5 Hz.

**Left out on purpose:**
- **A driver who corrects the steering.** There the lag does matter: a short-look-ahead driver on dt7dof stops settling with a 0.3 s first-order lag. The first version of this demo showed that (commit `728fabd`); the numbers are in `Documentation_VDClass_SteeringSubsystem.md`, section 3.6.
- **The slew rate:** the demo has it off, `maxSteeringRate = Inf`.

## Try this
- Set `maxSteeringRate = 0.2;` (rad/s): the steering becomes a ramp, and the car turns later still.
- Set `dampingRatio = 0.5;`: the wheels overshoot the angle asked for.

## Where it is tested
The actuator: `script_test_fcn_VD_controllerSubsystemSteeringSecondOrder` (against the exact step response; the slew rate; in st2dof). The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20020. Its panels: Claude's hidden panel check, `scratch\claudeRun_steer_panelCheck.m` (PASS 2026-12-22, 2 panels, 5 steps).

## Change log
- 2026-12-21, Claude: first version, a driver in the loop on dt7dof with growing lag (8 panels).
- 2026-12-22, Claude: rebuilt on Sean's two panels.
- 2026-12-22, Claude (Q332 A): panel 2 says the lag can matter more with a driver in the loop; the last-panel picture redrawn. Closed: is "hardly changes what the car does, only when" the message? Sean: yes, with that sentence added.
