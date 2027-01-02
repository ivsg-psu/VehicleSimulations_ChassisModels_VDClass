# Demo: anti-lock brakes (ABS), what they do to a wheel and to the car

*`DemoScripts/script_demo_VD_ABS.m` (menu: "Anti-lock brakes (ABS), what they do to a wheel and to the car"); it shows `fcn_VD_controllerSubsystemABSSlipThreshold` in `fcn_VD_dt7dofRK4` through the option `BrakeSubsystem=` (W138, D242, D265). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The technical design is in `Documentation_VDClass_ABSSubsystem.md`.*

**Status:** 2026-12-22, Sean Brennan (drafted with Claude); accepted by Sean (Q343 A).

## Review now
Nothing open.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_ABS
```
To open it at panel 2, the two stops side by side:
```matlab
demoStartPanel = 2; script_demo_VD_ABS
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
Units: speeds in m/s, distances in m, forces in N and torques in N-m. Slip is a fraction, 0 for a rolling wheel and 1 for a locked one.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 3, step 1 | A straight stop from 20 m/s on a wet road (friction 0.4), braking 1.6 times harder than the road allows, no ABS. The front left wheel's brake torque, its speed beside the car's, its slip; and the car's speed against distance | The wheel locks at once: its speed drops to zero while the car slides on for 59 m. |
| 1 of 3, step 2 | The same stop with ABS | The torque on the wheel zigzags below what the driver asks for, about 10 times a second. The slip stays near 0.1, the wheel keeps rolling, and the car stops after 54 m, 8% shorter. Below 2 m/s ABS lets go. |
| 1 of 3, step 3 | The front left wheel's braking force, per newton of load on it, against its slip, on the tire's own curve (gray). Left: the whole range. Right: zoomed in, with the two slips where ABS cuts and restores | The locked wheel sits at the far right, at the sliding force. The ABS wheel (blue) runs back and forth over the peak (slip 0.08), between 0.05 and 0.16, and gets 99% of the peak force on average. |
| 2 of 3, step 1 | The same straight stop from above, no ABS, in its own lane; below, the braking force of the four tires | The force passes its peak and drops to the sliding force as the wheels lock. The car stops after 59 m. |
| 2 of 3, step 2 | The car with ABS in the lane beside it | The force stays near its peak, and the car stops 5 m shorter. |
| 3 of 3, step 1 | The same braking, and the driver steers 0.05 rad (3°) to pass a stopped car. Seen from above; below, the sideways force of the two front tires | No ABS: the wheels are turned but locked, the tires make almost no sideways force, and the car slides straight into the stopped car. |
| 3 of 3, step 2 | The same with ABS | The rolling wheels make about ten times the sideways force. The car turns and passes. |

## The idea
A tire has only so much grip. A locked wheel spends all of it against the direction it slides, and none is left for steering. ABS keeps the wheel just below that point. As a student would type it:
```matlab
absParameters = fcn_VD_controllerSubsystemABSSlipThreshold("defaults");
antiLockBrakes = struct('Function', @fcn_VD_controllerSubsystemABSSlipThreshold, 'Parameters', absParameters);
inputs = [0 0 0; 0.5 0 0; 0.65 0 -3000; 20 0 -3000];   % [t steer totalTorque]
[states, t, ~, results] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 20], inputs, vehicleParameters, ...
    FrictionCoefficient=0.4, TirePeakOverSliding=1.15, BrakeSubsystem=antiLockBrakes);
```
Leave `BrakeSubsystem` out and the wheels get exactly what the driver asks for.

## The last panel
![The ABS demo's last panel: from above, the car with locked wheels sliding straight into a stopped car (black) and the car with ABS turning past it (blue); the stopped car is red; below, the sideways force of the front tires, nearly zero without ABS and up to 2500 N with it.](../Images/DemoExplanation_ABS_lastPanel.png)

**What to take away:** ABS is first about steering. A shorter stop is a bonus, and depends on the tire and the road.

## Design questions and choices
1. **Why this rule, and not a better controller?** It is the industry's early standard (Sean, D242). A PI controller that tracks a slip comes later (W139), after simulated sensors (W140).
2. **Why does ABS shorten the stop here?** This tire's braking force peaks at a small slip and is 15% lower when the wheel is locked. That peak is an estimate (D250), so the 8% is not a prediction for a real car. With the vehicle models' usual tire, one constant friction, a locked wheel brakes as hard as any, and the ABS stop is slightly longer: set `tirePeakOverSliding = 1` to see it.
3. **How does the ABS know the slip?** It is told the true one. A real one must estimate it from the wheels' speeds.
4. **Why a wet road?** The wheels lock with modest braking there, and the difference is easy to see.
5. **Why does the locked car pass "through" the stopped car?** The simulation knows no collisions. It is drawn on to show where the car would have slid.
6. **Why do the blue points lie on the gray curve?** The vehicle model's tire has no memory: its force follows the slip at once. The curve is computed on its own, with the same tire equations, at the wheel's mean load; a test holds the two within 1% of the peak force.
7. **Why does ABS spend more time to the right of the peak than to the left?** Its two slips, 0.08 and 0.15, sit at and above this tire's peak. The force is nearly flat there, so little is lost. The slips are estimates, not tuned to this tire.

**Left out on purpose:**
- **Loose surfaces.** On gravel or snow a locked wheel digs in and can stop shorter than ABS; this tire model does not have that.
- **The brakes' own delay,** and a driver who corrects the steering.
- **An animated road scene** (W114, Someday).

## Try this
- Set `roadFriction = 0.75;` (dry): the gain falls to about 3%.
- Set `tirePeakOverSliding = 1;`: the stop is no longer shorter, but the car still steers.
- Set `obstacleDistance = 30;`: does the car with ABS still pass?

## Where it is tested
The controller: `script_test_fcn_VD_controllerSubsystemABSSlipThreshold`. The options: TEST cases 20015 (`script_test_fcn_VD_st5dofRK4`) and 20017 (`script_test_fcn_VD_dt7dofRK4`). The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20022. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (PASS 2026-12-22, 3 panels, 7 steps).

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number. The picture is redrawn; no result has changed.
- 2026-12-22, Claude: first write (W138).
- 2026-12-22, Claude, after Sean's review (D266): the ABS car is blue and the stopped car red; new panel 2, the two straight stops side by side; panel 1, step 3, force against slip.
