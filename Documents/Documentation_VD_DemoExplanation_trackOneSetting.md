# Demo: Workflow 3a, one controller setting, simulated and scored

*`DemoScripts/script_demo_VD_trackOneSetting.m` (menu: "Steering controller example 3: one controller setting drives a sharp lane change, animated and scored"); it shows `fcn_VD_dt7dofRK4` with a steering controller, `fcn_VD_controllerDriverSpeedPlannedTorque` and `fcn_VD_pathTrackingError` (W054; case and look D073, D075, D077; assertion-evidence narration D078). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. Workflow 3b (`Documentation_VD_DemoExplanation_tuneLookAhead.md`) repeats this run for many settings.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** The four plots now share the navigator's figure (760 × 720 pixels by default, not the old 1400 × 900 window), so the three small plots are small; enlarging the window enlarges them. The road legend sits above the road. Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_trackOneSetting
```
To open it at a panel, for example the drive:
```matlab
demoStartPanel = 4; script_demo_VD_trackOneSetting
```
It first prints one line while it simulates the run (about 5 s). The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed; in the drive (panel 4), the blue marks on the progress bar jump to the peak error and the peak steering rate.

## Panel by panel
The case: a sharp 45 m lane change at 25 m/s (one steering period of 1.8 s), on dt7dof with brush tires, friction 0.75, no ABS; a planned drive torque holds the speed (24.8 to 25.0 m/s). The driver looks 0.75 s ahead (18.8 m) and steers 0.056 rad per meter of offset there. The road is on top; the lateral error, the steering rate and the trade-off plane are below. Units: speeds in m/s, distances in m, times in s, steering rates in rad/s with degrees per second on the right axes.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 8 | The goal: the car at the start, the whole road | Red bands are too much error, blue too fast a steering. |
| 2 of 8 | The setup | Speed, friction, the controller's look-ahead and gain. |
| 3 of 8 | The controller, frozen where its look-ahead error is largest | The orange dot is the point it looks at; the orange bar is its error, what it steers on. The plots below stop at the same moment. |
| 4 of 8 | The drive, one frame per 0.1 s (81 frames), the camera on the car | Each step's line gives the time, station, error and steering rate. Blue marks jump to the peak error and the peak rate. |
| 5 of 8 | The whole run: graded versus seen | The error the controller *acts on* (orange, at the look-ahead point) and the error the car is *graded on* (black, at the CG) differ in shape and timing: the controller sees the curve coming before the car gets there. |
| 6 of 8 | The two numbers (stars) | Peak graded error about 0.49 m, inside the ±1 m band; peak steering rate about 6.3°/s, far below the 30°/s limit. The star on the road marks where the peak error happened, just after the change. |
| 7 of 8 | One dot on the trade-off plane | The run, reduced to its two peaks; a dot in the white corner passes both limits. |
| 8 of 8 | Summary | A whole simulation becomes one dot. |

## The idea
A run is a whole time history; to tune, each run must become a point. The controller is handed to the model, which steers itself every step; the error is then measured at the CG, as a student would type it:
```matlab
controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
    struct('LookAheadDistance', 18.75, 'ProportionalGain', 10^(-1.25), 'MaxSteeringAngle', 30*pi/180));
[states, timeHistory, inputsUsed, runResults] = fcn_VD_dt7dofRK4([25 0 0 0 0 0], 0.01, [0 8], ...
    inputsVsTime, vehicleParameters, 'SteeringController', controller, 'FigNum', -1);
vehicle = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
cgErrors = fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath, FigNum=-1);
peakError = max(abs(cgErrors));
```
(`inputsVsTime` is `[t steering torque]`; the steering column is ignored when a controller is given; the torque holds the speed.)

## The last panel
![Workflow 3a's last panel: the lane change driven by dt7dof (top); the lateral error at the CG and at the look-ahead point (bottom left); the steering rate (bottom middle); and the run's one dot on the trade-off plane (bottom right).](../Images/DemoExplanation_trackOneSetting_lastPanel.png)

**What to take away:** a whole simulation becomes one dot. The next demo fills the plane with dots for many settings, and the best settings form a front.

## Design questions and choices
1. **Why grade at the CG, when the controller looks ahead?** The controller's error is its own internal signal; the question that matters is whether the car stays in its lane. Grading on the controller's own signal would let a controller grade itself.
2. **Why these two numbers?** Lateral error is safety; steering rate is what an actuator (or a passenger) feels. They pull against each other: a stiffer driver lowers one and raises the other.
3. **Why log axes on the plane?** The settings in Workflow 3b span decades in both numbers.
4. **Why dt7dof and friction 0.75?** The sharp lane change at 25 m/s is near the tires' limit, where the models differ; dt7dof is the most complete chassis (D073).
5. **Why hold the speed?** So the only thing changing between runs is the steering controller.
6. **Why is the drive one panel with marks?** It is a continuous animation (Templates rule 10): one step per frame, so play, pause and the step buttons work as everywhere else, and the marks reach the two moments that matter without hunting for a frame. Its frames draw no legend (slow to build); the panels before and after give it.

**Left out on purpose:**
- **Other cost measures** (overshoot, settling time, comfort): two numbers keep the plane two-dimensional.
- **ABS and speed control:** held constant, as above.

## Try this
- Set `lookAheadTime = 0.4;` in the script's settings: the error shrinks and the steering rate grows; the dot moves up and left.
- Set `speed = 30;`: the run moves toward the red zone.

## Where it is tested
`script_test_fcn_VD_dt7dofRK4`, `script_test_fcn_VD_controllerDriverSpeedPlannedTorque`, `script_test_fcn_VD_pathTrackingError`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo (W054).~~ Done 2026-12-07.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, the axes' units are in square brackets, and the summary names the panels. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; the drive is one animated panel with marks at the peak error and peak rate; the road legend moved above the road; the picture is the new last panel, `..._lastPanel.png` (L024).
- 2026-12-23, Claude (W147): solid lines only (the reference path is wide grey under the driven path); the picture redrawn, and panel 6's numbers from the same run (they were from before the tire parameters changed).

## Sources
- `DemoScripts/script_demo_VD_trackOneSetting.m` and its panels (hidden run, 2026-12-17).
