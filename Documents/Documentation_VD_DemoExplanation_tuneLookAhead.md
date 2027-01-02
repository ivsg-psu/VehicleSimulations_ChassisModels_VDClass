# Demo: Workflow 3b, tuning a look-ahead controller

*`DemoScripts/script_demo_VD_tuneLookAhead.m` (menu: "Steering controller example 4: tune the look-ahead controller: the trade-off plane and its Pareto front"); it shows `fcn_VD_dt7dofRK4` with a steering controller, run for a grid of settings, and `fcn_VD_pathTrackingError` (W055; narration in Sean's words, D078; the look D076, D077, D080, D081). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. It repeats the run explained in `Documentation_VD_DemoExplanation_trackOneSetting.md` for many settings.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** The search now runs before the figure opens, printing its progress (about 40 s); before, it ran live behind the first title. The legend sits under the plane, with shorter entries so it fits the navigator's band. Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_tuneLookAhead
```
To open it at a panel, for example the growing front:
```matlab
demoStartPanel = 6; script_demo_VD_tuneLookAhead
```
It first searches the 65 settings, printing a line after each look-ahead time (about 40 s). The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed; in panel 6 the blue marks on the progress bar jump to each new look-ahead time.

## Panel by panel
The case is Workflow 3a's: a 45 m lane change at 25 m/s, dt7dof, no ABS, friction 0.75, speed held. 5 look-ahead times (0.25 to 1.5 s) × 13 gains (0.01 to 10 rad/m, evenly on a log scale): 65 settings. Each dot is one run, reduced to its peak lateral error and peak steering rate as in Workflow 3a. Units: speeds in m/s, distances in m, times in s, steering rates in rad/s with degrees per second on the right axis.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal, the empty trade-off plane | Both axes are logarithmic: the settings span decades. |
| 2 of 7 | The limits, as shaded zones | Red: the car leaves its lane (error over 1 m); blue: steering faster than the actuator allows (over 30°/s). |
| 3 of 7 | One look-ahead time (0.25 s), gain rising along the line | Low gain gives a lazy driver (large error, gentle steering, bottom right); high gain a twitchy one (small error, fast steering, top left), until the loop goes unstable and the line shoots off the plot. |
| 4 of 7 | Every look-ahead time | Each line has the same shape; look-ahead sets the smallest error a line can reach. Short look-ahead (0.25 s) reaches the smallest errors only with fast steering; long look-ahead (1.5 s) steers gently but cuts the corner and errs by more than a meter. |
| 5 of 7 | One best point and its point-origin box | No run lies inside its box: nothing beats it in both numbers. That makes it Pareto optimal. |
| 6 of 7 | The runs redrawn one by one, the front growing (63 frames) | The front (green) is the set of runs no other run beats in both numbers. |
| 7 of 7 | Summary | 63 of 65 finish, 27 pass both limits; the front has 12 points, 10 of them passing. The middle times (0.5 to 1.0 s) fill most of the passing front. |

## The idea
Every setting is one run of Workflow 3a, and every run is one dot; the front is found by sorting the dots by error and keeping each one whose rate beats all the dots before it. One setting, as a student would type it:
```matlab
controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
    struct('LookAheadDistance', 25*0.5, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 30*pi/180));
[states, timeHistory, inputsUsed] = fcn_VD_dt7dofRK4([25 0 0 0 0 0], 0.01, [0 8], ...
    inputsVsTime, vehicleParameters, 'SteeringController', controller, 'FigNum', -1);
vehicle = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
peakError = max(abs(fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath, FigNum=-1)));
peakRate = max(abs(diff(inputsUsed(:,1))./diff(timeHistory)))*180/pi;   % deg/s
```

## The last panel
![Workflow 3b's last panel: 63 runs on the trade-off plane (peak lateral error against peak steering rate), one line per look-ahead time, the failure zones shaded, and the Pareto front in green.](../Images/DemoExplanation_tuneLookAhead_lastPanel.png)

**What to take away:** tuning is not finding *the* answer; it is finding the front, and then choosing on it. Certain settings give the best trade-offs, but the exact setting to use depends on preference.

## Design questions and choices
1. **Why a grid, not an optimizer?** A grid shows the whole landscape, including the failures and the unstable settings; an optimizer would show only its answer. 65 settings fit in under a minute.
2. **Why not look-ahead 0.10 s?** None of its settings pass (D078); it only cluttered the plane.
3. **Why lighten the line colors?** So the dots and the green front stand out (D077).
4. **Why "Instabilities and off-plot results not shown"?** Two runs do not finish (the loop goes unstable), and some leave the plot's range; the narration says so rather than hiding it.
5. **Why does the search run before the figure?** In the panel form every result is computed first, so any panel can be shown again at once; the search prints its progress instead (Templates rule 8).
6. **Why is the growing front one panel with marks?** It is an animation (Templates rule 10): one step per run, so it can be paused and stepped; the marks reach the first run of each look-ahead time. Its frames draw no legend (slow to build); the panels before and after give it.

**Left out on purpose:**
- **Animating where each front point came from** (parked, D078; the demo's TO-DO).
- **Other controllers** on the same plane: the plane is general, but this demo tunes one.

## Try this
- Add `0.1` to `lookAheadTimes` in the script's settings: a new line appears, and none of it passes.
- Set `maxRateLimit = 10;`: the blue zone grows, and the passing part of the front shrinks to long look-ahead times.

## Where it is tested
`script_test_fcn_VD_dt7dofRK4`, `script_test_fcn_VD_controllerDriverSpeedPlannedTorque`, `script_test_fcn_VD_pathTrackingError`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo (W055).~~ Done 2026-12-07.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, and the summary names the panel. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; the search runs first with printed progress; the front grows in one animated panel with marks; the legend under the plane with shorter entries; the picture is the new last panel, `..._lastPanel.png` (L024).
- 2026-12-23, Claude (W147): the picture redrawn, and the summary's numbers from the same run (they were from before the tire parameters changed).

## Sources
- `DemoScripts/script_demo_VD_tuneLookAhead.m` and its panels (hidden run, 2026-12-17: 65 settings, 63 finished, 30 pass, front of 15 with 12 passing).
