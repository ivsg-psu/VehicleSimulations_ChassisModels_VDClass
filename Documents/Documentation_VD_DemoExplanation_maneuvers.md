# Demo: maneuvers, the standard paths and steering cases, one call each

*`DemoScripts/script_demo_VD_maneuvers.m` (menu: "The standard reference paths and steering test cases"); it shows `fcn_VD_fillStandardReferencePath` and `fcn_VD_fillStandardTestCase`, whose headers list every name. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** The paths are now named at their ends instead of in a legend (the legend's long calls covered the paths); each path's call, length and speed is told in its step's narration. Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_maneuvers
```
To open it at a panel, for example the steering cases:
```matlab
demoStartPanel = 3; script_demo_VD_maneuvers
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
Reference paths are on top (for a driver to follow, closed loop), steering inputs below (given in advance, open loop). Units: distances in m, speeds in m/s, times in s, steering in rad with degrees on the right axis.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 5 | The goal, empty plots | A maneuver is one of two things, and each is one call. |
| 2 of 5 | The 6 reference paths, one per step | `[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(name)`; each step tells the path's length and the speed to drive it: the lane change (160 m at 20 m/s), two intersection corners at 6 m/s (a sharp one and an eased one), a work-zone lane shift (615 m at about 20 m/s), a winding road (882 m at 20 m/s), and the road of the animated model ladder demo (914 m at 20 m/s). `pathInfo` also holds the lane width. |
| 3 of 5 | The 5 steering test cases, one per step | `testCase = fcn_VD_fillStandardTestCase(name, AmplitudeDegrees=3)`: zero, constant, one sine, repeated sines, and a pseudo-random binary sequence (PRBS). Each `testCase` also holds the speed (20 m/s), the time step and the Prius parameters. |
| 4 of 5 | Where each goes | Paths go to a driver, `fcn_VD_st2dofClosedLoopControllerRK4` (menu: Workflow 2); steering goes straight to a model, `fcn_VD_st2dofRK4` (menu: Workflow 1). Each function's last output is its list of names. |
| 5 of 5 | Summary | Every demo and test in VDClass starts from one of these 11 calls; to try a new case, change the name. |

## The idea
A path and a steering case, as a student would type them:
```matlab
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);   % [X Y], and pathInfo.U, ...
testCase = fcn_VD_fillStandardTestCase('singleSine', AmplitudeDegrees=3, FigNum=-1);     % testCase.SteeringInputsVsTime, ...
[~, ~, allPathNames] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);        % every path name
[~, allCaseNames] = fcn_VD_fillStandardTestCase('zero', FigNum=-1);                      % every steering case name
```

## The last panel
![The maneuvers demo's last panel: the six standard reference paths, each named at its end (top), and the five standard steering test cases (bottom).](../Images/DemoExplanation_maneuvers_lastPanel.png)

**What to take away:** every demo and test in VDClass starts from one of these 11 calls; to try a new case, change the name.

## Design questions and choices
1. **Why two kinds?** They answer different questions. Steering given in advance tests the *vehicle* (how does it respond?); a path tests the vehicle *and* a driver (can it be driven there?). The README's workflow diagram has both arrows.
2. **Why does a test case carry its own speed and vehicle?** So a student needs one line to start, and every demo uses the same Prius by default.
3. **Why PRBS?** It excites every frequency at once, which is what model identification needs; the others are the classic textbook inputs.
4. **Why are the intersection paths at 6 m/s?** A tight corner at road speed would leave any tire; the speed in `pathInfo` is one that can be driven.
5. **Why names at the paths' ends, not a legend?** With the calls in it, the legend covered the paths (W093); the name at the end ties each line to its name, and the step's narration gives the call.

**Left out on purpose:**
- **Speed profiles** (braking, accelerating): the speed controllers have their own functions; here the speed is part of each case.
- **Equal axes:** the top plot's axes are not equal, so the lane change looks small next to the intersection corners.

## Try this
- Set `steeringAmplitudeDegrees = 20;` in the script's settings: the steering cases grow to the standard large amplitude.
- Pick one name and run it into a model: `testCase = fcn_VD_fillStandardTestCase('PRBS'); fcn_VD_st2dofRK4(...)` (Workflow 1 shows the full call).

## Where it is tested
`script_test_fcn_VD_fillStandardReferencePath` and `script_test_fcn_VD_fillStandardTestCase`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Wrap the story lines so they fit the figure.~~ Done by the panel form: the narration wraps (D158).
4. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, and the summary names the panels. The picture is redrawn, and this page's path count with it (6 paths, 11 calls; it said 4 and nine, from before the two winding roads were added); no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; one step per path and per steering case; paths named at their ends; the picture is the new last panel, `..._lastPanel.png` (L024).

## Sources
- `DemoScripts/script_demo_VD_maneuvers.m` and its panels (hidden run, 2026-12-17).
