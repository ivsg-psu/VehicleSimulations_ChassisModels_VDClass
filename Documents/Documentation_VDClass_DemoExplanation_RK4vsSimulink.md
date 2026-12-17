# Demo: the same st2dof run by RK4 in MATLAB and by Simulink

*`DemoScripts/script_demo_VD_rk4VsSimulink.m` (menu: "RK4 and Simulink"); it shows `fcn_VD_st2dofRK4` and `fcn_VD_st2dofSimulink`. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The technical comparison of every model, MATLAB against Simulink, is `Documents/Documentation_VDClass_RK4vsSimulink.md` (W066); the solver is `fcn_VD_simulateRungeKutta` (D039, D040). Needs Simulink.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** The Simulink run (about 10 to 20 s, most of it loading the model) now happens before the figure opens, with one printed line saying so (Templates' rule for long steps). Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_rk4VsSimulink
```
To open it at a panel, for example the differences:
```matlab
demoStartPanel = 5; script_demo_VD_rk4VsSimulink
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
The maneuver is the model ladder's: one sine period of steering, 3° at 20 m/s, on st2dof with the Prius. Paths are on top (the Y axis is stretched), their differences below, on a log scale.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal | The same model, the same step, two tools; then a coarser step, for scale. |
| 2 of 6 | 1. The maneuver | Every run uses the same st2dof and the same Prius. |
| 3 of 6 | 2. RK4 in MATLAB (thick blue), step 0.01 s | A few hundredths of a second of computer time. |
| 4 of 6 | 3. Simulink (dashed), same step | It lies on top of RK4; its computer time, most of it loading the model, is far longer. |
| 5 of 6 | 4. RK4 with a coarse 0.1 s step (dotted), and the differences (below) | Simulink minus RK4 stays near 10⁻¹⁵ m, round-off; the coarse step minus the fine step jumps to about 0.2 m as soon as the steering starts. |
| 6 of 6 | Summary | The tool does not matter here; the time step does. |

## The idea
The same model, solved with the same fixed step, gives the same answer in either tool; the step size is the choice that changes the answer. The two runs, as a student would type them:
```matlab
testCase = fcn_VD_fillStandardTestCase('singleSine', AmplitudeDegrees=3, FigNum=-1);
[statesRK4, timeRK4] = fcn_VD_st2dofRK4([0 0 0 0 0], testCase.DeltaT, testCase.TimeInterval, ...
    testCase.SteeringInputsVsTime, testCase.VehicleParameters, testCase.U, -1);
[statesSimulink, timeSimulink] = fcn_VD_st2dofSimulink([0 0 0 0 0], testCase.DeltaT, testCase.TimeInterval, ...
    testCase.SteeringInputsVsTime, testCase.VehicleParameters, testCase.U, -1);
```

## The last panel
![The RK4-vs-Simulink demo's last panel: the same st2dof path from RK4 in MATLAB, from Simulink, and from RK4 with a coarse step (top); their differences in Y on a log scale (bottom).](../Images/DemoExplanation_RK4vsSimulink_lastPanel.png)

**What to take away:** a difference of 10⁻¹⁵ m means the two are the same calculation. RK4 in MATLAB is plain code that can be read, changed, and run for many vehicles at once (`fcn_VD_simulateRungeKutta`).

## Design questions and choices
1. **Why a log scale for the differences?** The two differences are 14 orders of magnitude apart; on a linear scale the Simulink one would be a flat line at zero, and the reader could not tell "zero" from "small".
2. **Why show the computer time?** Simulink's load time is a real cost when running many short simulations, which is what the maneuver-envelope tools do.
3. **Why st2dof?** It is the simplest model with tires, and it is the one students build in Simulink first. The other models are compared in the technical doc (W066).
4. **Why is there empty room at the top of the differences plot?** It holds the legend, above the lines, so it covers neither.

**Left out on purpose:**
- **Closed loops** in Simulink: they are W066's remaining step.
- **Variable-step solvers:** both runs use a fixed step, so the comparison is exact.

## Try this
- Set `coarseDeltaT = 0.02;`: the coarse step's difference drops sharply (RK4's error falls fast as the step shrinks).
- Set `steeringAmplitudeDegrees = 6;`: the tools still agree to round-off.

## Where it is tested
The functions: `script_test_fcn_VD_st2dofRK4`, `script_test_fcn_VD_st2dofSimulink`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Wrap the story lines so they fit the figure.~~ Done by the panel form (W109, D158), 2026-12-17.
4. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; panel table, how to run it, the idea, try this; the Simulink run says so before it starts; the picture is the new last panel, `..._lastPanel.png` (L024).

## Sources
- `DemoScripts/script_demo_VD_rk4VsSimulink.m` and its panels (hidden run, 2026-12-17).
- `Documents/Documentation_VDClass_RK4vsSimulink.md` (the technical comparison).
