# Demo explanation: the same st2dof in RK4 and in Simulink (menu item "rk4VsSimulink")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_rk4VsSimulink.m`; the technical comparison of every model, MATLAB against Simulink, is `Documents/Documentation_VDClass_RK4vsSimulink.md` (W066). The solver is `fcn_VD_simulateRungeKutta` (D039, D040).*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame. Needs Simulink.

## Review now
- **(Claude to user)** As in the workflow demos, the last story line runs past the figure's right edge (noted under W082).

## 1. What it is for

**The question the demo answers:** does it matter whether a model runs in MATLAB (RK4, plain code) or in Simulink? VDClass keeps both, and students meet both; the demo shows that for the same model and the same time step they give the same answer, and that the time step matters far more than the tool.

## 2. What to notice, panel by panel

![The RK4-vs-Simulink demo's last frame: the same st2dof path from RK4 in MATLAB, from Simulink, and from RK4 with a coarse step (top); their differences in Y on a log scale (bottom).](../Images/DemoExplanation_RK4vsSimulink_lastFrame.png)

The maneuver is the model ladder's: one sine period of steering, 3° at 20 m/s, on st2dof with the Prius.

1. **RK4 in MATLAB (thick blue),** step 0.01 s: about 0.03 s of computer time.
2. **Simulink (dashed),** same step: lies on top of RK4; a few seconds of computer time, most of it loading the model.
3. **RK4 with a coarse step (dotted),** 0.1 s: visibly off, near the end.
4. **The differences (bottom, log scale).** Simulink minus RK4 stays near 10⁻¹⁵ m, round-off. The coarse step minus the fine step jumps to about 0.2 m as soon as the steering starts.

**What to take away:** the tool does not matter here; the time step does. A difference of 10⁻¹⁵ m means the two are the same calculation. RK4 in MATLAB is plain code that can be read, changed, and run for many vehicles at once (`fcn_VD_simulateRungeKutta`).

## 3. Design questions and choices

1. **Why a log scale for the differences?** The two differences are 14 orders of magnitude apart; on a linear scale the Simulink one would be a flat line at zero, and the reader could not tell "zero" from "small".
2. **Why show the computer time?** Simulink's load time is a real cost when running many short simulations, which is what the maneuver-envelope tools do.
3. **Why st2dof?** It is the simplest model with tires, and it is the one students build in Simulink first. The other models are compared in the technical doc (W066).

**Left out on purpose:**
- **Closed loops** in Simulink: they are W066's remaining step.
- **Variable-step solvers:** both runs use a fixed step, so the comparison is exact.

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. Wrap the story lines so they fit the figure (seen 2026-12-11; small).

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.

## Sources
- `DemoScripts/script_demo_VD_rk4VsSimulink.m` and its printed story (run 2026-12-11).
- `Documents/Documentation_VDClass_RK4vsSimulink.md` (the technical comparison).
