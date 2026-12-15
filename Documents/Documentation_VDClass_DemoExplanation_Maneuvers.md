# Demo explanation: maneuvers, the standard paths and steering cases (menu item "maneuvers")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_maneuvers.m`. The functions it shows are `fcn_VD_fillStandardReferencePath` and `fcn_VD_fillStandardTestCase`; their headers list every name.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** As in the workflow demos, the story lines run past the figure's right edge (noted under W082).

## 1. What it is for

**The question the demo answers:** where do the inputs to a simulation come from? A maneuver is one of two things, and each is one call:
- a **path** for a driver to follow (closed loop), or
- **steering** given in advance (open loop).

## 2. What to notice, panel by panel

![The maneuvers demo: the four standard reference paths (top) and the five standard steering test cases (bottom), each labeled with the call that makes it.](../Images/DemoExplanation_Maneuvers_lastFrame.png)

1. **Reference paths (top), 4 of them.** `[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(name)`. Each legend entry gives the call, the path's length and the speed to drive it: the lane change (160 m at 20 m/s), two intersection corners at 6 m/s (a sharp one and an eased one), and a work-zone lane shift (615 m at about 20 m/s). `pathInfo` also holds the lane width.
2. **Steering test cases (bottom), 5 of them.** `testCase = fcn_VD_fillStandardTestCase(name, AmplitudeDegrees=3)`: zero, constant, one sine, repeated sines, and a pseudo-random binary sequence (PRBS). Each `testCase` also holds the speed (20 m/s), the time step and the Prius parameters, so one call sets up a whole run.
3. **Where each goes (last story line).** Paths go to a driver, `fcn_VD_st2dofClosedLoopControllerRK4` (menu: Workflow 2). Steering goes straight to a model, `fcn_VD_st2dofRK4` (menu: Workflow 1). Each function's last output is its list of names.

**What to take away:** every demo and test in VDClass starts from one of these nine calls; to try a new case, change the name.

## 3. Design questions and choices

1. **Why two kinds?** They answer different questions. Steering given in advance tests the *vehicle* (how does it respond?); a path tests the vehicle *and* a driver (can it be driven there?). The README's workflow diagram has both arrows.
2. **Why does a test case carry its own speed and vehicle?** So a student needs one line to start, and every demo uses the same Prius by default.
3. **Why PRBS?** It excites every frequency at once, which is what model identification needs; the others are the classic textbook inputs.
4. **Why are the intersection paths at 6 m/s?** A tight corner at road speed would leave any tire; the speed in `pathInfo` is one that can be driven.

**Left out on purpose:**
- **Speed profiles** (braking, accelerating): the speed controllers have their own functions; here the speed is part of each case.
- **Equal axes:** the top panel's axes are not equal, so the lane change looks small next to the intersection corners.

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
- `DemoScripts/script_demo_VD_maneuvers.m` and its printed story (run 2026-12-11).
