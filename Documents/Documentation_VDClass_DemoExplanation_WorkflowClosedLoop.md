# Demo explanation: Workflow 2 of 3, closed loop (menu item "workflowClosedLoop")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_workflowClosedLoop.m` (W033); the workflow it shows is `README.md`, "How a simulation works" (D033). The driver is `fcn_VD_controllerDriverLookAheadP` (see `Documents/Documentation_VDClass_dt7dofControllerMap.md`).*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** As in Workflow 1, the last story line runs past the figure's right edge (noted under W082).

## 1. What it is for

**The question the demo answers:** what changes when a driver watches the path and corrects the steering every step? This is the second of three workflows: maneuver, driver, chassis, and back to the driver (the loop), then an assessment.

## 2. What to notice, panel by panel

![Workflow 2's last frame: the reference lane change (dashed), the st2dof path driven by a look-ahead driver (blue), the largest error (circle), and the lateral error along the path inside its allowed band (bottom).](../Images/DemoExplanation_WorkflowClosedLoop_lastFrame.png)

1. **Maneuver.** The standard 60 m lane change at 20 m/s (45 mph). This time it is a *path to follow*, not steering planned in advance.
2. **Driver.** A look-ahead proportional driver ("lookAheadP"): it looks 10 m ahead, finds how far that point is off the path, and steers 0.05 rad per meter of that offset. The console lists its three knobs: `LookAheadDistance`, `ProportionalGain`, `MaxSteeringAngle`.
3. **Chassis.** st2dof follows the driver's steering for 12.4 s. The blue path lands on the new lane, with a small overshoot just after the lane change.
4. **Assessment (bottom panel).** The lateral error along the path, inside a green band of ±1 m. The largest error is about 0.31 m (circle, at the overshoot); the steering stays under 1.6° and 3.2°/s, far inside the 30° and 30°/s limits. Result: PASS.

**What to take away:** the same st2dof that missed the lane by 1.1 m open loop (Workflow 1) now lands on it, because the driver keeps correcting. The price is a small overshoot; whether it is small enough is what the assessment decides. Changing the knobs changes that trade, which Workflow 3 searches.

## 3. Design questions and choices

1. **Why a look-ahead driver?** It is the simplest driver that works at speed: steering toward a point ahead damps the overshoot that steering on the error at the car itself would cause.
2. **Why these limits (1 m, 30°, 30°/s)?** Loose on purpose: this demo shows the workflow, not a hard test. Workflow 3 tightens them.
3. **Why does the bottom panel use station, not time?** The error is a property of where the car is on the path; station lines it up with the top panel's X.
4. **Why the same lane change as Workflow 1?** So the two demos compare directly.

**Left out on purpose:**
- **Tuning:** one setting only; Workflows 3a and 3b search the knobs.
- **Speed control:** the speed is held at 20 m/s.

## Plan
1. ~~The demo (W033).~~ Done 2026-12-06.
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
- `DemoScripts/script_demo_VD_workflowClosedLoop.m` and its printed story (run 2026-12-11).
