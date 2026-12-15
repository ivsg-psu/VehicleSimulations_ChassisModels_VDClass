# Demo explanation: Workflow 1 of 3, open loop (menu item "workflowOpenLoop")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_workflowOpenLoop.m` (W033); the workflow it shows is `README.md`, "How a simulation works" (D033).*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Seen while writing this: the story lines at the top of the figure run past its right edge at the default window size (the figure below shows it). Noted under W082; a fix would wrap the lines.

## 1. What it is for

**The question the demo answers:** what happens when a car is given steering planned in advance, with nothing watching where it goes? This is the first of three workflows: maneuver straight to chassis, no driver (README, the arrow from Maneuvers to the chassis).

## 2. What to notice, panel by panel

![Workflow 1's last frame: the planned lane change (dashed), where st2dof went (blue), the new lane's center, and the steering below.](../Images/DemoExplanation_WorkflowOpenLoop_lastFrame.png)

1. **Maneuver.** A one-lane change (3.66 m) at 20 m/s. The steering is planned on the kinematic bicycle: one sine period, about 1° at the road wheels (bottom panel). On the kinematic bicycle it gives exactly the dashed path, which ends on the new lane's center.
2. **Chassis.** st2dof gets exactly that steering, open loop. The blue line is where it went.
3. **Assessment.** Where the plan ends (circle), st2dof is about 1.1 m short of the new lane's center. Three seconds later (square) it is still there, heading straight (0.0°): it drives on, off center, and nothing corrects it.

**What to take away:** a plan made on one model and played into another (or into a real car) lands somewhere else. The plan assumed tires that never slip; st2dof's tires must slip to turn, so it turns less. Open loop, the error stays. Workflow 2 adds a driver that watches the path.

## 3. Design questions and choices

1. **Why plan on the kinematic bicycle?** The standard lane change (`fcn_VD_fillStandardReferencePath`) is by construction the kinematic bicycle's path under one sine period of steering, so the plan is exact for that model, and every difference seen is the chassis model's.
2. **Why 3 s of straight road after the lane change (`extraTime`)?** To show the error does not go away by itself: the heading is straight, so the offset stays.
3. **Why is the Y axis stretched?** A 3.66 m lane change over about 200 m of road would be a flat line at equal scales.

**Left out on purpose:**
- **A driver or any feedback:** that is the point; Workflow 2 adds it.
- **Speed change:** the speed is held, so the only difference is in the lateral motion.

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
- `DemoScripts/script_demo_VD_workflowOpenLoop.m` and its printed story (run 2026-12-11).
