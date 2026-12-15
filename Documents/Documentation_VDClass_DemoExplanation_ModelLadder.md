# Demo explanation: models from simple to detailed (menu item "modelLadder")

*A demo explanation (D114): what a person running the demo should notice, panel by panel, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_modelLadder.m` (W033, D030); the models themselves are described in `README.md` and in each function's header.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Section 2 is what a user reads; section 3 the design choices. Nothing to decide.

## 1. What it is for

**The question the demo answers:** how much model does a simulation need? The same steering, at the same speed, goes into three models of growing detail, one rung of the "model ladder" at a time (D030), so the reader sees what each rung adds.

## 2. What to notice, panel by panel

![The model ladder's last frame: the paths of the point mass, kinematic bicycle and st2dof (top) and their yaw rates (bottom), for a 3 degree single-sine steer at 20 m/s.](../Images/DemoExplanation_ModelLadder_lastFrame.png)

The steering is one sine period ("singleSine"), 3° at the road wheels, at 20 m/s (45 mph): roughly a lane change.

1. **The story lines (top).** One line per rung, with the numbers the run produced.
2. **The paths (middle).** The point mass (thick grey) and the kinematic bicycle (dashed) lie exactly on top of each other: the largest gap is about 10⁻¹⁶ m, round-off. The st2dof path (blue) turns later and less, and ends about 3.2 m short of the others, sideways.
3. **The yaw rates (bottom).** The point mass is *given* its yaw rate; the kinematic bicycle *computes* the same one from the steering (yaw rate = speed × tan(steering) / wheelbase). The st2dof yaw rate peaks about 0.08 s later, at about 71 % of the kinematic peak, because a tire makes sideways force only after it slips, and the car's mass and yaw inertia take time to respond.

**What to take away:** the two kinematic models are the same model said two ways; the first real difference comes from tires and inertia. At 5 m/s the same steering leaves only about 0.02 m between the kinematic and st2dof paths (the last story line): at low speed a kinematic model is enough, at highway speed it is not.

## 3. Design questions and choices

1. **Why give the point mass a yaw rate rather than a steering angle?** A point mass has no wheels, so it cannot be steered. Feeding it the kinematic bicycle's yaw rate shows that the bicycle is "the point mass plus one rule".
2. **Why 3° and 20 m/s?** Small enough that the st2dof tires stay in their linear range, large enough that the 3 m gap is plain on the plot.
3. **Why is the Y axis stretched?** The lateral motion (about 11 m) is small next to the forward motion (about 90 m); at equal scales the three paths would look like one line.
4. **Why one figure that fills in?** The Templates demo rules: one figure that narrates, at least 2 s per step (`demoPauseSeconds`, settable before running).

**Left out on purpose:**
- **st5dof and dt7dof** (the higher rungs): they need wheel torques and a speed state; the animated ladder of all five rungs is W070–W073.
- **Tire saturation:** at 3° the linear tire is right; the "Tires" demos show where it stops being right.

## Plan
1. ~~The demo (W033).~~ Done 2026-12-06.
2. ~~This explanation (W082).~~ Draft 2026-12-11.

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.

## Sources
- `DemoScripts/script_demo_VD_modelLadder.m` and its printed story (run 2026-12-11).
