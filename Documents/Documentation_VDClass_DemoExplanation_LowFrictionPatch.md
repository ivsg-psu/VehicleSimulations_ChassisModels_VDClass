# Demo explanation: driving over low-friction patches (menu item "lowFrictionPatch")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_lowFrictionPatch.m` (W048). How it was built, its results history and the sweep behind its brake torques are in the technical doc, `Documents/Documentation_VDClass_DemoLowFrictionPatch.md`; the road-surface design is `Documentation_VDClass_RoadSurface.md`.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Nothing to decide.

## 1. What it is for

**The question the demo answers:** what happens when the friction changes from place to place under the car? Real roads have ice patches, wet lanes and gravel shoulders; the models look up the friction under each wheel at every step.

## 2. What to notice, panel by panel

![The low-friction-patch demo's last frame: speed while braking across an ice patch (2, left) and the friction under the front and rear left wheels (2, right); a lane change over a slippery patch in the right lane (3); and split-mu braking with and without a driver steering (4).](../Images/DemoExplanation_LowFrictionPatch_lastFrame.png)

1. **Roads by name (story line 1).** `road = fcn_VD_fillStandardRoadSurface(name)`, with the names dry, icePatch, lanePatch, splitMu and gravelShoulder. Given to a model as `RoadSurface=road`, the friction under each wheel is looked up every step.
2. **Braking across an ice patch (panels 2).** Braking 2500 N·m from 55 mph: on a dry road the car stops in 52.4 m. With ice from 30 to 50 m ahead, the wheels lock on the ice (30.0 to 51.7 m), the car barely slows there, and the stop takes 68.2 m. st5dof and dt7dof agree. The right panel shows dt7dof's front left wheel reaching the ice first and the rear left wheel about a wheelbase later.
3. **A lane change over a slippery patch (panel 3, dt7dof, closed loop).** A patch of friction 0.30 lies in the right lane, where the lane change starts. Without braking, the driver still makes it, but strays up to 0.91 m off the lane (0.52 m on a dry road). Braking 2500 N·m on the patch locks the wheels: 2.79 m off, and the car overshoots to Y = 4.13 m before the driver recovers.
4. **Split μ (panel 4).** Braking 2000 N·m from 20 m/s with the left wheels on friction 0.10. With no steering, the car turns 96° right and spins (red ticks show the heading). A driver holding the lane needs at most 3.0° of steering and stays within 0.48 m.

**What to take away:** friction is a property of the road, place by place, not of the vehicle; the same braking that is safe on one stretch locks the wheels on the next. A driver can handle split friction with small steering, if they steer.

## 3. Design questions and choices

1. **Why is the road separate from the vehicle?** Friction is not a tire property (Sean, 2026-12-09, W092): the same car meets different roads. The road surface is its own input.
2. **Why 2000 N·m in step 4?** The sweep in the technical doc (section 5.3) picked the torque that spins the car without steering but leaves a driver able to hold it.
3. **Why the patch in the right lane only (step 3)?** So the car is on the patch while it starts the lane change, when it needs the most grip, and off it afterwards.

**Left out on purpose:**
- **Friction that changes with speed or time:** the friction is fixed in place.
- **Gravel shoulder:** used by the work-zone demo (`Documentation_VDClass_DemoExplanation_WorkZoneGravel.md`).

## Plan
1. ~~The demo (W048).~~ Done 2026-12-05.
2. ~~This explanation (W082).~~ Draft 2026-12-11.

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's printed tables and its last frame.

## Sources
- `DemoScripts/script_demo_VD_lowFrictionPatch.m` and its printed story (run 2026-12-11).
- `Documents/Documentation_VDClass_DemoLowFrictionPatch.md` (the technical doc).
