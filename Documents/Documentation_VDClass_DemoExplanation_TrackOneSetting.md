# Demo explanation: Workflow 3a, one controller setting (menu item "trackOneSetting")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_trackOneSetting.m` (W054; case and look D073, D075, D077; assertion-evidence titles D078). Workflow 3b (`Documentation_VDClass_DemoExplanation_TuneLookAhead.md`) repeats this run for many settings.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame (the animation is not shown).

## Review now
- **(Claude to user)** Nothing to decide.

## 1. What it is for

**The question the demo answers:** how is one run of a controller turned into something that can be compared with other runs? A run is a whole time history; to tune, each run must become a point. Here it becomes two numbers: the peak lateral error and the peak steering rate.

## 2. What to notice, panel by panel

![Workflow 3a's last frame: the lane change driven by dt7dof (top); the lateral error at the CG and at the look-ahead point (bottom left); the steering rate (bottom middle); and the run's one dot on the trade-off plane (bottom right).](../Images/DemoExplanation_TrackOneSetting_lastFrame.png)

The case: a sharp 45 m lane change at 25 m/s (one steering period of 1.8 s), on dt7dof with brush tires, friction 0.75, no ABS; a planned drive torque holds the speed (24.8 to 25.0 m/s). The driver looks 0.75 s ahead (18.8 m) and steers 0.056 rad per meter of offset there. Each step's title states what the figure shows.

1. **The path (top).** The car (black) cuts the lane change a little short and settles on the new lane; the star marks where the peak error happened, just after the change.
2. **Lateral error (bottom left).** Two curves: the error the controller *acts on*, at the look-ahead point (orange), and the error the car is *graded on*, at its center of gravity (black). They differ in shape and timing: the controller sees the curve coming before the car gets there. The peak graded error is about 0.44 m, inside the ±1 m band (red: lane departure).
3. **Steering rate (bottom middle).** The road-wheel steering rate, with its peak (star) at about 5.6°/s, far below the 30°/s actuator limit (blue band).
4. **Trade-off plane (bottom right).** The run, reduced to its two peaks, is one dot. Red: too much error; blue: too fast a steering. A dot in the white corner passes both.

**What to take away:** a whole simulation becomes one dot. The next demo fills the plane with dots for many settings, and the best settings form a front.

## 3. Design questions and choices

1. **Why grade at the CG, when the controller looks ahead?** The controller's error is its own internal signal; the question that matters is whether the car stays in its lane. Grading on the controller's own signal would let a controller grade itself.
2. **Why these two numbers?** Lateral error is safety; steering rate is what an actuator (or a passenger) feels. They pull against each other: a stiffer driver lowers one and raises the other.
3. **Why log axes on the plane?** The settings in Workflow 3b span decades in both numbers.
4. **Why dt7dof and friction 0.75?** The sharp lane change at 25 m/s is near the tires' limit, where the models differ; dt7dof is the most complete chassis (D073).
5. **Why hold the speed?** So the only thing changing between runs is the steering controller.

**Left out on purpose:**
- **Other cost measures** (overshoot, settling time, comfort): two numbers keep the plane two-dimensional.
- **ABS and speed control:** held constant, as above.

## Plan
1. ~~The demo (W054).~~ Done 2026-12-07.
2. ~~This explanation (W082).~~ Draft 2026-12-11.

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.

## Sources
- `DemoScripts/script_demo_VD_trackOneSetting.m` and its printed story (run 2026-12-11).
