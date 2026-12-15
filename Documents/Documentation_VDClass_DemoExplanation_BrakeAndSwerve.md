# Demo explanation: braking and swerving (menu item "brakeAndSwerve")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_brakeAndSwerve.m`. How it was built, its results history and the reasons behind each step are in the technical doc, `Documents/Documentation_VDClass_DemoBrakeAndSwerve.md`; this file points there instead of repeating it.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Nothing to decide.

## 1. What it is for

**The question the demo answers:** what do the brush-tire models (st5dof, dt7dof) show that the linear-tire st2dof cannot? Braking, sliding, split friction, and above all that braking and steering compete for the same grip.

## 2. What to notice, panel by panel

![The brake-and-swerve demo's last frame: stopping distance against brake torque (2); sideways move after one sine of steering for three models (3); heading during split-mu braking (4); and a closed-loop lane change while braking, on a dry and a wet road (5).](../Images/DemoExplanation_BrakeAndSwerve_lastFrame.png)

1. **Brush tires from the sidewall (story line 1).** `fcn_VD_brushModelParameters` works out the brush-tire numbers from the tire size printed on the sidewall (P195/65R15), the pressures and the axle loads: about 42 / 38 kN/rad of cornering stiffness per wheel, front / rear. The road's friction comes from its own table (dry 0.75, wet 0.45), not from the vehicle.
2. **Braking from 55 mph (panel 2).** More brake torque stops shorter, 125 m at 1000 N·m, until about 4000 N·m; past that the wheels lock and more torque no longer helps: 40 m, close to the textbook locked-wheel distance U²/(2μg) = 41 m. st5dof and dt7dof give the same numbers in straight braking.
3. **One sine of steering, open loop (panel 3).** At 0.5° all three models end about 1.7 m over; at 3° the linear-tire st2dof ends 10.2 m over and the brush-tire models about 9.4 m. The linear and brush tires part as the steering grows. (Not a lane change: open-loop steering does not land on a lane; technical doc, section 3.)
4. **Split μ (panel 4, dt7dof only).** Braking 4000 N·m from 20 m/s with the left wheels on dry road and the right on ice. Nobody steers, yet within 1.4 s the car has turned 89° left and spun: the dry side brakes, the icy side does not, and the difference twists the car. Only a model with a wheel on each side can show this.
5. **Lane change while braking, closed loop (panels 5).** A driver steers a 3.66 m lane change at 55 mph while braking. On the dry road, with no braking or 2500 N·m, the car changes lanes (the braked run stops at the end of it); at 6000 N·m the wheels lock and the car slides straight on (0.05 m over). On the wet road even 2500 N·m locks the wheels.

**What to take away:** braking uses the grip that steering needs; a locked wheel cannot steer at all, which is why cars have ABS. A linear-tire model cannot show any of this.

## 3. Design questions and choices

1. **Why one total brake torque, split front and rear by the load on each axle?** The "ideal" split (D053) keeps the comparison about the tires, not about brake balance.
2. **Why is step 3 open loop, and not a lane change?** It shows where the linear tire stops being right; a closed loop would hide the difference by correcting it (D063; technical doc, section 3).
3. **Why dry and wet side by side in step 5?** The same driver and the same brake torque succeed on one and fail on the other: the friction, not the driver, decides.

**Left out on purpose:**
- **ABS:** the demo shows why it is needed; modeling it is a separate piece of work.
- **The other steering controllers:** compared in the technical doc, section 4.4 (W047).

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's printed tables and its last frame.

## Sources
- `DemoScripts/script_demo_VD_brakeAndSwerve.m` and its printed story (run 2026-12-11).
- `Documents/Documentation_VDClass_DemoBrakeAndSwerve.md` (the technical doc).
