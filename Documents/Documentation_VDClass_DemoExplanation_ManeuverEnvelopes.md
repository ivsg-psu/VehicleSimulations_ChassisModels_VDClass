# Demo explanation: maneuver envelopes and the point of no return (menu item "maneuverEnvelopes")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_maneuverEnvelopes.m`. The design and the derivations are in `Documents/Documentation_VDClass_ManeuverEnvelopes.md`; the idea behind it, running the arrows backward, is in `README.md` (D039, D040).*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame. Times are from Claude's computer, in a hidden batch run.

## Review now
- **(Claude to user)** Nothing to decide.

## 1. What it is for

**The questions the demo answers:** what can this vehicle still do from here, and what can it no longer avoid? These are the "backward" questions (from motion to what inputs are possible), and they must be answered fast enough to use while driving. The demo builds the answer in eight steps on one figure.

## 2. What to notice, panel by panel

![The maneuver-envelope demo's last frame: tightest turn against speed (panel 1); 21 steering primitives (2); where the car can be in 2 s for three models (4); one envelope placed along a bend, with a parked car blocking some maneuvers (5-6); and the last chance to avoid a cube in the lane, against speed, dry and wet (8).](../Images/DemoExplanation_ManeuverEnvelopes_lastFrame.png)

The vehicle is the Prius, friction 0.75 unless the panel says wet; "55 mph" is 24.6 m/s.

1. **Capability (panel 1), `fcn_VD_maneuverEnvelopesCapability`.** The tightest turn at each speed. Below about 5.9 m/s the steering stops limit it (radius about 4.7 m); above, the tires' grip does. At 55 mph: radius 82 m, which needs only 1.88° of steering, reached in 0.063 s at 30°/s.
2. **Primitives (panel 2), `fcn_VD_maneuverEnvelopesPrimitives`.** 21 steering commands, each ramping at the steering rate to its own target, evenly from 1.88° right to 1.88° left: the set of things a driver could do.
3. **One solver call (console), `fcn_VD_maneuverEnvelopesSimulate`.** All maneuvers in one vectorized call: 1000 in about 0.01 s and 100 000 in about 0.6 s, where the old loop took about 0.6 s for 1000.
4. **The envelope (panel 4).** Where the car can be in 2 s at 55 mph. Sideways reach: 13.8 m for the kinematic model at 30°/s, 10.3 m at a comfortable 3°/s, and only 7.3 m for st2dof, whose tires take time to build up yaw. The simpler model promises more than the car can do.
5. **Placing (panel 5-6), `fcn_VD_maneuverEnvelopesPlace`.** The same envelope, moved by a transform to six poses along a bend: about 0.01 s, against about 0.04 s to simulate again. Computed once, used anywhere.
6. **An obstacle (panel 5-6).** A parked car 30 m ahead and 1.5 m right, moved into the vehicle's frame: it blocks 9 of the 21 maneuvers (red); the green ones are still open.
7. **Point of no return (console), `fcn_VD_maneuverEnvelopesPointOfNoReturn`.** Driving straight at a 10 in cube: the last moment to act comes 4.5 m before it (at the CG) at 6 m/s, but 15.5 m before it at 55 mph.
8. **The last chance at every speed (panel 8).** The gap from the front bumper at the point of no return, for braking only (dashed), steering only (dotted) and either (solid), dry and wet. Braking wins at low speed; steering beats braking from about 27 mph (dry) and 18 mph (wet). At 55 mph the driver must act at least 13 m (dry) or 17 m (wet) before the cube.

**What to take away:** "what can it still do" becomes a set of shapes that are computed once, fast, and moved by a transform; obstacles cut maneuvers out of the set; and when the set is empty, the point of no return has passed. The `lastChance` demo explores step 8 on its own.

## 3. Design questions and choices

1. **Why primitives (a few fixed steering commands)?** They make the set of possible futures finite, so it can be simulated in one call and checked against obstacles one by one.
2. **Why a vectorized solver?** Real-time use needs thousands of maneuvers in milliseconds; the one-call RK4 is plain, readable code that does that (D039, D040).
3. **Why compare kinematic and st2dof envelopes?** To show the cost of the simpler model: it overstates the reach by almost a factor of two at highway speed.
4. **Why a 10 in cube?** A small object in the lane, the kind a driver sees late (W042, D059).

**Left out on purpose:**
- **Combined braking and steering primitives:** the "either" curve is the better of the two, not a combination.
- **The no-maneuver zone** (`fcn_VD_maneuverEnvelopesNoManeuverZone`, W049): built, but its design section waits on the design file.

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's own printed tables and its last frame.

## Sources
- `DemoScripts/script_demo_VD_maneuverEnvelopes.m` and its printed story (run 2026-12-11).
- `Documents/Documentation_VDClass_ManeuverEnvelopes.md` (the technical design).
