# Demo explanation: the last chance to avoid an obstacle, at every speed (menu item "lastChance")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_lastChance.m` (W042, D059). It is step 8 of the maneuver-envelope demo on its own; that demo's explanation, `Documentation_VDClass_DemoExplanation_ManeuverEnvelopes.md`, builds up the envelopes and the point of no return step by step.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its only frame.

## Review now
- **(Claude to user)** Seen while writing this: the demo's figure has no name (its window title is blank), unlike the other demos. Noted under W082; small.

## 1. What it is for

**The question the demo answers:** a car drives straight at a 10 in (0.254 m) cube in its lane. How close can it get before nothing the driver does will miss it? The answer is the gap from the front bumper to the cube at the **point of no return**, for braking only, steering only, and either, on a dry and a wet road.

## 2. What to notice

![The last chance to avoid a 10 in cube in the lane, 2013 Prius: the gap from the front bumper at the point of no return against speed, for braking only (dashed), steering only (dotted) and either (solid), on a dry (blue) and a wet (orange) road.](../Images/DemoExplanation_LastChance_lastFrame.png)

1. **Braking only (dashed)** grows with the square of speed: the stopping distance. On the wet road it is far larger: at 80 mph about 147 m wet against 88 m dry.
2. **Steering only (dotted)** grows about in proportion to speed: the car needs a fixed sideways distance, and covers ground faster. At low speed it is the worse choice (about 4 m even at walking pace, the room needed to swing the car's corner past the cube).
3. **Either (solid)** is the smaller of the two at each speed: the last chance is whichever still works. The curves cross where steering starts to beat braking: about 27 mph (12 m/s) dry, 18 mph (8 m/s) wet.
4. **At highway speed** the driver must act at least about 13 m (dry) or 17 m (wet) before the cube, and only steering can still avoid it there.

**What to take away:** above about 20 to 30 mph, steering, not braking, is the last chance, and on a wet road the crossing comes sooner. A driver (or an automated system) that only brakes has to see the obstacle much earlier.

## 3. Design questions and choices

1. **Why a 10 in cube?** A small object in the lane, the kind a driver sees late; small enough that steering past it needs only a little sideways room (W042, D059).
2. **Why the gap from the front bumper, not from the CG?** It is the distance a driver would see. The envelope demo's step 7 gives the CG version.
3. **Why dry and wet only?** Two surfaces show the trend; the speeds and surfaces are in the demo's EDIT HERE block (`speedsLastChance`, `surfaces`), so others are one edit away.
4. **Why 41 primitives here (21 in the envelope demo)?** A finer set of steering commands gives a smoother "steering only" curve; the speed is still fine.

**Left out on purpose:**
- **Reaction time:** the gap is where the driver must *act*, not where they must *see*; adding a reaction time moves every curve up by speed × time.
- **Combined braking and steering:** "either" is the better of the two, not a blend.

## Plan
1. ~~The demo (W042).~~ Done 2026-12-05.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. Give the figure a name (seen 2026-12-11; small).

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's printed summary and its figure.

## Sources
- `DemoScripts/script_demo_VD_lastChance.m` and its printed summary (run 2026-12-11); the numbers at 80 mph and at walking pace from the table printed by the maneuver-envelope demo's step 8, the same calculation.
