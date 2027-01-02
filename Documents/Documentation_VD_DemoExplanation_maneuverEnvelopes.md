# Demo: maneuver envelopes and the point of no return

*`DemoScripts/script_demo_VD_maneuverEnvelopes.m` (menu: "Maneuver envelopes and the point of no return"); it shows `fcn_VD_maneuverEnvelopesCapability`, `...Primitives`, `...Simulate`, `...Place`, `...Transform`, `...GrowObstacle`, `...Blocked` and `...PointOfNoReturn`. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The design and the derivations are in `Documents/Documentation_VDClass_ManeuverEnvelopes.md`; the idea behind it, running the arrows backward, is in `README.md` (D039, D040).*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels. Times are from Claude's computer, in a hidden batch run.

## Review now
- **(Claude to user)** Each step is now a full-size plot of its own, not a small tile; panels 5 (timing) and 9 (point of no return), which were only printed tables, have plots. Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_maneuverEnvelopes
```
It opens in about 2 s: the points of no return are stored (`demoRecompute = true` first finds them again); the timings shown are measured on the computer it runs on. To open it at a panel, for example the last chance at every speed:
```matlab
demoStartPanel = 10; script_demo_VD_maneuverEnvelopes
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
The vehicle is the Prius, friction 0.75 unless the panel says wet; "55 mph" is 24.6 m/s. Units: speeds in m/s or mph, distances in m, times in s, and angles in rad and deg, as in the figure.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 11 | The goal | Two "backward" questions: what can it still do, and what can it no longer avoid? |
| 2 of 11 | Setup: the two limits on the tightest turn, against speed (log scale) | The steering stops give one fixed radius (about 4.7 m); the tires' grip gives a radius that grows with the square of the speed. |
| 3 of 11 | Capability: the tightest turn (red), the smaller of the two | Below about 5.9 m/s the steering stops limit the turn; above, the grip. At 55 mph: radius 82 m, which needs only 1.88° of steering, reached in 0.063 s at 30°/s. |
| 4 of 11 | The 21 primitives' steering, first moments | Each ramps at the steering rate to its own target, evenly from 1.88° right to 1.88° left: the set of things a driver could do. |
| 5 of 11 | Time against the number of maneuvers (log-log) | One vectorized call: 1000 maneuvers in about 0.01 s, 100 000 in about 0.5 s; the old loop takes about 0.4 s for 1000. |
| 6 of 11 | Where the car can be in 2 s at 55 mph, three ways | Sideways reach: 13.8 m (kinematic, 30°/s), 10.3 m (a comfortable 3°/s), 7.3 m (st2dof, whose tires take time to build up yaw). The simpler model promises more than the car can do. |
| 7 of 11 | One envelope placed at six poses along a 150 m bend | A transform: about 0.002 s, against about 0.04 s to simulate again. Computed once, used anywhere. |
| 8 of 11 | A parked car 30 m ahead and 1.5 m right | Moved into the vehicle's frame and grown by the Prius's size, it blocks 9 of the 21 maneuvers (red); the green ones are still open. |
| 9 of 11 | The last moment to act, driving at a 10 in cube, at four speeds | 4.5 m before it (at the CG) at 6 m/s, but 15.5 m at 55 mph. Braking's line climbs with the square of the speed; above about 33 mph steering alone sets the last chance (its magenta line lies on the black one). |
| 10 of 11 | The gap from the front bumper at the point of no return, every speed, dry and wet | Steering beats braking from about 27 mph (dry) and 18 mph (wet). At 55 mph the driver must act at least 13 m (dry) or 17 m (wet) before the cube. |
| 11 of 11 | Summary, on the plot of panel 10 | Braking wins at low speed, steering at high speed, and a wet road needs more room for both. |

## The idea
"What can it still do" becomes a set of shapes: a few steering primitives, integrated all at once in one plain Runge-Kutta call, give the envelope; a transform moves it anywhere; obstacles, moved into the vehicle's frame, cut maneuvers out of it. The envelope and the blocked check, as a student would type them:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 24.6, FrictionCoefficient=0.75);
times = (0:0.01:2)';
steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=21);
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories, FigNum=2);   % draws it
```

## The last panel
![The maneuver-envelope demo's last panel: the gap from the front bumper to a 10 in cube at the point of no return, against speed, for braking only, steering only and either, on a dry and a wet road.](../Images/DemoExplanation_maneuverEnvelopes_lastPanel.png)

**What to take away:** when the set of open maneuvers is empty, the point of no return has passed; at highway speed it comes well before the object, and steering, not braking, is what still works there. The `lastChance` demo explores panel 10 on its own.

## Design questions and choices
1. **Why primitives (a few fixed steering commands)?** They make the set of possible futures finite, so it can be simulated in one call and checked against obstacles one by one.
2. **Why a vectorized solver?** Real-time use needs thousands of maneuvers in milliseconds; the one-call RK4 is plain, readable code that does that (D039, D040).
3. **Why compare kinematic and st2dof envelopes?** To show the cost of the simpler model: it overstates the reach by almost a factor of two at highway speed.
4. **Why a 10 in cube?** A small object in the lane, the kind a driver sees late (W042, D059).
5. **Why one untimed call before the timing?** The first call of a MATLAB session also pays for loading the functions; without it, 10 maneuvers looked slower than 1000.
6. **Why a plot of its own for each step?** The old figure fit five steps in small tiles; in the panel form each step gets the whole plot area, and stepping back shows any one again.

**Left out on purpose:**
- **Combined braking and steering primitives:** the "either" curve is the better of the two, not a combination.
- **The no-maneuver zone** (`fcn_VD_maneuverEnvelopesNoManeuverZone`, W049): built, but its design section waits on the design file.
- **The printed tables:** their numbers are in the panels' narration.

## Try this
- Set `maxSteeringRate = 10*pi/180;` (a gentler driver, D058): the envelope of panel 6 shrinks and the last chance of panel 10 moves out.
- Set `surfaceName = 'wet';` in the settings: every capability and envelope is computed for a wet road.

## Where it is tested
Each function's own test script in `Functions/ManeuverEnvelopes/` (`script_test_fcn_VD_maneuverEnvelopes<...>`). The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the summary names the panels. The picture is redrawn; no result has changed.
- 2026-12-23, Claude (L041): opens at once, from stored results.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own printed tables and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; panel table, how to run it, the idea, try this; the picture is now the last panel, `..._lastPanel.png` (L024); the timing now runs one untimed call first.
- 2026-12-23, Claude (W147): solid lines only, told apart by color, shade and width; the picture redrawn.

## Sources
- `DemoScripts/script_demo_VD_maneuverEnvelopes.m` and its panels (hidden run, 2026-12-17).
- `Documents/Documentation_VDClass_ManeuverEnvelopes.md` (the technical design).
