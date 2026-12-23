# Demo: the last moment to swerve around an object, looked up instead of simulated

*`DemoScripts/script_demo_VD_lastMomentSwerve.m` (menu: "The last moment to swerve around an object, looked up instead of simulated"); it shows `fcn_VD_maneuverEnvelopesTurnTable`, `fcn_VD_maneuverEnvelopesCorrectForCurve`, `fcn_VD_maneuverEnvelopesSwerveTable`, `fcn_VD_maneuverEnvelopesSwervePaths` and `fcn_VD_maneuverEnvelopesKeepOutZone` (W159, D296 to D301). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The method itself, with a flow chart, is in `Documentation_VDClass_ManeuverTrees.md`.*

**Status:** DRAFT, 2026-12-23, Sean Brennan (drafted with Claude).

## Review now
- **(Claude to user)** The whole demo is new. T009 (in the work queue) asks whether the story and the last panel answer the question well.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_lastMomentSwerve
```
To open it at a panel, for example the last one:
```matlab
demoStartPanel = 16; script_demo_VD_lastMomentSwerve
```
It opens within a few seconds, from stored results (`demoRecompute = true` first runs everything again, about 3 minutes).

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 | The goal: a parked car partly in the lane | The answer is needed at once, anywhere on the road. |
| 2 | The template: paths of a car going straight | Simulated once. The blue path is followed through the next panels. |
| 3 | The same path from five steady turns, and the stored differences | The tighter the turn, the larger the difference. |
| 4 | The paths on a 250 m curve, and placed on it | Nothing is simulated here. |
| 5 | Hard steering against a lane change | Hard steering leaves the car pointing 10 degrees to the left. The lane change ends along the road. |
| 6 | Three lane changes | A longer period moves further, with less steering. |
| 7 | The object grown by the car's size | The car is one point; only one corner matters. |
| 8 | Swerves for five places in the lane, then the outline of the 10 cm box | All swerves meet at the corner. |
| 9 | The parked car | About 13 m, half a second, from the middle of the lane. |
| 10 | The parked car on a left and a right curve | Both curves bring the last moment forward. |
| 11 | The three outlines laid out along the road | The left curve is the hardest. |
| 12 | Check 1: looked-up paths on simulated ones | At most 0.04 m apart. |
| 13 | Check 2: the outline against the real car, three roads | The circles are always closer to the object than the line. |
| 14 | Check 3: the work for one outline | A search that simulates every try takes minutes; looking up takes milliseconds. |
| 15 | The tradeoffs | Room on the left against distance; when the table pays. |
| 16 | Does this method work, generally? | 150 cases: none is late. |

## The last panel
![Two plots. Left: the looked-up last moment against the real car's, all 150 cases above the line, so early. Right: how early, by condition, from 0.3 to 6.3 m](../Images/DemoExplanation_LastMomentSwerve_lastPanel.png)

**What to take away:** in every case tried the looked-up outline is on the safe side: 35 to 75 mph, dry and wet, a straight road, left and right curves, a small box and a parked car. The price is that it asks the driver to act 0.3 to 6.3 m earlier than strictly needed, most at high speed.

## Design questions and choices
1. **Why a lane change, not hard steering?** It is a true recovery, needs only two numbers, and starts and ends at the steering that holds the road (Sean, D299).
2. **Why no further left than the centre line?** Someone may be coming (Sean, D300).
3. **Why is the outline early?** The object is grown as if the car never turned, and 0.1 m is left free beside it. A turning car needs less room than that.
4. **How is the search in panel 14 made?** For each place in the lane, the start is found to 0.1 m by halving the range. At each start the stored swerves are simulated one by one until one clears the parked car. It is **given** the amplitudes, which it would otherwise have to find too. A cleverer search (gray bar) simulates each swerve once and slides it; that takes about 0.6 s, still about 80 times longer than looking up.
5. **Why is one condition near the grip limit?** The tires are least like a simple rule there: 0.65 g of the 0.75 g available. It has the smallest reserve, 0.3 m.
6. **Why are the times not stored?** They are measured each time the demo runs, on the reader's computer.

**Left out on purpose:** reaction time, braking while swerving, curves that change radius, a car that is not in a steady state when it starts, other cars, and several objects.

## Try this
- Add a condition: one more entry in each of `conditionNames`, `speedsMph`, `surfaces` and `accelerationLimits`, and a color in `fcn_INTERNAL_colors`.
- Move `parkedCar` further into the lane.

## Where it is tested
`script_test_fcn_VD_maneuverEnvelopesSwerveTable`, `..._SwervePaths` and `..._KeepOutZone` (which simulates the real car, and starts it 5 m later to see it hit). The demo's numbers: case 20026 of `script_test_fcn_VD_demoRunExample`.

## Plan
1. Sean's review of the demo (T009).

## Tests for the user
- T009, in `Documents/Claude/work_queue.md`.

## Open questions
- (none open)

## Change log
- 2026-12-23, Claude: first write (W159).

## Sources
- `DemoScripts/script_demo_VD_lastMomentSwerve.m` and its panels (hidden run, 2026-12-23). Sean's words: D296 to D301.
