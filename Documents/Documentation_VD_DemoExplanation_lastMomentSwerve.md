# Demo: the last moment to swerve around an object, looked up instead of simulated

*`DemoScripts/script_demo_VD_lastMomentSwerve.m` (menu: "The last moment to swerve around an object, looked up instead of simulated"); it shows `fcn_VD_maneuverEnvelopesTurnTable`, `fcn_VD_maneuverEnvelopesCorrectForCurve`, `fcn_VD_maneuverEnvelopesSwerveTable`, `fcn_VD_maneuverEnvelopesSwervePaths` and `fcn_VD_maneuverEnvelopesKeepOutZone` (W159, D296 to D301). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The method itself, with a flow chart, is in `Documentation_VDClass_ManeuverTrees.md`.*

**Status:** DRAFT, 2026-12-23, Sean Brennan (drafted with Claude).

## Review now
- **(Claude to user)** Changed since Sean's approval (W165, Q388 A): the outlines and zones of panels 10 to 13 and 15 run across the whole front of the object, as in the several-objects demo; one sentence each in panels 10, 11, 14 and 17.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_lastMomentSwerve
```
To open it at a panel, for example the last one:
```matlab
demoStartPanel = 17; script_demo_VD_lastMomentSwerve
```
It opens within a few seconds, from stored results (`demoRecompute = true` first runs everything again, about 5 minutes).

## Panel by panel
Units: speeds in mph, distances in m, times in s, steering in deg, and accelerations in g, as in the figure.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 | The goal: a car parked half on the shoulder, half in the slow lane | True scale: two 12 ft lanes, 4 ft shoulders. The answer is needed at once, anywhere on the road. |
| 2 | Before and after: the moving car shrunk to its CG, the object grown by the same amounts | Step 1, sideways, half the width; step 2, along the road, the CG to the bumper. |
| 3 | The template: paths of a car going straight | Simulated once. The blue path, to the left, is followed through the next panels. |
| 4 | The same path from five steady turns, and the stored differences | The tighter the turn, the larger the difference. |
| 5 | The paths on a curve of 250 m radius, and placed on it three times | The pale blue line on each tree is the template's path. Nothing is simulated here. |
| 6 | The same picture with lane changes instead of constant steering | On the curve the lane changes bend with the road and stay on it. Those to the right are mirror images from the table; simulated again, they agree within 1.4 cm. |
| 7 | Hard steering against a lane change | Hard steering leaves the car pointing 10 degrees to the left and off the road. The lane change ends along the road. |
| 8 | The lane change's two values, period P and amplitude A, with their equations | Same A, longer P: moves further. Same P, larger A: more of everything. Step 3 is the demo's choice. |
| 9 | The target: the one corner the CG must miss | With the car as a point, nothing else matters. |
| 10 | Paths from five places in the lane that just miss it, then the outline of the 10 cm box | All paths meet at the corner. The thick red outline is not a path: it joins the places where they start, from the right edge to the left edge of the grown box. The keep-out zone is closed by a thin line. |
| 11 | The parked car | About 14 m, 0.6 s, from the middle of the lane. |
| 12 | The parked car on a left and a right curve | Part of the 0.5 g is used to stay on the curve. |
| 13 | The three outlines in station-transverse coordinates | On a curve the last moment comes earlier, most on the left one. |
| 14 | Check 1: a curve halfway between two stored turns, the worst place in the table | Left: the two stored paths (reds), and the looked-up one between them, on top of the simulated one. From the shoulder the swerves are slower, up to 3.4 s, and agree within 15 cm. |
| 15 | Check 2: the outline against the real car, three roads | The circles are always closer to the object than the line, also on the shoulder. |
| 16 | Check 3: the work for one outline | A search that simulates every try takes minutes; looking up takes milliseconds. The table must be made beforehand. |
| 17 | Does this method work, generally? | 150 cases: none is late. |

## The last panel
![Two plots. Left: the looked-up last moment against the real car's, all 150 cases above the line, so early. Right: how early, by condition, from 0.3 to 6.1 m](../Images/DemoExplanation_lastMomentSwerve_lastPanel.png)

**What to take away:** in every case tried the looked-up outline is on the safe side: 35 to 75 mph, dry and wet, a straight road, left and right curves, a small box and a parked car. The price is that it asks the driver to act 0.3 to 6.1 m earlier than strictly needed, most at high speed.

## Design questions and choices
1. **Why a lane change, not hard steering?** It is a true recovery, needs only two numbers, and starts and ends at the steering that holds the road (Sean, D299).
2. **Why no further left than the center line?** Someone may be coming (Sean, D300).
3. **Why is the outline early?** The object is grown as if the car never turned, and 0.1 m is left free beside it. A turning car needs less room than that.
4. **How is the search in panel 16 made?** For each place in the lane, the start is found to 0.1 m by halving the range. At each start the stored swerves are simulated one by one until one clears the parked car. It is **given** the amplitudes, which it would otherwise have to find too. A cleverer search (gray bar) simulates each swerve once and slides it; that takes about 0.6 s, still about 80 times longer than looking up.
5. **Why is one condition near the grip limit?** The tires are least like a simple rule there: 0.65 g of the 0.75 g available. It has the smallest reserve, 0.3 m.
6. **Why are the times not stored?** They are measured each time the demo runs, on the reader's computer.
7. **Why H(P), not G, in panel 8's acceleration?** G is what one degree of steering gives in a steady turn. In a quick swerve the car does not have time to build up that acceleration: at P = 1.2 s it reaches less than half. H(P) is that smaller number, read from the simulations. The other two equations need only G, or nothing. The one for the distance is approximate: 7 to 10 % too large for the hardest swerves of 2 to 4 s, more for quicker ones.
8. **Why no panel on tradeoffs?** There was one; it confused more than it helped (Sean, D302). What it said: the less room the car may use on its left, the earlier it must act; and the table is made once for each car, speed, friction and acceleration limit.
9. **Why does check 1 show a swerve on a right curve?** Of the eight places halfway between stored turns, it has the largest error for the periods the outlines use. The numbers in the text come from all eight places and all twelve periods.

**Left out on purpose:** reaction time, braking while swerving, a car that is not in a steady state when it starts, and other cars. Several objects and curves that change radius are in the next demo, `script_demo_VD_severalObjects`.

## Try this
- Add a condition: one more entry in each of `conditionNames`, `speedsMph`, `surfaces` and `accelerationLimits`, and a color in `fcn_INTERNAL_colors`.
- Move `parkedCar` further into the lane.

## Where it is tested
`script_test_fcn_VD_maneuverEnvelopesSwerveTable`, `..._SwervePaths` and `..._KeepOutZone` (which simulates the real car, and starts it 5 m later to see it hit). The demo's numbers: case 20026 of `script_test_fcn_VD_demoRunExample`.

## Plan
1. Sean's look at the changed panels (T021).

## Tests for the user
- T021, in `Documents/Claude/work_queue.md`.

## Open questions
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the axes' units are in square brackets. The picture is redrawn; no result has changed.
- 2026-12-23, Claude: first write (W159).
- 2026-12-23, Claude: reworked to Sean's notes of 5:05 PM (D302): true scale, a real road and cars, the new panel 2, equations in panel 7, check 1 over the whole table, no tradeoffs panel.
- 2026-12-23, Claude: after Sean's second look (D304): panel 1 reworded, new panel 6 with the tree of lane changes.
- 2026-12-23 7:52 PM, Claude: Sean approved panels 1 and 6 (T009c, D305); all 17 panels are approved.
- 2026-12-23, Claude: outlines across the whole front of the object, results computed again (W165, Q388 A, D311).

## Sources
- `DemoScripts/script_demo_VD_lastMomentSwerve.m` and its panels (hidden run, 2026-12-23). Sean's words: D296 to D305.
