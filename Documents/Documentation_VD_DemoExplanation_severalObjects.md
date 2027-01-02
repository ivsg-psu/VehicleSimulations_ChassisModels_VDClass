# Demo: the last moment to swerve around several objects at once

*`DemoScripts/script_demo_VD_severalObjects.m` (menu: "The last moment to swerve around several objects at once"); it shows `fcn_VD_maneuverEnvelopesKeepOutZone` with several objects, and on a road whose radius changes (W159, D284, D307, D308). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The method for one object is in the demo before it (`Documentation_VD_DemoExplanation_lastMomentSwerve.md`); the rule and its checks are in `Documentation_VDClass_ManeuverTrees.md`, part 4.*

**Status:** DRAFT, 2026-12-23, Sean Brennan (drafted with Claude).

## Review now
- (nothing; the demo is approved, D310)

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_severalObjects
```
To open it at a panel, for example the last one:
```matlab
demoStartPanel = 9; script_demo_VD_severalObjects
```
It opens within a few seconds, from stored results (`demoRecompute = true` first runs everything again, about 2 minutes).

## Panel by panel
Units: distances in m (the closest ones in cm), times in s, and accelerations in g, as in the figure; the car drives at 55 mph.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 | The goal: a parked car, and a van just behind it | Step 2: as with one object, the car becomes a point and both objects are grown. |
| 2 | The shift rule | Step 1: the last swerve for the parked car touches the van (thick red). Step 2: started 9 m earlier, it clears both, and the van's corner decides. Step 3: the outline, thick red, is not a path: it joins the last places to start. The green swerves that start on it all clear both objects. The keep-out zone, closed by a thin line, holds both. |
| 3 | A queue of cars in the left lane | The largest swerve no longer fits. A smaller one does, but moves over more slowly, so it starts earlier. |
| 4 | A truck across the lane, further on | Top: the car clears the parked car, but has 42 m left where it needs 62 m to stop. Bottom: started 13 m earlier, it can stop. |
| 5 | A car standing at an angle, as one box and as eight | The eight boxes follow its shape, and the last moment comes 3 m later. |
| 6 | The parked car and the van on a left and a right curve | On both curves the last moment comes earlier than on the straight road. |
| 7 | The parked car where a straight road bends into a left curve | Top: the curvature changes during the swerve; the green line is its mean, which is looked up. Bottom: the outline lies between those of the straight road and of the full curve. |
| 8 | The simulated car driving past, in three scenes | Its body turns and still clears every object, by 7 to 27 cm. |
| 9 | Does this work, generally? | 292 random cases: none touches. |

## The last panel
![Two plots by road. Left: how close the simulated car comes to any object, always above zero. Right: how much later the same swerve could start, 1.4 to 7.3 m](../Images/DemoExplanation_severalObjects_lastPanel.png)

**What to take away:** the rule was never too late in any case tried, on a straight road and on curves of 250 m radius. Where an object decides, it is 1.4 to 7.3 m early.

## Design questions and choices
1. **Why not find the zone of each object, and lay them over each other?** A swerve that is best for one object may run into another. In panel 3 that would be up to 2 m too late. For the parked car and the van of panel 2 it happens to give the right answer.
2. **Why are smaller swerves tried only with several objects?** With one object, the hardest swerve allowed always gets past soonest.
3. **Why 62 m of free road?** It is the distance to stop at the same 0.5 g, counted from the end of the swerve (Sean, D284). Objects further on do not count: the car can still stop for them.
4. **Why are many circles at the top of panel 9's left plot?** In those scenes the car must swerve early, to be able to stop for a further object, so it is far from everything.
5. **Why only 82 cases on the right of panel 9?** There, an object decides the last moment. In the others the room to stop does, or the same swerve, started later, touches nothing within 20 m.
6. **What if no swerve gets past?** `FlagImpossible` says so: the car must brake. This happened in 64 more random cases.
7. **Why 0.3 m beside the car in panel 7?** The mean curvature is not the real one, so the looked-up path is up to about 0.2 m off (Sean, D308). It asks for the swerve 1.5 to 3 m earlier. In 252 other cases the simulated car never touched with 0.1 m either (`Documentation_VDClass_ManeuverTrees.md`, part 5).
8. **Why does the outline start on the shoulder?** It runs across the whole front of the objects, from the right edge to the left edge of the grown boxes, also where a car would seldom drive (Sean, D309). In panel 3 it covers the parked car only: the queue reaches the center line, so no swerve to the left passes it.

**Left out on purpose:** moving objects, other speeds and road friction, reaction time, braking while swerving, swerves to the right.

## Try this
- Move `van`, or make `queueRight` smaller: at some point no swerve fits between the queue and the parked car.
- Move `truck` further away: beyond the stopping distance it no longer matters.

## Where it is tested
`script_test_fcn_VD_maneuverEnvelopesKeepOutZone`: several objects against the simulated car and against a plain search, and roads whose radius changes against the simulated car. The demo's numbers: case 20027 of `script_test_fcn_VD_demoRunExample`.

## Plan
(nothing planned; the demo is approved, D310)

## Tests for the user
- none open (T010b approved, D310)

## Open questions
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the axes' units are in square brackets. The picture is redrawn; no result has changed.
- 2026-12-23, Claude: first write (W159, D307), with panel 7 on a changing radius (D308).
- 2026-12-23, Claude: after Sean's first look (D309): outlines across the whole front of the objects, closed keep-out zones, swerves drawn from the outline in panel 2.

## Sources
- `DemoScripts/script_demo_VD_severalObjects.m` and its panels (hidden run, 2026-12-23). Sean's words: D283, D284, D307 to D310.
