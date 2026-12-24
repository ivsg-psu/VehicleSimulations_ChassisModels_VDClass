# Maneuver trees: fast paths on any curve, and the last moment to swerve

*Words: a **maneuver tree** is the set of paths a car can follow in the next few seconds, one per steering command. The **template** is the tree of a car going straight. A **correction** is how far one point of one path moves when the car is already in a turn. **Station S** is the distance along the road, **transverse T** the distance to the left of the pavement's center. The **CG** is the car's center of gravity, the point whose path is drawn.*

**Status:** 2026-12-23, Claude. Part 1 (the method) and part 3 (the keep-out zone, in the form of section 3.6) are BUILT and tested, and shown in `script_demo_VD_lastMomentSwerve`. Part 2 and sections 3.1 to 3.5 are the trials that led there.

## Review now

- **(Claude to user)** The flow chart (1.2), the step pictures (1.3), the obstacle trial (part 2), the keep-out zone (part 3, above all 3.6). The demo is approved (D305). New: part 4, several objects, and part 5, roads whose radius changes.

# Part 1. A maneuver tree for any curve, without simulating again

## 1.1 What it is for

Simulating a tree of 21 paths takes about half a second with st5dof. A planner needs a new tree at every place on the road, many times a second. So the slow work is done once, and each new tree is looked up from the curvature of the road.

**What the table belongs to:** one car model, one speed, one friction, and one set of steering commands. Change any of these and a new table is needed (a few seconds).

## 1.2 Flow chart

![Flow chart. Once, ahead of time: steady turns, five stored turns, simulate every path, subtract, giving the turn table. Each time on the road: curvature gives steering, blend the two nearest stored turns, add to the template, turn and shift to the car's place](../Images/ManeuverTrees_flowChart.png)

## 1.3 Step by step

![Six pictures: the template; the five stored turns; one path from each stored turn; its stored corrections; the corrected tree; the tree placed on a 150 m bend](../Images/ManeuverTrees_steps.png)

*2013 Prius, st5dof, 55 mph, friction 0.75. Blue is one path of the template, followed through every step. Reds are the stored turns, darker for tighter. Green is the result for a 150 m bend.*

1. **The template.** All paths of a car going straight, simulated once.
2. **The stored turns.** The gray curve is the steering that holds each curvature. It rises steeply near the grip limit, so the turns are spaced evenly in steering: that puts them close together where the car changes fastest.
3. **The same path from each stored turn.** Same steering target, but the car starts out already turning.
4. **The corrections.** The distance of each red path from the blue one, point by point. For a curve in between, the two nearest are blended (green). There is also a correction along the path, and one for the heading.
5. **The tree on this curve.** Template plus corrections. A right bend uses the mirror image.
6. **Placed on the road.** One turn and one shift per place.

## 1.4 In code

```matlab
% Once (a few seconds)
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);
turnTable  = fcn_VD_maneuverEnvelopesTurnTable(capability, (0:0.01:2)', vehicleParameters);

% At every place on the road (under a millisecond)
tree   = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 1/150);      % the road's curvature, 1/m
placed = fcn_VD_maneuverEnvelopesPlace(tree, [100 50 pi/4]);             % where the car is: X, Y, the road's heading
```

## 1.5 How good it is

At 55 mph, halfway between the stored turns, against st5dof simulated again: at most **0.061 m** off, and 7.0 m without the correction. All 21 paths take about 0.5 ms; simulating one path takes about 30 ms.

The tree is laid out along the **road**, not along the car's nose. In a steady turn the nose points a little into the turn (about 0.1 rad at 0.7 g), which at 20 m ahead would be 2 m to the side. The earlier studies in `Documentation_VDClass_PathTrees.md` (sections 2.4 to 2.6) line up the noses, so their errors without correction are smaller; the errors with the table are about the same.

# Part 2. The last moment to swerve past an obstacle (trial)

## 2.1 The idea, in Sean's steps (2026-12-23, 7:09 AM)

1. **Grow the box, shrink the car to a point.** The 10 cm box grows sideways by the car's half width (0.873 m), and toward the car by the distance from the CG to the front bumper (1.994 m). The car is then one point, and "does it hit?" is "does its path enter the grown box?"
2. **One maneuver instead of a tree.** The box is on the right side of the pavement and the recovery is always to the left, toward the center. So only the leftmost path matters: the last one that still clears the box.
3. **Limit its acceleration.** Its steering target is the one that holds 0.5 g.
4. **Slide it up against the box.** The last moment is where that path just touches the near left corner of the grown box.
5. **Wider objects push that point up the road.** A wider object needs more sideways movement, which is read further along the same path. No new simulation is needed.

![The car's path, hard left at up to 0.5 g, touching the near left corner of the grown box; the car at the last moment is 20.6 m before the box](../Images/ManeuverTrees_lastSwerve.png)

**There is no search.** With d(y) the distance the path needs to move y to the left:

> last start = (station of the grown box's near side) - d(T of its left edge - T of the car)

One curvature and 21 object widths take 0.1 ms.

## 2.2 What it gives

Car and box in the middle of the right lane (T = -1.8 m), 55 mph, 0.5 g. Front bumper to object at the last moment:

| Road | 0.1 m box | 0.5 m | 1.0 m | 2.0 m |
|---|---|---|---|---|
| Right bend, 0.2 g | 18.4 m | 21.1 m | 23.9 m | 28.3 m |
| Straight | 20.6 m | 23.7 m | 26.9 m | 32.0 m |
| Left bend, 0.2 g | 25.2 m | 29.0 m | 33.0 m | 39.6 m |
| Left bend, 0.4 g | 38.8 m | 45.0 m | 51.6 m | 62.5 m |

![Bumper to object at the last moment, against the object's width, for a left bend, a straight road and a right bend: looked up (lines) and the real car simulated (circles)](../Images/ManeuverTrees_objectWidth.png)

- **A left bend is the hard case.** The car already uses grip to turn left, so less is left for a swerve to the left. This is Sean's friction margin (D284), and it comes out by itself, because the limit is on the total.
- **Steering beats braking here.** Braking at 0.5 g needs 61.6 m, and the swerve past the small box 20.6 m.
- **The limit matters less than one might think:** the swerve past the small box is 24.8 m long at 0.3 g, 20.6 m at 0.5 g and 17.6 m at 0.7 g.

## 2.3 How it was checked

The check shares nothing with the shortcut: st5dof simulated again for each curve, and the car's real turning rectangle slid toward the ungrown object until they touch. Nine curves (0.4 g right to 0.4 g left) and five widths, 45 cases.

1. **The table is not the weak part.** Looked-up path against simulated path, both with the grown box: 0 to 0.22 m.
2. **Growing the box is nearly always on the safe side.** In 44 of the 45 cases the shortcut says "act" earlier than the real car needs, by up to 1.3 m. The grown box ignores that the car turns as it swerves.
3. **One case was late, by 0.31 m:** the 0.1 m box on the 0.4 g left bend. Claude's reading, not tested: in a hard left turn the car's tail swings to the right, which the grown box also ignores. A small extra margin would cover it.
4. **Many boxes.** In 200 random scenes of 1 to 6 boxes on a straight road, one of them straight ahead, Sean's shift rule (D284) gave the same last start as testing every start, within 0.02 m. It needed 0.5 shifts on average.

## 2.4 The weakest point: hard left is not yet a recovery

When it clears the small box, the car points 0.165 rad (9 degrees) to the left, and it will cross the whole pavement. A real recovery steers back and ends along the road. One was tried, on a straight road: hard left, then hard right, ending on the pavement's center (1.8 m to the left), pointing along the road:

| Object width | Hard left only | Ends on the center line |
|---|---|---|
| 0.1 m | 20.6 m | 21.5 m |
| 0.5 m | 23.7 m | 26.6 m |
| 0.8 m | 25.7 m | 32.2 m |

*(length of the swerve, CG to the grown box)*

For the small box the two nearly agree. For wider objects, hard left gives an answer that is too late: 6.5 m at 0.8 m. An object wider than about 0.98 m cannot be passed at all by a swerve that ends on the center line; the car would have to end further left, or stop.

**Not covered:** speeds other than 55 mph, traffic coming the other way, the driver's reaction time, braking during the swerve, and a car that is not in the middle of its lane.

*Section 2.4 is answered by part 3: the sine swerve ends along the road (D299).*

# Part 3. The keep-out zone in front of an object (trial)

## 3.1 The swerve: one period of a sine

Sean's template (D299): the steering follows one period of a sine, left then right, and ends where it began. Two numbers describe it: **amplitude** (how hard) and **period** (how long; frequency = 1/period). The acceleration limit fixes the amplitude for each period, so only the period is left to choose, and it sets how far the car moves over. On a curve, the sine is added to the steering that holds the curve.

![Steering of three sine swerves, and the sideways movement each one gives](../Images/ManeuverTrees_sineSwerve.png)

At 55 mph and 0.5 g on a straight road:

| Period | Amplitude | Moves left | Direction left over at the end |
|---|---|---|---|
| 1.2 s | 5.1 deg | 2.3 m | 0.005 rad |
| 1.8 s | 3.7 deg | 4.0 m | 0.008 rad |
| 2.6 s | 3.0 deg | 6.6 m | 0.005 rad |

- **It is a true recovery.** The car ends within 0.017 rad (1 degree) of the road's direction, on curves up to 0.4 g too. Tested for swerves up to 0.5 g; at 0.7 g, near the grip limit, it was 0.13 rad off, so there the sine alone does not bring the car back.
- **Three equations** (P the period, A the amplitude), checked against st5dof on a straight road at 55 mph:
  - Largest steering rate: 2 pi A / P. Exact.
  - Moves over: about G A P^2 / (2 pi), with G = 0.22 g per degree, the sideways acceleration of a steady turn. Compared with the table's paths: within 5 % at a quarter of the full amplitude; at the full amplitude 7 to 10 % too large for periods of 2 to 4 s, and 27 % at 0.8 s.
  - Largest acceleration: H(P) A, and H(P) must be measured. H is less than G because the car cannot follow quick steering: 0.10 g per degree at P = 1.2 s. Using G there would give 1.1 g instead of 0.5 g.
- **The steering rate** (0.52 rad/s) rules out periods under about 1.2 s on a straight road.
- **The table still works.** Stored for nine curves and nine periods and looked up halfway between, the path is at most 0.11 m off (median 0.03 m), if the stored paths are lined up by their share of the period.

## 3.2 The outline

A car that keeps its place in the lane (constant T, also on a curve) has one last moment to start the swerve. Doing this for every T gives a line in front of the object: the **last-moment outline**. Between it and the object is the **keep-out zone**: once the CG is inside, no swerve to the left within the limit gets the car past.

![Outline in front of the 10 cm box, with three last-moment swerves](../Images/ManeuverTrees_keepOutBox.png)

![Outline in front of a car parked 1.2 m into the lane](../Images/ManeuverTrees_keepOutParkedCar.png)

All swerves go through the same point, the near left corner of the grown object. On a straight road the outline is therefore one curve for every object, slid to that corner; only a long object can need more, because the car must stay clear until it has passed.

**Choices made here (the trial's; the demo now uses 12 ft lanes, two in one direction, and 4 ft shoulders):** lane 3.6 m wide; the parked car is another Prius, 1.2 m of its 1.75 m inside the lane; 0.1 m of space beside the object. Swerves go left only: beside the box there is no room to pass on the right within the lane.

## 3.3 On a curve

![The parked car's outline on a left and a right curve of 250 m radius, seen from above](../Images/ManeuverTrees_keepOutCurveMap.png)

![The three outlines laid out along the road](../Images/ManeuverTrees_keepOutCompare.png)

Front bumper to the parked car at the last moment:

| Car's place in the lane | Straight | Left curve, 250 m | Right curve, 250 m |
|---|---|---|---|
| Right edge (T = -2.73 m) | 22.4 m | 33.3 m | 29.2 m |
| T about -2.3 m | 18.7 m | 26.7 m | 22.2 m |
| T about -1.9 m | 14.4 m | 18.8 m | 15.2 m |

**Both curves are harder than the straight road.** The curve takes 0.25 g of the 0.5 g. The sine goes as far left as right, so its smaller side sets the amplitude: the left half on a left curve, the right half on a right curve. On a right curve a harder left half would be possible; one amplitude cannot use it.

**The tail.** On a left curve the car's nose points into the curve and its tail hangs out to the right: 0.05 m at 250 m radius, 0.09 m at 0.4 g. The grown object includes this. Without it, two points of the outline were 0.5 to 0.6 m late.

## 3.4 How it was checked

As in 2.3: st5dof simulated again, and the car's real turning rectangle slid toward the ungrown object. Two objects, three roads, seven places in the lane, 42 cases. In 36 the outline is on the safe side, 0.7 to 3.7 m early. In the other 6, next to the outline's left end, the real car misses the object even without the 0.1 m of space. None is late.

The outline (60 places) takes 19 ms from stored paths, not optimized.

## 3.5 The weakest point: the swerves go into the other lane

The shortest swerve is often one that goes further left than needed. From the middle of the lane, the CG ends 0.54 m beyond the center line, on a road where someone may be coming. Limiting how far left it may go moves the outline (straight road, bumper to object; both amplitude and period are free here, on a coarse grid of six limits from 0.1 to 0.5 g):

| Object, car's place | No limit | CG stays right of the center line | Whole car stays in its lane |
|---|---|---|---|
| Box, T = -2.73 | 27.9 m | 28.1 m | not possible |
| Box, T = -2.20 | 23.4 m | 27.1 m | not possible |
| Box, T = -1.80 | 19.9 m | 22.5 m | not possible |
| Parked car, T = -2.73 | 22.4 m | 22.4 m | 25.9 m |
| Parked car, T = -2.20 | 17.6 m | 19.3 m | 22.9 m |
| Parked car, T = -1.80 | 13.2 m | 13.7 m | 15.3 m |

The pictures above have no limit. Sean chose the center line (D300).

**Not covered:** speeds other than 55 mph, frictions other than 0.75, braking, reaction time, curves whose radius changes, and a car not yet running parallel to the road when it reaches the outline.

## 3.6 Built, with the center line as the limit

Sean, Q384: "To the centre line" (D300). The pictures above are from the trial, without that limit; the functions and the demo use it.

```matlab
% Once (about a minute)
swerveTable = fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters);          % up to 0.5 g

% At every place on the road (about 10 ms)
parkedCar = [0 4.48 -4.145 -2.4];           % [near station, far station, right T, left T]
zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, linspace(-2.7,-1.4,40)', RoadCurvature=1/250);
plot(zone.LastStations, zone.Transverse)
```

- **One change from the trial:** the swerve for each period is the hardest one that stays within the acceleration limit, the steering rate, and the center line.
- **Does it work, generally?** 150 cases: 35, 55 and 75 mph; dry and wet; 0.3 to 0.65 g; straight, left and right curves that use half of the limit; the box and the parked car; five places in the lane. The outline is never late. It is early by 0.3 to 6.1 m. The smallest reserve is at 0.65 g, near the grip limit.
- **The work:** one outline of 60 places takes about 7 ms. Simulating each swerve once takes about 0.6 s. A search that simulates every try needs about 3600 simulations, 3 to 5 minutes. (Lane of 12 ft; times vary from run to run.)
- **What the table costs:** 1250 simulations, once. That is less than one such search.
- **The looked-up paths** are worst halfway between two stored turns. Over the whole table: within 7 cm for periods up to 2.3 s, the ones the demo's outlines use, and within 20 cm for the slowest, 4 s.

![All 150 cases: the looked-up last moment against the real car's, and how early it is in each condition](../Images/DemoExplanation_LastMomentSwerve_lastPanel.png)

# Part 4. Several objects

`fcn_VD_maneuverEnvelopesKeepOutZone` takes any number of boxes, one row each, anywhere on the road (Sean's stage 5 and his shift rule, D283, D284). For one object it gives exactly the numbers it gave before.

```matlab
parkedCar = [0 4.48 -4.145 -2.4];           % [near station, far station, right T, left T]
van = [5.7 11.3 -3.3 -1.2];
zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, [parkedCar; van], linspace(-2.7,-1.4,40)');
zone.Spans                                   % rows of [T, start, end]: where the car must not be
```

## 4.1 The shift rule

Slide the swerve up to the first object in the car's way. If it touches another object, slide it further back until it clears that one, and repeat until it touches none. Each shift is calculated, not searched.

![The last swerve for the parked car runs into a van behind it; started 9 m earlier, it clears both](../Images/ManeuverTrees_severalShift.png)

## 4.2 A smaller swerve can fit between two objects

With one object, the hardest swerve allowed is always the best. With several it may run into the next one, so smaller swerves are tried too.

![A queue in the left lane: a smaller swerve passes between the queue and the parked car, started 1.4 m earlier](../Images/ManeuverTrees_severalGap.png)

Here, laying the zones of the single objects over each other gives a last moment that is up to 2.0 m too late. In random crowded scenes it was too late in 614 of 822 cases, mostly because another object stood where the swerve ends. For the car and the van of 4.1 it happens to be right.

## 4.3 An odd shape as many boxes

![A car standing at an angle, as one box and as eight: with eight, the last moment comes 3 m later](../Images/ManeuverTrees_severalBoxes.png)

Eight boxes follow the shape more closely than one, so the last moment comes 3 m later, and the simulated car still clears it.

## 4.4 How far to look

After the swerve, the car's new place on the road must be free for the distance it needs to stop: 61.6 m at 55 mph and 0.5 g (Sean's rule, counted from the end of the swerve; `LookAhead` changes it). When something further on blocks the whole road, the swerve must come early enough to stop in front of it. `FlagImpossible` says that an object in the lane cannot be passed at all: the car must brake.

## 4.5 How it was checked

At 55 mph, friction 0.75, 0.5 g, on a straight road and on curves of 250 m radius to the left and right:

| Check | Result |
|---|---|
| One object, against the function before the change | no difference in any output |
| 822 cases in random scenes of 2 to 6 objects: st5dof simulated again, with the car's real rectangle | never touches; smallest gap 2 cm |
| The same scenes, against a search over starts, periods and sizes: can it be passed at all? | the same answer in 1072 of 1075 cases; in 3, only the rule found a way past, since the search tries fewer swerves |
| The same: is there a later start? | in 55 of the 822, more than 0.5 m later, 1.4 m at most: the rule is early there, which is safe. More often the rule finds the later one, because the search tries fewer swerves |
| The three pictured scenes, four places in the lane, three roads | never touches; started 6 m later, it touches in 34 of 36 |

**Limits:** the simulated car was followed until 1 s after the swerve; after that it is taken to keep its place. One speed and one friction. All objects stand still. One zone of 40 places takes about 60 ms with two objects, against 7 ms with one.

# Part 5. Roads whose radius changes

Built: `RoadCurvature` may be rows of `[station curvature]`. Each swerve is then looked up at the mean curvature over its length, and 0.3 m is left free beside the car instead of 0.1 m (Sean, D308).

```matlab
road = [-35 0; 5 1/250];      % straight until station -35 m, 250 m radius from station 5 m
zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, linspace(-2.7,-1.4,40)', RoadCurvature=road);
```

## 5.1 The trial: which curvature to look up

The table holds curves of one radius. On a winding road the curvature changes during the swerve, so one value must be chosen to look up. Trial (55 mph, 0.5 g, swerves of 1.0, 1.4 and 1.8 s, five starting places per road): a look-ahead driver keeps the lane within 8 cm, the swerve is added to its steering, and st5dof is simulated.

Largest error of the looked-up path, m to the side:

| Road | Curvature at the start | **Mean over the swerve** | Largest over the swerve |
|---|---|---|---|
| One radius, 250 m | 0.02 | **0.02** | 0.02 |
| Straight to a left curve of 250 m, within 40 m | 0.19 | **0.19** | 0.31 |
| Left curve to straight, within 40 m | 0.17 | **0.14** | 0.17 |
| Straight to a right curve, within 40 m | 0.25 | **0.11** | 0.15 |
| Left curve to right curve, within 60 m | 0.35 | **0.11** | 0.19 |
| Right curve to left curve, within 60 m | 0.19 | **0.21** | 0.41 |
| Winding, 250 m radius at the bends, one wave in 150 m | 0.16 | **0.20** | 0.39 |

- **The mean is the best single choice:** never more than 0.21 m off. Blending point by point along the road (each point of the path from its own local curvature) was worse, up to 1.0 m.
- **In distance along the road,** the car reaches 1 m to the side up to 1.4 m later than the mean says, and up to 2.2 m earlier. Later is the unsafe side, so the outline needs a margin on such roads.
- **These changes are abrupt:** real roads usually ease into a curve more gently, which should make the errors smaller. Not tested.

## 5.2 How it was checked

The last moment for the 10 cm box and the parked car, at nine places along each of the seven roads above and from two places in the lane (252 cases). A look-ahead driver keeps the simulated car in its lane, then the swerve is added:

| | 0.3 m beside the car (built) | 0.1 m |
|---|---|---|
| Touches | never | never |
| Closest | 28 cm | 9 cm |
| Started 4 m later | touches in 19 of 252 | not run |
| Started 8 m later | touches in all 252 | not run |

- **What the wider margin costs:** on three of these roads, the swerve must start 1.5 to 3 m earlier. Since 0.1 m never touched either, 0.3 m may be more than is needed: Q387.
- **Limits:** one speed and friction. The road's curvature is measured along the center of the pavement and changes in at least 40 m. On such a road `Spans` gives only the first stretch of the zone.
- **Time:** about 20 ms for one place.

## Plan

1. ~~The sine swerves as a table, and the outline as a library function, each with a test.~~ 2026-12-23.
2. ~~The demo.~~ 2026-12-23; approved by Sean (D305).
3. ~~Several objects (Sean's shift rule, D284).~~ Built and tested 2026-12-23 (part 4), with a demo of its own, `script_demo_VD_severalObjects`; waits for Sean's second look (T010b).
4. ~~Winding roads.~~ Built and tested 2026-12-23 (part 5, D308); panel 7 of the several-objects demo.

## Tests for the user

- T010b, the several-objects demo, in `Documents/Claude/work_queue.md`. (T009 to T009c: the last-moment demo is approved, D305.)

## Open questions

- **Q387** (Claude, 2026-12-23): how much room beside the car on a road whose radius changes? A, recommended: keep 0.3 m, since only one speed and friction were tried. B: 0.1 m, as on other roads: it never touched in 252 cases, and the last moment comes 1.5 to 3 m later.

## Change log

- 2026-12-23 9:28 PM, Claude: part 5 is built (D308), with its check (5.2).
- 2026-12-23 9:15 PM, Claude: the free road is counted from the end of the swerve, as Sean's rule says; the function had counted from 1 s after it, which was too cautious. The numbers of 4.5 are from new runs. Q385 closed (A, a new short demo, D307) and Q386 (A, the mean curvature with a side margin of about 0.3 m, D308).
- 2026-12-23, Claude: part 5, the trial on winding roads (W159 stage 3).
- 2026-12-23, Claude: part 4, several objects (W159 stage 5).
- 2026-12-23 11:46 AM, Claude: section 3.6. Q384 (how far left: center line, own lane, or no limit) answered by Sean at 11:12 AM: "To the center line" (D300).
- 2026-12-23 10:30 AM, Claude: part 3, on Sean's requests of 10:18 and 10:22 AM. Q383 (which swerve: ends on the center line, or hard left only) is closed by Sean's sine swerve (D299).
- 2026-12-23, Claude: first version, on Sean's request of 7:09 AM (D298).

## Sources

- Sean's words: D283, D284, D296 to D301. The studies behind the table: `Documentation_VDClass_PathTrees.md`.
- `Project_VDClass\scratch\claudeRun_W159_method.m` (the flow chart and step pictures), `claudeRun_W159_lastSwerve.m` (all of part 2), `claudeRun_W159_sine.m`, `_keepOut.m`, `_tail.m`, `_howFarLeft.m` (part 3), `claudeRun_W159_multi.m`, `_multiPictures.m`, `_scenes.m` (part 4), `_winding.m`, `_windZone.m`, `_margin.m` (part 5).
