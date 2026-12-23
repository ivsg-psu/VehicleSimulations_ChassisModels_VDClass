# Maneuver trees: fast paths on any curve, and the last moment to swerve

*Words: a **maneuver tree** is the set of paths a car can follow in the next few seconds, one per steering command. The **template** is the tree of a car going straight. A **correction** is how far one point of one path moves when the car is already in a turn. **Station S** is the distance along the road, **transverse T** the distance to the left of the pavement's centre. The **CG** is the car's centre of gravity, the point whose path is drawn.*

**Status:** 2026-12-23, Claude. Part 1 (the method) is BUILT and tested. Part 2 (the obstacle) is a TRIAL in scratch, not library code. Together they are the draft story of a demo (D298).

## Review now

- **(Claude to user)** The flow chart (1.2), the step pictures (1.3), the obstacle trial (part 2), and Q383 below.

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
2. **One maneuver instead of a tree.** The box is on the right side of the pavement and the recovery is always to the left, toward the centre. So only the leftmost path matters: the last one that still clears the box.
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

When it clears the small box, the car points 0.165 rad (9 degrees) to the left, and it will cross the whole pavement. A real recovery steers back and ends along the road. One was tried, on a straight road: hard left, then hard right, ending on the pavement's centre (1.8 m to the left), pointing along the road:

| Object width | Hard left only | Ends on the centre line |
|---|---|---|
| 0.1 m | 20.6 m | 21.5 m |
| 0.5 m | 23.7 m | 26.6 m |
| 0.8 m | 25.7 m | 32.2 m |

*(length of the swerve, CG to the grown box)*

For the small box the two nearly agree. For wider objects, hard left gives an answer that is too late: 6.5 m at 0.8 m. An object wider than about 0.98 m cannot be passed at all by a swerve that ends on the centre line; the car would have to end further left, or stop.

**Not covered:** speeds other than 55 mph, traffic coming the other way, the driver's reaction time, braking during the swerve, and a car that is not in the middle of its lane.

## Plan

1. Q383, then the recovery as the maneuver in the turn table.
2. The obstacle part as a library function with its test.
3. The demo: part 1's six steps as panels, then the obstacle.

## Tests for the user

(none yet; the demo's panels will be the first)

## Open questions

- **Q383.** Which swerve decides the last moment? **A** *Recommended*: one that ends on the pavement's centre line, pointing along the road (a true recovery; earlier for wide objects). **B**: hard left only (simpler; right for small objects, up to 6.5 m too late at 0.8 m width).

## Change log

- 2026-12-23, Claude: first version, on Sean's request of 7:09 AM (D298).

## Sources

- Sean's words: D283, D284, D296 to D298. The studies behind the table: `Documentation_VDClass_PathTrees.md`.
- `Project_VDClass\scratch\claudeRun_W159_method.m` (the flow chart and step pictures), `claudeRun_W159_lastSwerve.m` (all of part 2).
