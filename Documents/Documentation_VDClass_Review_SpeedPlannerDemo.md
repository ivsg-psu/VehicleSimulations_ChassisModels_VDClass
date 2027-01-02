# Mock-up: planning a safe speed (W204)

## Review now

One new demo would replace two older demonstrations: an obstacle on the Penn State test track, and a path that crosses a boundary. Sean, please decide:

- **Q470: Should Claude build the demo as shown below?**
  - A (recommended): Yes, as shown: seven panels.
  - B: Yes, but shorter: leave out the bend (panels 1 and 2) and start with the obstacle.
  - C: Change it first; Sean says what.
- **Q471: Panels 5 and 6 use 20 m/s on the test track, as the older demonstration does. Clockwise braking is then 4.8 m longer. Which speed should the demo use?**
  - A (recommended): Keep 20 m/s. It is just below the limit in the turn there (20.2 m/s), so only the obstacle makes the car brake.
  - B: A higher speed. The car then also brakes for the turn itself, which is harder to follow.
- **Q472: The planner can report the wrong place where braking for an obstacle starts, if there is a bend before it (see "Found on the way"). What should Claude do?**
  - A (recommended): Correct the function, with a test, before the demo is built.
  - B: Leave the function, and let the demo find the place itself, as the older demonstration does.

All numbers come from the library's own planners. The car is a point that can use 90% of the friction (the planner's margin). In the drawings, the front bumper is at that point.

## Panel 1: the goal

![Left: a road from above with a bend of 50 m radius and a car. Right: the posted speed and the speed limit in the bend, along the road](../Images/DemoReview_SpeedPlanner_panel1.png)

> Panel 1 (goal): plan the fastest safe speed on a road. First a bend, then an obstacle, then a test track.
> The posted speed is 25 m/s. In the bend, friction (0.6) allows only 16.3 m/s: faster, and the car slides out.
> The plan keeps 10% of the friction in reserve. Where must the car start to brake?

Still, 3 seconds.

## Panel 2: the plan for the bend

![Top: the speed plan under the two limits, with the point where braking starts. Bottom: the share of the friction used for turning, braking and speeding up](../Images/DemoReview_SpeedPlanner_panel2.png)

> Panel 2: braking starts 42.5 m before the tightest part of the bend, while the road is still straight.
> Turning and braking share the friction: as turning takes more, less is left for braking.
> In the tightest part, turning takes all of it, so the speed is constant. Then the car speeds up again.

Moves: the car drives the road of panel 1, drawn small above the plots, and a dot moves along both plots. It plays once.

## Panel 3: an obstacle ahead

![Top: two cars on a straight road before an obstacle. Bottom: their speeds; one stops, one hits the obstacle](../Images/DemoReview_SpeedPlanner_panel3.png)

> Panel 3: an obstacle blocks a straight road. The car comes at 20 m/s, and the friction is 0.6.
> Black, the plan: braking starts 37.7 m before the obstacle, and the car just stops.
> Pink: braking starts only 25 m before. The car hits the obstacle at 11.6 m/s, more than half its speed.

Moves: both cars drive to the obstacle, and their speeds are drawn as they go. It plays once.

## Panel 4: less friction

![Left: speed against distance from the obstacle for five values of friction. Right: braking distance against friction, from the planner and by hand](../Images/DemoReview_SpeedPlanner_panel4.png)

> Panel 4: the same obstacle with other friction, still from 20 m/s.
> Friction 1.0 needs 22.6 m, 0.6 needs 37.7 m, and 0.2 needs 113.2 m.
> A third of the friction takes three times the distance. Gray: by hand, speed^2 / (2 x 0.9 x friction x 9.81).

Still, 3 seconds.

## Panel 5: the test track

![Left: the Penn State test track from above with an obstacle. Right: the same place, larger, with the braking distance in each direction](../Images/DemoReview_SpeedPlanner_panel5.png)

> Panel 5: the Penn State test track, mapped, with an obstacle where a turn begins or ends.
> Both cars come at 20 m/s, with friction 0.6. The colors show where each one brakes.
> Counter-clockwise it takes 38.9 m, and clockwise 43.7 m: 12% more, for the same obstacle.

Moves: the two cars come to the obstacle, one from each side. It plays once. (They are two separate drives, drawn together.)

## Panel 6: friction for turning, friction for braking

![Three plots against distance from the obstacle: speed, the share of friction for turning, and the share for braking, in both directions and on a straight road](../Images/DemoReview_SpeedPlanner_panel6.png)

> Panel 6: why clockwise takes longer. Its turn is tighter, so turning uses up to 67% of the friction while it brakes.
> That leaves only 74% for braking there: the squares of the two shares add up to 1, not the shares.
> Counter-clockwise, turning uses at most 33%, which leaves 94%. That is almost a straight road (black).

Still, 3 seconds.

## Panel 7: main points

![Bars of the braking distance from 20 m/s: straight road with friction 1.0, 0.6 and 0.2, and the test track in both directions](../Images/DemoReview_SpeedPlanner_panel7.png)

> Panel 7 (main points): 1. Friction limits the speed in a bend, so braking starts before the bend (panel 2).
> 2. Braking too late means a hit, not a near miss (panel 3). A third of the friction: three times the distance (panel 4).
> 3. Turning takes friction from braking, so braking in a turn must start earlier (panels 5 and 6).

Still, 3 seconds.

## The two planners in the library

This demo uses `fcn_VD_computeSpeedProfile`, which takes a road's curvature, friction that may change along the road, and grade; `fcn_VD_computePredictiveSafetySpeedProfile` adds the obstacle to it. `fcn_VD_planSpeedFrictionLimited`, used by the campus drive demo, instead takes a path from a map, rounds its corners, and also limits how fast the car speeds up to its engine's power, but it has one friction value and no grade.

On the road of panel 1 both plan 16.3 m/s in the bend, and braking starts within 0.5 m of the same place. After the bend, the one with the engine is back at 25 m/s 14 m later.

## Design choices

- **A bend with spirals.** The curvature rises over 30 m, as on a real road. The planner then has to brake and turn at once, which panel 2 shows and panel 6 needs.
- **The same friction, 0.6, and the same speed, 20 m/s,** in panels 3, 5 and 6, so their distances can be compared. They are the values of the older test track demonstration.
- **The older boundary demonstration used 5 m/s,** and braking distances of 1.4 to 7 m. At 20 m/s the effect of friction is easier to see.
- **Colors:** black is always the plan on a straight road or the bend with friction 0.6; purple is turning; brown is the obstacle; blue and orange are the two directions.
- **A late driver** is new (pink, panel 3). The older demonstrations did not show it; the planner already computed it.

For the explanation page, not for the demo: the car is a point, with one friction circle for all tires, no load transfer, and no delay before the brakes act. The plan speeds up as hard as the friction allows, without an engine. In panel 1 the small car is drawn to scale.

## Found on the way

- **The place where braking starts can be wrong.** `fcn_VD_computePredictiveSafetySpeedProfile` reports the first place where the plan brakes for anything. On the road of panel 1, from 25 m/s and with an obstacle 300 m along, it says braking starts 212.2 m before the obstacle. That is the braking for the bend. Braking for the obstacle starts 58.9 m before it. The speed plan itself is right, and so are all the numbers on this page (Q472).

## What was checked, and how

| Check | Against | Result |
|---|---|---|
| Speed in the bend | by hand, sqrt(0.9 x 0.6 x 9.81 x 50) = 16.28 m/s | 16.28 m/s |
| Braking distance, five friction values | by hand, 22.65 to 113.26 m | up to 0.06 m shorter (the steps are 0.1 m) |
| Speed at the obstacle when braking 25 m before | by hand, 11.63 m/s | 11.63 m/s |
| Test track, both directions | the older demonstration, run today | the same: 38.9 and 43.7 m, 33.1% and 67.3% |
| Friction used in the bend and on the track | the limit, worked out from the slope of the planned speed | at most 100.03% |

Not checked:

- **No measured data:** nothing here was compared with a real car on the test track.
- **The map of the track** was taken as it is. Its curvature is smoothed by the planner, and no one has compared it with a survey.
- **The movements** are described, not made. How long they take is not known yet.

## Change log

- 2027-01-01 9:50 PM, Claude: first mock-up (scratch `claudeRun_W204_calc.m` and `claudeRun_W204_mock.m`)
