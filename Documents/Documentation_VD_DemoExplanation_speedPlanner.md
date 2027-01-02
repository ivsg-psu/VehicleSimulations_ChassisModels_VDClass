# Demo: plan a safe speed: a bend, an obstacle, and a test track

*`DemoScripts/script_demo_VD_speedPlanner.m` (menu: "Plan a safe speed: a bend, an obstacle, and a test track"); it shows the speed planner `fcn_VD_computeSpeedProfile` and, with an obstacle, `fcn_VD_computePredictiveSafetySpeedProfile` (W204). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design.*

**Status:** 2027-01-01, Sean Brennan (drafted with Claude). Built after a mock-up, which Sean approved; the demo is approved too (T047, D393).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_speedPlanner
```
To open it at a panel, give its number:
```matlab
demoStartPanel = 5; script_demo_VD_speedPlanner
```
Each animation plays once, and a still panel stays 3 seconds: about half a minute in all. To read a panel in detail, pause (space bar).

## Panel by panel
Units: speeds in m/s and distances in m, as in the figure.

### Panel 1: the goal
![Left: a road from above with a bend of 50 m radius and a car. Right: the posted speed and the speed limit in the bend, along the road](../Images/DemoExplanation_speedPlanner_panel1.png)

The limit in the bend is the speed at which turning alone uses all the friction that the plan may use.

### Panel 2: the plan for the bend
![The car in the bend, the plan under the two limits, and the share of the friction for turning, braking and speeding up](../Images/DemoExplanation_speedPlanner_panel2.png)

Notice that the red curve falls as the purple one rises. The car still brakes while it begins to turn, but less and less.

### Panel 3: an obstacle ahead
![Two roads with a car and an obstacle each, and the speeds of both cars](../Images/DemoExplanation_speedPlanner_panel3.png)

Notice how much speed is lost in the last meters. Braking 12.7 m too late leaves more than half of the speed.

### Panel 4: other friction
![Left: speed against distance from the obstacle for five values of friction. Right: braking distance against friction, from the planner and by hand](../Images/DemoExplanation_speedPlanner_panel4.png)

### Panel 5: the test track, in both directions
![The track from above, the place of the obstacle with a car from each side, and the two braking distances as bars](../Images/DemoExplanation_speedPlanner_panel5.png)

The difference, 4.8 m, is about the length of the car. It is hard to see on the map, so the bars under it show the two distances side by side.

### Panel 6: friction for turning, friction for braking
![Speed, the share of the friction for turning, and the share for braking, in both directions and on a straight road](../Images/DemoExplanation_speedPlanner_panel6.png)

Notice that the curves meet near the obstacle: a slow car needs hardly any friction to turn.

### Panel 7: main points
![Bars of the braking distance from 20 m/s: straight road with friction 1.0, 0.6 and 0.2, and the test track in both directions](../Images/DemoExplanation_speedPlanner_panel7.png)

## The idea
The plan is made in three steps, after Gao's dissertation:
1. **The limit at each place.** Turning at speed U on a curve of radius R takes an acceleration of U^2/R. It may not be more than 0.9 x friction x 9.81 m/s^2.
2. **Forward and backward.** From the start, the car speeds up as hard as the friction left over allows. From the end, the same is done backward, which gives the braking.
3. **The plan** is the lowest of these at each place.

Turning and braking share the friction as the two sides of a right triangle do: turning^2 + braking^2 is at most 1. An obstacle is a place where the speed must be 0.

As a student would type it:
```matlab
predictedPath = [0 0; 80 0];                              % [X Y], m: straight ahead
obstacle = [60 -2; 60 2];                                 % [X Y], m: a wall across the road
settings = struct('U_posted', 20, 'U_initial', 20, 'U_terminal', 0, 'lambda', 0.9, 'g', 9.81);
[speed, road, ~, ~, brakingStart, brakingDistance] = ...
    fcn_VD_computePredictiveSafetySpeedProfile(predictedPath, obstacle, 0.6, settings, 0.1, 1);
```

## The two planners in the library
This demo uses `fcn_VD_computeSpeedProfile`, which takes a road's curvature, friction that may change along the road, and grade; `fcn_VD_computePredictiveSafetySpeedProfile` adds the obstacle to it. `fcn_VD_planSpeedFrictionLimited`, used by the campus drive demo, instead takes a path from a map, rounds its corners, and also limits how fast the car speeds up to its engine's power, but it has one friction value and no grade.

On the road of panel 1 both plan 16.3 m/s in the bend, and braking starts within 0.5 m of the same place. After the bend, the one with the engine is back at 25 m/s 14 m later.

## How the numbers were checked

| Check | By hand or reference | Result |
|---|---|---|
| Speed in the bend | sqrt(0.9 x 0.6 x 9.81 x 50) = 16.27 m/s | 16.27 m/s |
| Braking distance, five friction values | 22.65 to 113.26 m | up to 0.06 m shorter (the steps are 0.1 m) |
| Speed at the obstacle when braking 25 m before | 11.62 m/s | 11.62 m/s |
| Test track, both directions | the older demonstration: 38.9 and 43.7 m, turning up to 33.1% and 67.3% | the same |
| Friction used in the bend and on the track | the limit, worked out from the slope of the planned speed | at most 100.03% |

**What is not verified:**
- No measured data: nothing was compared with a real car on the test track.
- The map of the track is taken as it is. The planner smooths its curvature, and that was not compared with a survey.

## Design questions and choices
1. **Why spirals into and out of the bend?** The curvature rises over 30 m, as on a real road. The planner then has to brake and turn at once, which panel 2 shows and panel 6 needs.
2. **Why 20 m/s on the track?** Sean's choice, and the older demonstration's. The limit in the turn there is 20.2 m/s, so only the obstacle makes the car brake. At a higher speed it would also brake for the turn. **This is the demo's weakest point:** the difference between the directions is only 4.8 m.
3. **Why the same friction and speed in panels 3, 5 and 6?** So that their distances can be compared: 37.7 m on a straight road, 38.9 m and 43.7 m on the track.
4. **Why a car that brakes too late?** It shows what the distance is for. The planner computes that drive as well.
5. **Which point of the car is the plan for?** The planner moves a point. The drawings put the front bumper there, so a car that stops in time stops just before the obstacle.

**Left out on purpose:** the car is a point, with one friction circle for all tires, no load transfer, and no time between seeing the obstacle and braking. After the bend the plan speeds up as hard as the friction allows, without asking whether the engine can.

**Where it comes from:** it replaces two demonstrations by Jaime Rodriguez (2026-07-10 and 2026-07-18): a path that crosses a boundary, at 5 m/s, and an obstacle on the test track.

## Try this
- Set `lateDistance = 35;`: how fast is the car when it hits the obstacle, only 2.7 m too late?
- Set `bendRadius = 100;`: where does braking start now?
- Set `friction = 0.8;`: how much longer does clockwise take then?

## Where it is tested
The planners: `script_test_fcn_VD_computeSpeedProfile`, with Gao's oval road as TEST case 20004, and `script_test_fcn_VD_computePredictiveSafetySpeedProfile`, with a bend before the obstacle as BUG case 90001.

## Tests for the user
(none)

## Open questions
(none)

## Change log
- 2027-01-01 10:32 PM, Sean: "Looks good. Let's build it." Built by Claude (W204) from the mock-up, `Documentation_VDClass_Review_SpeedPlannerDemo.md`. New since then: the cars move, each drive of panel 3 has a road of its own, and the braking distances of panel 5 are also shown as bars.
