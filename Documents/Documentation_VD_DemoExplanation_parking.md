# Demo: park with one turn, or drive through an intersection

*`DemoScripts/script_demo_VD_parking.m` (menu: "Steering controller example 6: park with one turn, or drive through an intersection"); it shows `fcn_VD_parkingCalcEntryArcExitPaths`, with its option to back up, and the other functions in `Functions/Parking/`; the car is steered by `fcn_VD_controllerDriverPath` (W198). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design.*

**Status:** 2027-01-01, Sean Brennan (drafted with Claude). Built after Sean's review of a mock-up, and approved on 2027-01-01 (T049, D392).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_parking
```
To open it at a panel, give its number:
```matlab
demoStartPanel = 7; script_demo_VD_parking
```
Each animation plays once, and a still panel stays 3 seconds. To read a panel in detail, pause (space bar).

## Panel by panel
Units: distances in m, speeds in m/s, times in s and angles in degrees (deg), as in the figure. The car is the 2013 Prius, drawn to scale. Every path is that of the middle of its rear axle.

### Panel 1: the goal
![A car in an aisle, and a row of parking spots with one empty spot](../Images/DemoExplanation_parking_panel1.png)

### Panel 2: one standard turn
![Left: the car on the standard turn, and the corner where the lines before and after the turn cross. Right: the distance from the start of the turn to the corner, against the change of heading](../Images/DemoExplanation_parking_panel2.png)

Notice the red dot: the corner moves away faster and faster as the car turns.

The front wheels are held at 20 deg. Most vehicles can steer to about 25 deg at the road wheels. To track a path, the steering must not already be at its stop, so 5 deg are left over for the controller (Sean Brennan, Q466). In panel 6 the controller uses up to 21 deg.

### Panel 3: the path into one spot
![The start line and the line through the spot cross at a corner; the path has an approach, a turn and an exit](../Images/DemoExplanation_parking_panel3.png)

### Panel 4: any place, any direction, left or right
![Left: three cars and spots at different places and directions. Right: the same paths, seen from the car's start](../Images/DemoExplanation_parking_panel4.png)

### Panel 5: which spots one turn can reach, without and with backing up
![The areas reached forward (green), by backing up before the turn (blue) and by backing up after the turn (yellow), for spots at 90 and at 45 deg](../Images/DemoExplanation_parking_panel5.png)

Backing up is a negative distance: a negative approach, or a negative exit. In the white area above the start line, the car must back up both before and after the turn.

### Panel 6: a controller drives the path, and its swept area is checked
![The car has driven into the spot; the area its body swept, and the closest distance to a parked car](../Images/DemoExplanation_parking_panel6.png)

Notice where the car comes closest to a parked car: the front corner on the outside of the turn swings wide, just before the car is straight.

### Panel 7: how wide must the aisle be?
![Left: the car parked at 45 deg, the aisle it needs, and its closest distance to a parked car. Right: both numbers for spots at 90, 60 and 45 deg](../Images/DemoExplanation_parking_panel7.png)

- **Aisle width the car needs:** from the line where the spots begin to the far edge of the swept area.
- **Closest distance to a parked car:** the shortest line between the swept area and any parked car.

### Panel 8: the same paths through an intersection
![Six ways through a T-intersection, each with the area the car's body sweeps](../Images/DemoExplanation_parking_panel8.png)

The start and the goal are now lanes. Cars drive on the right. Each swept area stays in its own lane before and after the roads cross.

### Panel 9: main points
![Five main points with their numbers](../Images/DemoExplanation_parking_panel9.png)

## The idea
A turn of a given angle starts as far before the corner as it ends after it. That distance is the radius times the tangent of half the angle. What is left on each side is the approach and the exit.

As a student would type it:
```matlab
[turnPath, tDistances, uDistances] = fcn_VD_parkingFillStandardParkingTurnPath(-1);
startPose = [0 0 0];              % X in m, Y in m, heading in rad, of the middle of the rear axle
goalPose  = [4 10 pi/2];          % too near ahead to reach without backing up
allowBackingUp = true;            % false, or left out: such a goal is an error
[approach, turn, exitPath, approachDistance, turnAngle, exitDistance] = ...
    fcn_VD_parkingCalcEntryArcExitPaths(turnPath, tDistances, uDistances, startPose, goalPose, allowBackingUp, 1);
```
The last input is always the figure number. Here `approachDistance` is -3.4 m: the car backs up first.

## How it was checked

| Check | By hand or reference | Result |
|---|---|---|
| Radius of the turn | wheelbase/tan(20 deg) = 7.418 m | 7.418 m |
| The areas of panel 5, at 4000 random goals | the function's own approach and exit | all agree |
| Closest distance, 90 deg, no exit (panel 7) | 0.24 m | 0.24 m |
| Distance to the edge of the lane, right turn (panel 8) | 0.20 m | 0.20 m |
| The body used for the swept area | the library's drawing of the car | the same corners |

**What is not verified:**
- No measured drive and no real parking lot were compared.
- The body is a rectangle without mirrors. Rounded bumpers would come less close, mirrors closer.
- In panels 7 and 8 the car is on its planned path exactly. Panel 6 shows how far a controller is from it: up to 3.2 cm.

## Design questions and choices
1. **Why the swept area, and not parked cars made larger?** The demo of the last-moment swerve grows the obstacle by the car's size, and then treats the car as a point. Here the car's heading changes a lot, so every parked car would have to grow by about half a car's length to be safe. That is far too careful for parking (Sean Brennan, Q465). The swept area is the ground the body really covers. The functions in `Functions/Parking/` do not check it; the demo does.
2. **Why must the car stay 0.5 m from the spots in panel 7?** So that it has room to drive along the aisle. Without this rule, spots at 45 deg would seem to need less aisle than the car is wide. It sets the narrowest aisle at 45 deg, 2.3 m. There the closest distance is already 0.64 m.
3. **Why does the 90 deg curve start flat?** With an exit shorter than about 0.9 m, the front corner swings widest right beside the parked car, whatever the aisle. With a longer exit it swings widest in the aisle, before it reaches the parked car.
4. **Why lanes of 3.66 m and curbs of 6 m radius?** 12 feet is a common lane width. With these lanes the standard turn just fits: the front corner passes 0.20 m from the edge of its lane. The curb radius was chosen for this demo.
5. **Why a look-ahead of 1.5 m?** A short one keeps the car near the path. The controller's gain is the one with which a car on a circle has no sideways error.

**This is the demo's weakest point:** the swept area is worked out in the demo script, not in a library function with its own test.

**Left out on purpose:** paths with several turns, such as parallel parking.

## Try this
- Set `goalPose = [9 8 90];`: how long are the approach and the exit now?
- Set `laneWidth = 3.3;`: how much room is left at the edge of the lanes in panel 8?
- Set `lookAheadDistance = 3;`: how far from the path is the car in panel 6?

A changed setting makes the demo compute its results again, about 10 s, and rewrites `Data/demoData_parking.mat`. Set it back afterward.

## Where it is tested
Backing up and the path: `script_test_fcn_VD_parkingCalcEntryArcExitPaths`, DEMO case 10004 and BUG cases 90001 to 90005. The spot: `script_test_fcn_VD_parkingPlotParkingSpot`, BUG cases 90001 to 90004.

## Tests for the user
(none)

## Open questions
(none)

## Change log
- 2027-01-01, Claude: built (W198), from the mock-up (`Documentation_VDClass_Review_ParkingDemo.md`) and Sean's review of it. New since then: backing up in panel 5, panel 7 as an animation, and the intersection in panel 8.
