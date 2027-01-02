# Mock-up: parking with one turn (W198)

## Review now

**Nothing to review here any more.** The demo is built, as `DemoScripts/script_demo_VD_parking.m`, with Sean's changes. Its page, `Documentation_VD_DemoExplanation_parking.md`, replaces this one. The mock-up below is kept as the record of how it came about. Its numbers are from before the parking spot's width was corrected. Sean's answers to Q464, Q465 and Q466 are in the change log.

This mock-up shows a new demo of the library's parking functions. They find a path of three parts into a spot: straight (approach), one turn, straight (exit). Sean judges the story, panel by panel, and answers three questions:

1. **Q464: Should the car drive the path in the demo (panel 6)?**
   - **A (recommended):** yes, with the library's kinematic car and its steering controller. It makes the demo fit the steering controller series.
   - **B:** no. The car slides along the planned path, and the demo is about the path only.
2. **Q465: The parking functions do not look at the car's body or at parked cars. What should be done with the check of panel 6?**
   - **A (recommended):** the check stays inside the demo for now. The functions stay as they are.
   - **B:** it becomes a library function with its own test script, so that the other repo can use it too.
   - **C:** leave it out. Panel 6 shows only the drive.
3. **Q466: The standard turn has 20 deg of steering, a radius of 7.4 m at the rear axle. Should the library offer tighter turns?**
   - **A (recommended):** no. The demo shows the turn the library has.
   - **B:** yes. The function that makes the turn gets the steering angle as an input, and the demo compares two turns.

Every path comes from the library's own functions, for the 2013 Prius. Every path is that of the middle of the rear axle. Panels 2, 5 and 6 would move; the others stand still for 3 s. Each sequence plays once.

## 1. Goal

![A car in an aisle, and a row of parking spots with one empty spot](../Images/DemoReview_Parking_panel1.png)

> Panel 1 (goal): A car is in the aisle of a parking lot, and one spot is empty.
> Find a path into the spot that the car can drive slowly, forward, with one turn.

Still.

## 2. One standard turn

![Left: the car at four headings along the standard turn. Right: the distance from the start of the turn to the corner, against the change of heading](../Images/DemoReview_Parking_panel2.png)

> Panel 2: One turn serves for every spot: front wheels held at 20 deg, rear axle on a circle of 7.4 m radius.
> Right: the lines along the car before and after the turn cross at a corner. The more the car must turn,
> the farther before the corner it must start: 3.1 m for 45 deg, 7.4 m for 90 deg, 17.9 m for 135 deg.

Moves: the car drives around the turn, and a point runs along the curve on the right.

## 3. The path into one spot

![The start line and the line through the spot cross at a corner; the path has an approach, a turn and an exit](../Images/DemoReview_Parking_panel3.png)

> Panel 3: The line ahead of the car and the line through the spot cross at the corner, 12 m ahead of the car.
> A turn of 90 deg starts 7.4 m before the corner, so the approach is 12.0 - 7.4 = 4.6 m.
> The turn ends 7.4 m after the corner, and the spot is 10 m after it, so the exit is 2.6 m.

Still.

## 4. Any place, any direction, left or right

![Left: three cars and spots at different places and directions. Right: the same paths, seen from the car's start](../Images/DemoReview_Parking_panel4.png)

> Panel 4: Three cars, each with its own spot. Seen from the car (right), paths 1 and 2 are the same path.
> Path 3 is its mirror image, a turn to the right.
> So one turn is enough: all three have an approach of 4.6 m and an exit of 2.6 m.

Still.

## 5. Which spots one turn can reach

![Green: places of the rear axle that one turn can reach; red: places it cannot, for spots at 90 and at 45 deg](../Images/DemoReview_Parking_panel5.png)

> Panel 5: Green: where the rear axle can end with one turn. Red: where it cannot.
> Spots at 90 deg must be at least 7.4 m ahead of the rear axle, and 7.4 m to the side.
> Spots at 45 deg can be much nearer to the side: 2.2 m is enough.

Moves: three goals, one after another, in each plot. The path is drawn for the one that can be reached.

## 6. The car drives the path, past the parked cars

![Left: the car drives into the spot, with the area its body covers. Right: the smallest gap to a parked car against the width of aisle the car uses, for spots at 90, 60 and 45 deg](../Images/DemoReview_Parking_panel6.png)

> Panel 6: Left: a steering controller drives the car at 1 m/s. It stays within 4 cm of the path, and its body
> (light blue) passes the parked cars with a gap of 0.46 m.
> Right: for a gap of 0.5 m, spots at 90 deg need 9.8 m of aisle, at 60 deg 3.8 m, and at 45 deg 2.0 m.

Moves: the car drives, and its body leaves the light blue area behind. The drive takes 18.8 s, so it would play faster than real time.

## 7. Main points

> Panel 7 (main points):
> 1. A path into a spot has three parts: approach, turn and exit (panel 3).
> 2. One standard turn serves for every place and direction, to the left and to the right (panels 2 and 4).
> 3. Some spots are too near for one turn. Spots at 45 deg can be much nearer than spots at 90 deg (panel 5).
> 4. The body needs more room than the path. Angled spots need much less aisle (panel 6).

Still, over the picture of panel 6.

## Design questions and choices

- **Order:** the old script about rotated cases became panel 4, which shows that place and direction do not matter. In the two scripts for dragging with the mouse, a drag does not work out a new path. Their idea, moving the goal and watching the path, is panel 5 without the mouse.
- **The car stands in the middle of its spot.** The library's drawing puts the front line 0.5 m ahead of the front axle, and the nose of this car reaches 0.92 m ahead of it. So the mock-up moves the drawn spot 0.93 m ahead.
- **The controller works at the rear axle,** since the path is that of the rear axle. It is the library's `lookAheadP`, looking 1.5 m ahead. Its gain, 2.4 rad/m, is chosen by a formula so that the car needs no error to stay on a circle.
- **The "aisle the car uses"** runs from the far edge of the area the body covers to the nearest end of a spot line. Each curve is for exits from 0 to 4 m. The spots to each side, two on the left and two on the right, hold the same car.
- **The steering jumps** from 0 to 20 deg where the planned turn starts, as if the wheels were turned at a standstill. The controller steers by the path ahead instead, and its largest distance from the path is 3.2 cm.
- **The turn is not the car's tightest.** The parameter file lists a minimum turn radius of 5.5 m, but does not say for which point of the car. This is the reason for Q466.
- **Only forward parking with one turn.** The functions have no backing up and no path of several turns, so the demo does not speak of them.

## What was checked, and how

| Check | Expected | Result |
|---|---|---|
| Radius of the standard turn | wheelbase/tan(20 deg) = 7.418 m | 7.418 m |
| Distance to the corner, 45, 90 and 135 deg | radius times tan(half the angle): 3.073, 7.418, 17.909 m | the same |
| End of the path in panel 3 | the spot | 0.01 mm apart |
| Approach and exit of the three paths in panel 4 | the same | 4.5818 m and 2.5818 m, all three |
| Nearest spots in panel 5, 90 deg | 7.42 m ahead and to the side | 7.50 m and 7.50 m, on a grid of 0.25 m |
| Nearest spots in panel 5, 45 deg | 2.17 m to the side | 2.25 m, on the same grid |
| The body's gap in panel 6, 90 deg, no exit | 0.29 m, by hand | 0.29 m |

**To correct when it is built:** in panel 6, the 45 deg curve starts at an aisle of 1.1 m, but the car itself is 1.75 m wide. So the car must be drawn with room to drive along the aisle, and the curves must start at the car's width. The 2.0 m for 45 deg leaves only 0.25 m beside the car; a real aisle needs more.

What was not checked:

- **The area covered by the body and the gaps** come from the mock-up's script, not from a library function. Only one point was checked by hand.
- **The spots are 5 cm too wide:** the library's drawing uses 2.80 m for 9 ft, which is 2.74 m. With the right width, the gap checked by hand would be 5 cm smaller: 0.24 m. The other gaps were not worked out again.
- **No real parking lot and no measured drive** were compared. Mirrors are not part of the body drawn.
- **The speed of the demo on screen** is not known until it is built.

## Open questions

- None. Q464, Q465 and Q466 are answered: see the change log.

## Change log

- 2027-01-01, Claude: built, with the changes below
- 2027-01-01 10:28 PM, Sean's answers and review:
  - **Q464** (should the car drive the path in the demo?): A, yes.
  - **Q465** (the functions do not check whether the area swept by the car's outline hits objects around it; what should be done?): A, "the demo should check for this swept-area collision". Growing the objects by the car's size would be too careful for parking, as the car's heading changes a lot: "swept-area tests are a good approach".
  - **Q466** (should the library offer tighter turns?): none added. "Most vehicles can steer up to about 25 degrees of road wheel angle. The planned radii were kept at 20 degrees because, to track a trajectory, the steering system cannot be up against a limit stop."
  - **Panel 5:** show also what backing up reaches, before the turn and after it. Backing up becomes an optional input of the function.
  - **Panel 6:** the right plot was not clear. Build it up in an animation, one angle after another, each in its own color.
  - **New panel:** the same maneuvers at a low-speed intersection, for example a T-intersection.
- 2027-01-01, Claude: first mock-up (scratch `claudeRun_W198_mock.m`)
