# Demo explanation: from a map to a drive across campus (menu item "osmRouteDrive")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_osmRouteDrive.m` (W096). The details of each step are in the header of the function that does it (section 4 lists them).*

**Status:** DRAFT, 2026-12-12, Sean Brennan (drafted with Claude, W096). The figures were drawn by the same functions the demo calls.

## Review now
- **(Claude to user)** Nothing to decide.

## 1. What it is for

**The question the demo answers** (Sean, 2026-12-11): can a map give a vehicle a path to follow, from the Reber Building to the Berkey Creamery, and how fast could the 7-degree-of-freedom model (dt7dof) drive it?

It takes about 1 minute; most of that is the drive, played live twice at 3 times real time. The map pictures need the internet; without it, the route and the drive are drawn on a blank background. This is a simulation only: the posted limit is 15 mph all the way, and the speed panel shows it.

## 2. What to notice, window by window

The demo opens three windows. Put them where you like: running the demo again draws in the same windows and does not move them.

### 2.1 Window "OSM route"

![The route from Reber to the Creamery over the campus roads, colored by speed limit](../Images/DemoExplanation_OSMRouteDrive_speedLimits.png)

1. The route is 1,476 m: North Burrowes Road, then Curtin Road. It is the shortest route a car may drive: one-way streets and roads closed to cars are respected.
2. A building's middle is not on a road, so each end moves to the nearest road point: 30 m from Reber, 31 m from the Creamery.
3. The colors are the speed limits written in the map itself.

### 2.2 Window "Speed plan, limited by the tires"

![Planned speed along the route, with the cornering limit](../Images/DemoExplanation_OSMRouteDrive_speedPlan.png)

"As fast as possible" means using the tires' grip fully, but never more than there is.

1. **The dotted grey line is the cornering limit.** In a curve of curvature κ the sideways acceleration is U²κ, and it may not pass the grip. On a straight there is no limit, so the line leaves the plot.
2. **The blue line is the plan.** It touches the grey line only in the curves. Between them it climbs, then falls early: grip used for cornering is not left for braking, so braking must be finished before the curve.
3. **The climbs flatten out at high speed.** There the engine's power is the limit, not the tires.
4. The plan takes 53 s, with a top speed of 100 mph.

### 2.3 Window "Path following": the drive, three ways at once

![The drive on the whole route, under a camera that follows the car, and as speed against distance](../Images/DemoExplanation_OSMRouteDrive_driveRedGreen.gif)

The car moves through all three views together, first in red (slow) to green (fast), then again in blue to white. Closing the window stops it.

- **Top left:** the whole route. The light labels (200 m, 400 m, ...) are distances along it, the same marks as on the bottom panel's axis.
- **Top right:** the camera follows the car, over a satellite picture.
- **Bottom:** the car's speed (colored) against the plan (grey), the cornering limit (dotted) and the posted limit (dashed).

What to notice:

1. dt7dof drives the route in 59 s, to a full stop. At the posted limit it would take 220 s.
2. The car (colored) stays a little under the plan (grey), with a top speed of 91 mph. The speed controller looks 1 s ahead and takes the lowest planned speed it sees, so it eases off early.
3. It stays within about 1 m of the path. Its total acceleration peaks at 7.2 m/s², just under the grip (7.4 m/s²).
4. Under the camera, the car is drawn to scale in a view 44 m wide, with its front wheels turned by the steering. The most steering is 5.6°, 35 s into the drive.
5. The car can look off the road's center there: the map's line and the satellite picture do not line up exactly.

To play it slower or faster, or in one color scheme only, change `playSpeed` and `colorSchemes` in the demo's settings. To save the two animations as GIF files too (about 2 minutes more), name a folder before running it:

```matlab
gifFolder = tempdir;
script_demo_VD_osmRouteDrive
```

**What to take away:** an ordinary map is enough to give a vehicle model a path and its speed limits. Once the path has curves, how fast it can be driven is decided by the tires in the curves, and by the braking before them.

## 3. Design questions and choices

1. **Why this route?** Sean's choice: students know both buildings, and the route has long straights and three real curves.
2. **Why is the map file saved in the repo?** So that everyone in a class works from the same data (D129). It is one extract of the campus, never edited.
3. **Why are the corners rounded?** A map route is straight pieces joined at corners, and no car can turn a corner of zero radius. Smoothing over 25 m turns them into curves; the path moves by at most 0.5 m.
4. **Why 85 % of the grip?** A plan that uses all of it leaves nothing for the controllers' errors. Friction is 0.75, a dry road.
5. **Why look 15 m ahead, with a gain of 0.08 rad per m?** The best of 12 settings tried. The softest one tried (10 m, 0.02) spun the car out.
6. **Why red to green?** Sean's choice: red is slow, green is fast. Red against green is hard to tell apart for some viewers, so the speed panel and the colorbar give the numbers too, and the drive is played again in one blue hue, dark (slow) to light (fast):

   ![The same drive in blue to white](../Images/DemoExplanation_OSMRouteDrive_driveBlue.gif)

7. **Why three views in one window?** On the whole route the car is a dot; the camera that follows it shows the car, its steering and the road, but not where that road is; the speed panel shows why it speeds up and slows down. Side by side, and moving together, each explains the others (Sean, 2026-12-12).
8. **Why are the route and the speed plan in windows of their own?** They are the steps before the drive, with details that would not fit beside it: the roads and limits read from the map, and the plan's smoothed path.

**Left out on purpose:** lanes (the path follows the map's line for the road); hills (the path is flat); turn restrictions, traffic lights and stop signs; load transfer in the speed plan, which uses one friction circle for the whole car (dt7dof itself has each wheel's load).

## 4. The function for each step

| Step | Function | Gives |
|---|---|---|
| 1. Read the map | `fcn_VD_osmRead` | points, roads with their tags, named places |
| 1. Find a place by name | `fcn_VD_osmFindPlace` | its latitude and longitude |
| 2. The roads as a graph | `fcn_VD_osmRoadGraph` | which road piece leads to which, with lengths |
| 2. The shortest route | `fcn_VD_osmRoute` | the route's points, road names and speed limits |
| 3. The route in meters | `fcn_VD_osmRouteToPath` | a reference path `[X Y]` (east, north), the speed limit at each point, and the origin |
| 4. The speed plan | `fcn_VD_planSpeedFrictionLimited` | a smoothed path and the fastest speed the tires allow along it |
| 5. Follow the plan | `fcn_VD_controllerDriverSpeedPlan` | wheel torque, once per time step, through the `TorqueController` option of `fcn_VD_dt7dofRK4` |
| 6. Play the drive | `fcn_VD_plotDriveOnMap` | the drive on a map, colored by speed, with a camera that follows the car, or both in one figure; live, as a picture or as a GIF |

The steps are numbered as in the demo script. The speed functions are in `Functions/ControllersDriver/`, the others in `Functions/Maps/`. Each has a test script beside it. The general part of `fcn_VD_plotDriveOnMap` is planned to move to the PlotRoad library (D131, W097); its name and use here stay the same.

**Another speed planner:** `fcn_VD_computeSpeedProfile` in `Functions/SpeedPlannerCodes/` (Aneesh Batchu, after Gao) also finds the cornering limit and the friction circle's plan. It starts from a curvature instead of a path, and can handle hills and friction that changes along the road. The one used here rounds the corners of a path, and adds engine power and a speed limit at each point. Where both apply, a test checks that they agree: within 0.3 m/s at speeds up to 40 m/s.

**Another place:** export a map from openstreetmap.org as an `.osm` file, and change the file and the two names in the demo's settings. Map data is © OpenStreetMap contributors, under the Open Database License (ODbL); any figure made from it must carry that credit, and the functions here add it. See `Data/OSM_PennStateUniversityPark/LICENSE.txt`.

## Plan
1. ~~The demo (W096).~~ Built 2026-12-11; on the menu 2026-12-12 (D132).
2. ~~This explanation.~~ Draft 2026-12-12.
3. Later: the general map drawing moves to PlotRoad (W097).

## Tests for the user
(none: the demo is tested by `script_test_fcn_VD_demoRunExample`, TEST 20018)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-12, Claude: the drive is played live, in one window with three linked views and both color schemes; windows have names and stay where they are put; distance labels on the route (W105, B014; Sean, 3:38 AM). Sections 2 and 3 rewritten to match.
- 2026-12-12, Claude: renamed from `Documentation_VDClass_OSMRouteDrive.md` and reworked into a demo explanation (Sean, 2:22 AM: "shouldn't it have a _DemoExplanation_ in the name?"; D132).
- 2026-12-12, Claude: the camera view no longer jumps from frame to frame (B012); animation redrawn.
- 2026-12-11, Claude: first write (W096).

## Sources
- `DemoScripts/script_demo_VD_osmRouteDrive.m` and its printed results (run 2026-12-12).
- The steering settings: Claude's 12-run sweep (W096, 2026-12-11).
- Map: OpenStreetMap extract of 2026-12-11, © OpenStreetMap contributors, ODbL.
