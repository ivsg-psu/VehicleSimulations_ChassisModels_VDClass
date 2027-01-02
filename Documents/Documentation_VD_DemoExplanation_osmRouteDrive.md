# Demo explanation: from a map to a drive across campus (menu item "osmRouteDrive")

*A demo explanation (D114): what a person running the demo should notice, panel by panel, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_osmRouteDrive.m` (menu: "From a map to a drive: across the Penn State campus as fast as the tires allow") (W096; panel form W110). The details of each step are in the header of the function that does it (section 4 lists them).*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W110). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels. The drive is drawn by the PlotRoad library, in its format, since 2026-12-23 (W097); the numbers of the drive are from that day.

## Review now
- **(Claude to user)** The drive panels: the two maps and the speed panel are now laid out by PlotRoad (D290): shorter maps, no degree labels on the camera's map, the legend under the speed panel. Judge whether they read well at the navigator's size.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_osmRouteDrive
```
To open it at a panel, for example the drive itself:
```matlab
demoStartPanel = 6; script_demo_VD_osmRouteDrive
```
It opens at once, from a stored drive (`demoRecompute = true` first reads the map, plans the speed and drives the route again), and the panels play. When the drive first moves (panel 6), it stops for some seconds while the map pictures along the whole route are loaded, so that the drive itself plays without stops; a bar shows how long. The map pictures need the internet; without it, the drive is drawn on a blank background. This is a simulation only: the posted limit is 15 mph all the way, and the plots show it.

## 1. What it is for

**The question the demo answers** (Sean, 2026-12-11): can a map give a vehicle a path to follow, from the Reber Building to the Berkey Creamery, and how fast could the 7-degree-of-freedom model (dt7dof) drive it?

## 2. Panel by panel
Units: speeds in mph, distances in m, and times in s, as in the figure.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 8 | The goal, the route on a street map | The question, and the two places. |
| 2 of 8 | The route (steps 1 to 3 of section 4), on the street map | 1,476 m: North Burrowes Road, then Curtin Road, the shortest route a car may drive (one-way streets and roads closed to cars respected). A building's middle is not on a road, so each end moves to the nearest road point: 30 m from Reber, 31 m from the Creamery. |
| 3 of 8 | The route colored by its speed limits | The limits are the ones written in the map itself: 15 mph all the way on this route, so it has one color. |
| 4 of 8 | The speed plan (step 4) | See 2.1. It takes 53.3 s, with a top speed of 100 mph. |
| 5 of 8 | dt7dof's speed against the plan (step 5) | See 2.2. 59.3 s, top 91 mph; 220 s at the posted limits. |
| 6 of 8 | The drive, red (slow) to green (fast), 120 steps | See 2.3. Blue ticks on the progress bar mark the top speed and the most steering. |
| 7 of 8 | The same drive in one blue hue, 120 steps | For readers who cannot tell red from green. |
| 8 of 8 | Summary, on the drive's last moment | The picture below. |

### 2.1 The speed plan (panel 4)

"As fast as possible" means using the tires' grip fully, but never more than there is.

1. **The grey line is the cornering limit.** In a curve of curvature κ the sideways acceleration is U²κ, and it may not pass the grip. On a straight there is no limit, so the line leaves the plot.
2. **The blue line is the plan.** It touches the grey line only in the curves. Between them it climbs, then falls early: grip used for cornering is not left for braking, so braking must be finished before the curve.
3. **The climbs flatten out at high speed.** There the engine's power is the limit, not the tires.

### 2.2 The drive's speed (panel 5)

1. dt7dof drives the route in 59.3 s, to a full stop. At the posted limit it would take 220 s.
2. The car (orange) stays a little under the plan (blue), with a top speed of 91 mph. The speed controller looks 1 s ahead and takes the lowest planned speed it sees, so it eases off early.
3. It stays within 1.4 m of the path. Its total acceleration peaks at 7.2 m/s², just under the grip (7.4 m/s²) (from the run of 2026-12-12; the demo does not show this number).

### 2.3 The drive, three ways at once (panels 6 to 8)

![The drive's last moment: the whole route on a street map (left), the camera that follows the car over a satellite picture (right), and the speed against distance with the plan, the cornering limit and the posted limit (below)](../Images/DemoExplanation_osmRouteDrive_lastPanel.png)

Each step is half a second of driving, played at 3 times real time; the car moves through all three views together.

- **Top left:** the whole route. The light labels (200 m, 400 m, ...) are distances along it, the same marks as on the bottom panel's axis. Next to a place's name the label is left out, and only its dot is drawn.
- **Top right:** the camera follows the car, over a satellite picture. The car is drawn to scale in a view 44 m wide; its front wheels are drawn at 4 times their angle, so they can be seen to turn (the line above gives the true angle). The most steering is 0.122 rad (7.0°), 35 s into the drive. The dotted white line is the planned route, the one dotted line in the demos (D289). The map has no degree labels; its scale bar gives the size.
- **Bottom:** the car's speed (colored) against the plan (blue), the cornering limit (grey) and the posted limit (black); the legend is under it.
- The car can look off the road's center under the camera: the map's line and the satellite picture do not line up exactly.

To save the two animations as GIF files too (about 2 minutes more), name a folder before running it. The GIFs show the same three views, in a window of their own:

```matlab
gifFolder = tempdir;
script_demo_VD_osmRouteDrive
```

![The same drive as a GIF, red to green](../Images/DemoExplanation_osmRouteDrive_driveRedGreen.gif)

**What to take away:** an ordinary map is enough to give a vehicle model a path and its speed limits. Once the path has curves, how fast it can be driven is decided by the tires in the curves, and by the braking before them.

## 3. Design questions and choices

1. **Why this route?** Sean's choice: students know both buildings, and the route has long straights and three real curves.
2. **Why is the map file saved in the repo?** So that everyone in a class works from the same data (D129). It is one extract of the campus, never edited.
3. **Why are the corners rounded?** A map route is straight pieces joined at corners, and no car can turn a corner of zero radius. Smoothing over 25 m turns them into curves; the path moves by at most 0.5 m.
4. **Why 85 % of the grip?** A plan that uses all of it leaves nothing for the controllers' errors. Friction is 0.75, a dry road.
5. **Why look 15 m ahead, with a gain of 0.08 rad per m?** The best of 12 settings tried. The softest one tried (10 m, 0.02) spun the car out.
6. **Why red to green?** Sean's choice: red is slow, green is fast. Red against green is hard to tell apart for some viewers, so the speed panel and the colorbar give the numbers too, and the drive is played again in one blue hue, dark (slow) to light (fast):

   ![The same drive in blue to white](../Images/DemoExplanation_osmRouteDrive_driveBlue.gif)

7. **Why three views at once?** On the whole route the car is a dot; the camera that follows it shows the car, its steering and the road, but not where that road is; the speed panel shows why it speeds up and slows down. Side by side, and moving together, each explains the others (Sean, 2026-12-12).
8. **Why is the drive drawn live, not played from pictures?** The first panel version read the drive's GIF frames into memory, and its check took MATLAB past 12 GB (L025). Now `fcn_VD_plotDriveOnMap` draws one moment at a time into the navigator's figure (its option `Axes`): the two maps and the speed panel are made once, at the first step, and each later step only moves the car. The map pictures along the route are loaded once, before the drive first moves (about 12 s in Claude's hidden run, with other programs running). In that run a step took 174 ms on average, against 276 ms with VDClass's own drawing before it. In the check of 2026-12-17, MATLAB held 4.4 GB at the end of the whole demo.
9. **Why is the route on a street map, and the speed plan not?** The route is where the car goes, so it is shown where it is (panels 1 to 3; Sean, T006, 2026-12-17: "the maps are missing", when the first panel version drew it in meters). The speed plan is speed against distance along the route, which no map can show. Every map panel is checked to show its map picture: `script_test_fcn_VD_demoRunExample`, TEST 20018, compares each map with and without its picture (it fails when less than 30 % of the map's box is picture; the maps measured 93 to 99 %, a map without its picture 0 %).

**Left out on purpose:** lanes (the path follows the map's line for the road); hills (the path is flat); turn restrictions, traffic lights and stop signs; load transfer in the speed plan, which uses one friction circle for the whole car (dt7dof itself has each wheel's load).

## 4. The function for each step

| Step | Function | Gives |
|---|---|---|
| 1. Read the map | `fcn_VD_osmRead` | points, roads with their tags, named places |
| 1. Find a place by name | `fcn_VD_osmFindPlace` | its latitude and longitude |
| 2. The roads as a graph | `fcn_VD_osmRoadGraph` | which road piece leads to which, with lengths |
| 2. The shortest route | `fcn_VD_osmRoute` | the route's points, road names and speed limits; with `FigNum`, the route on a street map colored by speed limit (below) |
| 3. The route in meters | `fcn_VD_osmRouteToPath` | a reference path `[X Y]` (east, north), the speed limit at each point, and the origin |
| 4. The speed plan | `fcn_VD_planSpeedFrictionLimited` | a smoothed path and the fastest speed the tires allow along it; with `FigNum`, its plot (below) |
| 5. Follow the plan | `fcn_VD_controllerDriverSpeedPlan` | wheel torque, once per time step, through the `TorqueController` option of `fcn_VD_dt7dofRK4` |
| 6. Show the drive | `fcn_VD_plotDriveOnMap` | the drive on a map, colored by speed, with a camera that follows the car, or both with the speed panel; live in a window (real time, unless `PlaySpeed` says otherwise), as a picture, as a GIF, or one moment at a time in axes it is given (option `Axes`, as this demo's panels use it) |

What `fcn_VD_osmRoute` and `fcn_VD_planSpeedFrictionLimited` draw on their own, when given a figure number:

![The route from Reber to the Creamery over the campus roads, colored by speed limit](../Images/DemoExplanation_osmRouteDrive_speedLimits.png)

![Planned speed along the route, with the cornering limit](../Images/DemoExplanation_osmRouteDrive_speedPlan.png)

The steps are numbered as in the demo script. The speed functions are in `Functions/ControllersDriver/`, the others in `Functions/Maps/`. Each has a test script beside it. `fcn_VD_plotDriveOnMap` turns VDClass's structures and units into the inputs of PlotRoad's `fcn_plotRoad_plotDriveOnMap`, which does the drawing (D131, W097); its name and use here stay the same.

**Another speed planner:** `fcn_VD_computeSpeedProfile` in `Functions/SpeedPlannerCodes/` (Aneesh Batchu, after Gao) also finds the cornering limit and the friction circle's plan. It starts from a curvature instead of a path, and can handle hills and friction that changes along the road. The one used here rounds the corners of a path, and adds engine power and a speed limit at each point. Where both apply, a test checks that they agree: within 0.3 m/s at speeds up to 40 m/s.

**Another place:** export a map from openstreetmap.org as an `.osm` file, and change the file and the two names in the demo's settings. Map data is © OpenStreetMap contributors, under the Open Database License (ODbL); any figure made from it must carry that credit, and the functions here add it. See `Data/OSM_PennStateUniversityPark/LICENSE.txt`.

## Plan
1. ~~The demo (W096).~~ Built 2026-12-11; on the menu 2026-12-12 (D132).
2. ~~This explanation.~~ Draft 2026-12-12.
3. ~~The panel form (W110).~~ 2026-12-17 (D190).
4. ~~The general map drawing moves to PlotRoad (W097).~~ 2026-12-23 (D290).

## Tests for the user
(none: the demo is tested by `script_test_fcn_VD_demoRunExample`, TEST 20018; the one-moment drawing by `script_test_fcn_VD_plotDriveOnMap`, TEST 20004)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, the axes' units in panels 4 and 5 are in square brackets, and the summary names the panels. The last panel's picture is redrawn; the two animations are from before; no result has changed.
- 2026-12-23, Claude (L041): opens at once, from stored results.
- 2026-12-23, Claude (W097, D290): the drive is drawn by PlotRoad, in PlotRoad's own format; the last panel's picture and both animations redrawn; section 2.3, design question 8 and section 4 say what changed; the most steering and the distance from the path brought up to date (they were from before the tire parameters changed).
- 2026-12-23, Claude (W147): solid lines only, told apart by color; the last panel's picture and the two animations redrawn, and the drive's time from the same run. The speed plan's picture (section 4) is the function's own plot, unchanged.
- 2026-12-17, Claude (W110, T006): the route panels 1 to 3 are drawn on a street map (Sean, 11:27 PM: "the maps are missing"; the first panel version drew them in meters, by choice, and no check looked for maps). TEST 20018 now fails when a map panel shows no map picture. Design question 9 rewritten.
- 2026-12-17, Claude (W110, D190): rewritten for the panel form: one figure of 8 panels instead of three windows; the drive drawn live, one moment per step, by `fcn_VD_plotDriveOnMap`'s new option `Axes`; how to run it, the panel table, design question 8; the picture is the new last panel, `..._lastPanel.png` (L024). The route and plan pictures stay, as what their functions draw on their own.
- 2026-12-12, Claude: the drive is played live, in one window with three linked views and both color schemes; windows have names and stay where they are put; distance labels on the route (W105, B014; Sean, 3:38 AM). Sections 2 and 3 rewritten to match.
- 2026-12-12, Claude: renamed from `Documentation_VDClass_OSMRouteDrive.md` and reworked into a demo explanation (Sean, 2:22 AM: "shouldn't it have a _DemoExplanation_ in the name?"; D132).
- 2026-12-12, Claude: the camera view no longer jumps from frame to frame (B012); animation redrawn.
- 2026-12-11, Claude: first write (W096).

## Sources
- `DemoScripts/script_demo_VD_osmRouteDrive.m` and its panels (run 2026-12-17, Claude's hidden panel check); the peak acceleration from the run of 2026-12-12.
- The steering settings: Claude's 12-run sweep (W096, 2026-12-11).
- Map: OpenStreetMap extract of 2026-12-11, © OpenStreetMap contributors, ODbL.
