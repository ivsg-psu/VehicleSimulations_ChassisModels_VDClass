# From a map to a drive: routes from OpenStreetMap

How VDClass turns "from the Reber Building to the Berkey Creamery" into a path a vehicle model can follow, and drives it. Written 2026-12-11 (W096, D129, D130).

The demo is `DemoScripts/script_demo_VD_osmRouteDrive.m`. Run `script_demo_VD` first, once per MATLAB session. The map pictures need the internet.

## The steps, and the function for each

| Step | Function | Gives |
|---|---|---|
| 1. Read the map | `fcn_VD_osmRead` | points, roads with their tags, named places |
| 2. Find a place by name | `fcn_VD_osmFindPlace` | its latitude and longitude |
| 3. The roads as a graph | `fcn_VD_osmRoadGraph` | which road piece leads to which, with lengths; one-way streets and roads closed to cars respected |
| 4. The shortest route | `fcn_VD_osmRoute` | the route's points, road names and speed limits |
| 5. The route in meters | `fcn_VD_osmRouteToPath` | a reference path `[X Y]` (east, north), the speed limit at each point, and the origin |
| 6. The speed plan | `fcn_VD_planSpeedFrictionLimited` | a smoothed path and the fastest speed the tires allow along it |
| 7. Follow the plan | `fcn_VD_controllerDriverSpeedPlan` | wheel torque, once per time step, through the `TorqueController` option of `fcn_VD_dt7dofRK4` |
| 8. Show the drive | `fcn_VD_plotDriveOnMap` | the drive on a map, colored by speed, or with a camera that follows the car |

Steps 1 to 5 and 8 are in `Functions/Maps/`, steps 6 and 7 in `Functions/ControllersDriver/`. Each function has a test script beside it.

## The route

![The route from Reber to the Creamery over the campus roads, colored by speed limit](../Images/W096_routeSpeedLimits.png)

The route is 1,476 m: North Burrowes Road, then Curtin Road. A building's middle is not on a road, so each end moves to the nearest road point: 30 m from Reber, 31 m from the Creamery. The posted limit is 15 mph all the way (the map's `maxspeed` tag).

The route is the shortest, not the fastest. Turn restrictions, traffic lights and stop signs are not used.

## The speed plan

![Planned speed along the route, with the cornering limit](../Images/W096_speedPlan.png)

"As fast as possible" means using the tires' grip fully, but never more than there is:

1. **Round the corners.** A map route is straight pieces joined at corners. Smoothing over 25 m turns them into curves; the path moves by at most 0.5 m.
2. **Cornering limit** (dotted grey). In a curve of curvature κ the sideways acceleration is U²κ, and it may not pass the grip. The plan uses 85 % of μg, with μ = 0.75, and keeps the rest for the controllers' errors.
3. **The friction circle** (blue). Grip used for cornering is not left for braking or speeding up. Working forward from the start limits how fast the speed can rise; working backward from the end says where braking must begin. The engine's power also limits the rise, which is why the climbs flatten out at high speed.

The plan takes 53 s, with a top speed of 100 mph.

An older planner, `fcn_VD_computeSpeedProfile` in `Functions/SpeedPlannerCodes/` (Aneesh Batchu, after Gao), also does parts 2 and 3. It starts from a curvature instead of a path, and can handle road grade and friction that changes along the road. The new one rounds the corners of a path, and adds engine power and a speed limit at each point. Where both apply, a test checks that they agree: within 0.3 m/s at speeds up to 40 m/s.

## The drive

![The drive on the campus map, colored by speed](../Images/W096_dt7dofSpeedColored_redgreen.gif)

dt7dof drives the route in 59 s, to a full stop. At the posted limit it would take 220 s. The top speed is 91 mph, below the plan's 100: the speed controller looks 1 s ahead and takes the lowest planned speed it sees, so it eases off a little early. The car stays within about 1 m of the path, and its total acceleration peaks at 7.2 m/s², just under the grip (7.4 m/s²). This is a simulation only.

Steering is the look-ahead controller, looking 15 m ahead with a gain of 0.08 rad per m. That was the best of 12 settings tried. The softest one tried (10 m, 0.02) spun the car out.

Red against green is hard to tell apart for some viewers, so the panel and the colorbar give the numbers too. `ColorScheme="blue"` uses one hue instead:

![The same drive in one blue hue](../Images/W096_dt7dofSpeedColored_blue.png)

## The camera on the car

![The camera follows the car over the satellite map](../Images/W096_dt7dofFollowCamera_satellite.gif)

The car is drawn to scale, with its front wheels turned by the steering, in a window 44 m wide and 61 m tall, at 5 times real speed. Only the map moves: the frame, the colorbar and the axis names stay in place (until 2026-12-12 they jumped from frame to frame, because MATLAB fitted the map and the colorbar together again each time the longitude labels changed; B012). The distances the body extends past the axles (0.9 m in front, 1.0 m behind) are estimates.

The car can look off the road's center, because the map's line and the satellite picture do not line up exactly.

## The map data

`Data/OSM_PennStateUniversityPark/` holds one OpenStreetMap extract of the campus, downloaded once and never edited, so everyone in a class works from the same data. It is © OpenStreetMap contributors, under the Open Database License (ODbL). Any figure made from it must carry that credit, and the functions here add it. See `LICENSE.txt` beside the data.

For another place, export a map from openstreetmap.org as an `.osm` file and give its name to `fcn_VD_osmRead`.

## What is left out

- Lanes: the path follows the map's line for the road, not a lane.
- Hills: the path is flat.
- Load transfer: the plan uses one friction circle for the whole car; dt7dof itself has each wheel's load.
