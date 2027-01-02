# Demo: roads with shape

*`DemoScripts/script_demo_VD_roadSurfaces.m` (menu: "Roads with shape: grades, bumps, potholes and rough ground, as a grid of heights"); it shows `fcn_VD_plotRoadSurface`, `fcn_VD_fillStandardRoadSurface` and `fcn_VD_roadSurface` (W190, D332, D333). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. How the functions work: `Documentation_VDClass_RoadSurface.md`.*

**Status:** 2026-12-29, Sean Brennan (drafted with Claude). The roads and their four views are approved (T027); the demo waits for Sean's look (T028).

## Review now
- T028: the demo, played from the menu.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_roadSurfaces
```
To open it at panel 8:
```matlab
demoStartPanel = 8; script_demo_VD_roadSurfaces
```

## Panel by panel
Every panel but the last has the same four views: the road in 3D, its height from above, the height along the left (blue) and right (orange) wheel tracks, and its friction from above. Units: distances along and across the road in m, heights in cm, and speeds in m/s, as in the figure; friction is a ratio, without a unit.

| Panel | Road | What to notice |
|---|---|---|
| 1 of 10 | `pothole` | The hole is under the right wheels only. Its edges are pairs of grid lines 1 cm apart |
| 2 of 10 | `gradeAndBank` | 2 x 2 heights hold the whole 550 m road: a steady slope needs only its ends |
| 3 of 10 | `crownAndDitch` | One grid line where the slope changes: ditch, shoulder edge, centerline |
| 4 of 10 | `step` | The hardest single hit: 5 cm up within 1 cm of road |
| 5 of 10 | `speedBump` | Left and right wheels rise together, so blue and orange lie on top of each other |
| 6 of 10 | `alternatingBumps` | Left and right take turns: the car rolls, and its front and rear twist against each other |
| 7 of 10 | `washboard` | Small waves, close together. At 9.7 m/s they shake a tire at 12 Hz, the quarter-car's wheel hop |
| 8 of 10 | `offRoad` | Every wheel meets its own heights |
| 9 of 10 | `offRoad` with ice | Height and friction are separate layers, and neither needs the other's grid |
| 10 of 10 | your own | The lines to type, and the ramp that the last two of them make |

![Panel 9: rough ground in 3D and from above, the heights along the two wheel tracks, which differ, and an icy patch, almost white, under the right wheels only.](../Images/DemoExplanation_roadSurfaces_roughWithIce.png)

## Design questions and choices
1. **Why a grid, and why along the road?** Sean's request: the road is an item of its own, looked up from station-transverse coordinates, so that a new road changes nothing in the vehicle model (D332). Bumps and patches then follow a curved road by themselves.
2. **Why may the lines be unevenly spaced?** A sharp edge needs two lines 1 cm apart; the 90 m before it need none. An edge at an angle to the road is the weak case: it becomes a staircase and needs a fine grid.
3. **Where do the slopes come from?** From the same four heights as the height itself, so the two cannot disagree (D333). Measured heights must be smoothed first: 1 mm of noise on lines 5 cm apart is about 1.3 degrees of slope.
4. **Why are the heights stretched?** 5 cm on a road 18 m wide would not show. The title says how many times, never more than 10.
5. **Are these real roads?** No. Their sizes are round numbers chosen as test cases, and `offRoad` is random, not fitted to measured ground.

**Left out on purpose:** a car. The four-wheel models use only a road's friction until they have a suspension; the quarter-car has its own demo. Curved roads are drawn straight.

## Try this
- `fcn_VD_fillStandardRoadSurface('offRoad', Seed=2, FeatureHeight=0.1, FigNum=1);`: other ground, twice as rough.
- `fcn_VD_fillStandardRoadSurface('washboard', FeatureLength=2, FigNum=1);`: longer waves.

## Where it is tested
The functions: `script_test_fcn_VD_roadSurface`, `script_test_fcn_VD_fillStandardRoadSurface`, `script_test_fcn_VD_plotRoadSurface`. The demo, and its lines to copy: `script_test_fcn_VD_demoRunExample`, TEST case 20030. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with "Panel" and its number, and the units are named above. The picture is redrawn; no result has changed.
- 2026-12-29, Claude: first write (W190).
