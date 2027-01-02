# Design: road surface lookup (`Functions/RoadSurfaces/`)

*Words: the **road surface** is the ground the tires stand on. A **lookup** takes a tire's map position and returns the ground under it: its **height** (z), its **surface normal** (the unit vector pointing straight out of the ground), and its **friction coefficient** (μ). A **surface type** is one way of describing the ground (flat, a plane, a bump, a grid of measured heights, ...).*

**Status:** DESIGN; the friction part (flat ground, `constant` and `stRegions` friction, the standard roads of section 4.1, the friction colors of section 4.2) BUILT 2026-12-05 14:08 under W048 (D067–D070); not yet reviewed by Sean. The height grid, slopes, normals, eight test roads and the visualizer (sections 4 to 4.3) BUILT 2026-12-28 under W190 (Q419 A, D333), approved (T027, D334). Drafted by Claude 2026-12-03 12:10 for W030 (VDC-W071, request `from_VDCore_2026-12-03_b.md` §2; Sean's ASIDE 2026-12-03 10:32; D026).

## Review now

- Nothing is waiting for Sean here. The menu demo of the test roads is approved (T028, D335).
- The rules for the height grid, as Sean chose them (Q419 A, D333):

  | Question | Rule | Why |
  |---|---|---|
  | Regular or irregular grid? | A rectangle of station lines and transverse lines, whose spacing may vary (`ground` type `stGrid`: `Stations`, `Transverse`, `Heights` T x S) | A sharp edge needs only two lines close together. Uneven spacing costs 8 µs per lookup of 4 tires, even spacing 4 µs; both are small beside the 36 µs that XY to station-transverse takes. Scattered points are as fast (5 µs), but a square edge then depends on how the points happen to be joined into triangles |
  | Same grid for height and friction? | No, each has its own | Friction patches are meters long; height needs centimeters at edges |
  | Slope from the grid, or its own field? | From the grid | A stored slope can disagree with the heights. The slope of the cell comes from the same four corners as the height |
  | One function or two? | One, `fcn_VD_roadSurface`, with separate layers, as Sean chose in Q025 A (D069) | One position is converted to station-transverse once |

  Also part of it: a point off the grid gets the nearest edge value, as friction does. Nothing needs to be prepared before a run after all: the function finds the grid cell itself.
  **Gentle grades and banks** (Sean, 2026-12-28 23:13): the ends of a slope are enough. Grade 1 deg with bank 2 deg over 1 km from 4 corner heights is exact to rounding, and so is a bank that grows steadily along the road. A grid line is needed wherever the slope changes: on the ridge of a crown, and every few meters through a hill top (+3% to -3% over 200 m: lines 10 m apart are at most 4 mm and 0.09 deg off). Heights are kept in full precision: rounded to 1 mm on lines 5 cm apart, the grade is off by 0.3 deg RMS, and 1 mm of measurement noise there gives 1.3 deg, so measured roads need smoothing first. Checked with `claudeRun_W190_slopes.m`.
  **Known weak point:** beside a corner of the reference path the station jumps by the transverse distance times the change of heading: 30 mm at t = 1.8 m on a 60 m curve with path points 1 m apart, 150 mm with points 5 m apart. Heights then jump too, so curved roads need closely spaced path points, or a smoother conversion. Measured with `claudeRun_W190_gridTimes.m` in `Project_VDClass\scratch`.
- Friction (sections 2 and 4) holds Sean's decisions of 2026-12-05.

## 1. What it is for

- Today the road reaches the models in two pieces, both from outside:
  - `fcn_VD_dt7dofModel` takes `friction_coefficient` (4 x 1) as an input. The old way to get it was a database call over UDP (`fcn_VD_udpReceiveFriction`, now in `Archive/`).
  - `road_properties` holds one grade and one bank angle for the whole vehicle (`fcn_VD_dtNormalForce` uses them).
- Sean's words (2026-12-02): the missing input is "the vertical profile of the road ... the tires geographic position on the road maps to a vertical height and friction, instead of just friction". And (17:45): "simply returning the normal vector in 3D directly underneath each tire's contact patch", because grade and cross slope are "widely abused" terms, while a normal vector is "very clearly defined for a mesh".
- Sean's 2026-12-03 10:32 ASIDE: the lookup is "called with the XY position of a tire", and returns the pavement under it "in pure z, which ignores a small amount of shift if the tire is leaning".
- Goal: one lookup function, the surface type chosen by the surface's own description, giving each tire its own height, normal and μ. Bumps, banked turns and split-μ stops then come from the road, not from special inputs to each model.

## 2. The interface

```matlab
[surfaceHeights, surfaceNormals, frictionCoefficients, surfaceSlopes] = ...
    fcn_VD_roadSurface(roadSurface, tirePositions, (InputCoordinates=...), (FigNum=...))

roadSurface = fcn_VD_fillStandardRoadSurface('speedBump', (Name=Value...))   % ready-made test roads
fcn_VD_plotRoadSurface(roadSurface, (Name=Value...))                          % see one
allTypes    = fcn_VD_roadSurface('list')
```

| | Size | Units | Meaning |
|---|---|---|---|
| `roadSurface` | struct | - | What the ground is. `roadSurface.Type` names the type (section 4); the other fields are that type's numbers. `roadSurface.ReferencePath` (`[X Y]`, M x 2) is the road's reference centerline, needed by anything described in station-transverse coordinates (README C9). `roadSurface.Friction` is the friction layer (section 4). One structure is one input (README C7). |
| `tirePositions` | N x 2 | m | (With `InputCoordinates="ST"`: station and transverse position, which skips the conversion.) Each tire's contact point, `[X Y]` in ENU (README C1: east, north; origin at the Test Track base station). One row per tire, FL RL RR FR for four tires (README C5). **Pure z**: the lookup reads the ground straight below each point and ignores the small sideways shift of a leaning tire (Sean, 10:32). |
| `surfaceHeights` | N x 1 | m | Z of the ground at each point (ENU up). |
| `surfaceNormals` | N x 3 | - | The unit normal `[nE nN nU]` at each point, pointing up out of the ground (nU > 0). Flat ground gives `[0 0 1]`. |
| `surfaceSlopes` | N x 2 | - | The height's change per meter along the road and per meter to its left. A wheel moving at `[sDot tDot]` sees the road rise at `sum(surfaceSlopes.*[sDot tDot], 2)`. |
| `frictionCoefficients` | N x 1 | - | μ at each point. Goes straight into the tire models' `frictionCoefficients` input (`Documentation_VDClass_TireModels.md` section 3). |

- **The list of types lives in one place:** an EDIT HERE block in `fcn_VD_roadSurface` (name, required fields, description), as for the controllers (D015).
- **The normal comes from the slope of the height**: n = [−∂z/∂X, −∂z/∂Y, 1] / ‖·‖. The slopes come from the four corners of the grid cell the point is in, so the normal matches the heights the same call returns.
- **Friction is a separate layer of the same structure** (`roadSurface.Friction`, its own type: constant, stRegions, or grid). Any height shape can then be paired with any friction pattern: a split-μ patch on a banked road, for example (Q025 A, D069).
- **Friction follows the road, so it is described in station-transverse (st) coordinates** (D069, README C9): roads curve, but friction patches (a gravel shoulder, a wet lane) keep a constant transverse position, so a box `[sStart sEnd tLow tHigh]` bends with the road for free. Tires still arrive as XY; the lookup converts them with `fcn_Path_convertXY2St` (PathClass) and uses the real part of its answer: near a corner of the reference path the answer can be complex, its imaginary part measuring how far the bend pushes the point out of the box, and that small error is accepted (Sean, 2026-12-05 13:43).
- **Grade and bank for today's models:** a helper, `fcn_VD_surfaceNormalToGradeBank(surfaceNormals, vehicleHeading)`, gives each tire's grade and bank in the vehicle's own axes. The existing `road_properties` code can then use the new lookup before the models are rebuilt (README B1).

## 3. What changes in the models (not part of the first build)

- `fcn_VD_dt7dofModel` keeps its `friction_coefficient` input. A caller fills it from the lookup instead of from outside, so the model itself does not change at first.
- Normal forces on grades and banks are taken per tire, not one angle for the whole car. That change goes in with the tire-model work (W032) and W017.
- Heights matter only once there is a suspension model. Until then they are returned and plotted, and they let a test check the normals against the heights.

## 4. The first surface types

| Type | Fields (besides `Type`) | Used for |
|---|---|---|
| `flat` | `Height` (default 0) | the default: everything as today |
| `stGrid` | `Stations` (1 x S, m), `Transverse` (1 x T, m), `Heights` (T x S, m), along `ReferencePath` | every road with shape: grades, banks, crowns, edges, bumps, waves, rough ground (Q419 A, D333). It takes the place of the types `plane`, `step`, `bump`, `sine` and `grid` planned here before; those shapes are now standard roads (section 4.1) |
| `tiles` (later) | a folder of grid tiles and an index | large maps (the Test Track), loading only the tiles near the vehicle; the "database call" of old, kept inside the lookup |

Friction layer (`roadSurface.Friction.Type`):
- `constant` (`Value`, default dry pavement, `fcn_VD_roadFrictionCoefficient('dry')`, 0.75; D052);
- `stRegions` (`Regions`: B x 5, one box per row, `[sStart sEnd tLow tHigh mu]` in meters along `roadSurface.ReferencePath`; `DefaultValue` for points in no box, default dry pavement as for `constant`): split-μ, ice patches, wet lanes, gravel shoulders. **Where boxes overlap, the lowest μ wins**, whatever the row order, so a setup mistake can only make the road worse, never better (D070). `-Inf`/`Inf` are allowed as box edges (a patch across the whole road). Points before the path's start or past its end get stations below 0 or beyond the path length and fall in a box only if the box reaches there.
- `stGrid` (`Stations`, `Transverse`, `Mu` T x S; `Method` 'linear' or 'nearest'), on its own lines, which need not match those of the heights.

### 4.1 Standard roads (`fcn_VD_fillStandardRoadSurface`)

Named, ready-made roads, so a test setup is reused by name (D068). The first five roads are flat; every number below can be changed by Name=Value. The name is matched ignoring case, spaces, hyphens and underscores, and "μ" reads as "mu" ("Split-mu", "split mu", "splitMu" are one road; D068).

Layout, from Sean's example (D069): the centerline is the double yellow; two lanes go the car's way to its right (left lane t = −`LaneWidth` to 0, right lane −2`LaneWidth` to −`LaneWidth`; `LaneWidth` 3.6576 m, 12 ft), then the shoulder (−3`LaneWidth` to −2`LaneWidth`). The default reference path is straight along +X at Y = 1.5`LaneWidth`, from X = −50 to 500 m, so a car at the origin heading +X is centered in the right lane (station = X + 50), and a lane change of one lane width to the left ends centered in the left lane.

| Name | Friction | Used for |
|---|---|---|
| `dry` | constant, `HighFriction` (dry pavement, 0.75) | the default road |
| `icePatch` | `LowFriction` (ice, 0.075) for stations `PatchStart` to `PatchStart + PatchLength` (90 to 110 m: 40 m ahead of a car at the origin), across the whole road | braking across a patch (W048 scene A) |
| `lanePatch` | `LowFriction` (0.075) for stations 90 to 110 m, in the right lane only (the lane a lane change starts in) | lane change over a patch (W048 scene B) |
| `splitMu` | `LowFriction` (0.075) for t ≥ `SplitAt` (default −1.5`LaneWidth`, the middle of the right lane: the car's left wheels on the low side), all stations | split-μ braking (W048 scene C) |
| `gravelShoulder` | `ShoulderFriction` (0.5) for t from −3`LaneWidth` to −2`LaneWidth` (−36 to −24 ft), all stations | Sean's example (D069) |

Roads with shape (W190), all with `HighFriction`; give `roadSurface.Friction` another layer to combine them. The vehicle models read only their friction until they have a suspension:

| Name | Shape (defaults) | Used for |
|---|---|---|
| `gradeAndBank` | 1 deg uphill, 2 deg up to the left, from four corners | gentle slopes |
| `step` | up 5 cm over 1 cm, at station 90 m | the hardest single hit |
| `speedBump` | one cosine bump, 8 cm high, 1 m long, across the road | heave and pitch |
| `pothole` | 5 cm deep, 0.5 m long, 0.7 m wide, square edges, under the right wheels | one side only: roll |
| `alternatingBumps` | bumps 6 cm high, left and right in turn, every 4 m, for 20 m | roll and twist of the car |
| `washboard` | waves of 0.8 m, 2 cm up and down, for 20 m | wheel hop: at 9.7 m/s it shakes the tire at 12 Hz |
| `crownAndDitch` | 2% down to both sides, a ditch 0.4 m deep beside the shoulder | leaving the road |
| `offRoad` | random ground, 5 cm RMS, waves of 1.5 to 10 m in all directions | each wheel by itself; not fitted to measured ground |

The list of names lives in one EDIT HERE block of `fcn_VD_fillStandardRoadSurface`. The default frictions are not repeated there: they come from the project's one table of surface frictions, `fcn_VD_roadFrictionCoefficient` (dry 0.75, ice 0.075; D052).

### 4.2 Friction colors (`fcn_VD_roadFrictionColormap`)

**(User to Claude)** Sean, 2026-12-05 14:03 (ASIDE): "for viewing road friction, it would be nice to have a colorbar that goes from dark grey to ice-blue, such that the colors make sense: pavement values (0.75 or so) are obviously grey. Wet road values (around 0.4 to 0.5) are obviously wet, and snow values (below 0.3) are obviously white mixed with blue, and ice values (0.1 or below) look "almost" pure white (almost meaning what? not pure white because it doesn't plot or show up in a legend well, but barely any blue in it at all)".

**(Claude to user)** Built that way. One color is pinned at each surface's typical μ from `fcn_VD_roadFrictionCoefficient` (so the colors follow that table if it changes), and colors blend in a straight line between them:

| μ | Surface | Color (RGB) | Looks like |
|---|---|---|---|
| 0 | – | 0.95 0.98 1.00 | almost white, the faintest blue |
| 0.075 | ice | 0.89 0.94 1.00 | almost white, barely blue |
| 0.25 | snow | 0.68 0.83 0.96 | white mixed with blue |
| 0.45 | wet | 0.30 0.45 0.62 | dark, wet blue-grey |
| 0.75 | dry | 0.40 0.40 0.42 | grey pavement |
| 1 | – | 0.20 0.20 0.21 | dark grey |

Lower μ is always lighter. `fcn_VD_roadSurface`'s plot uses it, with a colorbar whose ticks name the surfaces, and grey edges on its points so icy (almost white) points still show. The colors live in one EDIT HERE block of `fcn_VD_roadFrictionColormap`. Code tests: `script_test_fcn_VD_roadFrictionColormap` (each surface's color looks like it, ice is not pure white, lighter as μ falls, no jumps).

### 4.3 The visualizer (`fcn_VD_plotRoadSurface`)

Four views of one stretch of road: the surface in 3D, its heights drawn 1, 2, 5 or 10 times too tall (the title says which); the heights from above; the height along each wheel track; and the friction from above in the colors of section 4.2. All values come from `fcn_VD_roadSurface`, so the picture shows what a tire gets. Everything is drawn over station and transverse position, so a curved road is drawn straight. `fcn_VD_fillStandardRoadSurface(name, FigNum=1)` draws a road with shape this way, over the stretch where the shape is.

### 4.4 A road smoothed by the tire's circle (`fcn_VD_roadSurfaceTireEnvelope`)

A suspension with one contact point per tire feels sharp edges too hard. This function rolls a circle of the tire's radius along each transverse line once, and gives the road its lowest point follows, as a new height grid with lines only where they are needed (heights within 0.1 mm). The circle meets a 5 cm edge 17 cm ahead (radius 0.3 m). Large rough grounds grow: `offRoad` goes from 3,668 station lines to 23,441 and takes 6 s to make, once. What it does to the tire's force: `Documentation_VDClass_SuspensionModels.md` section 1.1 (Q420 A, D337).

## 5. Lookup methods compared (request §2, step 2)

| Method | Good | Not so good | First use |
|---|---|---|---|
| Analytic (plane, step, bump, sine) | exact heights and normals; tiny; ideal for tests and homework | not real roads | tests, HW, suspension checks |
| One grid (`griddedInterpolant`) | real terrain; fast after the first build | memory grows with area × resolution; edges need a rule (points off the grid: Q025's note) | test track sections, scanned roads |
| Map tiles | whole maps, bounded memory | needs a tile index and loading logic; seams between tiles must match | later, when a map is needed |

Recommendation: build the analytic types and `grid` first. Tiles wait until a real map is needed. The interface does not change when they are added.

## 6. Code tests (`script_test_fcn_VD_roadSurface.m`)

Checked by the script, not by a person:
1. `flat`: heights equal `Height`, normals `[0 0 1]`, for any points.
2. `plane`: heights and normals match the closed form, for grade only, bank only, and both.
3. Every type: normals have unit length and nU > 0.
4. Normals match heights: a small finite-difference slope of the returned heights gives the returned normal (to a tolerance), for every type.
5. `grid` built by sampling a `plane` gives the plane's heights and normals back (exactly for 'linear').
6. `step`: heights equal the low side before the ramp and the high side after it; the normal is `[0 0 1]` away from the ramp.
7. `bump` and `sine`: peak height, length and period are right; the surface is flat outside the bump.
8. Friction `stRegions`: a point inside each box gets that μ; a point outside gets the default; overlapping boxes give the lowest μ in either row order; split-μ gives left and right tires different μ; t is positive to the left of the path (README C9); on a bent (S-shaped) path a box follows the bend; a point just outside a corner of the path gets a real, finite μ.
9. Points off a `grid`: a clear rule (default: the nearest edge value, with one warning per call), never NaN.
10. N = 1, 4 and 1000 points (vectorized, no loop per point); fast mode gives the same answer; bad inputs give clear errors.
11. `fcn_VD_surfaceNormalToGradeBank`: on a `plane`, it returns the plane's grade and bank for headings of 0, 90 and 180 deg.

## 7. Plan

1. Sean reviews this note and answers Q025. Done: Q025 A (D069).
1a. First slice, W048 (2026-12-05): `fcn_VD_roadSurface` with `flat` ground and `constant` and `stRegions` friction; `fcn_VD_fillStandardRoadSurface` (section 4.1); an opt-in `RoadSurface` option in `fcn_VD_dt7dofRK4` and `fcn_VD_st5dofRK4` (D067) that looks up each wheel's μ every step; the demo `script_demo_VD_lowFrictionPatch.m`.
2. `fcn_VD_roadSurface` (flat, plane, step, bump, sine, grid; constant and regions friction), `fcn_VD_fillStandardRoadSurface`, `fcn_VD_surfaceNormalToGradeBank`, and their test scripts.
3. A demo: a car-sized set of four tire points driven over each standard road, with height, normal and μ plotted against station.
4. Callers: fill dt7dof's friction input from the lookup (a small change in the callers, not in the model).
5. Later: `tiles`; per-tire normals into the normal-force and suspension models.

## Tests for the user

Key: see `Documentation_VDClass_template.md`.

(none yet. After step 3 of the plan, one T-step will ask Sean whether the standard roads look like the roads he has in mind for class.)

## Open questions

Key: see `Documentation_VDClass_template.md`.

### Question list

(none)

## Change log

- 2026-12-29 15:07, Claude: `fcn_VD_roadSurfaceTireEnvelope` (section 4.4), and the option `FindFriction=false` of `fcn_VD_roadSurface`, for callers that need only heights and slopes. T028 (the menu demo): "Approve the demo" (D335).
- 2026-12-29, Claude: the menu demo `script_demo_VD_roadSurfaces`. T027 (the visualizer and the eight roads): "Yes, use them" (D334).
- 2026-12-28 23:36, Claude: the height grid (`stGrid` ground), slopes, normals, `InputCoordinates`, eight roads with shape and `fcn_VD_plotRoadSurface` BUILT (W190).
  - Q419 (Claude to user, 2026-12-28): the rules for a height grid, all four as in "Review now"? **Answer: A, "all four"** (Sean, 2026-12-28 23:24; D333).
- 2026-12-05 14:08, Claude: friction part BUILT (W048). Default frictions now come from `fcn_VD_roadFrictionCoefficient` (dry 0.75, ice 0.075; D052) instead of 0.9 and 0.1 (section 4, 4.1). New section 4.2, friction colors (Sean's ASIDE 14:03). Tests: `script_test_fcn_VD_roadSurface`, `script_test_fcn_VD_fillStandardRoadSurface`, `script_test_fcn_VD_roadFrictionColormap` pass hidden; full suite 114 pass / 13 fail, the same 13 as before W048.
- 2026-12-05 13:45, Claude: friction part of the design updated from Sean's decisions D067–D070 (W048): friction boxes in station-transverse coordinates along `ReferencePath` (`stRegions`, replacing XY polygons), lowest μ wins where boxes overlap, real part of the XY-to-st conversion, standard roads (section 4.1), plan step 1a. README gained guideline C9 (st coordinates).
  - Q025 (Claude to user, 2026-12-03 12:10): "Should friction be a separate layer inside the same road structure?" A (recommended): yes, `roadSurface.Friction` with its own type; B: a separate lookup. **Answer: A** (Sean 2026-12-05 13:34, "Q068 (A)", where Q068 A said it also answers Q025 A; D069).

- 2026-12-03 12:10, Claude: first draft (W030, D026).

## Sources

- Request `Documents/Claude/requests/from_VDCore_2026-12-03_b.md` §2 (Sean's words of 2026-12-02 and 17:45).
- Sean's ASIDE in the VDClass chat, 2026-12-03 10:32 (recorded in `work_queue.md`, W030).
- Existing code: `Functions/dt7dof_MATLAB/fcn_VD_dt7dofModel.m` (friction input), `fcn_VD_dtNormalForce.m` (`road_properties` grade and bank), `fcn_VD_udpReceiveFriction` (the old database call, now in `Archive/`).
- README C1, C5, C7, C9, B1; D015 (one list in one place, by name).
- Sean in the VDClass chat, 2026-12-05 13:26, 13:27, 13:34, 13:41, 13:43 (D067–D070).
- PathClass `Utilities/PathClass_v2026_06_01/Functions/fcn_Path_convertXY2St.m` (header: complex answers at vertices).
