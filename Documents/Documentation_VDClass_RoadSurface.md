# Design: road surface lookup (`Functions/RoadSurfaces/`)

*Words: the **road surface** is the ground the tires stand on. A **lookup** takes a tire's map position and returns the ground under it: its **height** (z), its **surface normal** (the unit vector pointing straight out of the ground), and its **friction coefficient** (μ). A **surface type** is one way of describing the ground (flat, a plane, a bump, a grid of measured heights, ...).*

**Status:** DESIGN. Drafted by Claude 2026-12-03 12:10 for W030 (VDC-W071, request `from_VDCore_2026-12-03_b.md` §2; Sean's ASIDE 2026-12-03 10:32; D026). Nothing built yet.

## Review now

- **(Claude to user)** Section 2 (the interface), section 4 (the first surface types), section 6 (code tests), and Q025 under "Open questions".

## 1. What it is for

- Today the road reaches the models in two pieces, both from outside:
  - `fcn_VD_dt7dofModel` takes `friction_coefficient` (4 x 1) as an input. The old way to get it was a database call over UDP (`fcn_udpDB2V_receiveFriction`).
  - `road_properties` holds one grade and one bank angle for the whole vehicle (`fcn_VD_dtNormalForce` uses them).
- Sean's words (2026-12-02): the missing input is "the vertical profile of the road ... the tires geographic position on the road maps to a vertical height and friction, instead of just friction". And (17:45): "simply returning the normal vector in 3D directly underneath each tire's contact patch", because grade and cross slope are "widely abused" terms, while a normal vector is "very clearly defined for a mesh".
- Sean's 2026-12-03 10:32 ASIDE: the lookup is "called with the XY position of a tire", and returns the pavement under it "in pure z, which ignores a small amount of shift if the tire is leaning".
- Goal: one lookup function, the surface type chosen by the surface's own description, giving each tire its own height, normal and μ. Bumps, banked turns and split-μ stops then come from the road, not from special inputs to each model.

## 2. The interface

```matlab
[surfaceHeights, surfaceNormals, frictionCoefficients] = ...
    fcn_VD_roadSurface(roadSurface, tirePositionsXY, (FigNum=...))

roadSurface = fcn_VD_fillStandardRoadSurface('bump', (Name=Value...))   % ready-made test roads
allTypes    = fcn_VD_roadSurface('list')
```

| | Size | Units | Meaning |
|---|---|---|---|
| `roadSurface` | struct | - | What the ground is. `roadSurface.Type` names the type (section 4); the other fields are that type's numbers. One structure is one input (README C7). |
| `tirePositionsXY` | N x 2 | m | Each tire's contact point, `[X Y]` in ENU (README C1: east, north; origin at the Test Track base station). One row per tire, FL RL RR FR for four tires (README C5). **Pure z**: the lookup reads the ground straight below each point and ignores the small sideways shift of a leaning tire (Sean, 10:32). |
| `surfaceHeights` | N x 1 | m | Z of the ground at each point (ENU up). |
| `surfaceNormals` | N x 3 | - | The unit normal `[nE nN nU]` at each point, pointing up out of the ground (nU > 0). Flat ground gives `[0 0 1]`. |
| `frictionCoefficients` | N x 1 | - | μ at each point. Goes straight into the tire models' `frictionCoefficients` input (`Documentation_VDClass_TireModels.md` section 3). |

- **The list of types lives in one place:** an EDIT HERE block in `fcn_VD_roadSurface` (name, required fields, description), as for the controllers (D015).
- **The normal comes from the slope of the height**: n = [−∂z/∂X, −∂z/∂Y, 1] / ‖·‖. Analytic types use exact derivatives. Grid types use the derivative of their interpolant, so the normal matches the heights the same call returns.
- **Friction is a separate layer of the same structure** (`roadSurface.Friction`, its own type: constant, regions, or grid). Any height shape can then be paired with any friction pattern: a split-μ patch on a banked road, for example. Q025 asks whether to keep this.
- **Grade and bank for today's models:** a helper, `fcn_VD_surfaceNormalToGradeBank(surfaceNormals, vehicleHeading)`, gives each tire's grade and bank in the vehicle's own axes. The existing `road_properties` code can then use the new lookup before the models are rebuilt (README B1).

## 3. What changes in the models (not part of the first build)

- `fcn_VD_dt7dofModel` keeps its `friction_coefficient` input. A caller fills it from the lookup instead of from outside, so the model itself does not change at first.
- Normal forces on grades and banks are taken per tire, not one angle for the whole car. That change goes in with the tire-model work (W032) and W017.
- Heights matter only once there is a suspension model. Until then they are returned and plotted, and they let a test check the normals against the heights.

## 4. The first surface types

| Type | Fields (besides `Type`) | Used for |
|---|---|---|
| `flat` | `Height` (default 0) | the default: everything as today |
| `plane` | `Height`, `GradeAngle`, `BankAngle`, `HeadingOfGrade` (rad) | a steady grade and/or cross slope; checks the normal math exactly |
| `step` | `Height`, `Position` (a line: a point and a direction), `RampLength` (m, default 0.05) | a curb or pothole edge. The edge is a short ramp, not a jump, so the normal is defined everywhere; `RampLength` sets how sharp it is |
| `bump` | `Center`, `Length`, `Height`, `Width` (Inf = across the whole road) | a speed bump or hump: one cosine bump, smooth |
| `sine` | `Amplitude`, `Wavelength`, `Direction`, `Phase` | a washboard road; a frequency-response input for the suspension |
| `grid` | `X` (vector), `Y` (vector), `Z` (matrix), `Method` ('linear' or 'cubic') | measured or generated terrain; `griddedInterpolant`. 'cubic' gives smooth normals; 'linear' gives flat facets, like a mesh |
| `tiles` (later) | a folder of grid tiles and an index | large maps (the Test Track), loading only the tiles near the vehicle; the "database call" of old, kept inside the lookup |

Friction layer (`roadSurface.Friction.Type`):
- `constant` (`Value`, default 0.9);
- `regions` (polygons in `[X Y]`, each with its μ; points outside use `DefaultValue`): split-μ, ice patches, wet lanes;
- `grid` (as for heights, `Method` 'nearest' or 'linear').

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
8. Friction `regions`: a point inside each polygon gets that μ; a point outside gets the default; split-μ gives left and right tires different μ.
9. Points off a `grid`: a clear rule (default: the nearest edge value, with one warning per call), never NaN.
10. N = 1, 4 and 1000 points (vectorized, no loop per point); fast mode gives the same answer; bad inputs give clear errors.
11. `fcn_VD_surfaceNormalToGradeBank`: on a `plane`, it returns the plane's grade and bank for headings of 0, 90 and 180 deg.

## 7. Plan

1. Sean reviews this note and answers Q025.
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

**Q025 (Claude to user, 2026-12-03 12:10).** Should friction be a separate layer inside the same road structure (section 2)?
- A *(Recommended)*: yes, `roadSurface.Friction` with its own type. Any shape pairs with any friction pattern, and one call returns height, normal and μ together, as the request asks.
- B: friction comes from a separate lookup and function. Cleaner if friction maps will come from a different source (for example a live friction estimate), but two calls everywhere.

## Change log

- 2026-12-03 12:10, Claude: first draft (W030, D026).

## Sources

- Request `Documents/Claude/requests/from_VDCore_2026-12-03_b.md` §2 (Sean's words of 2026-12-02 and 17:45).
- Sean's ASIDE in the VDClass chat, 2026-12-03 10:32 (recorded in `work_queue.md`, W030).
- Existing code: `Functions/dt7dof_MATLAB/fcn_VD_dt7dofModel.m` (friction input), `fcn_VD_dtNormalForce.m` (`road_properties` grade and bank), `fcn_udpDB2V_receiveFriction` (the old database call).
- README C1, C5, C7, B1; D015 (one list in one place, by name).
