Taken: W032 (VDC-W070, tire models), W030 (VDC-W071, road surface; merged with Sean's 10:32 ASIDE) (2026-12-03 11:15)

# Change request: from VDCore to VDClass, 2026-12-03 (b): tire models and road surfaces

Who asked and when: Sean Brennan (repo owner), VDCore chat 2026-12-03 10:28, "Q104 (A) then, but as noted with your corrections" (VDC-D115). Written by Claude in the VDCore session, 2026-12-03 10:29. Follows `from_VDCore_2026-12-03.md` (the main hand-off); these two items were left out of it by mistake.

The VDClass session gives each item its OWN VDClass ID and writes one line at the top of this file: `Taken: W### … (date time)`. VDCore IDs (`VDC-W070`) are references only. Both fit under VDClass W016 (component families: `TireModels/`, `RoadSurfaces/`); merging them into W016 is VDClass's choice.

## 1. VDC-W070: shared tire-model folder with load-dependent tire forces
- Stage 3 (new quantity). Agreed by Sean 2026-12-02 17:29 ("Question 097, a").
- Why, in Sean's words (2026-12-02 16:54): "one of the things that's missing in the class and may become pretty important soon is the need for a model that can handle variations in normal Force on the tire... driven by a possible creation of a new model that includes suspension Dynamics on each of the four tires".
- What Claude found (2026-12-02 16:55, reading only):
  - The models use only linear tires (st2dof) and the combined-slip brush model (st5dof, dt7dof). The brush model is copied into each model's folder.
  - LuGre and Magic Formula exist only in VDCore's lesson material.
  - There is no tire folder.
  - Normal force is quasi-static load transfer (`fcn_VD_dtNormalForce`).
  - The brush stiffnesses `Cx`, `Ca` are constant; only the friction limit sees Fz.
- Plan:
  1. A short design note first.
  2. Then `Functions/TireModels/` with one interface (model chosen by name), normal forces as an input, load-dependent stiffness, wheel order per README C5.
- Done when: Sean agrees the design note; then the folder, the interface and tests pass.

## 2. VDC-W071: road-surface lookup (height, normal vector and friction by position)
- Stage 3. Agreed by Sean 2026-12-02 17:29.
- Why, in Sean's words: "there's a class of inputs that's missing that we need to think about, namely the vertical profile of the road... This ends up looking a lot like the friction lookup table where the tires geographic position on the road maps to a vertical height and friction, instead of just friction. We'd need to develop supporting functions and some test cases around methods of looking up the data. Previously, that was pushed outside of the function into what was essentially a database call".
- The interface, in Sean's words (2026-12-02 17:45): "Instead of slope, perhaps we could say normal vector instead? This allows us to specify both the cross slope and the grade immediately at the point of each tire. And because those terms are widely abused, and because the word normal vector is very clearly defined for a mesh, that's why I'm suggesting simply returning the normal vector in 3D directly underneath each tire's contact patch."
- Today:
  - `fcn_VD_dt7dofModel` takes `friction_coefficient` (4x1) as an input from outside.
  - `road_properties` holds only grade and bank.
  - The UDP database (`fcn_udpDB2V_receiveFriction`) is the old outside lookup.
- Plan:
  1. A design note, written together with section 1: one road-surface interface. Input: each tire's ENU position. Output per tire: height, the unit 3D surface normal (ENU) under the contact patch, and friction.
  2. Lookup methods to compare: gridded interpolation, map tiles, and analytic test roads (step, bump, sine, split-mu).
  3. Test cases first.
- Done when: Sean agrees the design note; then the lookup functions and their tests pass.

## 3. What VDCore needs back
Nothing directly. These feed W051 (VDClass W023, the tire-model homework "HW2") and any later suspension model.
