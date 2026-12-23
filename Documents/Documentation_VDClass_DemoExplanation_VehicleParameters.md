# Demo explanation: view and edit vehicle parameters (menu item "vehicleParameters")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_vehicleParameters.m` (menu: "Vehicle parameters: view and edit them in a stepped window (fcn_VD_vehicleParameterWindow), on a COPY"); the window is `fcn_VD_vehicleParameterWindow`; what each parameter means is in `fcn_VD_vehicleParameterTemplate` and in `README.md`, "Vehicle and road parameters".*

**Status:** DRAFT, 2026-12-18, Sean Brennan (drafted with Claude, W127). Rewritten for the stepped window (D185); the command-window menu of the 2026-12-11 draft is still there, as `fcn_VD_getStudentVehicle`. Sean tried the window on 2026-12-18 (T007): two labels renamed, two mass checks added.

## Review now
- **(Claude to user)** Nothing to decide.

## 1. What it is for

**The question the demo answers:** where do a vehicle's numbers come from, and how does a student change them? Every VDClass model reads one structure of vehicle parameters (mass, inertia, wheelbase, CG position, tire markings, the steering axis, and more). This demo opens a window that shows them one group at a time, draws what they mean, and checks that they fit together before saving.

## 2. What to notice

1. **It works on a copy.** The demo copies the Prius file to the computer's temporary folder and opens the window on that copy, so the file in `Data` is never changed. Save writes back to the copy; the last line printed says where it is.
2. **Seven steps, one group each:** Vehicle, Masses, Lengths and CG, Inertia, Tires and steering, Engine, Check and save. The list on the left jumps to any step; Back and Next walk through them. The current step is marked by a triangle as well as by the highlight.
3. **Each step's table** gives the field, its value and its units; the selected field's meaning is in the box below. Type a new value into the Value column. A value outside the field's allowed range, or text where a number is needed, is refused: the old value stays, and the message line (with a warning sign) says why.
4. **The drawing redraws as values change, to scale.** The selected field's dimension is thick and orange; click any dimension to select its row. Every arrow points in a positive direction (forward, up, left).

   ![Step 3, lengths and CG: the car from the side and from above, to scale; the CG distance from the rear axle is selected (orange)](../Images/DemoExplanation_VehicleParameters_lengthsStep.png)

   ![Step 5, tires and steering: the front tire from the front (section from the sidewall marking, kingpin inclination angle, scrub radius) and from the side (caster angle, mechanical trail, pneumatic trail), to scale](../Images/DemoExplanation_VehicleParameters_tireStep.png)

5. **Check and save** lists every change (field, value in the file, value now), values worked out from the fields, and warnings where fields disagree. For the Prius file as it is, two warnings show:
   - the CG position puts 60.4% of the weight on the front axle, the axle masses 55.5% (bug B005: which is right is still open);
   - torque x speed / 5252 gives 104 hp at peak power, against the file's 134 hp (probably the hybrid's combined system power, not the engine alone).
   Masses that cannot be right together are warned too: gross mass below curb mass, or the mass used outside curb to gross.
6. **Save rebuilds the tire structures** (`TireFront`, `TireRear`) from the new values first, so a changed cornering coefficient reaches the tire models.

**What to take away:** to simulate your own vehicle, give `fcn_VD_vehicleParameterWindow` your own file instead of the copy, and pass the structure it returns to any model.

## 3. Design questions and choices

1. **Why a copy in the temporary folder?** So running a demo can never change the repo's data (raw data is never modified), and a student who experiments loses nothing.
2. **Why the Prius?** Every VDClass demo uses the 2013 Prius, so numbers can be compared across demos.
3. **Why steps by parameter group, a table and a drawing?** Sean's choice among fifteen sketched layouts (D185, Q215 to Q217): the input table of one sketch, the topic-by-topic steps of another, the drawing of a third. A student meets the numbers a group at a time and sees what each one measures.
4. **Why checks at the end, and not only ranges per field?** Each field can be inside its own range while the fields disagree with each other (axle masses against the CG, gross against curb). Only the whole set shows that.
5. **One list of fields:** the window and the older menu read the same template, `fcn_VD_vehicleParameterTemplate`, so a field added there appears in both, with its meaning and units, even for files saved before it existed.

**Left out on purpose:**
- **The tire structures themselves** (`TireFront`, `TireRear`, the anchors of the tire models): rebuilt on save, not shown; a step for them may come with the tire work (card #2).
- **Derived brush-tire stiffnesses** (from the sidewall marking): worked out by `fcn_VD_brushModelParameters` and `fcn_VD_processParameters`, shown in the brake-and-swerve demo's step 1.

## Plan
1. ~~The demo.~~ Done 2026-12-05 (the menu).
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~The stepped window (W127).~~ Built 2026-12-18; the demo opens it.

## Tests for the user
- T007 (2026-12-18): Sean tried the window. Results: "kingpin" and "caster" labels renamed to "kingpin inclination angle" and "caster angle"; the checks at the end liked ("Warnings were thrown when I tried to give unrealistic values! Very nice."); two mass checks added.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-23, Claude (W147): the two pictures of the window redrawn with solid lines.
- 2026-12-18, Claude: rewritten for the stepped window (W127, D185); T007's results.
- 2026-12-11, Claude: first write (W082, D114), from the script and the function's header.

## Sources
- `DemoScripts/script_demo_VD_vehicleParameters.m`; `Functions/Parameters/fcn_VD_vehicleParameterWindow.m`; `Functions/Parameters/fcn_VD_vehicleParameterTemplate.m`; `Functions/Parameters/fcn_VD_getStudentVehicle.m`.
