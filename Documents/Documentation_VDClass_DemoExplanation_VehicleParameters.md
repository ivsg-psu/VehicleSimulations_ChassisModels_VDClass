# Demo explanation: view and edit vehicle parameters (menu item "vehicleParameters")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_vehicleParameters.m`; the menu is `fcn_VD_getStudentVehicle`, and what each parameter means is in its header and in `README.md`, "Vehicle and road parameters".*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the script; the demo waits for the user's answers, so it was not run for this doc and there is no figure.

## Review now
- **(Claude to user)** Nothing to decide.

## 1. What it is for

**The question the demo answers:** where do a vehicle's numbers come from, and how does a student change them? Every VDClass model reads one structure of vehicle parameters (mass, inertia, wheelbase, CG position, tire markings and pressures, and more). This demo opens the menu that shows and edits them.

## 2. What to notice

1. **It works on a copy.** The demo copies the Prius file to the computer's temporary folder and opens the menu on that copy, so the file in `Data` is never changed. The last line it prints says where the edited copy is.
2. **The menu** (`fcn_VD_getStudentVehicle(file, figNum)`) lists each parameter with its value, its units and a line of help text, and lets the user change one at a time. Any figure number opens it; `-1` only loads the file, with no menu (that is how every other demo and test loads the Prius).
3. **The result** is printed at the end (`disp(vehicleParameters)`): the same structure every model takes as its `vehicleParameters` input.

**What to take away:** to simulate your own vehicle, give `fcn_VD_getStudentVehicle` your own file instead of the copy, and pass the structure it returns to any model.

## 3. Design questions and choices

1. **Why a copy in the temporary folder?** So running a demo can never change the repo's data (raw data is never modified), and a student who experiments loses nothing.
2. **Why the Prius?** Every VDClass demo uses the 2013 Prius, so numbers can be compared across demos.
3. **Why a menu, not a script of assignments?** Students meet the parameters one at a time, with their units and meaning beside them.

**Left out on purpose:**
- **Derived parameters** (such as the brush-tire stiffnesses from the sidewall markings): worked out by `fcn_VD_brushModelParameters` and `fcn_VD_processParameters`, shown in the brake-and-swerve demo's step 1.

## Plan
1. ~~The demo.~~ Done 2026-12-05.
2. ~~This explanation (W082).~~ Draft 2026-12-11.

## Tests for the user
(none: `script_test_fcn_VD_getStudentVehicle` checks the loading; the menu itself is interactive)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the script and the function's header.

## Sources
- `DemoScripts/script_demo_VD_vehicleParameters.m`; `Functions/Parameters/fcn_VD_getStudentVehicle.m`.
