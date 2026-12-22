# Design: tire models (`Functions/TireModels/`)

*Words: a **tire model** turns how a tire slips into the forces it makes. **Slip** means the slip angle (sideways) and the slip ratio (along the tire). A **tire family** is one model's formula (linear, brush, ...); **tire parameters** are the numbers one tire puts into it.*

**Status:** DESIGN. Drafted by Claude 2026-12-03 12:09 for W032 (VDC-W070, request `from_VDCore_2026-12-03_b.md` §1; D026). Nothing built yet.

## Review now

- **(Claude to user)** Sections 2–5 (the interface), section 6 (the first models) and section 8 (code tests). Then Q023 and Q024 under "Open questions".

## 1. What it is for

- The models now use two tire formulas, each copied into the model's own folder:
  - a linear tire in st2dof (`fcn_VD_st2dofTireForcesLinear`);
  - the combined-slip brush tire (Svendenius) in st5dof and dt7dof (`fcn_VD_stTireForceBrush`, `fcn_VD_dtTireForceBrush`, and their aligning moments).
- Their stiffnesses are fixed numbers. Normal force (Fz) enters only through the friction limit, and in st2dof only through the static axle load.
- Sean's reason for this work (2026-12-02 16:54): models are needed "that can handle variations in normal Force on the tire", for a coming suspension model with dynamics at each of the four tires. Tire models are also the subject of HW2 (W023).
- Goal: **one folder, one interface, the tire family chosen by name**. A vehicle model can then swap tires the way it swaps steering controllers (D015), and a homework can ask students to compare families on the same maneuver.

## 2. The interface: one function, the family chosen by name

The pattern is the steering-controller pattern (D015, D016), so there is one list in one place:

```matlab
tireInfo  = fcn_VD_tireModel('brush')            % what this family needs
allModels = fcn_VD_tireModel('list')             % {'linear', 'brush', ...}

[tireForces, nextTireStates, tireOutputs] = fcn_VD_tireModel(tireModelName, ...
        tireSlips, normalForces, frictionCoefficients, tireParameters, ...
        (TireStates=...), (DeltaT=...), (FigNum=...))
```

- An **EDIT HERE** block at the top lists each family: its name, its parameter names, its state names and initial states (LuGre has states; the others have none), and a one-line description.
- Each family is one `case` in the function. Adding a family means adding one row and one case; no vehicle model changes.
- `tireInfo` (the call with only a name) returns `Type`, `ParameterNames`, `NumStates`, `StateNames`, `InitialStates` and `Description`, as `fcn_VD_steeringController` does.
- Name=Value for all settings (README C7). `FigNum = -1` is fast mode.

## 3. Inputs

All per-tire inputs have **one row per tire**: 2 rows for a single-track model (front, rear), 4 rows for a double-track model in the order **FL RL RR FR** (README C5). The function does not know how many tires the vehicle has; it takes N rows.

| Input | Size | Units | Meaning |
|---|---|---|---|
| `tireSlips` | N x 2 | [rad, -] | `[slipAngle slipRatio]` for each tire. Sign: Fy = −Cα·α for small α (the sign of today's linear and brush tires; Sean's 2026-11-11 fix). Slip ratio positive when driving (the wheel turns faster than it rolls). |
| `normalForces` | N x 1 | N | Fz on each tire, from any source: static loads, quasi-static load transfer (`fcn_VD_dtNormalForce`), or a later suspension model. **This is what makes load-dependent forces possible.** Fz ≤ 0 (wheel in the air) gives zero force. |
| `frictionCoefficients` | N x 1 | - | μ under each tire, from the road-surface lookup (`Documentation_VDClass_RoadSurface.md`) or a constant. |
| `tireParameters` | N x 1 struct array | - | One structure per tire, so the front and rear tires (or one worn tire) can differ. Field names come from the family's `ParameterNames` (section 5). |

- **Slips are computed outside**, by one shared helper, `fcn_VD_tireSlips(wheelVelocitiesInTireFrame, wheelSpeeds, effectiveRadii)` → N x 2. Every family then sees the same slip definitions, and a model that already has slips (st2dof has only slip angles; it passes a zero slip ratio) skips the helper.
- Why slips and not velocities: the textbook forms of each family are written in slips, so the code can be checked against the book line by line. The cost is that slip ratio is undefined near zero speed. The helper handles that once, for every family, rather than in each one: below a small speed it holds the slip at zero (to be tested, section 8).

## 4. Outputs

- `tireForces`: N x 3, `[Fx Fy Mz]` in each **tire's own axes** (ISO: x along the wheel's heading, y to its left, z up; README C1). Fx and Fy are in N, Mz (aligning moment) in N·m. A family without an aligning moment returns Mz = 0.
- `nextTireStates`: N x NumStates (N x 0 for families without states). The caller passes them back in at the next step, as with the PID controller states (D016).
- `tireOutputs`: a structure of extras for plots and grading: `CorneringStiffness` (N x 1, after the load dependence), `FrictionUsed` (N x 1, |F|/(μ·Fz), from 0 to 1), `IsSliding` (N x 1 logical).
- Turning tire-frame forces into body-frame forces (through the steering angle) stays in the vehicle model, as it does today.

## 5. Load-dependent stiffness

- Today, in st2dof: Cα = (cornering coefficient) × (static axle load). The coefficient is the vehicle field `TireFrontCorneringCoefficient` (1/rad, typically 10–14), so the stiffness is **proportional** to Fz and fixed at the static load.
- Real tires are **degressive**: stiffness grows more slowly than Fz. This matters for load transfer: moving load from the inside tire to the outside tire then lowers the axle's total stiffness. That is the effect that makes load transfer change handling.
- Proposed, per tire (Q023 chooses):
  - `CorneringCoefficient` c (1/rad), the same meaning as the vehicle field today;
  - `NominalLoad` Fz0 (N);
  - `LoadSensitivity` k (-, 0 = proportional, as today; about 0.1–0.3 for passenger tires, **estimate E**, to check against VDCore's lessons);
  - Cα(Fz) = c · Fz · (1 − k · (Fz − Fz0)/Fz0), held at zero or above.
- The same form gives the longitudinal stiffness Cx, with its own coefficient.
- With k = 0 and Fz at the static load, the new linear family gives exactly today's st2dof forces. That is a code test (section 8), so nothing that works now changes (README B1).

## 6. The first families

| Name | Formula | States | Source | Notes |
|---|---|---|---|---|
| `linear` | Fx = Cx·κ, Fy = −Cα·α, Mz = 0; no friction limit | 0 | today's st2dof | For controllers and checks; shows what saturation leaves out. |
| `brush` | Combined-slip brush, adhesion plus sliding; aligning moment from the same pressure distribution | 0 | Svendenius (today's st5dof/dt7dof copies) | Computed for \|α\| and multiplied by sign(α), which fixes B001 inside the new function (Q013 decides the old copies). |
| `magicFormula` (later) | Pacejka's Magic Formula, simplified (B, C, D, E per direction) | 0 | VDCore lessons | Parameters named after the book's. |
| `LuGre` (later) | Dynamic friction model with bristle states | 1–2 per tire | VDCore lessons | Needs `DeltaT`. The reason the interface carries states. |

## 7. How it joins the models (not part of the first build)

- The old functions keep working as they are (README B1). Moving the models onto the new interface is W017's merge of the st/dt duplicates, one model at a time, each checked against its old output.
- Each model gets a `TireModelName` option (default: the family it uses today), so the default results do not change.
- Normal forces come from `fcn_VD_dtNormalForce` today. A suspension model later only has to supply a different `normalForces`.

## 8. Code tests (`script_test_fcn_VD_tireModel.m`)

Checked by the script, not by a person:
1. Zero slip gives zero Fx, Fy, Mz, for every family.
2. Odd symmetry: Fy(−α) = −Fy(α), and Mz too (this would have caught B001).
3. Small slips: brush matches linear within 1% when α < 0.5 deg.
4. Friction limit: sqrt(Fx² + Fy²) ≤ μ·Fz (plus rounding), for every family except linear, over a grid of slips and loads.
5. Load dependence: with k = 0, the stiffness is exactly proportional to Fz; with k > 0, doubling Fz less than doubles Cα.
6. Matches today's code: `linear` reproduces `fcn_VD_st2dofTireForcesLinear`, and `brush` reproduces `fcn_VD_dtTireForceBrush` at positive slips (wheel rows reordered from FL FR RL RR to FL RL RR FR).
7. A wheel in the air (Fz ≤ 0) gives zero force and no NaN.
8. N = 1, 2 and 4 tires, and mixed parameters per tire.
9. The `tireSlips` helper near zero speed: no NaN or Inf.
10. Bad inputs (wrong row counts, an unknown name, missing parameters) give clear errors; fast mode gives the same answer.

## 9. Plan

1. Sean reviews this note and answers Q023 and Q024.
2. `fcn_VD_tireModel` with `linear` and `brush`, plus `fcn_VD_tireSlips`, and their test scripts (section 8).
3. A demo for HW2: Fy against α for three loads, linear and brush; then the friction circle.
4. `magicFormula`, then `LuGre`, as HW2 needs them (W023).
5. Models move onto the interface under W017.

## Tests for the user

Key: see `Documentation_VDClass_template.md`.

(none yet. After step 2 of the plan, one T-step will ask Sean whether the Fy–α curves for three loads look like the lecture's.)

## Open questions

Key: see `Documentation_VDClass_template.md`.

### Question list

**Q023 (Claude to user, 2026-12-03 12:09).** How should cornering stiffness depend on normal force (section 5)?
- A *(Recommended)*: the degressive form Cα = c·Fz·(1 − k·(Fz − Fz0)/Fz0). With k = 0 it is today's proportional rule exactly; k is one number per tire, easy for students to vary in HW2.
- B: proportional only (k = 0 always), as today. Simpler, but load transfer then does not change the axle's total stiffness, which is the effect Sean wants to show.
- C: Pacejka's form Cα = c1·sin(2·atan(Fz/c2)). Closer to measured tires, but its two numbers are harder to explain and to find for a student's vehicle.

**Q024 (Claude to user, 2026-12-03 12:09).** Where do the tire parameters live (section 3)?
- A *(Recommended)*: a new `Tire` part of the vehicle structure, `vehicleParameters.TireFront` and `vehicleParameters.TireRear` (each with the family's fields), filled with defaults from the existing cornering coefficients. One vehicle file then holds everything, and `fcn_VD_getStudentVehicle` asks for nothing new.
- B: a separate tire structure, passed next to the vehicle. Easier to swap tires between vehicles, but one more input everywhere.

## Change log

- 2026-12-03 12:09, Claude: first draft (W032, D026).

## Sources

- Request `Documents/Claude/requests/from_VDCore_2026-12-03_b.md` §1 (Sean's words of 2026-12-02 16:54).
- Existing code: `Functions/st2dof_MATLAB/fcn_VD_st2dofTireForcesLinear.m`, `Functions/dt7dof_MATLAB/fcn_VD_dtTireForceBrush.m`, `fcn_VD_dtCombinedSlip.m`, `fcn_VD_dtNormalForce.m`, `fcn_VD_dtAligningMomentBrush.m` (B001).
- J. Svendenius, *Tire Models for Use in Braking Applications*, licentiate thesis ISRN LUTFD2/TFRT--3232--SE, Lund Institute of Technology, November 2003 (the brush model; equations and pages in `fcn_VD_tireBrush`). The vehicle models' code also cites his later *Tire Modeling and Friction Estimation* (eq. 4.10–4.18), not checked here.
- H. B. Pacejka, *Tire and Vehicle Dynamics* (Magic Formula; load sensitivity).
- README C1, C5, C7, B1; D015, D016 (the controller-by-name pattern).
