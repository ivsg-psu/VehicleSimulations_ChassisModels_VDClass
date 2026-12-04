
# VehicleSimulations_ChassisModels_VDClass

<!--
The following template is based on:
Best-README-Template
Search for this, and you will find!
>
<!-- PROJECT LOGO -->
<br />
<p align="center">
  <!-- <a href="https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass">
    <img src="images/logo.png" alt="Logo" width="80" height="80">
  </a> -->

  <h2 align="center"> VehicleSimulations_ChassisModels_VDClass
  </h2>

  <!-- pre align="center">
    (a picture for the top of this page is still to be chosen)
  </pre -->

  <p align="center">
    The purpose of this code is to simulate vehicle chassis dynamics, mainly for research: vehicle models from a kinematic point mass up to a 7-degree-of-freedom double-track model, in MATLAB and Simulink, together with the parts a model needs (tire models, simple path-tracking controllers, road surfaces) and tools to plot, test and assess them. It is also used, for the first time in 2026, for homework in Sean Brennan's vehicle dynamics class at Penn State.
    <br />
    <!-- a href="https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass"><strong>Explore the docs »</strong></a>
    <br />
    <br />
    <a href="https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass/tree/main/Documents">View Demo</a>
    <a href="https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass/issues">Report Bug</a>
    <a href="https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass/issues">Request Feature</a -->
  </p>
</p>

***

<!-- TABLE OF CONTENTS -->
<details open="open">
  <summary><h2 style="display: inline-block">Table of Contents</h2></summary>
  <ol>
    <li>
      <a href="#about-the-project">About the Project</a>
    </li>
    <li>
      <a href="#how-a-simulation-works">How a Simulation Works</a>
    </li>
    <li>
      <a href="#getting-started">Getting Started</a>
      <ul>
        <li><a href="#installation">Installation</a></li>
      </ul>
    </li>
    <li><a href="structure">Repo Structure</a>
      <ul>
        <li><a href="#directories">Top-Level Directories</li>
        <li><a href="#dependencies">Dependencies</li>
      </ul>
    </li>
    <li><a href="#functions">Functions</li>
      <ul>
        <li><a href="#chassis-models">Chassis Models</li>
        <li><a href="#path-tracking-controllers">Path-Tracking Controllers</li>
        <li><a href="#assessing-path-and-trajectory-tracking">Assessing Path and Trajectory Tracking</li>
        <li><a href="#support-functions">Support Functions</li>
        <li><a href="#old-and-deprecated-code">OLD and DEPRECATED Code</li>
      </ul>
    <li><a href="#usage">Usage</a></li>
     <ul>
     <li><a href="#general-usage">General Usage</li>
     <li><a href="#examples">Examples</li>
     </ul>
    <li><a href="#license">License</a></li>
    <li><a href="#contact">Contact</a></li>
  </ol>
</details>

***

<!-- ABOUT THE PROJECT -->
## About The Project

<!--[![Product Name Screen Shot][product-screenshot]](https://example.com)-->

VDClass ("vehicle dynamics, class") is a vehicle simulation library used mainly for research. It is the bottom layer that other vehicle-dynamics repos build on, and it depends on none of them. So the question that guides its design is: **what makes it easier for people who need tools to simulate a vehicle (and, to a small extent here, to automate one) to use?**

What this repo does **not** try to be: a library of advanced steering control. Other IVSG repos go deeply into that (model predictive control, speed- and friction-aware path planning, and more). The controllers here, and the tools to assess and tune them, are kept simple on purpose. They are there so that the simulation tools can be exercised properly in closed loop, not to develop controllers.

A user, or anyone learning vehicle dynamics, can start with the simplest model of a car and step up to more detailed ones, each written so that its equations can be read in the code:

* Kinematic models: a point mass, and a kinematic bicycle (no tire forces).
* Single-track ("bicycle") models: st2dof (lateral velocity and yaw rate, linear tires) and st5dof (adds longitudinal speed and the front and rear wheel speeds).
* Double-track model: dt7dof (four wheels, load transfer, brush tire model).
* A first-order engine model.

Most models exist in MATLAB and in Simulink, and the two versions are tested against each other. Around the models are the parts they use, each tested on its own: tire models, path-tracking (steering) controllers with closed-loop simulations, reference paths for standard maneuvers (lane change, intersection corner), and plotting tools.

* Inputs: a vehicle's parameters (mass, inertia, axle distances, tire stiffness, ...), its starting state, and its inputs over time (steering, wheel torques) or a controller and a reference path to follow.
* Outputs: the vehicle's states over time (speeds, yaw rate, position and heading), tire forces, and tracking errors, with plots of each.

How the code is laid out, and the rules it is written to, are in the next sections.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- HOW A SIMULATION WORKS -->
## How a simulation works

Every simulation in this library passes signals through the same five stages, left to right. A **stage** is a group of functions; the arrows are the **signals** that pass between them (states, steering, errors). The function names in italics are the main VDClass functions for each stage, without their `fcn_VD_` prefix.

![Top-level signal flow: maneuvers, driver, chassis model, then assessment and plotting](Images/VDClass_signalFlow_topLevel.svg)

| Stage | What it does | Where to look |
|---|---|---|
| Maneuvers | Says what the vehicle should do. It produces two kinds of signal: **paths and trajectories** (lane change, intersection corner), which go to the driver to follow; and **open-loop commands** (steering and throttle over time), which go straight into the chassis model | `Functions/VD_Utilities/` (`fcn_VD_fillStandardReferencePath`, `fcn_VD_steeringFillTestCase`) |
| Driver | A driver-like controller: turns the reference path and the vehicle's current states into a steering command (later also throttle and brake) | `Functions/Controllers/` (`fcn_VD_steeringController`) |
| Chassis model | The vehicle itself: from its inputs and parameters, its states over time | `Functions/<model>_MATLAB/` and `Functions/<model>_Simulink/` (point mass, kinematic bicycle, st2dof, st5dof, dt7dof) |
| Assessment | Turns the outputs into numbers and pass/fail: tracking error, steering limits, and tuning a controller's settings | `Functions/Controllers/` (`fcn_VD_pathTrackingError`, `fcn_VD_driverAssessment`, `fcn_VD_evaluateSteeringController`, `fcn_VD_tuneSteeringController`) |
| Plotting | Shows the signals over time and the path driven | `Functions/VD_plot/` (`fcn_VD_plotTime...`, `fcn_VD_plotTrajectory`) |

Two loops close the flow. In **closed loop**, the vehicle's states go back to the driver at every time step, so it can correct its steering. In **tuning** (dashed), the assessment tries many driver settings and keeps the best one. An **open-loop** run has no driver: the maneuver's open-loop commands go straight into the chassis model (the lower arrow).

### Inside a chassis model: one time step

Each chassis model is solved one time step at a time by a Runge-Kutta (RK4) solver. The picture shows the single-track model st2dof; the other models have the same shape, with more parts in the middle (for example dt7dof adds load transfer and wheel spin).

![Inside a chassis model: one RK4 time step of st2dof](Images/VDClass_signalFlow_chassisRK4Step.svg)

* The signals coming in (plain text at the top) are the state at step k, the steering from the Driver stage (held constant over the step), and the parameters (vehicle, speed, road).
* The **derivative function** (`fcn_VD_st2dofDerivatives`) chains the parts of the model: slip angles at each tire, then tire forces, then the body's motion (lateral velocity and yaw rate), then its motion on the map (X, Y, heading). The solver (`fcn_VD_RungeKutta`) calls it four times per step.
* The result is the state at step k+1. It is saved, and becomes step k of the next time step.
* The coral parts are the ones that can be swapped by name, the same way controllers are chosen (see [How the simulation code is organized](#how-the-simulation-code-is-organized)): for example a linear or a brush tire model.

The demos in `script_demo_VD.m` follow these two pictures: the first ones walk one path through the stages, and later ones show the choices inside each stage (a menu of these demos is being built).

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- CODE DEVELOPMENT GUIDELINES -->
## Code development guidelines

These guidelines apply to VDCore, VDClass, and the semester repo (now 2026Fall). The same text is in all three READMEs; change all three together. They were set by Sean Brennan on 2026-12-02. Part A is in order of importance: when two tasks compete, the one that serves the higher guideline comes first. Parts B to E say how to apply Part A.

### A. Priorities, most important first

1. **What already works should keep working.**
   - 1a. Every function file (`fcn_...`) and every Simulink model has its own test script, beside it. Internal helper functions are tested through their parent function's script. Scripts are tested by running them. Files named `OLD_...` and files in `DEPRECATED/` are not tested (see E3, E4).
   - 1b. The tests include the expected usage scenarios, taken from the shared standard test cases (D2).
   - 1c. After a change, the tests run for every function the change can affect: the changed function, its callers, and what it calls.
   - 1d. Anything that breaks a test today becomes a test case for tomorrow.
   - 1e. A test script is created when its function is created (placeholders are fine), so that errors found during development have a place to land. Tests drive development; they are not added at the end.
2. **Quality before quantity.**
   - 2a. Code is clearly functionalized. Each function checks its inputs (MATLAB's `arguments` block, or the DebugTools checker) and clearly describes its outputs. No function passes a variable along while ignoring its type or shape: a column is indexed as a column (`x(:,1)`), not by element (`x(1)`). **Fast mode:** where it can, a function lets its caller skip input checks and other verification for speed (in IVSG functions: `FigNum = -1`, or the `MATLABFLAG_<REPO>_FLAG_CHECK_INPUTS` flag). A caller who turns checks off is expected to have validated the inputs higher in the call stack, and takes responsibility for them. Each test script includes a fast-mode case showing the same results with checks on and off.
   - 2b. When the same logic appears in two or more places, it becomes a shared helper function: explicit, well scoped, and tested.
   - 2c. Related variables are passed together in structures organized by topic (for example vehicle parameters, controller parameters, vehicle states), so a user can see which functions are affected when a new assumption needs a new variable.
3. **When adding quantity (for example, a new group of functions), keep the scope of the addition very clear.**
   - 3a. A function's name leads the user directly to the folder or subfolder where it is found, and folders follow one organizational rule across the repo.
   - 3b. **Interface changes are deliberate, never incidental.** New functionality is added with the smallest change to existing inputs and outputs: a new dimension in data organized by columns (or rows) goes in trailing columns (or rows), never at the front, and existing arguments are not reordered just to make room. An interface *should* change when the change is itself an improvement under Part A, for example replacing a run of single parameters with a topic structure (2c). Such a change is made under B1 (build beside, retire the old) and E1 (listed with its test).

### B. Tie-breakers when two guidelines pull apart

- B1. **Build beside, then retire.** A function whose interface must change is rebuilt as a new function beside the old one. The old one keeps working, with its tests, until every caller has moved to the new one; then it is retired (E3).
- B2. **Vectors inside solvers, names at boundaries.** Inside an integrator (Runge-Kutta, Simulink) the states are one column vector. Wherever a person reads or writes states, they are a structure with named fields, made by the model's own conversion function. Code outside those conversion functions never picks a state by its number.
- B3. **Deadlines.** A deadline may move one task ahead of its stage, but never past Part A1 (keep working) for the code that task touches.
- B4. **MATLAB and Simulink run the same code.** Simulink blocks call the same MATLAB functions where they can, and MATLAB code is written so Simulink can call it (for example, block parameters must be numbers or numeric structures). Simulink models are templates: a test makes a copy of the model (`Simulink.SimulationInput`) and sets parameters only on the copy, never in the saved model. This keeps the template free of fixed values and shows which parameters each test changes.

### C. Conventions

- C1. **Axes and units.** Vehicle body axes: ISO (x forward, y left, z up). Map and track plots: ENU (east, north, up), origin at the Test Track base station. Units: SI (meters, kilograms, seconds); angles in radians inside code, degrees only in labels and printed text.
- C2. **Signs and path errors.** Steering angle is positive to the left; yaw angle and yaw rate are positive counterclockwise seen from above. Errors are measured of the vehicle relative to the reference path, not the reverse: the lateral offset is positive when the vehicle is to the left of the path, and the heading error is the vehicle's heading minus the path's heading at the projected point. The projected point is found by orthogonal projection from the reference path to a chosen point on the vehicle (use the Path library's projection functions; a path can give more than one candidate). Three vehicle points are common: the center of the rear axle (the research community's default, used almost exclusively below 5 m/s), the center of gravity (CG), and a look-ahead point ahead of the vehicle along its longitudinal axis, whose distance is measured from the rear axle (most common) or from the CG (common alternative). **In this repo and its homework, all projections and look-ahead distances use the CG**, as taught in the lectures, for every model.
- C3. **Data layout.** States and other long variables are columns. A single state is an n x 1 column; a time history is N x n (one row per time step, one column per state or signal). New states or signals are added as trailing columns.
- C4. **State order** for all models: global position and heading first `[X Y Phi]`, then body-fixed velocities `[U V r]`, then wheel speeds `[omegaFL omegaRL omegaRR omegaFR]` (wheels 1 to 4, C5), then other states (to be set as models are added). A model without one of these states skips it and keeps the order of the rest (for example, a model with constant U has `[X Y Phi V r]`). Existing models with another order keep working until rebuilt (B1). Model names count degrees of freedom without the pose, as is usual in the field: `[X Y Phi]` comes from a separate step that integrates the body velocities into global coordinates (so dt7dof = `U V r` + 4 wheel speeds; st5dof = `U V r` + front and rear wheel speeds).
- C5. **Wheel numbering and letters:** 1 = FL (front left), 2 = RL (rear left), 3 = RR (rear right), 4 = FR (front right). Wherever wheels are listed, in text, names or columns, they go in this order: FL RL RR FR. Code whose own variables use another order still names each wheel by its letters; reordering such code to match is a cleanup, not a requirement.
- C6. **Field names.** One set of names is used in every structure: `X`, `Y`, `Phi`, `U`, `V`, `r`, `omegaFL`, `omegaRL`, `omegaRR`, `omegaFR` (wheel speeds, each its own state and column, lettered and ordered as in C5; never one 4 x 1 vector), `SteeringAngle` (road wheel angle), `omegaMotor` (motor or engine angular velocity). Single-track (bicycle) models, which have one front and one rear wheel, use `omegaFront` and `omegaRear`; one shared helper maps them to four wheels for plots and comparisons (`omegaFL` = `omegaFR` = `omegaFront`, `omegaRL` = `omegaRR` = `omegaRear`). New names are added to this list before they are used.
- C7. **Argument style: Name=Value.** Positional arguments are error-prone and hard to read, and code that matures here is often ported to Python, where keyword arguments are the norm. So new functions take only their main data inputs by position (a few, in a fixed order; a topic structure counts as one input), and every setting or option as Name=Value (MATLAB `arguments` block, `options.<Name>`), which maps directly to Python keyword arguments. Existing positional functions move to Name=Value under B1: while they move, a library function accepts both forms (old positional calls keep working, new callers use Name=Value), and the positional form is retired (E3) once no caller uses it.
- C8. **Paths and trajectories.** A *path* is an ordered series of points, `[X Y]` or `[X Y Z]`, one point per row: the order of the points gives the direction of travel, and their values give positions in space. A path says where a vehicle can go or where it went, but not when. A *trajectory* says where **and when**: it must have a time column, and by convention time is the first column, `[t X Y]` or `[t X Y Z]`, strictly increasing. Variables are named by what they hold: a variable named `...Path` has no time column, and a variable named `...Trajectory` always has one. The *station* of a point is the distance traveled along a path from its start, so every station needs a reference path to be measured on.

### D. Testing

- D1. Each test script follows the IVSG template sections (demo, test, fast mode, bug cases, fail conditions).
- D2. **Standard test cases** come from one helper function in VDClass, so the range of conditions is the same everywhere and visible in one place; new cases are added only there. They include: zero input and zero state; constant input and constant state; a single sine (one period, zero otherwise); a repeated sine; a pseudo-random binary sequence with random amplitudes and dwell times (fixed seed). Steering amplitudes, as road wheel angle: modest about 3 degrees, severe about 20 degrees, beyond saturation up to the limit, about 25 degrees. Speed: 20 m/s. Vehicle: the 2013 Toyota Prius parameter set (`Data/vehicleParameters_2013ToyotaPriusFour.mat`).
- D3. **Passing.** A MATLAB model and its Simulink twin must agree within the tolerances set in one function (now 1E-6 on every state and input), using the same solver and step (for example, RK4 and ode4 at the same deltaT). When two different models disagree, neither is assumed right: the difference is recorded and investigated.

### E. How changes are made

- E1. **All work is on a branch.** On a branch, any change may be made: new files, changes to a function's inputs, outputs or results, moves, deletes, and changes to `OLD_` and `DEPRECATED/` files. Every change that alters an interface or a result, and every move or delete, is listed in the commit notes with the test that checks it. Prefer retiring (E3) to deleting: a function other code might call is moved to `DEPRECATED/`, not deleted. Deleting is for files nothing calls, exact duplicates, and generated files.
- E2. **Review before merge.** The repo owner tests and reviews each branch; only the repo owner merges into `main`.
- E3. **Retiring a function.** It moves to `DEPRECATED/` as a short wrapper that warns once per MATLAB session (a global flag stops repeated warnings) and then calls its replacement. `DEPRECATED/` exists to catch other code that still calls the old name, with a clear message instead of a crash.
- E4. **`OLD_` files** (prefix or suffix) are reference copies of code being rebuilt elsewhere. They are kept as they are until the replacement is built and tested, then retired. They are not brought up to these guidelines.
- E5. **Done includes documentation.** A change is finished only when the function's header and the README's function list match the code.
- E6. **When unsure, keep going safely.** Take the choice that is easiest to undo, write the assumption down where the next person will see it (commit notes or the work queue), and continue; collect the questions for the repo owner.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- HOW THE SIMULATION CODE IS ORGANIZED -->
## How the simulation code is organized

*Agreed 2026-12-02 (Sean Brennan). Being built now: the folders below marked "planned" do not exist yet.*

A chassis model (kinematic, st2dof, st5dof, dt7dof, ...) describes only the vehicle body and its wheels. Everything else that can be swapped is a **component**, chosen by the caller and passed in, never decided inside the model:

| Component | Folder | What it does | Default |
|---|---|---|---|
| Tire model | `Functions/TireModels/` (planned) | Tire forces from slip, normal load and the friction coefficient at each wheel | linear tire |
| Path-tracking controller | `Functions/PathTrackingControllers/` (planned; now `Functions/Controllers/`) | Steering command from the vehicle state and a reference path | look-ahead controller |
| Road surface | `Functions/RoadSurfaces/` (planned) | Friction coefficient at each wheel's position (X, Y) | uniform road (same friction everywhere) |
| Body to global coordinates | `Functions/Body2GlobalCoordinates_MATLAB/` | Integrates body velocities into the pose `[X Y Phi]` | (one method) |

Rules:
- Each component family has **one interface**: every tire model takes the same inputs and gives the same outputs, and the same for controllers and road surfaces. So any tire model, controller and road surface can be used with any chassis model, in MATLAB and in Simulink (guideline B4).
- The caller passes the chosen components in one structure. A chassis function has no `if` branches for "which tire model" or "which road": it calls the components it is given.
- **Road surfaces.** Road friction affects the vehicle only through the tire forces, so every chassis model always passes a friction coefficient per wheel to its tire model, and that coefficient comes from the chosen road-surface function. The default, a uniform road, returns the same value for every wheel; a road with wet or icy patches looks the value up from each wheel's position. There are no separate "road-dependent" copies of the models, and no optional road argument inside them. Road surfaces that need an outside data source (for example a friction database reached over the network) are non-default road-surface functions; they are kept out of the standard tests, so the library always runs on its own. Each road surface can be plotted, so the user sees the conditions being simulated.
- Each component has its own test script and is tested on its own before it is used in a chassis model (guideline 1a).

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- GETTING STARTED -->
## Getting Started

To get a local copy up and running follow these simple steps.

### Installation

1. Use MATLAB R2025b. The code is tested on R2025b, and the demo warns at install if another release is used. The Simulink models are saved for R2025b. Toolboxes: Simulink, for the Simulink models only.

2. Clone the repo

   ```sh
   git clone https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass
   ```

3. Run the main demo in the root of the folder (script_demo_VD.m). The first time, it downloads the libraries this code needs (see Dependencies) from GitHub into a Utilities folder (.\Utilities), and adds them and this repo's folders to the MATLAB path. Later runs only set the path. Note: to force the install to occur again, delete the Utilities directory and clear all global variables in MATLAB (type: "clear global *").
4. Confirm it works! Run script_demo_VD. If the code works, the script runs without errors and makes example plots.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- STRUCTURE OF THE REPO -->
### Directories

The following are the top level directories within the repository:
<ul>
 <li>/Functions folder: all of the library's code, one subfolder per model or topic (see Functions below). Every function has its test script beside it.</li>
 <li>/Data folder: data files the functions and demos use.</li>
 <li>/Documents folder: descriptions of the code and its design, and (in Documents/Claude) the project's work queue and decisions.</li>
 <li>/Images folder: pictures used in this README.</li>
 <li>/Installer folder: the installer function the demo uses to download the libraries.</li>
 <li>/Utilities folder: the libraries this code depends on, downloaded by the demo. Not part of the repo (each computer makes its own).</li>
 <li>/Submissions and /StudentWork folders: for class use; made by the demo.</li>
 <li>/ToAddFromOld folder: older code still to be brought in, kept for reference (see OLD and DEPRECATED Code).</li>
</ul>

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Dependencies

* [Errata_Tutorials_DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools) - The DebugTools repo is used for the initial automated folder setup, and for input checking and general debugging calls within subfunctions. The repo can be found at: <https://github.com/ivsg-psu/Errata_Tutorials_DebugTools>

* [PathPlanning_PathTools_PathClassLibrary](https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary) - tools for paths (lists of XY points): snapping a point onto a path, stations, offsets. Used for reference paths and tracking errors.

* [PathPlanning_PathTools_GetUserInputPath](https://github.com/ivsg-psu/PathPlanning_PathTools_GetUserInputPath) - draw a path by clicking on a plot.

* [Classes_Grading_PrepareSubmission](https://github.com/ivsg-psu/Classes_Grading_PrepareSubmission) - packs a student's homework for submission.

* [PathPlanning_GeomTools_GeomClassLibrary](https://github.com/ivsg-psu/PathPlanning_GeomTools_GeomClassLibrary) - geometry tools (lines, arcs, intersections).

* [FieldDataCollection_GPSRelatedCodes_GPSClass](https://github.com/ivsg-psu/FieldDataCollection_GPSRelatedCodes_GPSClass) - GPS coordinate conversions.

* [FieldDataCollection_VisualizingFieldData_PlotRoad](https://github.com/ivsg-psu/FieldDataCollection_VisualizingFieldData_PlotRoad) - plotting of roads and vehicle paths, including on maps.

* [VehicleSimulations_VehiclePlotting_PlotTire](https://github.com/ivsg-psu/VehicleSimulations_VehiclePlotting_PlotTire) - plotting of tires and tire forces.

    The demo script_demo_VD installs each of these into the "Utilities" folder under the root folder. The list itself is in the demo's "Settings for this repo (EDIT HERE)" section; that section is the one list of dependencies.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- FUNCTION DEFINITIONS -->
## Functions

*A map of the main folders and functions. Each function's help header (`help fcn_VD_...`) explains its inputs and outputs, and its test script shows it in use.*

### Chassis Models

| Model | MATLAB | Simulink | States |
|---|---|---|---|
| Kinematic point mass | `Functions/KinematicPointMass_MATLAB/` | `Functions/KinematicPointMass_Simulink/` | position and heading |
| Kinematic bicycle | `Functions/KinematicBicycle_MATLAB/` | `Functions/KinematicBicycle_Simulink/` | position and heading, no tire forces |
| st2dof: single track, 2 DoF | `Functions/st2dof_MATLAB/` (`fcn_VD_st2dofDerivatives`, `fcn_VD_st2dofRK4`, `fcn_VD_st2dofStateSpace`) | `Functions/st2dof_Simulink/` | lateral velocity V, yaw rate r (speed U held constant) |
| st5dof: single track, 5 DoF | `Functions/st5dof_MATLAB/` | `Functions/st5dof_Simulink/` | U, V, r, front and rear wheel speeds |
| dt7dof: double track, 7 DoF | `Functions/dt7dof_MATLAB/` (`fcn_VD_dt7dofModel`, `fcn_VD_dt7dofModelForController`) | `Functions/dt7dof_Simulink/` | U, V, r, four wheel speeds |
| First-order engine | `Functions/FirstOrderEngineModel_MATLAB/` | `Functions/FirstOrderEngineModel_Simulink/` | motor speed |

Vehicle parameters come from `Functions/Parameters/` (for example `fcn_VD_getStudentVehicle`). A st2dof version in Python is in `Functions/st2dof_Python/`.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Path-Tracking Controllers

In `Functions/Controllers/`:

* `fcn_VD_steeringController` - one steering controller, its type chosen by name: look-ahead P, look-ahead PD, look-ahead PID, and state feedback (lateral offset and heading error). `fcn_VD_steeringController('list')` lists the types. Controllers that need memory (the PID's integral and its previous look-ahead point) take their states in and give them back out, so a simulation can save, restart or inspect them.
* `fcn_VD_st2dofClosedLoopControllerRK4` - simulates the st2dof model following a reference path under any of those controllers, sampling the controller once per time step.
* `fcn_VD_pathLateralOffset` - how far a point is to the left (+) or right (-) of a path, and the path's heading there.
* `fcn_VD_pathTrackingError` - the lateral error of a whole run: worst case (left and right) and RMS, with a plot.
* `fcn_VD_steeringLookAheadController` and `fcn_VD_st2dofClosedLoopRK4` - the earlier look-ahead P controller and its closed loop, kept because the Simulink model uses them.

The script `script_demo_VD_steeringControllers.m` (repo root) runs each controller type on a lane change and plots the paths and the errors.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Assessing Path and Trajectory Tracking

*New; the inputs may still change.* These functions, in `Functions/Controllers/`, say whether a driver (a person or a controller) did well enough on one run. The user sets out the rules for passing, so the scoring is in plain view, not hidden inside a tuning script. (Paths and trajectories are defined in guideline C8.)

* `fcn_VD_driverAssessment` - runs a list of pass/fail tests on one run. Each test is one element of a structure array: a time window (`AssessmentStartTime`, `AssessmentEndTime`; `-inf` and `inf` mean the whole run), a limit (`AssessmentThreshold`), and what to judge (`AssessmentSignal`: `'lateralError'` in m, the default; `'arrivalTimeError'` in s; `'steeringAngle'` in rad; `'steeringRate'` in rad/s). For example, test 1 could check that the error has settled to within 5 cm between 7.2 s and 9 s, and test 2 that it stays within 20 cm for the whole run. For each test it returns pass or fail, the time of the first failure (`NaN` if the test passed), and the largest value in the window. `all([results.FlagPass])` says whether every test passed.
* `fcn_VD_errorAssessment` - one test on the **output** of the closed loop: lateral error or arrival-time error.
* `fcn_VD_inputAssessment` - one test on the **input**: the steering angle or the steering rate. A controller can track a path very well by steering harder and faster than any real steering system can; this test catches that. Suggested limits: 30 degrees road-wheel angle and 30 degrees per second road-wheel rate. Controllers that act on an error steer hard the moment the reference jumps, so a rate test over the whole run often fails for that reason alone: choose its window with that in mind.
* `fcn_VD_assessSignal` - the shared rule all of these use: a sample is judged if it lies in the window; the test fails at the first judged sample over the threshold; a window with no samples fails, with a warning, so a typing mistake cannot pass silently.

Two functions put these to work on a steering controller (st2dof model for now):

* `fcn_VD_evaluateSteeringController` - drives one controller setting through a list of scenarios (a standard path at a constant speed) and grades each run. By default, a run passes if it stays within 1 m of the path and has settled to within 1 cm in its last second; each path gets 5 s of straight road after it, so a setting that keeps oscillating fails. Its score is the worst-case lateral error over all the scenarios. The look-ahead may be given as a distance or as a time (distance = speed x time). It warns when a scenario would need more than 0.7 g of lateral acceleration, which real tires could not give (the linear tire model would not complain): on the standard paths, the lane change allows up to about 32.8 m/s and the intersection corner (7 m radius) about 6.9 m/s.
* `fcn_VD_tuneSteeringController` - tries every combination of the given gain values (a grid search) with `fcn_VD_evaluateSteeringController`, and returns the passing setting with the smallest worst-case error. Any controller parameter can be searched, the look-ahead included. Because the st2dof model has no steering lag or rate limit, the "best" gain is often simply the largest one tried; add steering tests (above) to keep the answer realistic.

**Path reference (the default): position error.** When the reference is a path, the tests check where the vehicle was: its lateral offset from the reference path.

**Trajectory reference (an option): position and timing error.** When the reference is a trajectory, time must be its first column and must be strictly increasing. Then the tests can also check *when* the vehicle got there:
1. Each point of the measured trajectory is projected onto the reference path, which gives the point's station and the time the vehicle arrived there.
2. The reference trajectory gives the time the vehicle should have arrived at that same station.
3. The arrival-time error at each station is the measured arrival time minus the expected one.

This is a timing check on top of the position check.

**Why timing matters: the closing gate.** A vehicle must drive through a garage gate before the gate closes. A "hesitant" controller can follow the road perfectly, with almost no lateral error, and still arrive at the gate too late and be hit as it closes. It tracks the path well and the trajectory badly. That is not a good controller, yet a path-only assessment would pass it. A trajectory assessment catches it, because the arrival-time error at the gate's station is too large.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Support Functions

* `Functions/VD_Utilities/`: standard test inputs (`fcn_VD_fillStandardTestCase`), standard reference paths (`fcn_VD_fillStandardReferencePath`: lane change, intersection corner), integration (`fcn_VD_RungeKutta`, `fcn_VD_simulateRungeKutta`), state names and test tolerances (`fcn_VD_getStateNames`, `fcn_VD_statesToStruct`, `fcn_VD_getTestTolerances`), and where Simulink writes its working files (`fcn_VD_setSimulinkFileFolders`: the `.slxc` cache files and `slprj` build folders go to a scratch folder in the computer's temporary folder, not the repository).
* `Functions/Body2GlobalCoordinates_MATLAB/`: turning body-frame velocities into the global pose `[X Y Phi]`.
* `Functions/VD_plot/`: plots of states, tire forces and slips over time.
* `Functions/ComparisonScripts/`: scripts that run a MATLAB model and its Simulink twin and compare them.
* `Functions/Parking/`, `Functions/SpeedPlannerCodes/`: parking-maneuver and speed-planning code.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### OLD and DEPRECATED Code

* **Files whose names start with `OLD_` or end in `_OLD`** (for example in `Functions/VD_plot/OLD_finished/`) are reference copies of earlier code. They are kept until their replacements are built and tested, and are not brought up to the current coding standards.
* **The `Functions/DEPRECATED/` folder** (and files named `DEPRECATED_...`) is, in Sean Brennan's words, "a "catch" item for when the library may be called by other code sets that did not yet update their calls into this code set, with intent to throw a clear warning to the user. The warnings are often global-flagged so that only one will be shown in a session, to avoid flooding screen of user when deprecated functions are repeatedly called." New code should call the replacement that the warning names.
* **`ToAddFromOld/`** holds older code still to be brought into `Functions/`.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- USAGE EXAMPLES -->
## Usage
<!-- Use this space to show useful examples of how a project can be used.
Additional screenshots, code examples and demos work well in this space. You may
also link to more resources. -->

### General Usage

Each of the functions has an associated test script, using the convention

```sh
script_test_fcn_fcnname
```

where fcnname is the function name as listed above.

As well, each of the functions includes a well-documented header that explains inputs and outputs. These are supported by MATLAB's help style so that one can type:

```sh
help fcn_fcnname
```

for any function to view function details.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Examples

1. Run the main script to install the libraries, set up the path, and show the main outputs:

   ```sh
   script_demo_VD
   ```

2. Run the steering-controller demo, which drives the st2dof model through a lane change with each controller type and plots the paths and the lateral errors:

   ```sh
   script_demo_VD_steeringControllers
   ```

3. After running the main script once (it sets the path), any function or test script under Functions can be run. Every function has a test script beside it, and its first cases (the DEMO cases) are the quickest examples. For example:

   ```sh
   script_test_fcn_VD_steeringController
   script_test_fcn_VD_st2dofClosedLoopControllerRK4
   script_test_fcn_VD_fillStandardReferencePath
   ```

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- LICENSE -->
## License

Distributed under the MIT License. See `LICENSE` for more information.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

## Major release versions

This code is still in development (alpha testing)

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- CONTACT -->
## Contact

Sean Brennan - sbrennan@psu.edu

Project Link: [https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass](https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass)

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- MARKDOWN LINKS & IMAGES -->
<!-- https://www.markdownguide.org/basic-syntax/#reference-style-links -->
