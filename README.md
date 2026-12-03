
# FeatureExtraction_DataClean_BreakDataIntoLaps

<!--
The following template is based on:
Best-README-Template
Search for this, and you will find!
>
<!-- PROJECT LOGO -->
<br />
<p align="center">
  <!-- <a href="https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation">
    <img src="images/logo.png" alt="Logo" width="80" height="80">
  </a> -->

  <h2 align="center"> FeatureExtraction_DataClean_BreakDataIntoLaps
  </h2>

  <pre align="center">
    <img src=".\Images\RaceTrack.jpg" alt="main laps picture" width="960" height="540">
    <!--figcaption>Fig.1 - The typical progression of map generation.</figcaption -->
    <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

  <p align="center">
    The purpose of this code is to break data into "laps", e.g. segments of data that are defined by a clear start condition and end condition. The code finds when a given path meets the "start" condition, then meets the "end" condition, and returns every portion of the path that is inside both conditions. Advanced features of the code include the ability to return the row indices defining each lap's data, as well as the path portions prior and after the lap area in case the "run in" or "run out" areas are needed. Yay! (I think)
    <br />
    <!-- a href="https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation"><strong>Explore the docs »</strong></a>
    <br />
    <br />
    <a href="https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/tree/main/Documents">View Demo</a>
    <a href="https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/issues">Report Bug</a>
    <a href="https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/issues">Request Feature</a -->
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
        <li><a href="#basic-support-functions">Basic Support Functions</li>
        <ul>
          <li><a href="#fcn_laps_plotlapsxy">fcn_Laps_plotLapsXY - Plotting utility for lap outputs</li>
          <li><a href="#fcn_laps_fillsamplelaps">fcn_Laps_fillSampleLaps - Creates test datasets</li>
          <li><a href="#fcn_laps_plotzonedefinition">fcn_Laps_plotZoneDefinition - Plots zone definitions</li>
          <li><a href="#fcn_laps_fillsamplelaps">fcn_Laps_fillSampleLaps - Creates test datasets</li>
        </ul>
        <li><a href="#core-functions">Core Functions</li>
        <ul>
          <li><a href="#fcn_laps_breakdataintolaps">fcn_Laps_breakDataIntoLaps - Core function of the repo, breaks data into laps</li>
          <li><a href="#fcn_laps_checkzonetype">fcn_Laps_checkZoneType - Checks inputs to determine if zone is a point or line segment type</li>
          <li><a href="#fcn_laps_breakdataintolapindices">fcn_Laps_breakDataIntoLapIndices - A more advanced version of fcn_Laps_breakDataIntoLaps, where the outputs are the indices that apply to each lap.</li>
          <li><a href="#fcn_laps_findsegmentzonestartstop">fcn_Laps_findSegmentZoneStartStop - Supporting function that finds the portions of a path that meet a segment zone criteria</li>
          <li><a href="#fcn_laps_findpointzonestartstopandminimum">fcn_Laps_findPointZoneStartStopAndMinimum - Supporting function that finds the portions of a path that meet a point zone criteria</li>
        </ul>
      </ul>
    <li><a href="#usage">Usage</a></li>
     <ul>
     <li><a href="#general-usage">General Usage</li>
     <li><a href="#examples">Examples</li>
     <li><a href="#definition-of-endpoints">Definition of Endpoints</li>
     </ul>
    <li><a href="#license">License</a></li>
    <li><a href="#contact">Contact</a></li>
  </ol>
</details>

***

<!-- ABOUT THE PROJECT -->
## About The Project

<!--[![Product Name Screen Shot][product-screenshot]](https://example.com)-->

The most common location of our testing is the Larson Test Track, and we regularly use “laps around the track” as replicates, hence the name of the library. And when not on the test track and on public roads, data often needs to be segmented from one keypoint to another. For example, it is a common task to seek a subset of path data that resides only from one intersection to the next. While one could segment this data during data collection by simply stopping the vehicle recordings at each segment, it is impractical and dangerous to stop data collection at each and every possible intersection or feature point. Rather, vehicle or robot data is often collected by repeated driving of an area over/over without stopping. So, the final data set may contain many replicates of the area of interest.

This "Laps" code assists in breaking recorded path data into paths by defining specific start and end locations, for example from intersection "A" to stop sign "B". Specifically, the purpose of this code is to break data into "laps", e.g. segments of data that are defined by a clear start condition and end condition. The code finds when a given path meets the "start" condition, then meets the "end" condition, and returns every portion of the path that is inside both conditions. There are many advanced features as well including the ability to define excursion points, the number of points that must be within a condition for it to activate, and the ability to extract the portions of the paths before and after each lap, in addition to the data for each lap.

* Inputs:
  * either a "traversals" type, as explained in the Path library, or a path of XY points in N x 2 format
  * the start, end, and optional excursions can be entered as either a line segment or a point and radius.  
* Outputs
  * Separate arrays of XY points, or of indices for the lap, with one array for each lap
  * The function also can return the points that were not used for laps, e.g. the points before the first start and after the last end

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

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

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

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

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

<!-- GETTING STARTED -->
## Getting Started

To get a local copy up and running follow these simple steps.

### Installation

1. Make sure to run MATLAB 2020b or higher. Why? The "digitspattern" command used in the DebugTools utilities was released late 2020 and this is used heavily in the Debug routines. If debugging is shut off, then earlier MATLAB versions will likely work, and this has been tested back to 2018 releases.

2. Clone the repo

   ```sh
   git clone https://github.com/ivsg-psu/FeatureExtraction_DataClean_BreakDataIntoLaps
   ```

3. Run the main code in the root of the folder (script_demo_Laps.m), this will download the required utilities for this code, unzip the zip files into a Utilities folder (.\Utilities), and update the MATLAB path to include the Utility locations. This install process will only occur the first time. Note: to force the install to occur again, delete the Utilities directory and clear all global variables in MATLAB (type: "clear global *").
4. Confirm it works! Run script_demo_Laps. If the code works, the script should run without errors. This script produces numerous example images such as those in this README file.

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

<!-- STRUCTURE OF THE REPO -->
### Directories

The following are the top level directories within the repository:
<ul>
 <li>/Documents folder: Descriptions of the functionality and usage of the various MATLAB functions and scripts in the repository.</li>
 <li>/Functions folder: The majority of the code for the point and patch association functionalities are implemented in this directory. All functions as well as test scripts are provided.</li>
 <li>/Utilities folder: Dependencies that are utilized but not implemented in this repository are placed in the Utilities directory. These can be single files but are most often folders containing other cloned repositories.</li>
</ul>

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

### Dependencies

* [Errata_Tutorials_DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools) - The DebugTools repo is used for the initial automated folder setup, and for input checking and general debugging calls within subfunctions. The repo can be found at: <https://github.com/ivsg-psu/Errata_Tutorials_DebugTools>

* [PathPlanning_PathTools_PathClassLibrary](https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary) - the PathClassLibrary contains tools used to find intersections of the data with particular line segments, which is used to find start/end/excursion locations in the functions. The repo can be found at: <https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary>

    Each should be installed in a folder called "Utilities" under the root folder, namely ./Utilities/DebugTools/ , ./Utilities/PathClassLibrary/ . If you wish to put these codes in different directories, the main call stack in script_demo_Laps can be easily modified with strings specifying the different location, but the user will have to make these edits directly.

    For ease of getting started, the zip files of the directories used - without the .git repo information, to keep them small - are included in this repo.

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

<!-- FUNCTION DEFINITIONS -->
## Functions

### Basic Support Functions

#### fcn_Laps_plotLapsXY

The function fcn_Laps_plotLapsXY plots the laps. For example, the function was used to make the plot below of the last Sample laps.
<pre align="center">
  <img src=".\Images\fcn_Laps_plotLapsXY.png" alt="fcn_Laps_plotLapsXY picture" width="400" height="300">
  <figcaption>Fig.1 - The function fcn_Laps_plotLapsXY plots the lap outputs.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

#### fcn_Laps_fillSampleLaps

The function fcn_Laps_fillSampleLaps creates dummy data to test lap functions. The test laps are in general difficult situations, including scenarios where laps loop back onto themself and/or with separate looping structures. These challenges show that the library can work on varying and complicated data sets. NOTE: within this function, commented out typically, there is code to allow users to draw their own lap test cases.

<pre align="center">
  <img src=".\Images\fcn_Laps_fillSampleLaps.png" alt="fcn_Laps_fillSampleLaps picture" width="400" height="300">
  <figcaption>Fig.2 - The function fcn_Laps_fillSampleLaps creates test data sets for exercising lap functions.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

#### fcn_Laps_plotZoneDefinition

The function fcn_Laps_plotZoneDefinition plots any type of zone, allowing user-defined colors. For example, the figure below shows a radial zone for the start, and a line segment for the end. For the line segment, an arrow is given that indicates which direction the segment must be crossed in order for the condition to be counted.

<pre align="center">
  <img src=".\Images\fcn_Laps_plotZoneDefinition.png" alt="fcn_Laps_plotZoneDefinition picture" width="400" height="300">
  <figcaption>Fig.3 - The function fcn_Laps_plotZoneDefinition plots the zone definitions.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

#### fcn_Laps_plotSegmentZoneDefinition

The function fcn_Laps_plotSegmentZoneDefinition plots a segment zone, allowing user-defined colors. This function is mostly used to support fcn_Laps_plotZoneDefinition.m.

<!--pre align="center">
  <img src=".\Images\fcn_Laps_plotZoneDefinition.png" alt="fcn_Laps_plotZoneDefinition picture" width="400" height="300">
  <figcaption>Fig.3 - The function fcn_Laps_plotZoneDefinition plots the zone definitions.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font>
</pre -->

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

### Core Functions

#### fcn_Laps_breakDataIntoLaps

The function fcn_Laps_breakDataIntoLaps is the core function for this repo that breaks data into laps. Note: the example shown below uses radial zone definitions, and the results illustrate how a lap, when it is within a start zone, starts at the FIRST point within a start zone. Similarly, each lap ends at the LAST point before exiting the end zone definition. The input data is a traversal type for this particular function.

<pre align="center">
  <img src=".\Images\fcn_Laps_breakDataIntoLaps.png" alt="fcn_Laps_breakDataIntoLaps picture" width="400" height="300">
  <figcaption>Fig.4 - The function fcn_Laps_breakDataIntoLaps is the core function in the repo, and breaks data into laps.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

#### fcn_Laps_checkZoneType

The function fcn_Laps_checkZoneType supports fcn_Laps_breakDataIntoLaps by checking if the zone definition inputs are either a point or line segment zone specification.

<!--pre align="center">
  <img src=".\Images\fcn_Laps_breakDataIntoLaps.png" alt="fcn_Laps_breakDataIntoLaps picture" width="400" height="300">
  <figcaption>Fig.5 - The function fcn_Laps_checkZoneType checks inputs to determine if zones are point or line segment type.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font>
</pre-->

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

#### fcn_Laps_breakDataIntoLapIndices

The function fcn_Laps_breakDataIntoLapIndices is a more advanced version of fcn_Laps_breakDataIntoLaps, where the outputs are the indices that apply to each lap. The input type is also easier to use, a "path" type which is just an array of [X Y]. The example here shows the use of a segment type zone for the start zone, a point-radius type zone for the end zone. The results of this function are the row indices of the data. The plot below illustrates that the function returns 3 laps in this example, and as well returns the pre-lap and post-lap data. One can observe that it is common that the prelap data for one lap (Lap 2) consists of the post-lap data for the prior lap (Lap 1).

<pre align="center">
  <img src=".\Images\fcn_Laps_breakDataIntoLapIndices.png" alt="fcn_Laps_breakDataIntoLapIndices picture" width="600" height="300">
  <figcaption>Fig.5 - The function fcn_Laps_breakDataIntoLapIndices is a more advanced version of fcn_Laps_breakDataIntoLaps, where the outputs are the indices that apply to each lap.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

#### fcn_Laps_findSegmentZoneStartStop

The function fcn_Laps_findSegmentZoneStartStop is a supporting function that finds the portions of a path that meet a segment zone criteria, returning the starting/ending indices for every crossing of a segment zone. The crossing must cross in the correct direction, and a segment is considered crossed if either the start or end of segment lie on the segment line. This is illustrated in the challenging example shown below, where the input path (thin blue) starts at the top, and then zig-zags repeatedly over a segment definition (green). For each time the blue line crosses the line segment, that portion of the path is saved as a separate possible crossing and thus, for this example, there are 5 possible crossings.

<pre align="center">
  <img src=".\Images\fcn_Laps_findSegmentZoneStartStop.png" alt="fcn_Laps_findSegmentZoneStartStop picture" width="400" height="300">
  <figcaption>Fig.5 - The function fcn_Laps_findSegmentZoneStartStop is a supporting function that finds the portions of a path that meet a segment zone criteria, returning the starting/ending indices for every crossing of a segment zone.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

#### fcn_Laps_findPointZoneStartStopAndMinimum

The function fcn_Laps_findPointZoneStartStopAndMinimum is a supporting function that finds the portions of a path that meet a point zone criteria, returning the starting/ending indices for every crossing of a point zone. Note that a minimum number of points must be within the zone for it to be considered activated, which is useful for real-world data (such as GPS recordings) where noise may randomly push one point of a path randomly into a zone, and then jump out. This number of points threshold can be user-defined. In the example below, the threshold is 4 points and one can see that, for a path that crosses over the zone three times, that two of the crossings are found to meet the 4-point criteria.

<pre align="center">
  <img src=".\Images\fcn_Laps_findPointZoneStartStopAndMinimum.png" alt="fcn_Laps_findPointZoneStartStopAndMinimum picture" width="400" height="300">
  <figcaption>Fig.6 - The function fcn_Laps_findPointZoneStartStopAndMinimum is a supporting function that finds the portions of a path that meet a point zone criteria, returning the starting/ending indices for every crossing of a point zone.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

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

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

### Examples

1. Run the main script to set up the workspace and demonstrate main outputs, including the figures included here:

   ```sh
   script_demo_Laps
   ```

    This exercises the main function of this code: fcn_Laps_breakDataIntoLaps

2. After running the main script to define the included directories for utility functions, one can then navigate to the Functions directory and run any of the functions or scripts there as well. All functions for this library are found in the Functions sub-folder, and each has an associated test script. Run any of the various test scripts, such as:

   ```sh
   script_test_fcn_Laps_breakDataIntoLapIndices
   ```

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

### Definition of Endpoints

The codeset uses two types of zone definitions:

1. A point location defined by the center and radius of the zone, and number of points that must be within this zone. An example of this would be "travel from home" or "to grandma's house". The point "zone" specification is given by an X,Y center location and a radius in the form of [X Y radius], as a 3x1 matrix. Whenever the path passes within the radius with a specified number of points within that radius, the minimum distance point then "triggers" the zone.

    <img src=".\Images\point_zone_definition.png" alt="point_zone_definition picture" width="200" height="200">

2. A line segment. An example is the start line or finish line of a race. A runner has not started or ended the race without crossing these lines. For line segment conditions, the inputs are condition formatted as: [X_start Y_start; X_end Y_end] wherein start denotes the starting coordinate of the line segment, end denotes the ending coordinate of the line segment. The direction of start/end lines of the segment are defined such that a correct crossing of the line is in the positive cross-product direction defined from the vector from start to end of the segment.

    <img src=".\Images\linesegment_zone_definition.png" alt="linesegment_zone_definition picture" width="200" height="200">

These two conditions can be mixed and matched, so that one could, for example, find every lap of data where someone went from a race start line (defined by a line segment) to a specific mountain peak defined by a point and radius.

The two zone types above can be used to define three types of conditions:

1. A start condition - where a lap starts. The lap does not end until and end condition is met.
2. An end condition - where a lap ends. The lap cannot end until this condition is met.
3. An excursion condition (optional) - a condition that must be met after the start point, and before the end point. The excursion condition must be met before the end point is counted.

Why is an excursion point needed? Consider an example: it is common for the start line of a marathon to be quite close to the start line, sometimes even just a few hundred feet after the start line. This setup is for the practical reason that runners do not want to make long walks to/from starting locations to finish location either before, and definitely not after, such a race. As a consequence, it is common that, immediately after the start of the race, a runner will cross the finish line before actually finishing the race. This happens in field data collection when one accidentally passes a start/end station, and then backs up the vehicle to reset. In using these data recordings, we would not want these small segment to count as a complete laps, for example the 100-ish meter distance to be counted as a marathon run. Rather, one would require that the recorded data enter some excursion zone far away from the starting line for such a "lap" to count. Thus, this laps code allows one to define an excursion point as a location far out into the course that one must "hit" before the finish line is counted as the actual "finish" of the lap.

* For each lap when there are repeats, the resulting laps of data include the lead-in and fade-out data, namely the datapoint immediately before the start condition was met, and the datapoint after the end condition is met. THIS CREATES REPLICATE DATA. However, this allows better merging of data for repeated laps, for example averaging data exactly from start to finish, or to more exactly calculate velocities on entry and exit of a lap by using windowed averages or filters.

* Points inside the lap can be set for the point-type zones. These occur as optional input arguments in fcn_Laps_findPointZoneStartStopAndMinimum and in the core definition of a point zone as the 2nd argument. For example, the following code:

  ```Matlab
  start_definition = [10 3 0 0]; % Radius 10, 3 points must pass near [0 0]
  ```

  requires 3 points to occur within the start zone area.

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

<!-- LICENSE -->
## License

Distributed under the MIT License. See `LICENSE` for more information.

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

## Major release versions

This code is still in development (alpha testing)

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

<!-- CONTACT -->
## Contact

Sean Brennan - sbrennan@psu.edu

Project Link: [hhttps://github.com/ivsg-psu/FeatureExtraction_DataClean_BreakDataIntoLaps](https://github.com/ivsg-psu/FeatureExtraction_DataClean_BreakDataIntoLaps)

<a href="#featureextraction_dataclean_breakdataintolaps">Back to top</a>

***

<!-- MARKDOWN LINKS & IMAGES -->
<!-- https://www.markdownguide.org/basic-syntax/#reference-style-links -->
