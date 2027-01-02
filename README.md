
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
  <!-- Every ## and ### heading below, in order, with GitHub's anchors (lower case, punctuation dropped, spaces as hyphens). Made from the headings themselves on 2026-12-17 (Sean, D191): when a heading changes, change its line here too. -->
  <ol>
    <li><a href="#about-the-project">About The Project</a></li>
    <li><a href="#how-a-simulation-works">How a simulation works</a>
      <ul>
        <li><a href="#inside-a-chassis-model-one-time-step">Inside a chassis model: one time step</a></li>
      </ul>
    </li>
    <li><a href="#running-the-arrows-backward-other-uses-of-these-tools">Running the arrows backward: other uses of these tools</a>
      <ul>
        <li><a href="#1-assessment--chassis-from-the-measured-motion-what-vehicle-and-road-was-this">1. Assessment → Chassis: from the measured motion, what vehicle and road was this?</a></li>
        <li><a href="#2-chassis--driver-from-the-motion-what-were-the-commands">2. Chassis → Driver: from the motion, what were the commands?</a></li>
        <li><a href="#3-driver--maneuvers-from-what-the-driver-did-what-were-they-trying-to-do">3. Driver → Maneuvers: from what the driver did, what were they trying to do?</a></li>
        <li><a href="#4-chassis--maneuvers-what-maneuvers-can-this-vehicle-make-at-all">4. Chassis → Maneuvers: what maneuvers can this vehicle make at all?</a></li>
        <li><a href="#5-states-from-outside-the-model-the-model-as-a-digital-twin">5. States from outside the model: the model as a digital twin</a></li>
        <li><a href="#6-driver--assessment-given-a-controller-which-tests-would-break-it">6. Driver → Assessment: given a controller, which tests would break it?</a></li>
        <li><a href="#7-reversing-time-where-could-the-vehicle-still-get-to-or-get-away-from">7. Reversing time: where could the vehicle still get to, or get away from?</a></li>
        <li><a href="#8-what-this-means-for-how-vdclass-is-built">8. What this means for how VDClass is built</a></li>
        <li><a href="#9-beyond-cars">9. Beyond cars</a></li>
      </ul>
    </li>
    <li><a href="#code-development-guidelines">Code development guidelines</a>
      <ul>
        <li><a href="#a-priorities-most-important-first">A. Priorities, most important first</a></li>
        <li><a href="#b-tie-breakers-when-two-guidelines-pull-apart">B. Tie-breakers when two guidelines pull apart</a></li>
        <li><a href="#c-conventions">C. Conventions</a></li>
        <li><a href="#d-testing">D. Testing</a></li>
        <li><a href="#e-how-changes-are-made">E. How changes are made</a></li>
      </ul>
    </li>
    <li><a href="#how-the-simulation-code-is-organized">How the simulation code is organized</a>
      <ul>
        <li><a href="#where-files-go-and-how-they-are-named">Where files go, and how they are named</a></li>
      </ul>
    </li>
    <li><a href="#getting-started">Getting Started</a>
      <ul>
        <li><a href="#installation">Installation</a></li>
        <li><a href="#directories">Directories</a></li>
        <li><a href="#dependencies">Dependencies</a></li>
      </ul>
    </li>
    <li><a href="#functions">Functions</a>
      <ul>
        <li><a href="#chassis-models">Chassis Models</a></li>
        <li><a href="#path-tracking-controllers">Path-Tracking Controllers</a>
          <ul>
            <li><a href="#tuning-a-controller-the-trade-off-plane">Tuning a controller: the trade-off plane</a></li>
          </ul>
        </li>
        <li><a href="#speed-keeping-driver-controllers">Speed Keeping (driver controllers)</a></li>
        <li><a href="#routes-from-a-map-openstreetmap">Routes from a Map (OpenStreetMap)</a></li>
        <li><a href="#assessing-path-and-trajectory-tracking">Assessing Path and Trajectory Tracking</a></li>
        <li><a href="#support-functions">Support Functions</a></li>
        <li><a href="#old-and-deprecated-code">OLD and DEPRECATED Code</a></li>
      </ul>
    </li>
    <li><a href="#vehicle-and-road-parameters-values-choices-and-sources">Vehicle and road parameters: values, choices and sources</a>
      <ul>
        <li><a href="#a-body-mass-inertia-and-dimensions-in-the-parameter-file">A. Body: mass, inertia and dimensions (in the parameter file)</a></li>
        <li><a href="#b-tires-and-wheels">B. Tires and wheels</a></li>
        <li><a href="#c-brakes-drag-and-rolling-resistance">C. Brakes, drag and rolling resistance</a></li>
        <li><a href="#d-road-inputs-not-vehicle-parameters">D. Road inputs (not vehicle parameters)</a></li>
      </ul>
    </li>
    <li><a href="#usage">Usage</a>
      <ul>
        <li><a href="#general-usage">General Usage</a></li>
        <li><a href="#examples">Examples</a></li>
      </ul>
    </li>
    <li><a href="#license">License</a></li>
    <li><a href="#major-release-versions">Major release versions</a></li>
    <li><a href="#release-notes">Release notes</a></li>
    <li><a href="#references">References</a></li>
    <li><a href="#contact">Contact</a></li>
  </ol>
</details>

***

<!-- ABOUT THE PROJECT -->
## About The Project

<!--[![Product Name Screen Shot][product-screenshot]](https://example.com)-->

VDClass ("vehicle dynamics, class") is a vehicle simulation library used mainly for research and teaching engineers about simplified models for chassis behavior. This code set is often the bottom layer that other vehicle-dynamics repos build on, and it intentionally seeks to depend on no others, for simplicity. The question that guides its design is: **what makes it easier for people who need tools to simulate a vehicle at a level that predicts accurate general motion of a vehicle for low and high speeds, for collision avoidance, and to predict behavior under driver steering and brake inputs, and to a small extent here understand  algorithm-to-vehicle interactions within an automation framework?**

What this repo does **not** try to be: a library of advanced steering control, fine engine or powertrain control, or fine-scale tire behavior for any motions faster than 5 cycles per second. Other IVSG repos go deeply into that (model predictive control, speed- and friction-aware path planning, and more). The controllers here, and the tools to assess and tune them, are kept simple on purpose, to run quickly with very obvious and clear dependence on external parameters and inputs. They are there so that the simulation tools can be exercised properly in closed loop, not to develop controllers.

A user, or anyone learning vehicle dynamics, can start with the simplest model of a car and step up to more detailed ones, each written so that its equations can be read in the code:

* Kinematic models: a point mass, and a kinematic bicycle (no tire forces).
* Single-track ("bicycle") models: st2dof (lateral velocity and yaw rate, linear tires) and st5dof (adds longitudinal speed and the front and rear wheel speeds).
* Double-track model: dt7dof (four wheels, load transfer, brush tire model).
* A first-order engine model.

The intent is to present vehicle motion models in layers of increasing complexity so that users can "climb the model ladder" into higher levels of prediction, but with higher cost of simulation difficulty. Animation tools are also provided to help understanding; see, for example, the animated model ladder (`DemoScripts/script_demo_VD_modelLadderAnimated.m`, "The model ladder animated" in the menu). This demo illustrates many key features of this code set: all five models operate on side-by-side copies of one road, with one driver and one speed plan. The road friction varies in a particular location, and where the road asks more grip than it has, the models without a grip limit (point mass, kinematic bicycle, linear st2dof) drive on and leave an outlined "would have slid here" mark; on the last stretch, an icy downgrade into a tight curve that no driver could make, st5dof and dt7dof slide off the road.

![The animated model ladder: five vehicle models on copies of one winding road, the camera climbing from one pair of models to the next; at the end st5dof and dt7dof slide off an icy curve](Images/README_modelLadderAnimated.gif)

Most models exist in MATLAB and in Simulink, and where possible, the two versions are tested against each other. Around the models are the parts they use, each tested on its own: tire models, path-tracking (steering) controllers with closed-loop simulations, reference paths for standard maneuvers (lane change, intersection corner), and plotting tools. Additional subsystem toolsets - ABS systems, suspension behavior, and steering actuators, for example - are in development.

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
| Driver | A driver-like controller: turns the reference path and the vehicle's current states into a steering command, and a target speed into a drive or brake torque | `Functions/ControllersDriver/` (`fcn_VD_controllerDriverPath`, `fcn_VD_controllerDriverSpeedProportional`, `fcn_VD_controllerDriverSpeedPlannedTorque`) |
| Chassis model | The vehicle itself: from its inputs and parameters, its states over time | `Functions/<model>_MATLAB/` and `Functions/<model>_Simulink/` (point mass, kinematic bicycle, st2dof, st5dof, dt7dof, dt14dof) |
| Assessment | Turns the outputs into numbers and pass/fail: tracking error, steering limits, and tuning a controller's settings | `Functions/Assessment/` (`fcn_VD_pathTrackingError`, `fcn_VD_driverAssessment`); `Functions/ControllersDriver/` (`fcn_VD_controllerDriverPathEvaluate`, `fcn_VD_controllerDriverPathTune`) |
| Plotting | Shows the signals over time, the path driven, and the vehicle itself as a stick figure that shows what each model has | `Functions/VD_plot/` (`fcn_VD_plotTime...`, `fcn_VD_plotTrajectory`, `fcn_VD_plotVehicleStickFigure` from above `fcn_VD_plotVehicleStickFigureSide` from the side and `fcn_VD_plotVehicleStickFigureRear` from the rear or the front, `fcn_VD_plotSpringPoints`, `fcn_VD_plotDamperPoints`) |

Two loops close the flow. In **closed loop**, the vehicle's states go back to the driver at every time step, so it can correct its steering. In **tuning** (dashed), the assessment tries many driver settings and keeps the best one. An **open-loop** run has no driver: the maneuver's open-loop commands go straight into the chassis model (the lower arrow).

The vehicle drawings, and the functions that draw them; the first demo of the menu (`DemoScripts/script_demo_VD_vehicleDrawings.m`) shows this image, how to read it, and the lines to type to draw your own:

![The vehicle drawings side by side. From above, by fcn_VD_plotVehicleStickFigure: point mass, kinematic bicycle, st2dof, st5dof and dt7dof. From the side, by fcn_VD_plotVehicleStickFigureSide: a bicycle braking and a four-wheel car on a bump. On the right, the spring and the damper by themselves.](Images/README_vehicleDrawings.png)

Quick estimates from a motion that is already known (for example a trajectory drawn for an animation) sit beside these stages, in `Functions/BodyMotion/`. `fcn_VD_calcBodyPitchRollFromAccel` estimates how the body pitches and rolls on its suspension from the forward and sideways accelerations, at a fixed number of degrees per g (quasi-static: no suspension dynamics). Other repos use it instead of keeping their own copy.

### Inside a chassis model: one time step

Each chassis model is solved one time step at a time by a Runge-Kutta (RK4) solver. The picture shows the single-track model st2dof; the other models have the same shape, with more parts in the middle (for example dt7dof adds load transfer and wheel spin).

![Inside a chassis model: one RK4 time step of st2dof](Images/VDClass_signalFlow_chassisRK4Step.svg)

* The signals coming in (plain text at the top) are the state at step k, the steering from the Driver stage (held constant over the step), and the parameters (vehicle, speed, road).
* The **derivative function** (`fcn_VD_st2dofDerivatives`) chains the parts of the model: slip angles at each tire, then tire forces, then the body's motion (lateral velocity and yaw rate), then its motion on the map (X, Y, heading). The solver (`fcn_VD_RungeKutta`) calls it four times per step.
* The result is the state at step k+1. It is saved, and becomes step k of the next time step.
* The coral parts are the ones that can be swapped by name, the same way controllers are chosen (see [How the simulation code is organized](#how-the-simulation-code-is-organized)): for example a linear or a brush tire model.

The demos follow these two pictures: the first ones walk one path through the stages, and later ones show the choices inside each stage. `script_demo_VD.m` opens a menu of them in its own window: click a demo to play it. They are grouped by topic, and each uses only what the ones before it showed. A demo plays as panels in one figure, with buttons to pause, step and jump; its results stay in the workspace, and the line that runs it is printed, so it can be copied. The list of demos is kept in one place, `demoList` in `script_demo_VD.m`; `fcn_VD_demoRunExample` can run a demo by name, for example `fcn_VD_demoRunExample('lastChance')`.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- RUNNING THE ARROWS BACKWARD -->
## Running the arrows backward: other uses of these tools

The diagram above runs forward: from causes (a maneuver, a driver, a vehicle's parameters) to effects (the motion, and how well it went). That makes VDClass a **simulator**: *given the causes, predict the motion*.

Point every arrow the other way and the same tools become an **inference engine**: *given the motion, a place, or an outcome, find the causes*. The users change completely. They are no longer only the people who design controllers, but people who reconstruct crashes, certify automated vehicles, design roads and buildings, set traffic-signal timings, coach drivers, and drive vehicles remotely.

Two questions decide which backward arrows are useful:

1. **Can the block be undone, and is the answer unique?** The kinematic bicycle can: the curvature of a path gives the steering exactly (steering angle = atan(wheelbase x curvature)). Many blocks cannot be undone uniquely: many different intentions produce the same motion, and near the friction limit many tire slips give the same force. Where the answer is not unique, the backward signal is a **set or a distribution, not a single value**. This is where probabilistic outcomes enter the library naturally.
2. **Is it cheap?** Backward problems are usually solved by trying many forward runs and keeping the ones that match. A Runge-Kutta solver that integrates one state vector or a million of them with the same few lines (one column per candidate) is what makes this practical. That is one reason the solvers in this library are exposed so plainly.

The sections below take each arrow of the diagram in turn, then time itself, then what this means for how VDClass is built. The ideas are directions, not features: most of them are not built yet.

### 1. Assessment → Chassis: from the measured motion, what vehicle and road was this?

*System identification.* A recorded track (a phone's GPS, a dashcam, a fleet's telematics) goes in; the vehicle's parameters (wheelbase, cornering stiffness, mass, tire condition) and the road's friction come out.

* **Fleet operators** could see a worn or soft tire as a slow drift in its estimated cornering stiffness, from ordinary driving, with no added sensors.
* **Road agencies** could combine many vehicles' estimates of the friction they used into a live map of slippery pavement (ice, oil, worn surfaces), without sensors in the road.
* **Researchers and students** could get real vehicles' parameters to drive the models in this library.

VDClass already has friction estimators and a transform-fitting tool; a tool that fits a model to a recorded track is not built yet.

### 2. Chassis → Driver: from the motion, what were the commands?

*Inverse dynamics.* From the motion, recover the steering and braking that produced it. For the kinematic bicycle this is exact; for the single-track models it needs the vehicle's states and is still well posed.

* **Crash reconstruction** (police, insurers, courts): from a dashcam track, the steering and braking that must have happened, and whether they were physically possible.
* **Driver coaching and fitness:** a "steering signature" (how smooth, how late) for training new drivers, assessing older drivers, or studying fatigue.
* **Insurance and fleet scoring** that judges driving by how close it came to the vehicle's physical limits, rather than by fixed acceleration thresholds.

In all three, an answer that can be explained matters more than the last bit of accuracy: a simple model with physical parameters can be explained to a court or a family; a black box cannot.

### 3. Driver → Maneuvers: from what the driver did, what were they trying to do?

*Intent inference.* The answer is not unique, so it is a distribution over the paths the driver may have intended.

* **Automated vehicles predicting other road users:** another car is a chassis whose observed motion tells, a second or two early, whether it is likely to turn, merge or stop.
* **Traffic engineers reading "desire lines":** from many recorded turns at an intersection, the path drivers actually want, which shows whether a curb radius or a lane is wrong. The standard intersection corner in this library is itself a road-design number (a curb radius plus half a lane); run backward, the tools tell a designer what corner a given set of vehicles needs.

### 4. Chassis → Maneuvers: what maneuvers can this vehicle make at all?

*Capability and maneuver envelopes.* Instead of a maneuver asking the vehicle to do something, the vehicle tells the maneuver (or a planner) what it can do: its tightest turn, how fast it can change its steering, its friction limit, and the set of places it can reach from where it is (its **maneuver envelope**). This is the backward arrow this library builds first.

* **Motion planners** (obstacle and pothole avoidance, comfort, energy use) get a fast map from "what is around the vehicle" to "which maneuvers are still safe", instead of finding the limits by failing.
* **Road and site designers** checking whether a delivery truck, a fire engine or an automated shuttle can make a turn, using a model with speed and friction rather than a fixed turning template.

The design is in `Documents/Documentation_VDClass_ManeuverEnvelopes.md`; the demo is `script_demo_VD_maneuverEnvelopes.m` (under a second). The functions are in `Functions/ManeuverEnvelopes/`:

* `fcn_VD_maneuverEnvelopesCapability`: the tightest turn at each speed (the smaller of the steering limit tan(δmax)/L and the friction limit μg/U²), and how fast the curvature can grow (steering rate / L). The steering rate is always an input: it depends on comfort settings and how the vehicle is built (D058).
* `fcn_VD_maneuverEnvelopesPrimitives`: K steering commands that ramp, at the steering-rate limit, from the present angle to targets spread from full right to full left; all K at once, as an N x K matrix.
* `fcn_VD_maneuverEnvelopesSimulate`: all K maneuvers in one Runge-Kutta call (one column each, D044), in the vehicle's own frame; end poses, an outline of the swept area, and its area. 100 000 maneuvers take about half a second. Model "kinematicBicycle" (default) or "st2dof" (starting with no sideways velocity and no yaw rate, D044).
* `fcn_VD_maneuverEnvelopesTransform`, `fcn_VD_maneuverEnvelopesPlace`: move points between the vehicle's frame and the world; place an envelope at any pose without simulating again.
* `fcn_VD_maneuverEnvelopesTurnTable`, `fcn_VD_maneuverEnvelopesCorrectForCurve`: the envelope of a car that is already turning on a bend. The table is made once (a few seconds, st5dof with brush tires); after that the road's curvature gives a small correction for every point of every path, with no new simulation. `fcn_VD_maneuverEnvelopesSteadyTurn` finds the steering, speeds and torque that hold a turn. How it works, with a flow chart: `Documents/Documentation_VDClass_ManeuverTrees.md`.
* `fcn_VD_maneuverEnvelopesSwerveTable`, `fcn_VD_maneuverEnvelopesSwervePaths`: lane changes to the left (one period of a sine), simulated once and looked up on any curve. `fcn_VD_maneuverEnvelopesKeepOutZone` uses them for the last moment to swerve around an object on the right, at every place in the lane, in about 10 ms; it also takes several objects at once, and roads whose radius changes (`script_demo_VD_severalObjects.m`). The demo is `script_demo_VD_lastMomentSwerve.m`.
* `fcn_VD_maneuverEnvelopesGrowObstacle`, `fcn_VD_maneuverEnvelopesBlocked`: grow an obstacle by the vehicle's size so the vehicle is one point (D041 to D043), then find which maneuvers it blocks (the inverse map).
* `fcn_VD_maneuverEnvelopesPointOfNoReturn`: along a path toward an obstacle, the first pose from which neither braking nor steering can avoid it.

### 5. States from outside the model: the model as a digital twin

*Data assimilation.* Measurements from a real vehicle push the model's states, so the model runs alongside, and ahead of, the real vehicle.

* **Remote driving** (mining trucks, farm machines, delivery robots, rescue vehicles): the operator's video and position arrive late, from a fraction of a second to seconds. Fast prediction from a delayed state shows where the vehicle is now and where it will be when the operator's command arrives; the maneuver envelope shows what it can still do before then. Speed and clarity matter more than detail here.

### 6. Driver → Assessment: given a controller, which tests would break it?

*Falsification.* Instead of tuning a controller until it passes the maneuvers, search the maneuvers for the ones that make the controller fail. A vectorized solver can try thousands of candidate maneuvers at once.

* **Safety certification:** scenario-based testing of automated driving looks for the scenarios a system cannot handle.
* **Teaching:** students write a controller, and the tools find the maneuver that breaks it. (While building this library, a corner too sharp for the steering limits was found by hand; this arrow would find such cases automatically.)

### 7. Reversing time: where could the vehicle still get to, or get away from?

The Runge-Kutta solver runs just as well with negative time steps. Run backward from a place, the tools answer: *from where could the vehicle still reach this place, or still avoid it?*

* **Points of no return:** the last place a vehicle can still avoid an obstacle, by steering or braking. Beyond it a collision cannot be avoided, whatever the driver does. This keep-out zone defines an exclusion area that automatic emergency braking and obstacle-avoidance planners need.
* **Traffic-signal timing:** a driver who sees a yellow light is either close enough to stop or far enough to clear the intersection; between them is a "dilemma zone" where they can do neither. Its size comes from the vehicle's braking and speed limits run backward from the stop line, and it changes as vehicles change (heavier electric vehicles, trucks, automated vehicles).
* **Railway and pedestrian crossings:** warning times from the backward envelopes of the slowest and fastest vehicles that use them.

### 8. What this means for how VDClass is built

1. **Each block should say whether it can be undone.** Besides what it needs from the blocks before it (smoothness, limits), each block should state: does an inverse exist, is it unique, how costly is it, and if it is not unique, what set comes back.
2. **Invertibility is a physical property worth teaching.** The kinematic bicycle can be inverted exactly; a tire near the friction limit cannot (many slips give the same force). Control and estimation get hard exactly where the inverse stops being unique.
3. **Uncertainty needs no new machinery.** A set of answers can be carried as many columns of states through the same vectorized solver, so probabilistic outcomes flow through the same blocks as single ones.
4. **One piece of work serves several arrows.** The maneuver envelope answers arrow 4 directly, marks where the breaking maneuvers of arrow 6 live (at its edge), and, run backward in time, gives the points of no return of section 7.

### 9. Beyond cars

A kinematic bicycle is any wheeled thing that cannot slide sideways, so the envelopes, transforms and backward maps apply unchanged to:

* **Accessibility:** a power wheelchair's envelope against a real doorway, bathroom or ramp turn, so a design is checked against a person's actual chair rather than a fixed turning circle.
* **Warehouses and hospitals:** forklifts, tuggers and wheeled hospital beds, for aisle and corridor layouts.
* **Farms:** a tractor and towed implement turning at the end of a field, where the envelope decides how much of the field edge is lost on every pass.
* **Airports:** aircraft taxiing on nose-wheel steering, where taxiway corners are curb radii by another name.
* **Sport:** a runner or cyclist cornering is a friction-limited vehicle, and a banked track is its road.

The longer thinking note behind this section is `Documents/Documentation_VDClass_ThinkReversedFlow.md`.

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
- B2. **Vectors inside solvers, names at boundaries.** Inside an integrator (Runge-Kutta, Simulink) the states are one column vector; to run many cases at once, one column per case (an n x K matrix, D044). Wherever a person reads or writes states, they are a structure with named fields, made by the model's own conversion function. Code outside those conversion functions never picks a state by its number.
- B3. **Deadlines.** A deadline may move one task ahead of its stage, but never past Part A1 (keep working) for the code that task touches.
- B4. **MATLAB and Simulink run the same code.** Simulink blocks call the same MATLAB functions where they can, and MATLAB code is written so Simulink can call it (for example, block parameters must be numbers or numeric structures). Simulink models are templates: a test makes a copy of the model (`Simulink.SimulationInput`) and sets parameters only on the copy, never in the saved model. This keeps the template free of fixed values and shows which parameters each test changes.

### C. Conventions

- C1. **Axes and units.** Vehicle body axes: ISO (x forward, y left, z up). Map and track plots: ENU (east, north, up), origin at the Test Track base station. Units: SI (meters, kilograms, seconds); angles in radians inside code, degrees only in labels and printed text.
- C2. **Signs and path errors.** Steering angle is positive to the left; yaw angle and yaw rate are positive counterclockwise seen from above. Errors are measured of the vehicle relative to the reference path (e.g. a positive error, e = r - y, means the vehicle is right of the road centerline, if the centerline is the reference path r). The lateral offset is positive when the vehicle is to the left of the reference path, and the heading error is the path's heading at the projected point minus the vehicle's heading (e.g. e_yaw = yaw_pathRef - yaw_vehicle). The projected point is found by orthogonal projection from the reference path to a chosen point on the vehicle (use the Path library's projection functions; a path can give more than one candidate). Three vehicle points are common: the center of the rear axle (the research community's default, used almost exclusively below 5 m/s), the center of gravity (CG), and a look-ahead point ahead of the vehicle along its longitudinal axis, whose distance is measured from the rear axle (most common) or from the CG (common alternative). **In this repo and its homework, all projections and look-ahead distances use the CG**, as taught in the lectures, for every model.
- C3. **Data layout.** States and other long variables are columns. A single state is an n x 1 column; a time history is N x n (one row per time step, one column per state or signal). New states or signals are added as trailing columns.
- C4. **State order** for all models: global position and heading first `[X Y Phi]`, then body-fixed velocities `[U V r]`, then wheel speeds `[omegaFL omegaRL omegaRR omegaFR]` (wheels 1 to 4, C5), then other states (to be set as models are added). A model without one of these states skips it and keeps the order of the rest (for example, a model with constant U has `[X Y Phi V r]`). Existing models with another order keep working until rebuilt (B1). Model names count degrees of freedom without the pose, as is usual in the field: `[X Y Phi]` comes from a separate step that integrates the body velocities into global coordinates (so dt7dof = `U V r` + 4 wheel speeds; st5dof = `U V r` + front and rear wheel speeds). A text that describes a model also gives its order, the number of states: a model with springs has more states than degrees of freedom (`Documents/Documentation_VDClass_FourWheelSuspension.md`, section 1.1).
- C5. **Wheel numbering and letters:** 1 = FL (front left), 2 = RL (rear left), 3 = RR (rear right), 4 = FR (front right). Wherever wheels are listed, in text, names or columns, they go in this order: FL RL RR FR. Code whose own variables use another order still names each wheel by its letters; reordering such code to match is a cleanup, not a requirement.
- C6. **Field names.** One set of names is used in every structure: `X`, `Y`, `Phi`, `U`, `V`, `r`, `omegaFL`, `omegaRL`, `omegaRR`, `omegaFR` (wheel speeds, each its own state and column, lettered and ordered as in C5; never one 4 x 1 vector), `SteeringAngle` (road wheel angle), `omegaMotor` (motor or engine angular velocity). A model on its suspension (dt14dof) adds the motions of the body, `z`, `zDot`, `roll`, `rollRate`, `pitch`, `pitchRate` (z is the height of its center of mass from rest; roll is positive right side down, pitch nose down), and the height of each wheel from rest with its rate, `zFL`, `zFLDot`, `zRL`, `zRLDot`, `zRR`, `zRRDot`, `zFR`, `zFRDot`. Single-track (bicycle) models, which have one front and one rear wheel, use `omegaFront` and `omegaRear`; one shared helper maps them to four wheels for plots and comparisons (`omegaFL` = `omegaFR` = `omegaFront`, `omegaRL` = `omegaRR` = `omegaRear`). New names are added to this list before they are used.
- C7. **Argument style: Name=Value.** Positional arguments are error-prone and hard to read, and code that matures here is often ported to Python, where keyword arguments are the norm. So new functions take only their main data inputs by position (a few, in a fixed order; a topic structure counts as one input), and every setting or option as Name=Value (MATLAB `arguments` block, `options.<Name>`), which maps directly to Python keyword arguments. Existing positional functions move to Name=Value under B1: while they move, a library function accepts both forms (old positional calls keep working, new callers use Name=Value), and the positional form is retired (E3) once no caller uses it.
- C8. **Paths and trajectories.** A *path* is an ordered series of points, `[X Y]` or `[X Y Z]`, one point per row: the order of the points gives the direction of travel, and their values give positions in space. A path says where a vehicle can go or where it went, but not when. A *trajectory* says where **and when**: it must have a time column, and by convention time is the first column, `[t X Y]` or `[t X Y Z]`, strictly increasing. Variables are named by what they hold: a variable named `...Path` has no time column, and a variable named `...Trajectory` always has one. The *station* of a point is the distance traveled along a path from its start, so every station needs a reference path to be measured on.
- C9. **Station-transverse (st) coordinates.** Road features that follow the road (lanes, shoulders, friction patches) are described in st coordinates along a reference centerline, not in XY, because a box `[sStart sEnd tLow tHigh]` bends with the road for free. The axes follow the right-hand rule: station s runs along the centerline, 0 at its start by convention (negative allowed), increasing in the road's nominal direction of travel; transverse t is measured from the centerline, **positive to the left, negative to the right**, left and right as seen facing the nominal direction. On a two-way road one side is chosen as the source definition, and the coordinates do not flip for traffic going the other way. The reference centerline is usually the leftmost line of the double yellow (or the single yellow), a marking that is consistent and rarely broken by on- and off-ramps, and that works for divided roads too; so vehicles in their own lanes usually have negative t. Example: two 12 ft lanes at t = 0 to −12 ft and −12 to −24 ft, a gravel shoulder at −24 to −36 ft. Convert with the Path library: `fcn_Path_convertXY2St`, `fcn_Path_convertSt2XY` (Sean Brennan, 2026-12-05, D070).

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
| Tire model | `Functions/TireModels/` (one interface, `fcn_VD_tireModel`; the chassis models do not choose from it yet, W175) | Tire forces from slip, normal load and the friction coefficient at each wheel | linear tire |
| Driver controller: path following | `Functions/ControllersDriver/` | Steering command from the vehicle state and a reference path | look-ahead controller |
| Driver controller: speed keeping | `Functions/ControllersDriver/` | Total wheel torque from the vehicle state and a target speed | none (open-loop torque) |
| Subsystem controller | `Functions/ControllersSubsystem/` (ABS and the steering actuator) | What reaches the wheels from the driver's command: ABS, the steering actuator, and their coarse approximations | none |
| Road surface | `Functions/RoadSurfaces/` (first part built: flat ground, friction boxes along the road; W048) | Friction coefficient at each wheel's position (X, Y) | uniform road (same friction everywhere) |
| Suspension | `Functions/Suspension/` (started: a quarter-car on a rigid tire over a moving road, `fcn_VD_suspensionQuarterCarRigidTire`, with a tire that can leave the road, `fcn_VD_suspensionQuarterCarAirborne`, and with a tire that compresses, `fcn_VD_suspensionQuarterCarFlexibleTire`; a half-car on a front and a rear wheel that also pitches, `fcn_VD_suspensionHalfCarPitch`, and one on a left and a right wheel that also rolls, `fcn_VD_suspensionHalfCarRoll`, both at steady speed; their forces are shared functions for any number of wheels, `fcn_VD_suspensionForces`, `fcn_VD_suspensionTireForces` and others; no chassis model uses them yet, W155) | The body's motion up and down, and the suspension's force, from the road's height | none |
| Body to global coordinates | `Functions/Body2GlobalCoordinates_MATLAB/` | Integrates body velocities into the pose `[X Y Phi]` | (one method) |

Rules:
- Each component family has **one interface**: every tire model takes the same inputs and gives the same outputs, and the same for controllers and road surfaces. So any tire model, controller and road surface can be used with any chassis model, in MATLAB and in Simulink (guideline B4).
- The caller passes the chosen components in one structure. A chassis function has no `if` branches for "which tire model" or "which road": it calls the components it is given.
- **Road surfaces.** Road friction affects the vehicle only through the tire forces, so every chassis model always passes a friction coefficient per wheel to its tire model, and that coefficient comes from the chosen road-surface function. The default, a uniform road, returns the same value for every wheel; a road with wet or icy patches looks the value up from each wheel's position. There are no separate "road-dependent" copies of the models, and no optional road argument inside them. Road surfaces that need an outside data source (for example a friction database reached over the network) are non-default road-surface functions; they are kept out of the standard tests, so the library always runs on its own. Each road surface can be plotted, so the user sees the conditions being simulated.
- Each component has its own test script and is tested on its own before it is used in a chassis model (guideline 1a).
- **Controllers plug into a model by input channel, not by type** (D082). A chassis model's RK4 function takes one option per input: `SteeringController` for the steering, `TorqueController` for the total wheel torque. Whatever fills the option (a schedule, a P controller, a driver controller followed by a subsystem controller), the model only sees the command, as in a block diagram. A subsystem between the command and the tires is its own option: `SteeringSubsystem` puts a steering actuator after the steering command (W010, D175; off by default), in `fcn_VD_st2dofClosedLoopRK4`, `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4`. Between the tires and the ground, the same three take `TireRelaxationLength`: the lateral forces build up over a rolling distance, one rolling radius (`"rollingRadius"`) or a number of meters (W131, D263; off by default; demo `script_demo_VD_tireRelaxation`). The car on its suspension, `fcn_VD_dt14dofRK4`, takes `SteeringController` and `TireRelaxationLength` too (W194); there a tire that leaves the ground loses its side force, and must roll to build it up again after landing.

**Controllers: the words and the names (D082, D083).** In this README and the design notes, controllers are named in plain words; in code, their names are built from the general to the specific, so a sorted list keeps a family together and the name tells the folder: folder `Controllers<Role>`, functions `fcn_VD_controller<Role><Topic><Variant>`.

| In plain words | Folder | Name stem | Status |
|---|---|---|---|
| Driver controllers: what a driver does, sampled once per time step | `Functions/ControllersDriver/` | `fcn_VD_controllerDriver...` | |
| Speed keeping (longitudinal) | | `fcn_VD_controllerDriverSpeed...` | built: `...SpeedPlannedTorque` (open loop, from a coasting pilot run), `...SpeedProportional` (feedback) |
| Path following (lateral) | | `fcn_VD_controllerDriverPath...` | built: `fcn_VD_controllerDriverPath` (the controller types, chosen by name), `...PathLookAhead`, `...PathEvaluate`, `...PathTune` (moved from `Functions/Controllers/` and renamed, 2026-12-08, W064; old names below) |
| Subsystem controllers: vehicle parts that have their own fast dynamics | `Functions/ControllersSubsystem/` | `fcn_VD_controllerSubsystem...` | started |
| Anti-lock brakes | | `fcn_VD_controllerSubsystemABS...` | built: `...ABSSlipThreshold`, the slip-threshold rule of early ABS systems, given the true wheel slip; used through the option `BrakeSubsystem` of `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4` (W138; demo `script_demo_VD_ABS`). ABS shortens a stop only on a tire with a friction peak: their option `TirePeakOverSliding`. Planned: a PI controller on a slip estimated from simulated sensors (W139, W140) |
| Steering actuator | | `fcn_VD_controllerSubsystemSteering...` | built: `...SteeringFirstOrder` (first-order dynamics) and `...SteeringSecondOrder` (natural frequency, damping ratio and slew rate set by the user; 3.5 Hz, critically damped by default), both with optional rate and angle limits, used through the option `SteeringSubsystem` of the chassis models, MATLAB and Simulink, and of the controller tuner (W010, W145; demo `script_demo_VD_steeringActuatorDynamics`). Planned: the fine-scale actuator loop (`...Steering`) and the other coarse approximation (`...SteeringLag`) |

A subsystem's fine-scale simulation (a very small time step, without the chassis) is the reference its coarse approximations are fitted to and tested against; the approximations are what a chassis model uses at its normal time step. Every name, test scripts included, stays within MATLAB's 63 characters.

### Where files go, and how they are named

*DRAFT for Sean's review (2026-12-17, card #29, W015): the decisions already made (D061, D064, D065, D066, D083, D114, L024), gathered into one rule.*

**Folders.** `Functions/` has one level of subfolders, of two kinds:
1. **Model folders**, one per model and tool: `<model>_MATLAB`, `<model>_Simulink` (and `<model>_Python` for a port). The model stems are `KinematicPointMass`, `KinematicBicycle`, `st2dof`, `st5dof`, `dt7dof`, `FirstOrderEngineModel`. Every file in a model folder carries its model's stem: `fcn_VD_dt7dofRK4`, `fcn_VD_st2dofClosedLoopRK4` (D065). `BrushVehicle_MATLAB` holds the one solver and the one set of equations that st5dof and dt7dof share; `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4` call them (W017).
2. **Topic folders**, one per component family or job: `TireModels`, `Wheels` (slip, load and forces at each wheel, for two or four wheels), `Suspension`, `RoadSurfaces`, `ControllersDriver`, `ControllersSubsystem`, `ManeuverEnvelopes`, `Assessment`, `Parameters`, `VD_plot`, `VD_Utilities`, `Demos`, `ComparisonScripts`. A family's files all start with the family's stem, so a sorted listing keeps the family together and the name tells the folder: `fcn_VD_maneuverEnvelopes<Thing>` (D061), `fcn_VD_controller<Role><Topic><Variant>` (D083). A folder that is not a family (`VD_Utilities`, `Parameters`) keeps plain verb-noun names (D065).

**Names.**
- Functions are `fcn_VD_<verbNoun>`, built from the general to the specific (D083); each has its test script beside it, `script_test_fcn_VD_<same>` (guideline D).
- Quantities given per wheel are plural in every model: `SlipAngles`, `WheelVelocities`, `TireForces`, `NormalForces` (D064).
- A time-free series is a `...Path`; a series with time first is a `...Trajectory` (guideline C8).
- Every name, test scripts included, stays within MATLAB's 63 characters.

**Scripts.**
- The main demo `script_demo_VD.m` stays at the repo root; every other demo is `DemoScripts/script_demo_VD_<topic>.m`, with its explanation in `Documents/Documentation_VD_DemoExplanation_<topic>.md`, the same `<topic>`, letter for letter (D114, D376).
- MATLAB-versus-Simulink checks are `Functions/ComparisonScripts/script_compare_<what>_MATvsSIM.m`.

**Data, pictures, documents.**
- `Data/`: data the functions and demos use; a demo's stored runs are `Data/demoData_<topic>.mat` (MF16, MF27). Files over 20 MB go to `LargeData/`, which is never committed (where to get it: [Directories](#directories)).
- `Images/`: only pictures a README or document uses, each named after that use (L024).
- `Documents/`: `Documentation_VDClass_<topic>.md`.

**Old code.**
- A renamed function leaves a thin wrapper under its old name in `Functions/DEPRECATED/`, which warns and points to the new name (D066); `Documents/Documentation_VDClass_Renames.md` lists every rename.
- Older code still to be brought in waits in `ToAddFromOld/` (and `Functions/ComparisonScripts/ToAddFromOld/`).
- Retired code, kept for reference, is in `Archive/`, off the path (D177).

**Not yet following this rule** (found 2026-12-17; each needs its own decision):
- Topic folders that are neither a family nor a plain-name folder yet: `BodyMotion`, `Maps`, `Parking` (to the maneuver repo, card #35), `SpeedPlannerCodes`.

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
4. Confirm it works! Run script_demo_VD. If the code works, the script runs without errors and opens the menu of demos (see [How a simulation works](#how-a-simulation-works)); click the first demo, and it plays in its own figure. Each row of the menu runs one demo script from the `DemoScripts` folder (`script_demo_VD_<topic>.m`); those scripts can also be run on their own, from the repo's root folder, once script_demo_VD has been run once to set up the path.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- STRUCTURE OF THE REPO -->
### Directories

The following are the top level directories within the repository:
<ul>
 <li>/Functions folder: all of the library's code, one subfolder per model or topic (see "Where files go, and how they are named"). Every function has its test script beside it.</li>
 <li>/DemoScripts folder: every demo except the main <code>script_demo_VD.m</code>, which stays at the root.</li>
 <li>/Archive folder: retired code kept for reference, off the MATLAB path.</li>
 <li>/Data folder: data files the functions and demos use.</li>
 <li>/Documents folder: descriptions of the code and its design, and (in Documents/Claude) the project's work queue and decisions.</li>
 <li>/Images folder: pictures used in this README.</li>
 <li>/Installer folder: the installer function the demo uses to download the libraries.</li>
 <li>/Utilities folder: the libraries this code depends on, downloaded by the demo. Not part of the repo (each computer makes its own).</li>
 <li>/LargeData folder: large files, and reference documents that may not be redistributed (see <a href="#references">References</a>). Not on GitHub. The IVSG engineering team can copy it from the group's OneDrive account, at <code>\\IVSG\GitHubMirror\VehicleSimulations\ChassisModels\VDClass</code>.</li>
 <li>/Submissions and /StudentWork folders: for class use; made by the demo.</li>
 <li>/ToAddFromOld folder: older code still to be brought in, kept for reference (see OLD and DEPRECATED Code).</li>
</ul>

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Dependencies

* [Errata_Tutorials_DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools) - The DebugTools repo is used for the initial automated folder setup, and for input checking and general debugging calls within subfunctions. The repo can be found at: <https://github.com/ivsg-psu/Errata_Tutorials_DebugTools>

* [PathPlanning_PathTools_PathClassLibrary](https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary) - tools for paths (lists of XY points): snapping a point onto a path, stations, offsets. Used for reference paths and tracking errors.

* [FieldDataCollection_GPSRelatedCodes_GPSClass](https://github.com/ivsg-psu/FieldDataCollection_GPSRelatedCodes_GPSClass) - GPS coordinate conversions.

* [FieldDataCollection_VisualizingFieldData_PlotRoad](https://github.com/ivsg-psu/FieldDataCollection_VisualizingFieldData_PlotRoad) - plotting of roads and vehicle paths, including on maps.

* [VehicleSimulations_VehiclePlotting_PlotTire](https://github.com/ivsg-psu/VehicleSimulations_VehiclePlotting_PlotTire) - plotting of tires and tire forces.

    The demo script_demo_VD installs each of these into the "Utilities" folder under the root folder. The list itself is in the file dependencies.json at the repo root; that file is the one list of dependencies.

    Each time script_demo_VD runs, it also takes off the MATLAB path every folder that belongs to another git repository, and any other folder that holds functions with the same names as this repo's or its libraries', so that this repo runs its own code. The menu shows what was taken off, above its table. Only the current MATLAB session is affected: restarting MATLAB gives back the usual path.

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
| st5dof: single track, 5 DoF | `Functions/st5dof_MATLAB/` (`fcn_VD_st5dofDerivatives`, `fcn_VD_st5dofRK4`) | `Functions/st5dof_Simulink/` | U, V, r, front and rear wheel speeds |
| dt7dof: double track, 7 DoF | `Functions/dt7dof_MATLAB/` (`fcn_VD_dt7dofDerivatives`, `fcn_VD_dt7dofRK4`; older: `fcn_VD_dt7dofModel`, `fcn_VD_dt7dofModelForController`) | `Functions/dt7dof_Simulink/` | U, V, r, four wheel speeds (FL RL RR FR, guideline C5; every per-wheel input and output uses this order) |
| dt14dof: double track on its suspension, 14 DoF, order 21 (24 if its body-fixed velocities are also integrated to global position and heading) | `Functions/dt14dof_MATLAB/` (`fcn_VD_dt14dofParameters`, `fcn_VD_dt14dofDerivatives`, `fcn_VD_dt14dofRK4`) | `Functions/dt14dof_Simulink/` (`fcn_VD_dt14dofSimulink`, called as `fcn_VD_dt14dofRK4`) | X, Y, Phi, U, V, r, four wheel speeds, then height, roll and pitch of the body and the height of each wheel, each with its rate (guidelines C4, C6) |
| First-order engine | `Functions/FirstOrderEngineModel_MATLAB/` | `Functions/FirstOrderEngineModel_Simulink/` | motor speed |

Vehicle parameters come from `Functions/Parameters/` (for example `fcn_VD_vehicleParameterWindow`, the stepped window of the vehicle-parameters demo, or the older command-window menu `fcn_VD_getStudentVehicle`). A st2dof version in Python is in `Functions/st2dof_Python/`.

**The 5- and 7-DOF models with brush tires** (*new; the inputs may still change*). `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4` are called like `fcn_VD_st2dofRK4`: starting states, a time step, a time interval, inputs over time (steering, and one total wheel torque or one torque per axle or wheel), and the standard vehicle parameter structure. Unlike st2dof, the speed is a state, so the vehicle can brake, stop, or spin out.
* The brush-tire numbers the standard structure lacks (stiffnesses, wheel inertia, rolling radius, drag) are worked out by `fcn_VD_brushModelParameters`; the choices are in "Vehicle and road parameters" below. Road friction comes from `fcn_VD_roadFrictionCoefficient` (dry, wet, snow, ice).
* One total brake torque is split front and rear by load at that moment (the "ideal" split, D053); driving torque goes to the front wheels.
* Wheel spin is stiff (wheel slip settles in a few milliseconds), so each time step is split into substeps chosen from the speed.
* Load transfer uses the previous step's acceleration, as in the older models; the derivative functions take it as an input, with no global variables.
* Changes from the older models: a locked wheel's slip is held at -0.99 (at -1 the tire equations divide by zero); a wheel cannot carry less than zero load (it lifts); optional aerodynamic drag and rolling resistance. The tests check that the new derivatives give the older models' numbers exactly when these do not act.
* A run ends when the forward speed falls below `StopSpeed`, as "stopped" or, if the car is still sliding sideways, "spun out" (`results.EndReason`). Not so with the option `TireSlipStates`, next.
* Steering can be open loop (given over time in the inputs) or closed loop: with the option `SteeringController` (a controller name from `fcn_VD_controllerDriverPath`, its parameters, and a reference path), a driver controller steers toward the path once per time step, seeing the vehicle's present speed, while the inputs still give the wheel torques (W045, D063).

**Starting from rest, stopping, and standing on a hill** (*new*, W202). A tire's slip is usually a speed divided by the wheel's speed, so it has no value at rest, and the tires react faster and faster as the car slows. With the option `TireSlipStates="defaults"`, `fcn_VD_st5dofRK4` and `fcn_VD_dt7dofRK4` make slip a state instead: each tire is a spring that sliding stretches and rolling relaxes. The idea is Bernard and Clover's (SAE 950311, see [References](#references)). The option is off by default.
* **What it allows:** a run may start from rest, spin its wheels, slide to a stop, hold on a slope, or roll backward. It lasts to the end of its time interval.
* **Torque:** a negative wheel torque is a brake, which also holds a standing wheel. So the car cannot be driven backward.
* **Time step:** one step fits every speed. The rule is 10 steps in each period of the fastest natural frequency. The paper's formulas take the wheels as locked (about 8 Hz for the Prius), but a wheel that can turn swings against its tire at 50 to 57 Hz, so the step is 1.8 ms, not 12 ms. `fcn_VD_tireSlipStates` calculates the frequencies and the step.
* **Changes to the paper:** the stretch stops where friction cannot hold more, and the damping near zero speed is limited by friction too. As printed, a car that slides sideways down a slope creeps back up, and a parked car stays put on ice.
* **Not together with** `TireRelaxationLength`, `TirePeakOverSliding` or `BrakeSubsystem`.

How it was checked (`fcn_VD_dt7dofRK4`, 2013 Prius without drag and rolling resistance):

| Check | By hand or reference | Result |
|---|---|---|
| Locked wheels on a 30% slope from 5 m/s, friction 0.35 | stops after 26.61 m | 26.67 m, and stays |
| The same on a 40% slope | must not stop | does not stop |
| Slide sideways down a 20% bank from 3 m/s, friction 0.35 | 3.12 m | 3.12 m, rests at 3.08 m |
| Parked on a 10% slope, then ice (friction 0.05), speed after 3 s | 1.46 m/s | 1.47 m/s |
| Front wheels spinning on ice (friction 0.1), speed after 1 s | 0.58 m/s | 0.57 m/s |
| Steady turns, 8 to 22 m/s: yaw rate | the usual slip | within 0.1% |
| Braking in a turn from 20 m/s, friction 0.9 and 0.4: place after 2 s | the usual slip | 1 cm apart with short relaxation lengths; 4 to 10 cm with the defaults, whose forces build up more slowly |
| Runs without the option | the solver before the change | the same, bit for bit (16 runs) |

What is not verified:

* **No measured data.** The checks are against hand calculations, the usual slip, and the paper's figures, not against a real car at walking pace.
* **The longitudinal relaxation length (0.091 m) is the paper's guess:** its authors know of no measured one. It sets the 50 to 57 Hz of the wheels, and so the time step.
* **The sideways one (0.91 m) is the paper's value** for a passenger-car tire. It may be long for a Prius tire.
* **The changes to the paper are this library's own,** not published work that has been checked.
* **Not tried:** the suspension model (dt14dof), Simulink, and roads with different friction left and right.

The menu demo `script_demo_VD_speedControl` shows it: a speed controller takes the car from rest to 25 m/s and back to rest, and wheels spin on ice. All cases, with figures, and the comparison with the paper as printed: `Documents/Documentation_VDClass_Review_LowSpeedTires.md`.

The script `DemoScripts/script_demo_VD_brakeAndSwerve.m` shows stopping distance against brake torque, where the linear st2dof model stops agreeing with the brush-tire models (one sine of steering, open loop: the same input to every model), a closed-loop lane change while braking (locked wheels cannot steer), and braking on split friction. What each step shows and why it is built that way: `Documents/Documentation_VDClass_DemoBrakeAndSwerve.md`.

**Roads whose friction changes from place to place** (*new*, W048). In `Functions/RoadSurfaces/`:
* `fcn_VD_roadSurface(roadSurface, tirePositions)` gives the ground under each point: height, surface normal, friction μ and slopes. The ground is flat, or a grid of heights along and across the road (`stGrid`), whose lines may be unevenly spaced; the vehicle models use only the friction until they have a suspension. Friction is one value everywhere (`constant`) or boxes along the road (`stRegions`, one row `[sStart sEnd tLow tHigh mu]` per box, in station-transverse coordinates along the road's reference centerline, guideline C9, so a box follows a curved road). Where boxes overlap, the lowest μ wins.
* `fcn_VD_fillStandardRoadSurface(name)` gives ready-made roads by name: `dry`, `icePatch`, `lanePatch`, `splitMu` (any spelling: "split mu", "Split-mu"), `gravelShoulder`; and with shape: `gradeAndBank`, `step`, `speedBump`, `pothole`, `alternatingBumps`, `washboard`, `crownAndDitch`, `offRoad`. Every number can be changed by Name=Value. The default frictions come from `fcn_VD_roadFrictionCoefficient`.
* `fcn_VD_plotRoadSurface(roadSurface)` shows a road in four views: in 3D, its height from above, the height along the wheel tracks, and its friction (menu demo `script_demo_VD_roadSurfaces`).
* `fcn_VD_roadFrictionColormap` colors friction so it looks like the road: dry grey, wet blue-grey, snow white-blue, ice almost white.
* `fcn_VD_dt7dofRK4` and `fcn_VD_st5dofRK4` take the option `RoadSurface`: each step they look up the friction under each wheel (or axle) from where it is, and return it in `results.FrictionAtWheels`.
* Design: `Documents/Documentation_VDClass_RoadSurface.md`. Demo: `script_demo_VD_lowFrictionPatch.m` (braking across an ice patch, a lane change over a slippery patch, split-μ braking with and without a driver steering); what each step shows: `Documents/Documentation_VDClass_DemoLowFrictionPatch.md`.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Path-Tracking Controllers

In `Functions/ControllersDriver/` (until 2026-12-08 in `Functions/Controllers/`, under the old names in the table below):

* `fcn_VD_controllerDriverPath` - one steering controller, its type chosen by name: look-ahead P, look-ahead PD, look-ahead PID, and state feedback (lateral offset and heading error). `fcn_VD_controllerDriverPath('list')` lists the types. Controllers that need memory (the PID's integral and its previous look-ahead point) take their states in and give them back out, so a simulation can save, restart or inspect them.
* `fcn_VD_st2dofClosedLoopControllerRK4` - simulates the st2dof model following a reference path under any of those controllers, sampling the controller once per time step.
* `fcn_VD_pathLateralOffset` - how far a point is to the left (+) or right (-) of a path, and the path's heading there.
* `fcn_VD_pathTrackingError` (in `Functions/Assessment/`) - the lateral error of a whole run: worst case (left and right) and RMS, with a plot.
* `fcn_VD_controllerDriverPathLookAhead` and `fcn_VD_st2dofClosedLoopRK4` - the earlier look-ahead P controller and its closed loop, kept because the Simulink model uses them.

Renamed on 2026-12-08 (W064). The old names no longer run, so change any code that uses them:

| Old name (in `Functions/Controllers/`) | New name (in `Functions/ControllersDriver/`) |
|---|---|
| `fcn_VD_steeringController` | `fcn_VD_controllerDriverPath` |
| `fcn_VD_steeringLookAheadController` | `fcn_VD_controllerDriverPathLookAhead` |
| `fcn_VD_evaluateSteeringController` | `fcn_VD_controllerDriverPathEvaluate` |
| `fcn_VD_tuneSteeringController` | `fcn_VD_controllerDriverPathTune` |
| `fcn_VD_pathLateralOffset` | `fcn_VD_pathLateralOffset` (moved, name unchanged) |

The old script `Archive/script_demo_VD_steeringControllers.m` ran each controller type on a lane change and plotted the paths and the errors. It is archived (off the path, kept for reference); the two demos below replace it.

#### Tuning a controller: the trade-off plane

A controller can always cut its tracking error by steering harder and faster, so "best" depends on two numbers at once: how far the car strays from its path, and how hard the steering works to keep it there. Two demos show this on one sharp lane change (45 m long at 25 m/s, dt7dof with brush tires, μ 0.75 on a dry road, no ABS, a planned drive torque holding the speed):

* `script_demo_VD_trackOneSetting.m` (steering controller example 3): one setting of the look-ahead P controller drives the lane change, animated. The whole run is then boiled down to two numbers, its peak lateral error and its peak steering rate, which mark one point on the trade-off plane.
* `script_demo_VD_tuneLookAhead.m` (steering controller example 4): the same run for 65 settings of the controller's two knobs, look-ahead time and gain (about 30 s, searched live). Each run is one point. The limits are shaded zones: more than 1 m of error leaves the lane, and more than 30 deg/s of steering rate is past what the steering actuator can do. The **Pareto front** is the set of best settings: those with no other setting better on both numbers.

![Tuning a look-ahead controller on the trade-off plane: limits, one trace per look-ahead time, and the Pareto front built run by run](Images/tuneLookAheadController.gif)

What the demo shows, step by step: each look-ahead time traces a curve as its gain rises; the look-ahead time sets the smallest error that can be reached; a setting is Pareto optimal when its "point-origin box" (everything with less error and less steering rate) holds no other run; and those settings together draw the front. Which point on the front to use is a choice of preference, not a calculation. The numbers in 3a are one of the points of 3b (the demo tests check this).

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Speed Keeping (driver controllers)

In `Functions/ControllersDriver/` (D082, D083). Ways for a driver to keep a speed, or follow a speed plan, for any chassis model that has the speed as a state (st5dof, dt7dof):

* `fcn_VD_controllerDriverSpeedPlannedTorque` - open loop. From a pilot run made with no drive torque (coasting), it gives the torque that cancels the pilot run's slowing, `-m Re dU/dt`, as a schedule `[time totalTorque]` for the next run's inputs. Workflow 3a and 3b hold 25 m/s this way, to within 0.2 m/s.
* `fcn_VD_controllerDriverSpeedProportional` - feedback, once per time step: torque = gain x (target speed - U), limited by what the vehicle can do. `fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters)` takes everything from the vehicle: the gain from a time constant (default 2 s), the drive limit from the engine's peak power at the present speed, the brake limit from a deceleration (default 1 g, an estimate). A P controller alone leaves a small steady error wherever a steady torque is needed (against drag, for example).
* `fcn_VD_planSpeedFrictionLimited` - the fastest speed along a path that the tires' friction circle and the engine's power allow, with optional speed limits (*new*; the inputs may still change).
* `fcn_VD_controllerDriverSpeedPlan` - feedback that follows such a plan: it looks a second ahead, and brakes before a curve (*new*).

`fcn_VD_dt7dofRK4` and `fcn_VD_st5dofRK4` call a feedback speed controller through their `TorqueController` option; the model splits its total torque between the wheels as it does any total torque. The older `fcn_VD_dt7dofVelocityController` (fixed 200/400 N-m limits per rear wheel, set low on purpose for an earlier icy-highway project) is kept for its own test.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Routes from a Map (OpenStreetMap)

*New; the inputs may still change.* The functions in `Functions/Maps/` read an OpenStreetMap file, find the shortest road route between two named places, and turn it into a reference path with its speed limits. A drive along it can then be shown on a street or satellite map, drawn by the PlotRoad library. `DemoScripts/script_demo_VD_osmRouteDrive.m` does all of this for the Penn State campus, from the Reber Building to the Berkey Creamery (menu option 7). What it shows and how it works: `Documents/Documentation_VD_DemoExplanation_osmRouteDrive.md`.

Map data © OpenStreetMap contributors, under the Open Database License (`Data/OSM_PennStateUniversityPark/LICENSE.txt`).

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### Assessing Path and Trajectory Tracking

*New; the inputs may still change.* These functions, in `Functions/Assessment/`, say whether a driver (a person or a controller) did well enough on one run. The user sets out the rules for passing, so the scoring is in plain view, not hidden inside a tuning script. (Paths and trajectories are defined in guideline C8.)

* `fcn_VD_driverAssessment` - runs a list of pass/fail tests on one run. Each test is one element of a structure array: a time window (`AssessmentStartTime`, `AssessmentEndTime`; `-inf` and `inf` mean the whole run), a limit (`AssessmentThreshold`), and what to judge (`AssessmentSignal`: `'lateralError'` in m, the default; `'arrivalTimeError'` in s; `'steeringAngle'` in rad; `'steeringRate'` in rad/s). For example, test 1 could check that the error has settled to within 5 cm between 7.2 s and 9 s, and test 2 that it stays within 20 cm for the whole run. For each test it returns pass or fail, the time of the first failure (`NaN` if the test passed), and the largest value in the window. `all([results.FlagPass])` says whether every test passed.
* `fcn_VD_errorAssessment` - one test on the **output** of the closed loop: lateral error or arrival-time error.
* `fcn_VD_inputAssessment` - one test on the **input**: the steering angle or the steering rate. A controller can track a path very well by steering harder and faster than any real steering system can; this test catches that. Suggested limits: 30 degrees road-wheel angle and 30 degrees per second road-wheel rate. Controllers that act on an error steer hard the moment the reference jumps, so a rate test over the whole run often fails for that reason alone: choose its window with that in mind.
* `fcn_VD_assessSignal` - the shared rule all of these use: a sample is judged if it lies in the window; the test fails at the first judged sample over the threshold; a window with no samples fails, with a warning, so a typing mistake cannot pass silently.

Two functions in `Functions/ControllersDriver/` put these to work on a steering controller (st2dof model for now):

* `fcn_VD_controllerDriverPathEvaluate` - drives one controller setting through a list of scenarios (a standard path at a constant speed) and grades each run. By default, a run passes if it stays within 1 m of the path and has settled to within 1 cm in its last second; each path gets 5 s of straight road after it, so a setting that keeps oscillating fails. Its score is the worst-case lateral error over all the scenarios. The look-ahead may be given as a distance or as a time (distance = speed x time). It warns when a scenario would need more than 0.7 g of lateral acceleration, which real tires could not give (the linear tire model would not complain): on the standard paths, the lane change allows up to about 32.8 m/s and the intersection corner (7 m radius) about 6.9 m/s.
* `fcn_VD_controllerDriverPathTune` - tries every combination of the given gain values (a grid search) with `fcn_VD_controllerDriverPathEvaluate`, and returns the passing setting with the smallest worst-case error. Any controller parameter can be searched, the look-ahead included. With no steering actuator dynamics or rate limit, the "best" gain is often simply the largest one tried; give a steering actuator and the tires' relaxation (`SteeringSubsystem=`, `TireRelaxationLength=`; demo `script_demo_VD_steeringControllerWithDynamics`) or steering tests (above) to keep the answer realistic.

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

* `Functions/VD_Utilities/`: standard test inputs (`fcn_VD_fillStandardTestCase`), standard reference paths (`fcn_VD_fillStandardReferencePath`: lane change, intersection corner), integration (`fcn_VD_RungeKutta`, `fcn_VD_simulateRungeKutta`; the latter also runs K cases at once with `MultipleRuns=true`: starting states n x K, one column per case, inputs shared or one set per case, result N x n x K. The same four Runge-Kutta lines integrate one case or a million, with no loop over cases, so the derivative must work on all K columns at once. This is how many maneuvers are predicted from one starting state, D040, D044), state names and test tolerances (`fcn_VD_getStateNames`, `fcn_VD_statesToStruct`, `fcn_VD_getTestTolerances`), and where Simulink writes its working files (`fcn_VD_setSimulinkFileFolders`: the `.slxc` cache files and `slprj` build folders go to a scratch folder in the computer's temporary folder, not the repository).
* `Functions/Body2GlobalCoordinates_MATLAB/`: turning body-frame velocities into the global pose `[X Y Phi]`.
* `Functions/VD_plot/`: plots of states, tire forces and slips over time.
* `Functions/ComparisonScripts/`: scripts that run a MATLAB model and its Simulink twin and compare them.
* `Functions/Parking/`, `Functions/SpeedPlannerCodes/`: parking-maneuver and speed-planning code.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

### OLD and DEPRECATED Code

* **Files whose names start with `OLD_` or end in `_OLD`** (in `Archive/` since 2026-12-23) are reference copies of earlier code. They are kept for comparison, are not on the MATLAB path, and are not brought up to the current coding standards.
* **The `Functions/DEPRECATED/` folder** (and files named `DEPRECATED_...`) is, in Sean Brennan's words, "a "catch" item for when the library may be called by other code sets that did not yet update their calls into this code set, with intent to throw a clear warning to the user. The warnings are often global-flagged so that only one will be shown in a session, to avoid flooding screen of user when deprecated functions are repeatedly called." New code should call the replacement that the warning names.
* **`ToAddFromOld/`** holds older code still to be brought into `Functions/`.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

## Vehicle and road parameters: values, choices and sources

*Why each parameter has the value it has.* A simulation is only as believable as its numbers, and many of them cannot be looked up directly: they are worked out from other values or estimated. This section records, one parameter at a time, the value used for the reference vehicle (the 2013 Toyota Prius Four, `Data/vehicleParameters_2013ToyotaPriusFour.mat`), how it was chosen, and the source that supports it.

Where things live (one fact, one home):
* **What each field means and its units:** the `_Text` and `_Units` entries in `Functions/Parameters/fcn_VD_vehicleParameterTemplate.m` (the one list of vehicle fields), shown step by step in the vehicle-parameters demo's window.
* **The values:** the parameter file in `Data/`.
* **Why the value is what it is:** this section. Anyone who adds or changes a parameter value adds or updates its row here, with a source.

Status of each value:
* **P** - published by the maker or a standard.
* **S** - a modeling choice by the repo owner (Sean Brennan), with its decision ID in `Documents/Claude/decisions.md`.
* **C** - calculated from other parameters (the rule is given).
* **E** - an estimate: a reasonable value with a stated reason, to be replaced when a better source is found.
* **NR** - in the parameter file, but the source was not recorded. These should get a source in time (work item W037).
* **Open** - not decided yet.

All values can change with the load in the car (passengers, fuel, cargo). They are meant to be typical, not exact.

### A. Body: mass, inertia and dimensions (in the parameter file)

| Field | Prius value | Status | Choice and source |
|---|---|---|---|
| `Mass` (test mass) | 1380 kg | NR | Equal to the curb mass. |
| `MassCurb`, `MassGross` | 1380 kg, 1805 kg | NR | |
| `MassCurbFrontAxle`, `MassCurbRearAxle` | 833.1 kg, 546.9 kg | E | They follow from `MassCurb` and `DistancesCGFromRearAxle`: with the CG 1.63 m ahead of the rear axle, 60.4% of the weight is on the front axle (D212). The file's earlier values, 765.9 and 614.1 kg, did not agree with that place. |
| `Ixx`, `Iyy`, `Izz` (and curb, gross) | 350, 1700, 1800 kg-m^2 | NR | |
| `DistancesWheelbase` | 2.70 m | NR | |
| `DistancesLength`, `DistancesFrontOverhang`, `DistancesRearOverhang` | 4.48, 0.924, 0.856 m | NR | Wheelbase + overhangs = length, as it should. (The `_Text` of the front overhang wrongly says "from the rear axle": bug B004.) |
| `DistancesFrontTrack`, `DistancesRearTrack` | 1.524, 1.519 m | NR | |
| `DistancesWidth`, `DistancesWidthWithMirrors` | 1.745, 2.02 m | NR | Half the width is how far obstacles are grown to treat the car as a point (D042). |
| `DistancesHeight`, `DistancesGroundClearance` | 1.49, 0.14 m | NR | |
| `DistancesCGFromRearAxle` (b) | 1.63 m | NR | a = wheelbase - b = 1.07 m. See the axle-mass note above. |
| `DistancesCGAboveGround` (h) | 0.540 m (0.50 m before 2026-12-04) | S, D050 | Sean: published values are 21 to 21.5 in; use the middle, 21.25 in = 0.540 m. It changes with the load anyway. |
| `MinimumTurnRadius` | 5.5 m | NR | |

### B. Tires and wheels

| Field or quantity | Prius value | Status | Choice and source |
|---|---|---|---|
| `TireSidewallMarkings` | P195/65R15 89S | NR | 195 mm section width, 65% aspect ratio, 15 in rim. |
| Unloaded tire radius R0 | 0.317 m | C | Rim radius + sidewall height = 15 x 25.4/2 + 0.65 x 195 mm (from the sidewall markings). The markings are read by the PlotTire library's `fcn_PlotTire_parseTireSidewallCode` (D057). |
| Static load per wheel | front 4086 N, rear 2683 N | C | m g b / L / 2 and m g a / L / 2. |
| Inflation pressure | 35 psi front, 33 psi rear (241, 228 kPa) | E, D054 | The door-placard values as Claude recalls them; not yet checked against a source. |
| Contact-patch length | front 87 mm, rear 61 mm | S, D049 | Sean's first approximation: patch area = wheel load / inflation pressure; the patch width is the section width from the sidewall; so length = area / width. This gives a smaller patch than a real tire's, because the carcass also carries some load and the tread is narrower than the section width (an option will allow a tread-width fraction). |
| Loaded radius | front 0.314 m, rear 0.316 m | C, D049 | The radius at which a circle of radius R0 cuts a chord as long as the patch: sqrt(R0^2 - (l/2)^2). |
| `TireFrontPneumaticTrail`, `TireRearPneumaticTrail` | 0.030 m, 0.030 m | S, W078 | Sean, 2026-12-17: "For my research work, we typically find values of about 3 cm", the middle of the 0.025 to 0.035 m usually quoted for a 195/65R15 tire at small slip. No maker publishes it: it is an operating value, largest near zero slip angle and shrinking toward zero as the tire nears its grip limit. (The brush model's own value, patch length / 6 with the first-approximation patch above, would be 0.015 m front and 0.010 m rear: that patch is short, row above.) |
| `SteeringAxisInclination` (kingpin inclination) | 0.2124 rad (12.17 deg) | P, W078 | Sean, 2026-12-17: about 12.17 deg, from an alignment-specification table for the Toyota (EUR) Prius, 17 inch wheels ([jltechno.com](http://www.jltechno.com/en/alignment_specs.php?brand=TOYOTA(EUR)&ModelName=Prius,17%20Inch&ModelID=105159)); a European variant, taken as close to the US car's (not checked). |
| `SteeringCasterAngle` | 0.052 rad (3 deg) | E, W078 | Typical 2 to 7 deg; to check against Toyota's alignment specification. |
| `SteeringScrubRadius` | 0.010 m | E, W078 | Small and positive (the axis meets the ground just inboard of the patch's center) is common; front-drive cars are often near zero or negative. To check. |
| `SteeringMechanicalTrail` | 0.0165 m | C, W078 | Loaded radius (front) x tan(caster), for a kingpin axis through the wheel's center. |
| Effective rolling radius `Re` | front 0.3163 m, rear 0.3168 m | E | R0 - deflection/3, where deflection = R0 - loaded radius: a common textbook approximation (a rolling tire travels farther per turn than its loaded radius suggests). Chosen by Claude while building W036; not yet confirmed by Sean. |
| Wheel-plus-tire mass | 36.5 lb = 16.56 kg | S, D048 | Sean: published values are 31 to 48 lb across Prius variants; 36 to 37 lb for this tire. |
| Wheel spin inertia `Iw` | 0.83 kg-m^2 | S, D048 | A solid disk: 1/2 m R0^2. A real wheel carries more mass at the rim, so this is a little low; it mainly affects how fast wheel slip builds, not stopping distance. The single-track model (st5dof) lumps both wheels of an axle into one, so it uses twice this value per axle (and twice `Ca` and `Cx`). |
| `TireFrontCorneringCoefficient`, `TireRearCorneringCoefficient` | 8, 11 per rad | S, D209, D210 | Cornering stiffness divided by the normal force. Sean, 2026-12-18 (Q251 A): economy and touring sedans sit at about 8 to 9.7 per rad; rear above front gives about 1.9 deg/g of understeer. Was 10.2, 14.2 before D209. |
| Cornering stiffness `Ca`, per wheel | front 32,690 N/rad, rear 29,510 N/rad | C, D052, D210 | Cornering coefficient x static wheel load. Sean: of the many ways to get it, this is probably the best. It also makes the 5- and 7-DOF models agree with the 2-DOF model at small slip. |
| Longitudinal stiffness `Cx`, per wheel | front about 73,400, rear about 95,200 N per unit slip | S, D051, D054, D210 | Cx = Ca x (patch width / patch length): longitudinal force deforms the tire along the patch, so the tire is stiffer that way. A first approximation that, in Sean's words, "works surprisingly well". |
| Relaxation lengths for `TireSlipStates` | sideways 0.91 m, along the wheel 0.091 m | E, D383 | The values of Bernard and Clover (SAE 950311, 1995), who call the first fairly typical for a passenger car and know of no data for the second. Settings of `fcn_VD_tireSlipStates`. |

### C. Brakes, drag and rolling resistance

| Quantity | Prius value | Status | Choice and source |
|---|---|---|---|
| Brake split, front/rear | front share = (b + h a_x/g)/L: 60% at rest, 70% at 0.5 g, 76% at 0.8 g | S, D053 | The "ideal" split: each axle brakes in proportion to the load it carries at that moment. Older cars used a mechanical proportioning valve, equal pressure front and rear up to a "split" or "knee" pressure and a smaller rear share after it ([patent US 3,950,037](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/3950037), [patent US 4,387,932](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/4387932)). The 2013 Prius instead has Toyota's electronically controlled brake with electronic brake-force distribution, which sets each wheel's pressure ([Electronically controlled brake](https://en.wikipedia.org/wiki/Electronically_controlled_brake); [Toyota hybrid braking system](https://automotivetechinfo.com/wp-content/uploads/2022/04/Understanding-the-Toyota-Hybrid-Braking-System.pdf)); the ideal split is the closest simple model of that. Regenerative braking (front wheels) is not modeled. |
| Drag coefficient Cd | 0.25 | P | Toyota, 2013 Prius product information ([PDF](https://attachments.priuschat.com/attachment-files/2020/04/185056_2013_Prius_Product_Info.pdf)). |
| Frontal area | about 2.2 m^2 | E | Not published by Toyota. Third-party estimates run from 2.1 m^2 ([PriusChat](https://www.priuschat.com/goto/post?id=2512682)) to 2.39 m^2 ([EcoModder, 2012 Prius](https://ecomodder.com/forum/348777-post40.html)). |
| Rolling-resistance coefficient | 0.0116 | E | A third-party estimate for the 2012 Prius on factory tires ([EcoModder](https://ecomodder.com/forum/348777-post40.html)). |

Drag and rolling resistance together are about 0.026 g at 55 mph. Sean (D052): they start to matter above about 70 mph.

### D. Road inputs (not vehicle parameters)

The road is an input to a simulation, not part of the vehicle, so these values are passed in separately.

| Input | Default | Status | Choice and source |
|---|---|---|---|
| Tire-road friction coefficient μ | 0.75 (dry) | S, D052 | Sean's typical values: dry pavement about 0.75, wet about 0.45, snow 0.2 to 0.3, ice 0.05 to 0.1. They change a lot with asphalt versus concrete, bridge decks, and added surface texture, none of which is modeled yet (see `Documents/Documentation_VDClass_RoadSurface.md`). A helper function will list these values for users. |
| Road grade, bank angle | 0, 0 | S, D052 | Flat road unless the user says otherwise. |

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

2. Run the two controller-tuning demos (see [Tuning a controller: the trade-off plane](#tuning-a-controller-the-trade-off-plane)): one controller setting on a sharp lane change, then the search over settings that draws the Pareto front:

   ```sh
   script_demo_VD_trackOneSetting
   script_demo_VD_tuneLookAhead
   ```

3. After running the main script once (it sets the path), any function or test script under Functions can be run. Every function has a test script beside it, and its first cases (the DEMO cases) are the quickest examples. For example:

   ```sh
   script_test_fcn_VD_controllerDriverPath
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

<!-- RELEASE NOTES -->
## Release notes

What changed in each release, newest first: [Documents/Documentation_VDClass_ReleaseNotes.md](Documents/Documentation_VDClass_ReleaseNotes.md).

The rule for the revision history in script_demo_VD.m: full notes until the release, one line after it. At release time, its entry is cut from the script and pasted into the release notes.

<a href="#vehiclesimulations_chassismodels_vdclass">Back to top</a>

***

<!-- REFERENCES -->
## References

* J. Svendenius, *Tire Models for Use in Braking Applications*, licentiate thesis ISRN LUTFD2/TFRT--3232--SE, Lund Institute of Technology, November 2003. The brush tire model; `fcn_VD_tireBrush` names the equation and page of each step. The IVSG team's copy: `LargeData/References/Svendenius_2003_TireModelsForUseInBrakingApplications_LicentiateThesis.pdf` (where to get `LargeData`: [Directories](#directories)). Lund University lets anyone [read it online](https://lup.lub.lu.se/search/files/4386030/8840416.pdf) but not redistribute it, so it is not in this repo.
  * **Misprint in this thesis:** eq. (3.40), p. 37, the sliding part of the aligning moment, is printed with a minus sign. It should be a plus: the integral on the line just above it gives a plus, and so does a direct sum over the bristles. The code here uses the plus.
* J. E. Bernard and C. L. Clover, "Tire Modeling for Low-Speed and High-Speed Calculations", SAE Technical Paper 950311, 1995, [saemobilus.sae.org](https://saemobilus.sae.org/papers/tire-modeling-low-speed-high-speed-calculations-950311). Slip and slip angle as states, for cars that start and stop; `fcn_VD_tireSlipStates` says where this library differs. The IVSG team's copy: `LargeData/950311.pdf` (not in this repo; SAE's copyright).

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
