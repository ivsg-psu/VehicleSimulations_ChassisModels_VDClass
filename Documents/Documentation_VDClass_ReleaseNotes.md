# VDClass release notes

The full notes of every release, newest first. The history at the top of `script_demo_VD.m` has one line per release. The notes of the release in progress are written there in full, and cut into this file when the release is made (D135).

The shorter notes written for users, from VDClass_2026_12_12 on, are on GitHub's [Releases page](https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass/releases).

Each dated entry is kept word for word from the history in `script_demo_VD.m`. Some functions have been renamed since: an entry uses the names of its own time. In older entries, "(new release)" under a date means that a release was made just after that entry.

## VDClass_2027_01_02: cars on their suspension; speed control, parking and speed planning; the current IVSG template

### 2026_12_29 to 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- WHAT MAY BREAK:
  * fcn_VD_roadSurface('list') has one more row, the ground type stGrid
  * The demos' numbers in the menu go up by one from "The standard
    reference paths" on, and by more after the new suspension demos and
    from "Driving over low-friction patches" on
  * Names: one script is a function now, five old test scripts are cases of
    other tests, and six old scripts in Functions/Parking and
    Functions/SpeedPlannerCodes are gone: Documents/Documentation_VDClass_Renames.md,
    section 4.11
  * fcn_VD_udpReceiveFriction and its two S-functions are in Archive, off the
    MATLAB path
  * The released quarter-car models give different answers: a wheel of 39 kg
    instead of 20, and steps of 1 ms inside (both below)
  * The speed planner's two functions read MATLABFLAG_VD_FLAG_CHECK_INPUTS and
    MATLABFLAG_VD_FLAG_DO_DEBUG; other debug flags set for them have no effect
- Roads with shape (W190): fcn_VD_roadSurface reads a grid of heights
  along and across the road, unevenly spaced if wanted, and gives
  height, slopes and the surface normal; positions may be given as
  station and transverse (InputCoordinates="ST"). The vehicle models
  still use only a road's friction
- fcn_VD_fillStandardRoadSurface: eight roads with shape, from a gentle
  grade and bank to potholes and rough ground
- New fcn_VD_plotRoadSurface: a road in four views
- New demo, script_demo_VD_roadSurfaces: these roads, and how to make
  your own
- Suspension forces as shared functions, for any number of wheels
  (fcn_VD_fillSuspensionCorners, fcn_VD_suspensionForces, ...TireForces,
  ...WheelAccelerations, ...RoadMotion), and
  fcn_VD_suspensionQuarterCarDerivatives, which shows how a model is
  built from them. The quarter-cars use them, and take about 2 times
  longer than in the last release
- Both quarter-cars now take steps of 1 ms inside (option InternalStep).
  With a rigid tire, results no longer depend on how far apart the times
  are, and sharp edges are no longer missed, so answers there change
- New fcn_VD_roadSurfaceGridHeights: only the height and slopes, fast
- script_demo_VD_quarterCar: new panel 9, a pothole at 20 m/s
- New half-car, fcn_VD_suspensionHalfCarPitch (W187): half the body on a
  front and a rear wheel, moving up and down and pitching, at steady
  speed; its equations, fcn_VD_suspensionHalfCarDerivatives; and its demo,
  script_demo_VD_halfCarPitch
- fcn_VD_demoPanels: a panel may move what it drew instead of drawing it anew
  (field InPlace), so its animation keeps real time; new option FigureSize
- New half-car seen from the rear, fcn_VD_suspensionHalfCarRoll (W191): it
  moves up and down and rolls, on a road that may differ from left to
  right, with or without an anti-roll bar (fcn_VD_suspensionAntiRollForces);
  and its demo, script_demo_VD_halfCarRoll. Both half-cars drive with
  fcn_VD_suspensionHalfCarSimulate
- New model dt14dof, the four-wheel car on its suspension (W156): dt7dof with
  a body that heaves, rolls and pitches on four springs, and wheels that
  move up and down; 14 degrees of freedom, order 21 (24 with the place on the
  map). fcn_VD_dt14dofParameters, fcn_VD_dt14dofDerivatives and
  fcn_VD_dt14dofRK4 in Functions/dt14dof_MATLAB, for steady speed, with
  steering, on any road; and its demo, script_demo_VD_dt14dofSuspension. Its
  states are in README C4's order, the place on the map first
- New demo, script_demo_VD_antiRollBar (W196): what anti-roll bars do to that
  car in turns, at one axle only, and over a bump at one side
- New demo, script_demo_VD_swingArmPitch (W157): how the pivot of a suspension's
  swing arm affects pitch, in braking and in acceleration. The arms are options
  of fcn_VD_dt14dofParameters, ArmPivots and AxleKinds, off by default, in
  MATLAB and Simulink
- New demo, script_demo_VD_rollAxis (W197): what the height of the roll axis
  does. Another option of that function, RollCenterHeights, 0 by default
- New option TireSlipStates of fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4 (W202):
  the tires' slip is a state, after Bernard and Clover (SAE 950311), so a car
  can start from rest, spin its wheels, stop and hold on a hill. Off by
  default; fcn_VD_tireSlipStates has its settings
- New demo, script_demo_VD_speedControl (W200): a speed controller takes a car
  from rest to 25 m/s and back to rest
- The demo menu scrolls: it shows at most 20 demos at once (W195)
- New fcn_VD_plotVehicleStickFigureRear: the vehicle from the rear or the
  front
- The wheel's default mass in all suspension models is 39 kg, not 20 (W193): the
  whole car then weighs its 1380 kg, and the wheel hops at 12 Hz, not 17.
  Answers of the released quarter-cars change where a tire can leave the road
- fcn_VD_suspensionQuarterCarFlexibleTire also drives on a road with a
  grid of heights, and has a new TireShape, "envelope": one contact point
  on a road that the tire's circle has rolled over
  (fcn_VD_roadSurfaceTireEnvelope)
- IVSG template (W189): section titles, headers and test scripts as in
  template v1.11; bootstrap v1.8, which says which folder it runs from and
  warns in cloud-synced folders. The speed planner's functions now read
  VDClass's own debug flags (MATLABFLAG_VD_...)
- The list of demos is in this script, as in the template (W189, D381);
  fcn_VD_demoRunExample reads it, and no longer prints a description
- This script no longer reports the path clean-up itself: the bootstrap does
- The demos play through the newer demo player, fcn_VD_demoPanels as in
  template v1.11 (W189): each step starts with a clean plot, a click is never
  lost while a step is drawn, and animations may have zoom buttons. The
  animated model ladder uses those buttons in place of its own
- Every demo's panels start their text with the panel's number, and give
  units, as in template v1.11 (W189)
- The demo menu takes a number of two digits: type it, then Enter (W195)
- New demo, script_demo_VD_speedPlanner (W204): where braking must start,
  for a bend and for an obstacle. It replaces two older scripts in
  Functions/SpeedPlannerCodes
- Fixed: with a bend before the obstacle,
  fcn_VD_computePredictiveSafetySpeedProfile reported the braking for the
  bend as the braking for the obstacle (B024)
- The demo of the vehicle's parameters now explains them in panels, and a
  button on its last panel opens the window (W205)
- New options of fcn_VD_dt14dofRK4 (W194): TireRelaxationLength, side forces
  that build up as a tire rolls, and SteeringController, a driver. Both off
  by default
- New demo, script_demo_VD_washboard (W194): that car on a gravel road with
  waves across it, straight ahead and in a curve
- Off the MATLAB path, in Archive: fcn_VD_udpReceiveFriction and its two
  S-functions, which asked an older project's database for friction
- New demo, script_demo_VD_parking (W198): plan a path into a parking spot,
  or through an intersection, with one turn
- The parking functions can plan to back up, before or after the turn:
  fcn_VD_parkingCalcEntryArcExitPaths, input flagAllowBackingUp. Fixed in
  them (B023): spots were drawn 5 cm too wide, and some spots that the
  car can reach were refused

## VDClass_2026_12_28: the vehicle drawings side by side; quarter-car suspension models and their demo

### 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- WHAT MAY BREAK:
  * GeometryClass, GetUserInputPath and PrepareSubmission are no longer
    installed with VDClass, which does not use them. Code of your own that
    found them through VDClass must install them itself. DebugTools is now
    on the list by name (W179)
  * The demos' numbers in the menu go up: by one, and by two from "The
    standard reference paths and steering test cases" on
- New first demo, script_demo_VD_vehicleDrawings: the vehicle drawings side
  by side, how to read them, and the lines that draw them (W185)
- New fcn_VD_plotVehicleStickFigureSide: the stick figure seen from the
  side, with a spring and a damper at each wheel (W184)
- New fcn_VD_plotSpringPoints, the points that draw a coil spring at a
  given elongation (W178), and fcn_VD_plotDamperPoints, the damper (the
  "shock") drawn in two styles and three positions beside it (W181)
- New demo, script_demo_VD_quarterCar: a quarter of the car's body on a
  spring and damper above one tire, moved by the road, in eight panels
  (W180, W182), with three models in Functions/Suspension:
  * fcn_VD_suspensionQuarterCarRigidTire: the tire follows the road; finds
    where it would lift off
  * fcn_VD_suspensionQuarterCarAirborne: the tire flies and lands, and the
    suspension's travel is limited (W183)
  * fcn_VD_suspensionQuarterCarFlexibleTire: the tire is a spring too,
    over potholes and edges; as options a round tire and a pivot arm
    (W186)
- New fcn_VD_roadSurfaceRandomHeight: a smooth random road (W180)
- script_demo_VD_lastMomentSwerve: the outlines and keep-out zones run
  across the whole front of the object, as in
  script_demo_VD_severalObjects

## VDClass_2026_12_23b: the last moment to swerve, looked up instead of simulated; one solver for st5dof and dt7dof

### 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- WHAT MAY BREAK:
  * fcn_VD_st5dofRK4, fcn_VD_dt7dofRK4 and the two ...Derivatives stop with
    an error when LoadTransfer is a name they do not know, or "both" for
    st5dof; before, they silently used no load transfer (B021)
  * Eleven jobs that had a function each for st5dof and dt7dof now have one
    function for both (W017). The 21 old names still work and warn;
    Documents/Documentation_VDClass_Renames.md lists the new ones
  * Moved to Archive, which is not on the MATLAB path:
    fcn_VD_tireMagicFormulaCoefficients1989 and ...MF52, whose figures
    mixed two different tires (W086, B010, B011);
    fcn_VD_rotateReachabilityTree, unfinished (Q379 A); two friction
    S-functions that no model uses, and four leftover scripts (W016)
- New in Functions/ManeuverEnvelopes (W159):
  * fcn_VD_maneuverEnvelopesSteadyTurn, what holds a car in a turn
  * fcn_VD_maneuverEnvelopesTurnTable and
    fcn_VD_maneuverEnvelopesCorrectForCurve, the paths of a car that is
    already turning, looked up from the road's curvature
  * fcn_VD_maneuverEnvelopesSwerveTable, ...SwervePaths and
    ...KeepOutZone, the last moment to swerve around one object or
    several, on straight roads, curves, and roads whose radius changes
- New demos: script_demo_VD_lastMomentSwerve and
  script_demo_VD_severalObjects
- One Runge-Kutta solver and one set of equations for st5dof and dt7dof,
  Functions/BrushVehicle_MATLAB; one function per wheel job for two or
  four wheels, Functions/Wheels. fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4
  keep their names. Same results as before, bit for bit; one rule is new:
  st5dof's axle load cannot go below zero, at about 2 g of braking (W017)
- fcn_VD_roadFrictionCoefficient is now in Functions/RoadSurfaces, and
  fcn_VD_tireGeometryFromSidewall in Functions/TireModels; same names
- fcn_VD_createTransformMatrix: no self-check in fast mode, about 50 times
  faster there (W164)
- Fixed: an older copy of script_VD_reproduceGaoChapter5Figs ran instead of
  the newer one (B022)

## VDClass_2026_12_23: steering actuator, tire relaxation, anti-lock brakes; Simulink models that take any input

### 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- WHAT MAY BREAK, added to the tire changes under 2026_12_22 below:
  * fcn_VD_dt7dofLookAheadLatController has no hidden steering filter any
    more: it returns the full angle at once, also at its first call (it
    returned 0). For the dynamics of a steering actuator, use the option
    SteeringSubsystem= (W146)
  * fcn_VD_dt7dofModel, fcn_VD_dt7dofModelForController and
    fcn_VD_st5dofModel take the acceleration of the step before as a last,
    optional input and return the acceleration as a second output. Calls
    in the old form still work, with one warning (W160)
  * fcn_VD_plotDriveOnMap draws through PlotRoad, in its format, and plays
    in real time by default (it was 4 times faster). It needs PlotRoad's
    fcn_plotRoad_plotDriveOnMap, in PlotRoad_v2026_12_19 or later (W097)
  * Old plotting functions, comparison scripts and the old bicycle model
    moved from Functions to Archive, which is not on the MATLAB path (73
    files; no code here called them). The old names in
    Functions/DEPRECATED still work (W012)
- Simulink: fcn_VD_st5dofSimulink and fcn_VD_dt7dofSimulink take any
  steering and wheel torques, option InputsVsTime=, in the same table form
  as the MATLAB solvers. The st2dof, st5dof and dt7dof models run at other
  time steps than 0.01 s. Steering and torque limits of the path-following
  models are controller settings (new fcn_VD_dt7dofControllerLimit).
  Existing runs give the same results, bit for bit (W135)
- One steering actuator in all dt7dof models, off by default: three
  path-following models and one controller had a filter of their own,
  whose speed changed with the time step (W146)
- New fcn_VD_fillTestCar2021: the made-up car that 32 tests, comparisons
  and a demo share, with normal tires (estimated); before, its cornering
  stiffness was about three times too high. Four dt7dof test scripts had
  the old wheel order (W154, B018)
- New fcn_VD_dt7dofPathFollowing: dt7dof driven along a path, in MATLAB or
  in Simulink, with the same settings and outputs
- New MATLAB vs Simulink comparisons for five models that had none (W158)
- Demos: script_demo_VD_rk4VsSimulink shows a driver on a path, other
  inputs, three time steps and a lower steering limit; solid lines only in
  every demo, checked by the menu test (W147); slow demos open within
  seconds from stored results (set demoRecompute = true first to compute
  them again)
- Words: "lag" only for a pure delay; tires relax, actuators have dynamics
  (W148)
- Fixed: fcn_VD_convertTrajectoryToRelativeTransform gave wrong positions
  unless the vehicle started at the map's origin (B017)
- Fixed: a Simulink model loaded before the repo was updated could stop
  the MATLAB vs Simulink demo; every place that runs a model now loads the
  changed file again, and a test checks that none forgets it (B019)
- The brush tire's equations checked against Svendenius's 2007 thesis

### 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- Steering actuator dynamics (W010, D175): the closed-loop solvers
  fcn_VD_st2dofClosedLoopRK4, fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4
  take a new option, SteeringSubsystem=, that puts a steering
  actuator (fcn_VD_controllerSubsystemSteeringFirstOrder, a
  first-order response with optional rate and angle limits) between the
  driver and the tires. Off by default: calls without it give the
  same results, bit for bit. fcn_VD_st2dofClosedLoopRK4 has a new,
  optional fifth output, the driver's command.
- New: fcn_VD_controllerSubsystemSteeringSecondOrder, a steering
  actuator with the natural frequency (3.5 Hz by default), damping
  ratio and slew rate set by the user, for the same option
- New menu demo: script_demo_VD_steeringActuatorDynamics, what
  they are and what they do to a car and its driver, and its explanation,
  Documentation_VD_DemoExplanation_steeringActuatorDynamics.md
- WHAT MAY BREAK: two models of the tire library, fcn_VD_tireModel and
  fcn_VD_tireFromAnchors, give different forces than before:
  brush: its friction falls with sliding speed (Svendenius 2003, eq.
  4.14) in place of a constant static friction, so the force no longer
  drops abruptly past its peak; its moment uses both slips.
  magicFormula, with both slips at once: Bakker's 1989 method, so a
  sliding tire's force points against the sliding; at a locked wheel
  its lateral force was about 25 percent too small. Its aligning
  moment returns to zero at 0.298 rad, where the brush tire's whole
  patch slides, no longer at 0.16 (MomentZeroCrossing, also in the
  Prius data file)
- Fixed: with one tire in the air, the library's brush gave zero force
  for another tire on the ground (B015)
- Fixed: the aligning moment of st5dof and dt7dof ignored wheel slip,
  so it was wrong for a braking or driving tire. In MATLAB, the two
  functions fcn_VD_st5dofAligningMomentsBrush and
  fcn_VD_dt7dofAligningMomentsBrush take it as a new, optional last
  input; the Simulink models use it always. The vehicle's motion does
  not change (W141)
- The vehicle models give the same forces as before. Their brush code
  now names the thesis equation and page of each line. Correction: the
  thesis cited as "Svendenius 2007" in the VDClass_2026_12_21 notes is
  his 2003 licentiate thesis
- README: a References section (with a misprint in the thesis), and where the LargeData folder is kept
- Faster: fcn_VD_tireBrush keeps the static friction it solves and
  reuses it, so a call at the same road friction takes about a
  quarter of the time; the forces are the same (W143)
- Work Zone demo: its summary names the exception to "never toward
  the cones" (a gravel patch), the gentle driver's note has its
  line's color, and the gray lines are in every legend
- Tires demo: a new panel 8, how long each tire model takes, timed
  on the reader's computer. New function for it:
  fcn_VD_tireEquationsAlone, the Magic Formula's and the brush
  tire's equations with nothing around them, for many slips at once
- Tire relaxation length (W131): the closed-loop solvers
  fcn_VD_st2dofClosedLoopRK4, fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4
  take a new option, TireRelaxationLength=, that makes the tires'
  lateral forces build up over a rolling distance: "rollingRadius" (the
  tire's rolling radius) or a number in m. Off by default: calls without
  it give the same results, bit for bit. New function:
  fcn_VD_tireRelaxationLength
- New menu demo: script_demo_VD_tireRelaxation, what a
  relaxation length is and what it does to st2dof, and its
  explanation, Documentation_VD_DemoExplanation_tireRelaxation.md
- Anti-lock brakes (W138, D242): fcn_VD_st5dofRK4 and
  fcn_VD_dt7dofRK4 take a new option, BrakeSubsystem=, for a brake
  controller between the torques asked for and the wheels. New
  function: fcn_VD_controllerSubsystemABSSlipThreshold, the
  slip-threshold rule of early ABS systems
- A tire with a friction peak in the same two solvers: the option
  TirePeakOverSliding= (1.15 is the tire library's anchor, an
  estimate). Both options are off by default: calls without them give
  the same results, bit for bit. New function:
  fcn_VD_tireBrushStaticRatio, now shared with fcn_VD_tireBrush
- New menu demo: script_demo_VD_ABS, what ABS does to a
  wheel and to the car, and its explanation,
  Documentation_VD_DemoExplanation_ABS.md
- The steering actuator (option SteeringSubsystem=) now also in the
  driver solver fcn_VD_st2dofClosedLoopControllerRK4, in
  fcn_VD_controllerDriverPathEvaluate and ...Tune (tune a driver with
  the actuator in the loop), and in Simulink: fcn_VD_st2dofClosedLoopSimulink,
  fcn_VD_st5dofSimulink and fcn_VD_dt7dofSimulink, through one shared
  part, sub_VD_steeringActuator. Off by default: runs without it give
  the same results, bit for bit (W145)
- The friction estimators take the wheel slip, so they are right while
  braking or driving too: a fifth, optional input of
  fcn_VD_st5dofEstimateFrictionCoefficient and
  fcn_VD_dt7dofEstimateFrictionCoefficient, and always in the five
  Simulink models that estimate friction, whose estimates change while
  braking (they read as low as 0.67 for a true 0.9). New function:
  fcn_VD_tireBrushFrictionFromMoment (W142)
- New menu demo: script_demo_VD_frictionFromMoment, and
  its explanation, Documentation_VD_DemoExplanation_frictionFromMoment.md
- Steering-actuator demo rebuilt: a step of the steering, the same into
  dt7dof open loop, and a driver tuned without the actuator who then
  drives with it (3 Hz bandwidth throughout)
- The demo menu in six groups by topic (models; the vehicle and its
  parts; maneuvers, scoring, plotting; drivers; road friction; working
  backward) instead of "new users" and "programmers": the demos'
  numbers change (W152)
- New menu demo: script_demo_VD_steeringControllerWithDynamics, a driver
  tuned with actuator dynamics and tire relaxation in the loop (W149);
  for it, the option TireRelaxationLength= also in
  fcn_VD_st2dofClosedLoopControllerRK4, fcn_VD_controllerDriverPathEvaluate
  and ...Tune
- Three demos start at once: their results are stored in Data (new
  function fcn_VD_demoStoredResults; set demoRecompute = true first to
  compute them again)
- New panel in script_demo_VD_rk4VsSimulink: three models with a
  steering actuator in both tools; its lines are solid now

## VDClass_2026_12_21: the Tires demo retold, three library tires corrected

### 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- WHAT MAY BREAK: three models of the tire library, fcn_VD_tireModel
  and fcn_VD_tireFromAnchors, give different forces than before:
  * dugoff: the textbook form, the sliding friction alone; the force
    rises toward friction x load and has no peak (D245)
  * brush: a static friction in the gripping part of the patch, so the
    force peaks at PeakOverSliding x sliding (Svendenius 2007, eq.
    4.11; D247). Its aligning moment now turns negative before the
    whole patch slides
  * magicFormula, with both slips at once: one combined slip drives the
    curves, so the total force falls back toward sliding; it stayed at
    the peak before (D248). With one slip alone it is unchanged
- The vehicle models are unchanged. The brush force code of st5dof and
  dt7dof now reads vehicle.friction_ratio (sliding over static
  friction), which every vehicle file sets to 1; a vehicle with another
  value gets a lower sliding force than before
- fcn_VD_tireBrush has a new option, PeakOverSliding (default 1: one
  friction, as before)
- The Tires demo retold in 8 panels (D243 to D249): the three things a
  tire makes from slip, each with a sketch; the linear and brush tires;
  braking while turning to a locked wheel, one model at a time; where
  the linear tire is close enough; the physics anchors explained; the
  longitudinal force from -100% to +100% slip; all five models together
- New fcn_VD_plotTireSlipSketches (Functions/VD_plot): the three
  sketches of a slipping tire with its force and moment arrows

## VDClass_2026_12_20: dt7dof wheels in README C5 order, shared Simulink parts

### 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- WHAT MAY BREAK: dt7dof lists its wheels in README C5's order FL RL RR
  FR everywhere, MATLAB and Simulink (W018, D223); before, FL FR RL RR.
  This changes, for every dt7dof caller: the wheel-speed states
  (omegaFL omegaRL omegaRR omegaFR, columns 4 to 7), the 6-column
  inputs of fcn_VD_dt7dofRK4 (steering, then torque FL RL RR FR),
  per-wheel friction, inputsUsed, every per-wheel result and plot
  column, the vehicle's per-wheel Ca, Cx, Iw, Re, contact patch, and
  fcn_VD_dt7dofSimulink's inputs and outputs. To update old code:
  newOrder = oldOrder([1 3 4 2]) (old values in the new order), and
  oldOrder = newOrder([1 4 2 3]). Rear-wheel drive is [0 T T 0], not
  [0 0 T T]. A wrong order gives the wrong wheel, not an error:
  script_test_fcn_VD_dt7dofCheckWheelOrder finds each wheel by braking
  and steering it alone.
- The dt7dof Simulink models share their subsystems: normal forces,
  slip angles, wheel slips, brush tire forces, aligning moments and
  body dynamics are one Subsystem Reference file each,
  Functions/dt7dof_Simulink/sub_VD_dt7dof*.slx, used by all 10 models;
  a fix is made once, in the file (D231). Where the old copies
  disagreed, the shared file follows the MATLAB functions (L032): load
  transfer uses the previous step's acceleration, the brush tire
  divides by the absolute peak force, the contact patch comes from
  vehicle.contact_patch_length (D233 to D235)
- The part-model tests of the dt7dof Simulink models check their
  results for the first time (they had no check)
- Every Simulink wrapper first makes sure the model in memory is the
  file on disk (fcn_VD_reloadIfStale): a model loaded before a pull
  or merge is closed, so the new file runs; with unsaved changes it
  stops with an error instead (W137, D239)

### 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- Written at the release (2026-12-20) from the merge messages of
  2026-12-17 to 12-19, which had no entry here:
- Demos: angles in radians, with degrees on a second axis
  (fcn_VD_plotAddDegreeAxis); the OpenStreetMap drive plays as
  panels; the MATLAB vs Simulink demo compares all five models; the
  vehicle-parameters demo opens a stepped window that views and edits
  a copy of the vehicle file (fcn_VD_vehicleParameterWindow; the list
  of vehicle fields is fcn_VD_vehicleParameterTemplate)
- Tires: one family of five models held to the same physics anchors
  (fcn_VD_tireAnchors, fcn_VD_tireDefaultParameters; the load rule
  fcn_VD_tireLoadSensitivity has a rounded corner). The Prius file's
  cornering coefficients are 8 front and 11 rear per rad, and its
  axle masses agree with its CG (B005)
- Friction: a per-wheel friction estimator for dt7dof
  (fcn_VD_dt7dofEstimateFrictionCoefficient) with real tests;
  fcn_VD_roadSurface takes a friction grid that bends with the road
  (type 'stGrid', station and transverse along the reference path)
- The Simulink st5dof and dt7dof models read the road grade along the
  road (W115); the code follows README C2's signs (W130)

### 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- The demo menu is a figure, fcn_VD_demoMenu, copied from Templates
  (template v1.6, release Templates_2026_12_16); it replaces the
  DebugTools Command Window menu. Every demo plays as panels through
  fcn_VD_demoPanels: play, pause, step back and forward, jump to a
  panel (W109, D157). The path clean-up lines print before the menu.

### 2026_12_12b by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- In this script: the history of past releases is one line each; the
  full notes moved, word for word, to
  Documents/Documentation_VDClass_ReleaseNotes.md (W101, D135)
- New fcn_VD_plotVehicleStickFigure (Functions/VD_plot): draws a vehicle
  from above as a stick figure that shows only what its model has
  (point mass, single or double track; steering, slip, tire forces,
  wheel torque colors). Inputs in three groups: the vehicle's
  constants, its states, the plot details (W072, D142 to D144)

## VDClass_2026_12_12: from a map to a drive

### 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- In this script: IVSG BOOTSTRAP v1.2 replaced by v1.3 (W098), copied
  from Errata_MATLAB_Templates:
  - Each run now takes every other repository, and any other folder that
    could hide this repo's functions, off the MATLAB path, for this
    session only (fcn_DebugTools_cleanPath; needs DebugTools_2026_12_12
    or newer, which the setup installs; B013, D133, W099)
  - The menu shows the result above its table (B013)
  - The list of libraries moved from this script to dependencies.json
  - GetUserInputPath and PrepareSubmission: only their Functions folders
    are put on the path, not the whole library
- Demo script_demo_VD_osmRouteDrive: the drive is played live in one
  window, three ways at once (W105). fcn_VD_plotDriveOnMap has the new
  view "all" and Animate, and an open figure keeps its place (B014)
- fcn_VD_demoFigure: the named window a demo draws in; running a demo
  again does not move it. Used by trackOneSetting, tuneLookAhead,
  workZoneGravel and lastChance (W106, D137)

### 2026_12_11c by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- Routes from OpenStreetMap (W096, D129, D130), new folder Functions/Maps:
  - fcn_VD_osmRead, fcn_VD_osmFindPlace, fcn_VD_osmRoadGraph,
    fcn_VD_osmRoute, fcn_VD_osmRouteToPath: from a map file and two
    place names to a reference path [X Y] with speed limits
  - fcn_VD_plotDriveOnMap: a drive on a map, colored by speed, or with
    a camera that follows the car
- In Functions/ControllersDriver:
  - fcn_VD_planSpeedFrictionLimited: the fastest speed along a path that
    the tires and the engine allow
  - fcn_VD_controllerDriverSpeedPlan: follows that plan (TorqueController)
- New demo script_demo_VD_osmRouteDrive, menu option 7, and data,
  Data/OSM_PennStateUniversityPark (ODbL)

## VDClass_2026_12_11b

This release had no entry in the history. These lines are a summary of its merge message, written 2026-12-12.

- `fcn_VD_simulateModel`: one call runs any of the five models (kinematic point mass to dt7dof) on the same inputs, and returns the same structure for each
- `fcn_VD_plotAnimateLanes`: animates several runs in stacked lanes
- `fcn_VD_controllerSubsystemSteeringFirstOrder`: a steering actuator with a lag
- `fcn_VD_exportSimulinkReleaseCopies`: saves a Simulink model again for older MATLAB releases
- Demos, solvers and tests read the states by name (`vehicle.X`), not by column number (W006)
- An explanation document for every menu demo (W082)
- The dt7dof path-following run matches Simulink to 1E-10 (W066); real tests for 8 Simulink models (W001)
- The plot functions draw nothing in fast mode (B002); the front overhang's help text names the front axle (B004)
- Claude's working files stay out of the release zips (`.gitattributes`, W094)

## VDClass_2026_12_11

The first release since VDClass_2026_11_13d, according to this repo's records. The release marked under 2026_12_03 was prepared, but not made.

### 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- New folder Functions/BodyMotion with fcn_VD_calcBodyPitchRollFromAccel:
  body pitch and roll from the forward and sideways accelerations, in
  degrees per g (quasi-static), taken from AnimateCar3D so other repos
  use VDClass for it

### 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- Every demo but this one moved from the root to DemoScripts/, which is
  now on the path (ProjectFolders); the menu still runs them by name
- New tire model fcn_VD_tireSaturatedLinear (Functions/TireModels): the
  linear tire, capped at full skid; its moment is force times trail
- Brush tire aligning moment halved (B008): contact_patch_length is the
  patch's full length, and the brush code now uses half of it, as
  brush theory's formula expects (MATLAB and Simulink)
- Tire models: fcn_VD_plotTireCurves (lateral, longitudinal and aligning
  moment, divided by the normal force, for any tire model);
  fcn_VD_tireMagicFormula in its stages, with load-dependent
  coefficients (fcn_VD_tireMagicFormulaCoefficients1989, ...MF52);
  Documents/Documentation_VDClass_TireCurves.md
- MATLAB and Simulink: fcn_VD_st5dofSimulink and fcn_VD_dt7dofSimulink
  run the models inside a function; open-loop comparison scripts
  agree to about 1E-10 (W066). Aligning-moment sign fixed in 8
  Simulink brush models (B007, W067)
- st5dof and dt7dof functions check inputs with DebugTools; NaN inputs
  are now refused (W007)

### 2026_12_08b by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- Path-following controllers renamed and moved from Functions/Controllers
  to Functions/ControllersDriver, beside the speed controllers (W064,
  D083, D087, D102). The old names no longer run (no wrappers); the
  README lists old and new names:
  - fcn_VD_steeringController -> fcn_VD_controllerDriverPath
  - fcn_VD_steeringLookAheadController -> fcn_VD_controllerDriverPathLookAhead
  - fcn_VD_evaluateSteeringController -> fcn_VD_controllerDriverPathEvaluate
  - fcn_VD_tuneSteeringController -> fcn_VD_controllerDriverPathTune
  - fcn_VD_pathLateralOffset moved, name unchanged
- The old dt7dof and st5dof test scripts step with
  fcn_VD_simulateRungeKutta, one step per call inside their for loop
  (W005, D103); same results

### 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- In script_demo_VD (the menu, Functions/Demos/fcn_VD_demoRunExample)
  - New menu demo workZoneGravel (script_demo_VD_workZoneGravel, about
    5 min, W061, D089 to D101): a 45 mph work zone shifts traffic
    onto a gravel shoulder; a tightly tuned and a gentle look-ahead
    driver are simulated live over shorter tapers, a moving gravel
    patch and softer tires; the error is signed, so each claim says
    which side a car leaves on (cones or shoulder)
  - New menu demo plotting (script_demo_VD_plotting, W051); every
    menu item is now built
- New functions
  - fcn_VD_controllerDriverSpeedProportionalIntegral: PI speed keeping
    with anti-windup (W063)
  - fcn_VD_maneuverEnvelopesNoManeuverZone: start positions from which
    no maneuver misses an obstacle (W049)
- Changed functions (calls without the new options are unchanged)
  - fcn_VD_fillStandardReferencePath: new path 'workZoneShift' (MUTCD
    shifting taper, cone positions in pathInfo)
  - fcn_VD_dt7dofRK4: option StiffnessReferenceFriction, cornering
    stiffness that follows the road friction under each wheel
  - fcn_VD_maneuverEnvelopesCapability: option Model="st2dof" (W041)
  - The plot functions take an axes handle (AxesHandle, W051)
  - fcn_VD_plotStickFigure2DOFBicycleModel: isfield bug fixed (W057)
  - Brush tire aligning moment uses each wheel's patch length (B006)
- Images/tuneLookAheadController.gif redrawn from the demo's own run
  (W062); Documents/Documentation_VDClass_dt7dofControllerMap.md (W008)

### 2026_12_07 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- In script_demo_VD
  - Menu items 4 and 5 are now Workflow 3a (script_demo_VD_trackOneSetting:
    one setting on a sharp lane change, dt7dof at a held 25 m/s,
    animated and scored) and 3b (script_demo_VD_tuneLookAhead: the
    trade-off plane and its Pareto front, the search run live), told
    in assertion-evidence style (D073 to D081). The old controller
    demo, script_demo_VD_steeringControllers, is off the menu
  - Images/tuneLookAheadController.gif, for the README

### 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- In script_demo_VD
  - Calls functions by their new names (W043, D066)
  - Opens with a menu of demos (W033 round 1, D029, D071, D072; the
    CarMesh3D pattern): new-user demos first, then one per group for
    programmers. The list lives in Functions/Demos/
    fcn_VD_demoRunExample (EDIT HERE block), which prints each demo's
    commands and then runs them. Demos not built yet say "coming".
  - The vehicle-parameter demo (fcn_VD_getStudentVehicle) now works on a
    temporary copy: before, it saved over
    Data/vehicleParameters_2013ToyotaPriusFour.mat
  - New menu entry: the last chance to avoid an obstacle (W042, D059)
  - Menu, after Sean's try (2026-12-05 23:45): every option calls one
    script and prints only the line or two that run it (again after
    the demo, so it is not scrolled away); each option says about
    how long it takes; options that run come before "coming" ones;
    new: the closed-loop workflow, and the controller search as its
    own (slow) option

### 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

- Simulink's working files (.slxc cache files, slprj build folders) now
  go to a scratch folder outside the repository (W035, D034):
  - fcn_VD_setSimulinkFileFolders (Functions/VD_Utilities), with its
    test script, points Simulink's cache and code generation folders
    to VDClass_SimulinkCache in the computer's temporary folder.
  - Called right after the installer below, and before every run in
    the Simulink wrappers (st2dof, kinematic point mass, kinematic
    bicycle, first-order engine, st2dof closed loop), the Simulink
    test scripts that call sim directly, and the two MATLAB vs
    Simulink comparison scripts.
- README: "How a simulation works", with the two signal-flow diagrams
  (Images/), and a design note for the demo menu
  (Documents/Documentation_VDClass_DemoFlow.md).

### 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

*(new release)*

- Steering controllers and their assessment, for the driver-controller
  homework (HW1), all in Functions/Controllers:
  - fcn_VD_steeringController: one function, controller chosen by
    name (lookAheadP, lookAheadPD, lookAheadPID, stateFeedback);
    controller states passed in and out step to step
  - fcn_VD_st2dofClosedLoopControllerRK4: st2dof closed loop with any
    of those controllers, sampled once per step
  - fcn_VD_pathTrackingError: lateral error and station of every
    driven point; worst-case and RMS summaries
  - fcn_VD_assessSignal, fcn_VD_errorAssessment (lateral error, or
    arrival-time error against a reference trajectory),
    fcn_VD_inputAssessment (steering angle and rate),
    fcn_VD_driverAssessment (a struct array of tests: pass/fail and
    time of first failure)
  - fcn_VD_evaluateSteeringController (grades a setting over several
    maneuvers, warns above 0.7 g) and fcn_VD_tuneSteeringController
    (grid search of any controller parameters)
- Functions/VD_Utilities/fcn_VD_fillStandardReferencePath: the standard
  lane change and intersection corner paths
- script_demo_VD_steeringControllers.m (root): controllers by name, then
  grading and tuning
- Real tests for 21 placeholder test scripts (st5dof, dt7dof, one plot
  function); two bugs found and kept as BUG cases (B001 aligning
  moment at negative slip, B002 fast mode still plots)
- README: purpose (research first, first use for classwork in 2026),
  guideline C8 (paths vs trajectories), and a section on assessing
  path and trajectory tracking
- Claude starter kit added (CLAUDE.md, .claude/, Documents/Claude/)

### 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)

*As script_demo_VD.m*

- Renamed script_demo_VDClass.m -> script_demo_VD.m with git mv, so the
  name matches the short name VD, which fcn_DebugTools_testRepoForRelease
  uses to find the demo (W064, D103). The old
  ToAddFromOld/script_demo_VD.m became ToAddFromOld/script_demo_VD_OLD.m
  so the two do not share a name.
- The RepoShortName comment names the two debug flags in full, which the
  release check looks for as text (the bootstrap builds them with
  sprintf).
- Data/reference_traversal.mat is now the only copy (the identical one
  in ToAddFromOld/Datafiles was removed with git rm)

### 2026_11_29 by Sean Brennan, sbrennan@psu.edu

- In script_demo_VDClass
  - Moved to IVSG template v1.1: settings this repo changes are in
    the "EDIT HERE" sections near the top; the install code is the
    verbatim "IVSG BOOTSTRAP" block at the end of this file, which
    also lists the dependencies before installing
  - Removed VDClass from its own dependency list. The demo installed
    a released copy of this repo into Utilities, so every fcn_VD_
    function was on the path twice
  - One short name, VD, for the function prefix, the environment
    flags and the folders flag. The demo used to set
    MATLABFLAG_VD2026_..., which no function reads (they read
    MATLABFLAG_VD_...), and its folders flag was
    flag_VDCLass_Folders_Initialized
  - Class repo: Submissions, StudentWork and Assignments are handled
    by the FlagClassRepo setting
  - Bootstrap v1.2: in a class repo, Submissions and StudentWork are
    created before the path is set, and only the folders listed in
    ProjectFolders go on the path (v1.1 also added Assignments and
    Submissions, and stopped with an error since this repo has no
    Assignments folder)
- .gitignore: added Submissions/ and StudentWork/ (student work is
  never committed), LargeData/, and Office lock files
- Removed leftover copies: the Laps images in Images, speedTest.m in
  the root folder, the older copy of
  script_VD_reproduceGaoChapter5Figs in PennDOTNIRA, and two of the
  three copies of the trajectory-replanning paper (one is kept in
  Documents)

### 2026_11_14 by Sean Brennan, sbrennan@psu.edu

- In script_demo_VDClass
  - Fixed flag_VDCLass_Folders_Initialized bug
  - Major changes to installer code so that it will work offline
    - Copied from script_demo_2026Spring

## VDClass_2026_11_13d and earlier

### 2026_11_13 by Sean Brennan, sbrennan@psu.edu

*(new release)*

- In script_test_fcn_VD_plotTimeSteeringInputs
  - Wrote the code originally,
  - Used script_test_fcn_VD_plotTimeLateralTireForce as starter
- In fcn_VD_plotTimeSteeringInputs
  - Wrote the code originally
  - Used fcn_VD_plotTimeLateralVelocity as template

### 2026_11_13 by Sean Brennan, sbrennan@psu.edu

*(new release)*

- In script_demo_VDClass
  - Did major directory reorganization and renaming
  - Goal is to clearly separate and isolate the different dof models
- In fcn_VD_plotTimeLateralVelocity
  - Updated the format to repo standards
- In script_test_fcn_VD_plotTimeLateralVelocity
  - Wrote the code originally,
  - Used script_test_fcn_VD_plotTimeLateralTireForce as starter
- In fcn_VD_plotTimeYawRate
  - Updated the format to repo standards
  - Used fcn_VD_plotTimeLateralVelocity as a template
- In script_test_fcn_VD_plotTimeYawRate
  - Wrote the code originally,
  - Used script_test_fcn_VD_plotTimeLateralVelocity as starter
- In fcn_VD_plotTimeYaw
  - Updated the format to repo standards
  - Used fcn_VD_plotTimeLateralVelocity as a template
- In script_test_fcn_VD_plotTimeYaw
  - Wrote the code originally,
  - Used script_test_fcn_VD_plotTimeLateralTireForce as starter

### 2026_11_13 by Sean Brennan, sbrennan@psu.edu

*(new release)*

- In fcn_VD_signalAddNoise
  - First write of function,
  - Using fcn_VD_derivatives2DOFBicycleModel as starter
- In script_test_fcn_VD_signalAddNoise
  - Wrote the code originally,
  - Used script_test_fcn_VD_st2dofDerivatives as starter

### 2026_11_12 by Sean Brennan, sbrennan@psu.edu

- In fcn_VD_body2GlobalCoordinatesDerivatives
  - Fixed bugs in header comment
- In script_test_fcn_VD_st2dofDerivatives
  - Updated test cases to finish testing
- In fcn_VD_st2dofDerivatives
  - Updated plotting outputs
- In script_test_fcn_VD_steeringFillTestCase
  - Wrote the code originally,
  - Used script_test_fcn_VD_st2dofDerivatives as starter
- In fcn_VD_steeringFillTestCase
  - First write of function,
  - Using fcn_VD_derivatives2DOFBicycleModel as starter
- In script_test_fcn_VD_steeringApplyRateLimit
  - Wrote the code originally,
  - Used script_test_fcn_VD_st2dofDerivatives as starter
- In fcn_VD_steeringApplyRateLimit
  - First write of function,
  - Using fcn_VD_derivatives2DOFBicycleModel as starter
- In script_test_fcn_VD_st2dofSimulink
  - First write of function
  - Used script_test_fcn_VD_kinematicBicycleModelSimulink as starter
- In fcn_VD_st2dofSimulink
  - First write of function
  - Used fcn_VD_kinematicBicycleModelSimulink as starter
- In script_compare_dt2dof_MATvsSIM
  - First write of function
  - Used script_compare_st2dofSlipAngles_MATvsSIM.m as template
- In script_test_fcn_VD_steeringFillTestCase
  - Wrote the code originally,
  - Used script_test_fcn_VD_st2dofDerivatives as starter
- In fcn_VD_steeringFillTestCase
  - First write of function,
  - Using fcn_VD_derivatives2DOFBicycleModel as starter

### 2026_11_11 by Sean Brennan, sbrennan@psu.edu

- In fcn_VD_st2dofSlipAngles
  - Updated header to match correct vehicleParameters structure
  - Changed inputs and outputs to 1x2 format, not 2x1
  - Added intermediate variable for debugging, velocityAnglesInRadians
  - Added flagUseLinear optional input to allow linear or nonlinear calculations
- In script_test_fcn_VD_st2dofDerivatives
  - Updated test cases to match change in formatting for inputs/outputs
  - Updated test cases to check new flag input
- In fcn_VD_plotTimeSlipAngle
  - Added plot handles as output
  - Removed plot clearing
  - Updated figure naming
- In script_test_fcn_VD_plotTimeSlipAngle
  - Added test cases to check plot handles
- In script_compare_dtSlipAngles_MATvsSIM
  - Renamed script to be consistent with 2DOF testing
  - Updated fcn_VD_dtSlipAngle to new name, fcn_VD_st2dofSlipAngles
  - Updated vehicle variable name to vehicleParameters, for consistency
- In script_test_fcn_VD_st2dofTireForcesLinear
  - Added test case to sweep through tire slips
- In fcn_VD_st2dofStateSpace
  - Updated header to reflect parameter dependency
  - Fixed -1 error on cornering stiffnesses in matrix
- In script_test_fcn_VD_plotTimeLateralTireForce
  - Renamed script
  - Previously named script_test_fcn_VD_plotLateralTireForce
- In fcn_VD_plotTimeLateralTireForce
  - Added plot handles as output
  - Removed plot clearing
  - Updated figure naming
- In script_test_fcn_VD_plotTimeLateralTireForce
  - Renamed script
  - Previously named script_test_fcn_VD_plotLateralTireForce
  - Added tests for handle outputs
- In fcn_VD_st2dofTireForcesLinear
  - Fixed -1 sign error in cornering stiffness
  - Negative because direction of rotation is negative from tire
    to slip velocity vector)
- In script_compare_dtTireForcesLinear_MATvsSIM
  - First write of script
  - Used script_compare_st2dofSlipAngles_MATvsSIM as starter

### 2026_11_10 by Sean Brennan, sbrennan@psu.edu

- In script_test_fcn_VD_st2dofStateSpace
  - Renamed the function
  - Used to be script_test_fcn_VD_fill2DOFBicycleModelStateSpace
- In fcn_VD_st2dofStateSpace
  - Renamed function
  - Used to be fcn_VD_fill2DOFBicycleModelStateSpace
- In script_test_fcn_VD_st2dofDerivatives
  - Renamed function
  - Used to be called script_test_fcn_VD_derivatives2DOFBicycleModel
- In fcn_VD_st2dofDerivatives
  - Renamed function
  - Used to be called fcn_VD_derivatives2DOFBicycleModel
- In script_test_fcn_VD_st2dofDerivatives
  - Renamed function
  - Used to be called script_test_fcn_VD_slipAnglesBicycleModel
- In fcn_VD_st2dofSlipAngles
  - Renamed function
  - Used to be called fcn_VD_slipAnglesBicycleModel
- In script_test_fcn_VD_st2dofTireForcesLinear
  - First write of script
  - Used script_test_fcn_VD_slipAnglesBicycleModel as starter
- In fcn_VD_st2dofTireForcesLinear
  - Renamed function
  - Used to be called fcn_VD_stTireForceLinear
  - Changed inputs and outputs to be column vectors, not row vectors
- In script_test_fcn_VD_st2dofTireForcesLinear
  - First write of script
  - Used script_test_fcn_VD_slipAnglesBicycleModel as starter
- In fcn_VD_st2dofLateralDynamics
  - Renamed function
  - Used to be called fcn_VD_stLateralDynamics
  - Changed inputs and outputs to be column vectors, not row vectors
- In fcn_VD_st2dofWheelVelocities
  - Renamed script for consistency
  - Copied material over from script_test_fcn_VD_wheelVelocitiesBicycleModel
- In fcn_VD_st2dofWheelVelocities
  - Renamed function for consistency
  - Copied material over from fcn_VD_wheelVelocitiesBicycleModel

### 2026_11_08 by Sean Brennan, sbrennan@psu.edu

*(new release)*

- In script_test_fcn_VD_parkingGenerateRandomParkingSpot
  - First write of script
  - Used script_test_fcn_VD_parking+CalcEntryArcExitPaths as starter
- In fcn_VD_parkingGenerateRandomParkingSpot
  - First write of function
  - Used fcn_VD_parkingCalcEntryArcExitPaths as starter

### 2026_11_07 by Sean Brennan, sbrennan@psu.edu

*(new release)*

- In script_test_fcn_VD_fill2DOFBicycleModelStateSpace
  - Wrote the code originally,
  - Used script_test_fcn_VD_derivativesKinematicBicycleModel as starter
- In fcn_VD_fill2DOFBicycleModelStateSpace
  - First write of function,
  - Using fcn_VD_derivatives2DOFBicycleModel as starter
- In script_test_fcn_VD_derivatives2DOFBicycleModelStateSpace
  - Wrote the code originally,
  - Used script_test_fcn_VD_derivativesKinematicBicycleModel as starter
- In fcn_VD_derivatives2DOFBicycleModelStateSpace
  - First write of function,
  - Using fcn_VD_derivatives2DOFBicycleModel as starter
  - NOT complete yet
- In script_test_fcn_VD_processParameters
  - First write of the script
  - Used script_test_fcn_VD_getStudentVehicle as starter
  - NOT complete yet
- In fcn_VD_processParameters
  - First write of the function
  - Used fcn_VD_getStudentVehicle as starter

### 2026_11_04b by Sean Brennan, sbrennan@psu.edu

*(new release)*

- In fcn_VD_getStudentVehicle
  - Added cornering coefficient values
  - Added 0-60 times

### 2026_11_04 by Sean Brennan, sbrennan@psu.edu

*(new release)*

- In script_test_fcn_VD_getStudentVehicle
  - First write of the script
  - Used script_test_fcn_fcn_VDCore_get+StudentID as starter
- In fcn_VD_getStudentVehicle
  - First write of the function
  - Used fcn_VDCore_getStudent+ID as starter

### 2026_10_30 by Sean Brennan, sbrennan@psu.edu

*(new release)*

- In script_test_fcn_VD_parkingFillStandardParkingTurnPath
  - First write of script
  - Used script_test_fcn_VD_parkingCalcEntryArcExitPaths as starter
- In fcn_VD_parkingFillStandardParkingTurnPath
  - Used fcn_VD_parkingCalcEntry+ArcExitPaths as starter
- In script_test_fcn_VD_parkingPlotParkingSpot
  - First write of script
  - Used script_test_fcn_VD_plotStick+Figure2DOFBicycleModel as starter
- In fcn_VD_parkingPlotParkingSpot
  - Used fcn_VD_plotSt+ickFigure2DOFBicycleModel as starter
- In script_test_fcn_VD_parkingPlotSolution
  - Created test cases for negative parking angles, entry, and exits
- In fcn_VD_parkingPlotSolution
  - Modified to allow negative input angles
- In fcn_VD_plotStickFigure2DOFBicycleModel
  - Added xyPlottingPoints as an output

### 2026_10_29 by Sean Brennan, sbrennan@psu.edu

- In script_test_fcn_VD_parkingCalcEntryArcExitPaths
  - First write of script
  - Used script_test_fcn_VD_parking+XYPhiToTU as starter
- In fcn_VD_parkingCalcEntryArcExitPaths
  - Used fcn_VD_parking+XYPhiToTU as starter

### 2026_10_28 by Sean Brennan, sbrennan@psu.edu

- In script_test_fcn_VD_parkingPlotSolution
  - First write of script
  - Used script_test_fcn_VD_plotStickFigure2DOFBicycleModel as starter
- In fcn_VD_parkingPlotSolution
  - Used fcn_VD_plotStickFigure2DOFBicycleModel as starter

### 2026_10_22 by Sean Brennan, sbrennan@psu.edu

- In script_test_fcn_VD_wheelVelocitiesBicycleModel
  - First write of script
  - Used script_test_fcn_VD_2DOFBicycleModelRK4 as starter
- In fcn_VD_2DOFBicycleModelRK4
  - Used script_test_fcn_VD_2DOFBicycleModelRK4 as starter
  - Copied material over from fcn_VD_stWheelVelocity

### 2026_10_21 by Sean Brennan, sbrennan@psu.edu

- In script_test_fcn_VD_derivatives2DOFBicycleModel
  - Wrote the code originally,
  - Used script_test_fcn_VD_derivativesKinematicBicycleModel as starter
- In fcn_VD_derivatives2DOFBicycleModel
  - First write of function,
  - Using fcn_VD_kinematicBicycleModel as starter
- In script_test_fcn_VD_2DOFBicycleModelRK4
  - Used script_test_fcn_VD_kinematicBicycleModelRK4 as starter
  - Copied material over from script_test_fcn_VD_bicycle2dofModel
- In fcn_VD_2DOFBicycleModelRK4
  - Used fcn_VD_kinematicBicycleModelRK4 as starter
  - Copied material over from fcn_VD_bicycle2dofModel

### 2026_09_16 by Sean Brennan, sbrennan@psu.edu

*(new release)*

- In fcn_VD_kinematicPointMassModelRK4
  - Typo fixes in header
- In script_test_fcn_VD_forwardReachabilityTreeRK4
  - Wrote the code originally,
  - Using script_test_fcn_VD_kinematicPointMassModelRK4 as starter
- In fcn_VD_forwardReachabilityTreeRK4
  - First write of function
  - Used fcn_VD_kinematicPointMassModelRK4 as starter
- In fcn_VD_derivativesKinematicBicycleModel
  - Typo fix where variable X used twice in different contexts
- In script_test_fcn_VD_convertTrajectoryToRelativeTransform
  - Wrote the code originally,
  - Using script_test_fcn_VD_kinematicBicycleModelRK4 as starter
- In fcn_VD_convertTrajectoryToRelativeTransform
  - First write of function
  - Used fcn_VD_forwardReachabilityTreeRK4 as starter

### 2026_09_15 by Sean Brennan, sbrennan@psu.edu

- In script_test_fcn_VD_fitTransformationSVD
  - Wrote the code originally,
  - Using fcn_VD_createTransformMatrix as starter
- In fcn_VD_fitTransformationSVD
  - First write of function,
  - using fcn_LiDARPoseEstimation_FitTransformationSVD as starter
  - See https://github.com/ivsg-psu/Publications_Journals_2025_JAVS_Cao_ExtrinsicCalibration

### 2026_09_14 by Sean Brennan, sbrennan@psu.edu

- In script_test_fcn_VD_createTransformMatrix
  - Wrote the code originally,
  - Using breakDataIntoLaps as starter
- In fcn_VD_createTransformMatrix
  - First write of function,
  - using fcn_VD_derivativesKinematicPointMassModel as starter

### 2026_09_10 by Sean Brennan, sbrennan@psu.edu

- In fcn_VD_body2GlobalCoordinatesDerivatives
  - Renamed function to more "standard" form
  - Created function from fcn_VD_Body2GlobalCoordinates in "old" folder
  - Changed number of input arguments
- In script_test_fcn_VD_body2GlobalCoordinatesDerivatives
  - Wrote the code originally,
- In fcn_VD_body2GlobalCoordinateRK4
  - First write of fcn_VD_body2GlobalCoordinateRK4 function, using
    fcn_VD_kinematicPointMassModel as starter
- In script_test_fcn_VD_body2GlobalCoordinateRK4
  - Wrote the code originally, using breakDataIntoLaps as starter

### 2026_09_03 by Sean Brennan, sbrennan@psu.edu

- In script_test_fcn_VD_kinematicPointMassModelSimulink
  - Updated the function inputs for consistency between functions
  - Change input naming to match general form (parameters, inputs)
    given by fcn_VD_FirstOrderEngineModelRK4
- In fcn_VD_kinematicPointMassModelSimulink
  - Changed input arguments for consistency
  - Change input naming to match general form (parameters, inputs)
    given by fcn_VD_FirstOrderEngineModelRK4
- In fcn_VD_kinematicPointMassModelRK4
  - Changed input arguments for consistency
  - Change input naming to match general form (parameters, inputs)
    given by fcn_VD_FirstOrderEngineModelRK4
- In script_test_fcn_VD_kinematicPointMassModelRK4
  - Updated the function inputs for consistency between functions
- In script_compare_kinematicPointMass_MATvsSIM
  - Changed input naming to match general form (parameters, inputs)
- In fcn_VD_kinematicBicycleModelSimulink
  - Added explicit variable inport into model to prevent scope errors
- In script_test_fcn_VD_kinematicBicycleModelSimulink
  - Updated the function inputs for consistency between functions
- In fcn_VD_kinematicBicycleModelRK4
  - Changed input arguments for consistency
- In script_test_fcn_VD_kinematicBicycleModelRK4
  - Updated the function inputs for consistency between functions
- In script_test_fcn_VD_kinematicBicycleModel_manyVehiclesRK4
  - Updated the function inputs for consistency between functions
  - Changed input naming to match general form (parameters, inputs)

### 2026_09_02 by Sean Brennan, sbrennan@psu.edu

*As script_demo_VDClass.m*

- In script_demo_VDClass
  - Renamed main function to match the class name
- In fcn_VD_kinematicPointMassModelSimulink
  - Added explicit variable inport into model to prevent scope errors
- In fcn_VD_kinematicBicycleModelSimulink
  - Added explicit variable inport into model to prevent scope errors
- In fcn_VD_FirstOrderEngineModelSimulink
  First write of function,
  Using fcn_VD_FirstOrderEngineModelSimulink as starter
- In script_test_fcn_VD_FirstOrderEngineModelSimulink
  - Wrote the code originally,
  - Using breakDataIntoLaps as starter
- In fcn_VD_derivativesFirstOrderEngineModel
  - First write of function,
  - Using fcn_VD_derivativesKinematicBicycleModel as starter
- In script_test_fcn_VD_derivativesFirstOrderEngineModel
  - Wrote the code originally,
  - Using breakDataIntoLaps as starter
- In fcn_VD_FirstOrderEngineModelRK4
  - First write of fcn_VD_FirstOrderEngineModelRK4 function
  - Used fcn_VD_kinematicBicycleModelRK4 as a starter
- In script_test_fcn_VD_FirstOrderEngineModelRK4
  - Wrote the code originally,
  - Using breakDataIntoLaps as starter

### 2026_02_20 by Sean Brennan, sbrennan@psu.edu

*(As script_demo_2026VDLibrary)*

- In script_demo_2026VDLibrary
  - Ported code over from VDClass library

### 2026_02_10 by Sean Brennan, sbrennan@psu.edu

- In script_demo_VD
  - Added check if repo is ready for release

### 2026_02_01 by Sean Brennan, sbrennan@psu.edu

- In fcn_VD_kinematicPointMassModelSimulink
  - Added a Simulink-based interface and multiple release-specific
    model files, plus a test script, and a small MATLAB plot fix.
  - Added fcn_VD_kinematicPointMassModelSimulink.m: Simulink-based
    simulation wrapper that runs the appropriate release SLX, extracts
    outputs, and plots results.
  - Added many versioned SLX files (R2018b through R2025b) under
    KinematicPointMass_Simulink and a top-level
    mdl_VD_KinematicPointMassModel_2024b.slx.
- Moved comparison scripts out of main codes and into subfolder
  - Added this to path

### 2026_01_31 by Sean Brennan, sbrennan@psu.edu

- In fcn_VD_kinematicPointMassModelRK4
  - Renamed function to indicate that it is for derivatives only
  - Improved header comments
  - Fixed input checking to use DebugTools
  - Set plot handle DisplayName for RK4 MATLAB plot.
- In fcn_VD_kinematicPointMassModelSimulink
  - Renamed function to indicate that it is for derivatives only
  - Improved header comments
  - Fixed input checking to use DebugTools
- In script_test_fcn_VD_kinematicPointMassModelSimulink
  - Wrote the code originally, using breakDataIntoLaps as starter
- In script_test_fcn_VD_kinematicPointMassModelRK4
  - Wrote the code originally, using breakDataIntoLaps as starter

### 2025_12_30 by Sean Brennan, sbrennan@psu.edu

- Updated formatting of Bicycle_MATLAB subdirectory functions
  - Edited these to standard form

### 2024_09_26 by Sean Brennan, sbrennan@psu.edu

- Updated function fcn_INTERNAL_clearUtilitiesFromPathAndFolders

### 2024_03_21 by Sean Brennan, sbrennan@psu.edu

*(As script_demo_2026VDLibrary.m)*

- Created master demo script by copy/pasting from ParseXODR
