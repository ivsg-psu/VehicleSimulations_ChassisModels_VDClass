function [stateTrajectory, t, inputsUsed, results] = fcn_VD_dt7dofRK4(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, options)
%% fcn_VD_dt7dofRK4
% Simulates the 7-DOF double-track (four-wheel) model with brush tires,
% using 4th-order Runge-Kutta. Like fcn_VD_st5dofRK4, the speed U is a
% state, so the vehicle can speed up, brake and stop; unlike it, the left
% and right wheels are separate, so load moves to the outside wheels in a
% turn and each wheel can be braked on its own (W036, D047).
%
% How it works (the same as fcn_VD_st5dofRK4):
%   * The solver is fcn_VD_brushVehicleRK4, shared by st5dof and dt7dof;
%     its derivative is fcn_VD_brushVehicleDerivatives, which
%     fcn_VD_dt7dofDerivatives gives for this model alone.
%   * Load transfer uses the acceleration from the previous time step, as
%     the old model did.
%   * Wheel spin is "stiff", so each step deltaT is split into smaller
%     substeps chosen from the current speed (Substeps="auto"). The
%     outputs are still given every deltaT.
%   * A braked wheel cannot spin backward: a wheel speed below zero is set
%     to zero (locked; the tire slides).
%   * The run ends early when the forward speed U falls below StopSpeed:
%     with FlagStopped true if the vehicle has stopped, or with EndReason
%     "spun out" if it is still sliding sideways (a spin on split mu, for
%     example). The tire equations divide by U, so neither can go on.
%   * When inputsVsTime gives one total wheel torque, braking is split
%     between the axles by load (the "ideal" split, D053): front share =
%     (b + h * deceleration/g)/L, and half of each axle's share to each of
%     its wheels. Driving torque goes to the front axle (front-wheel
%     drive), half to each wheel (an open differential), unless
%     DriveFrontShare says otherwise.
%
% Wheel order everywhere: README C5's [front left, rear left, rear right,
% front right] (FL RL RR FR, W018, D223). Before 2026-12-19 it was
% FL FR RL RR: to move old per-wheel columns to the new order, take
% columns [1 3 4 2] of them (for example oldTorques(:,[1 3 4 2])).
%
% FORMAT:
%
%      [stateTrajectory, t, inputsUsed, results] = fcn_VD_dt7dofRK4( ...
%          initialStates, deltaT, timeInterval, inputsVsTime, ...
%          vehicleParameters, (FrictionCoefficient=...), (Grade=...), ...
%          (BankAngle=...), (LoadTransfer=...), (StopSpeed=...), ...
%          (DriveFrontShare=...), (Substeps=...), (InputSampling=...), ...
%          (SteeringController=...), (TorqueController=...), ...
%          (SteeringSubsystem=...), (BrakeSubsystem=...), ...
%          (TireRelaxationLength=...), (TireSlipStates=...), ...
%          (TirePeakOverSliding=...), ...
%          (RoadSurface=...), ...
%          (StiffnessReferenceFriction=...), (FigNum=...))
%
% INPUTS:
%
%      initialStates: 1 x 10 [U V r omegaFL omegaRL omegaRR omegaFR X Y
%      Phi], or 1 x 6 [U V r X Y Phi], in which case the wheels start
%      rolling freely (omega = U / rolling radius). Units: m/s, m/s, rad/s,
%      rad/s (x4), m, m, rad.
%
%      deltaT: the output time step, in seconds (for example 0.01).
%
%      timeInterval: 1 x 2 [startTime endTime], in seconds.
%
%      inputsVsTime: M x 3 [time steering totalWheelTorque] or M x 6
%      [time steering torqueFL torqueRL torqueRR torqueFR], in s, rad
%      (front road-wheel angle), N-m (positive drives, negative brakes).
%      Linearly interpolated at each output time and held for that step;
%      zero outside the given times.
%
%      vehicleParameters: the standard parameter structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat), turned into the
%      brush-model values by fcn_VD_brushModelParameters with its default
%      choices; or a structure already made by fcn_VD_brushModelParameters
%      with Model="dt7dof", to use other choices.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FrictionCoefficient: tire-road friction, one value or one per wheel
%      (4 x 1). Default 0.75 (dry; see fcn_VD_roadFrictionCoefficient).
%      Different values left and right give a split-mu road.
%
%      Grade, BankAngle: road grade and bank, in radians. Default 0, 0.
%      Grade may instead change along a road (W115, D167): a structure
%      with ReferencePath (N x 2 [X Y], m) and Profile (K x 3 rows
%      [station start, station end, grade in rad], as pathInfo.GradeProfile
%      of fcn_VD_fillStandardReferencePath; level between rows). Once per
%      deltaT the CG's station on ReferencePath gives the grade, held for
%      that step. Positive grade is uphill.
%
%      LoadTransfer: "both" (default: front-rear and side to side),
%      "longitudinal", or "none". Any other name stops with an error.
%
%      StopSpeed: m/s; the run ends when U drops below it. Default 0.5.
%
%      DriveFrontShare: share of a positive total torque sent to the front
%      axle (3-column inputs only). Default 1 (front-wheel drive).
%
%      Substeps: "auto" (default: as many as the wheel spin needs, up to
%      2000 per step) or a whole number of substeps per deltaT.
%
%      InputSampling: "held" (default: the open-loop inputs are taken at
%      the start of each deltaT and held for it) or "stage": they are taken
%      at each Runge-Kutta stage's own time (t, t + h/2, t + h of each
%      substep), as Simulink's solver does with a source block, so the
%      two match to round-off with a changing steering input too (W129,
%      D190). Only the open-loop columns of inputsVsTime are sampled this
%      way: a SteeringController or TorqueController is still called once
%      per deltaT and held, and the braking split is kept for the step.
%      inputsUsed reports the inputs at the start of each step either way.
%
%      SteeringController: [] (default: open loop, the steering comes from
%      inputsVsTime) or a structure that makes the steering CLOSED LOOP: a
%      driver controller from fcn_VD_controllerDriverPath, called once per
%      deltaT and held for that step (as in
%      fcn_VD_st2dofClosedLoopControllerRK4), steers toward a reference
%      path; the steering column of inputsVsTime is then ignored (the wheel
%      torques are still used). Fields:
%          Type          : the controller's name, e.g. 'lookAheadP'
%          ReferencePath : N x 2 [X Y] path to follow, m
%          Parameters    : the controller's parameters (see
%                          fcn_VD_controllerDriverPath)
%          InitialStates : (optional) its starting states
%      The controller sees the vehicle's present speed U, so it keeps
%      working while the vehicle brakes (W045, D063).
%
%      TorqueController: [] (default: open loop, the total torque comes
%      from inputsVsTime) or a structure that makes the total wheel torque
%      CLOSED LOOP: a driver speed controller (for example
%      fcn_VD_controllerDriverSpeedProportional), called once per deltaT
%      and held for that step; the torque column of inputsVsTime is then
%      ignored, and the total torque is split between the wheels as an
%      open-loop total torque is (DriveFrontShare; braking by load). Needs
%      the 3-column inputsVsTime. Fields:
%          Function      : the controller, a function handle or its name;
%                          called as [totalTorque, states] =
%                          Function(vehicleState, states, Parameters,
%                          deltaT, FigNum=-1), where vehicleState has U,
%                          V, r, X, Y, Phi
%          Parameters    : the controller's parameters
%          InitialStates : (optional) its starting states, default []
%      (W058, D082: one option per input channel, whatever fills it.)
%
%      SteeringSubsystem: [] (default: none; the steering command, open
%      loop or from the SteeringController, goes straight to the tires) or
%      a structure that puts a steering actuator between the command and
%      the tires (W010, D175). Once per deltaT the command becomes the
%      actuator's input, and the angle it returns is held through the step
%      (also with InputSampling="stage": the steering is then not sampled
%      at each stage). Fields:
%          Function      : the actuator, a function handle or its name,
%                          called as [steeringAngle, states, outputs] =
%                          Function(steeringCommand, states, Parameters,
%                          deltaT, FigNum=-1); for example
%                          @fcn_VD_controllerSubsystemSteeringFirstOrder
%          Parameters    : the actuator's parameters (for the first-order
%                          lag: fcn_VD_controllerSubsystemSteeringFirstOrder("defaults"),
%                          then edited)
%          InitialStates : (optional) its starting states, default []
%      The same structure as in fcn_VD_st5dofRK4 and
%      fcn_VD_st2dofClosedLoopRK4.
%
%      BrakeSubsystem: [] (default: none; the wheel torques asked for go
%      straight to the wheels) or a structure that puts an anti-lock brake
%      controller between them and the wheels (W138, D242). Fields: Function
%      (a function handle or name, called as [wheelTorques, states] =
%      Function(torqueCommands, wheelSlips, vehicleSpeed, states, Parameters,
%      deltaT, FigNum=-1), for example
%      @fcn_VD_controllerSubsystemABSSlipThreshold), Parameters (for it:
%      fcn_VD_controllerSubsystemABSSlipThreshold("defaults"), then edited),
%      and optionally InitialStates (default []). It runs every
%      Parameters.SampleTime (every deltaT without that field), inside the
%      step, and is given each wheel's true slip.
%
%      TireRelaxationLength: [] (default: none; the tires' forces follow the
%      slip at once) or the distance a tire rolls before its lateral force
%      has gone 63% of the way to a new value (W131, D261):
%      "rollingRadius", the tire's rolling radius (about 0.3 m), or a number in m,
%      one or one per tire (fcn_VD_tireRelaxationLength). Each lateral force
%      F then follows dF/dt = (|V|/sigma)(F_steady - F), solved with the
%      vehicle's motion; it starts at the first instant's steady force. The
%      longitudinal forces do not lag; each lateral force is capped at what
%      the friction circle leaves after them (Q337 A), so the total force
%      never passes mu Fz: when braking starts in a turn, or the friction
%      drops, the lateral force falls at once.
%
%      TireSlipStates: [] (default: slip is calculated from the speeds, and the
%      run ends below StopSpeed) or the settings that make slip a state, so
%      that a run may start from rest, stop, and stand on a hill (W202,
%      after Bernard and Clover, SAE 950311): "defaults", or the structure
%      fcn_VD_tireSlipStates("defaults") gives, edited. Then StopSpeed is not
%      used, the run lasts to the end of timeInterval, and FlagStopped tells
%      whether the car was at rest (below 1 cm/s) at the end. A negative torque is a brake: it holds a wheel that
%      stands, so the car cannot be driven backward, only roll. The substeps
%      do not depend on the speed. Not with TireRelaxationLength,
%      TirePeakOverSliding or BrakeSubsystem.
%
%      TirePeakOverSliding: 1 (default: one constant friction, no peak, so a
%      locked wheel brakes as hard as any) or the braking curve's peak over
%      its sliding force, 1 to 2.5 (the tire library's anchor: 1.15, an
%      estimate). The friction then falls with the sliding speed
%      (fcn_VD_tireBrushStaticRatio), solved at each tire's static load; mu
%      stays the sliding friction. With another load the peak differs a
%      little (W138, D265).
%
%      RoadSurface: [] (default: friction from FrictionCoefficient) or a
%      road structure (fcn_VD_fillStandardRoadSurface, fcn_VD_roadSurface)
%      that gives the friction under each wheel from where the wheel is:
%      an ice patch, a split-mu road, a gravel shoulder. Once per deltaT,
%      each wheel's contact point is found from the CG position, the
%      heading, a, b and the track width d, and its mu is looked up and
%      held for that step (as the inputs are). FrictionCoefficient is then
%      ignored. The step sets how sharp a patch edge is: at 25 m/s and
%      deltaT 0.01 s a wheel moves 0.25 m per step (W048, D067).
%
%      StiffnessReferenceFriction: [] (default: each tire keeps its
%      cornering stiffness Ca on every surface) or the friction of the road
%      on which Ca was measured, e.g. 0.75 for dry pavement. When given,
%      each wheel's cornering stiffness is scaled every step by (the mu
%      under that wheel) / StiffnessReferenceFriction: on gravel at mu 0.40
%      a tire measured at 0.75 has 0.40/0.75 = 53% of its stiffness, so it
%      gives less force for the same slip angle, not only a lower limit.
%      The slip angle at which the tire saturates stays the same. Works
%      with RoadSurface (mu per wheel, per step) and with
%      FrictionCoefficient. The longitudinal stiffness Cx is not scaled
%      (W061, Sean 2026-12-08 04:58).
%
%      FigNum: a figure number to plot the path, speed and wheel speeds.
%      If -1, skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      stateTrajectory: N x 10 [U V r omegaFL omegaRL omegaRR omegaFR X Y
%      Phi], one row per output time (fewer rows if it stopped).
%
%      t: N x 1 output times, in seconds.
%
%      inputsUsed: N x 5 [steering torqueFL torqueRL torqueRR torqueFR]
%      used in each step (with a SteeringSubsystem, the steering is the
%      actuator's angle).
%
%      results: structure with
%          Acceleration: N x 2 [ax ay] body-frame accelerations, m/s^2
%          TireForcesLongitudinal: N x 4 [FL RL RR FR] tire force along
%              each wheel (forward +), N, in the wheel's own frame
%          TireForcesLateral: N x 4 [FL RL RR FR] tire force across each
%              wheel (to its left +), N, in the wheel's own frame
%          TireForcesLateralSteady: the same, from the tire model alone,
%              before the lag; only with TireRelaxationLength
%              (TireForcesLateral is then the lagged force on the ground)
%          TireStretchLongitudinal, TireStretchLateral: N x 4 [FL RL RR FR],
%              the slip states; only with TireSlipStates
%          TorqueCommand: N x 4, the wheel torques asked for, N-m; only
%              with BrakeSubsystem (inputsUsed then has the torques it let
%              through, the mean over each step)
%          WheelSlips: N x 4 slip ratio of each wheel (-0.99: locked);
%              only with BrakeSubsystem or TirePeakOverSliding above 1
%          FlagStopped: true if the vehicle stopped (U and V both below
%              StopSpeed)
%          EndReason: "end of time", "stopped", or "spun out" (U below
%              StopSpeed while V is not)
%          StopTime: the time it stopped (NaN if not)
%          StopDistance: distance driven from the start to there, m (NaN
%              if it did not stop)
%          MaxSubsteps: the most substeps used in one step
%          Vehicle: the brush-model parameters used
%          LateralOffset: N x 1 look-ahead offset the steering controller
%              saw, m (+ = left of the path); only with SteeringController
%          ControllerStates: N x n the controller's states; only with
%              SteeringController
%          FrictionAtWheels: N x 4 mu under [FL RL RR FR] used in each
%              step; only with RoadSurface
%          CorneringStiffnessAtWheels: N x 4 Ca of [FL RL RR FR] used in
%              each step, N/rad; only with StiffnessReferenceFriction
%          SteeringCommand: N x 1 steering command before the actuator,
%              rad; only with SteeringSubsystem
%          SteeringSubsystemOutputs: N x 1 structure array, the actuator's
%              third output at each step (for the first-order lag: its
%              start and end angles and whether a limit acted); only with
%              SteeringSubsystem, when its Function has a third output
%
% DEPENDENCIES:
%
%      fcn_VD_brushVehicleRK4 (the solver)
%      fcn_VD_brushModelParameters (when given the standard structure)
%      fcn_VD_controllerDriverPath (only with SteeringController)
%      the TorqueController's Function (only with TorqueController)
%      the SteeringSubsystem's Function (only with SteeringSubsystem)
%      fcn_VD_roadSurface (only with RoadSurface)
%      fcn_VD_tireRelaxationLength (only with TireRelaxationLength)
%      fcn_VD_tireSlipStates (only with TireSlipStates)
%      fcn_VD_tireBrushStaticRatio (only with TirePeakOverSliding above 1)
%      the BrakeSubsystem's Function (only with BrakeSubsystem)
%
% EXAMPLES:
%
%      % Brake hard from 55 mph on a dry road
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      U0 = 55*0.44704;
%      inputs = [0 0 0; 0.5 0 0; 0.6 0 -6000; 10 0 -6000];   % [t steer totalTorque]
%      [states, t, ~, results] = fcn_VD_dt7dofRK4([U0 0 0 0 0 0], 0.01, [0 10], inputs, vehicleParameters);
%
%      % Speed up from 20 to 25 m/s under a P speed controller
%      parameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
%      parameters.TargetSpeed = 25;
%      speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', parameters);
%      states = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 10], [0 0 0; 10 0 0], vehicleParameters, ...
%          TorqueController=speedController);
%
%     See the script: script_test_fcn_VD_dt7dofRK4
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * First write (W036, D047, D053), the double-track twin of
%   %   fcn_VD_st5dofRK4.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * New option SteeringController (W045, D063 <- Q063 A): closed-loop
%   %   steering toward a reference path, for a lane change while
%   %   braking. Calls without it are unchanged.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * New option RoadSurface (W048, D067): friction under each wheel
%   %   from where the wheel is on the road. Calls without it are
%   %   unchanged.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * New option TorqueController (W058, D082): closed-loop total wheel
%   %   torque from a driver speed controller. Calls without it are
%   %   unchanged.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * New option StiffnessReferenceFriction (W061; Sean 04:58: "Cornering
%   %   stiffness proportional to friction"): each wheel's Ca scales with
%   %   the mu under it. Calls without it are unchanged.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * The stop distance and the plot read the states by name, not by
%   %   column number (W006)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * results.TireForcesLongitudinal and results.TireForcesLateral: the
%   %   tire forces at each output time, from the same derivative call that
%   %   records the acceleration (W107). Nothing else changes.
%   % * Grade may be a grade that changes along a road (a structure with
%   %   ReferencePath and Profile), looked up at the CG each step (W115,
%   %   D167). A number works as before.
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * New option InputSampling="stage" (W129, D190): the open-loop
%   %   inputs at each Runge-Kutta stage's time, as Simulink takes them.
%   %   The default "held" is unchanged, bit for bit.
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * Wheels in README C5's order FL RL RR FR everywhere: states,
%   %   6-column inputs, per-wheel friction, inputsUsed and every
%   %   per-wheel result (W018 stage 3, D223, D226). Old columns move
%   %   with (:,[1 3 4 2]). The total-torque split is one internal
%   %   function, fcn_INTERNAL_splitTorque.
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * New option SteeringSubsystem (W010, D175 <- Q198 A): a steering
%   %   actuator, such as fcn_VD_controllerSubsystemSteeringFirstOrder,
%   %   between the steering command and the tires; results.SteeringCommand
%   %   and results.SteeringSubsystemOutputs with it. Off by default; calls
%   %   without it are unchanged, bit for bit.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * New option TireRelaxationLength (W131, D261): the tires' lateral
%   %   forces lag over a rolling distance; results.TireForcesLateralSteady
%   %   with it. Off by default; calls without it are unchanged, bit for
%   %   bit.

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * New options BrakeSubsystem, an anti-lock brake controller, and
%   %   TirePeakOverSliding, a friction peak for the tires (W138, D242,
%   %   D265). Off by default; calls without them are unchanged, bit for
%   %   bit.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * The solver itself is now fcn_VD_brushVehicleRK4, one for st5dof and
%   %   dt7dof (W174, Q391 B); this function is its front door for dt7dof.
%   %   Results are unchanged, bit for bit.
%   % * An unknown LoadTransfer now stops with an error (B021)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofRK4
%   % * New option TireSlipStates (W202, D383): slip as a state, so a run may
%   %   start from rest and stop. Off by default; calls without it are
%   %   unchanged, bit for bit

% TO-DO:
%
% (none; see fcn_VD_brushVehicleRK4)

arguments
	initialStates
	deltaT
	timeInterval
	inputsVsTime
	vehicleParameters
	options.FrictionCoefficient = 0.75
	options.Grade = 0
	options.BankAngle = 0
	options.LoadTransfer = "both"
	options.StopSpeed = 0.5
	options.DriveFrontShare = 1
	options.Substeps = "auto"
	options.InputSampling = "held"
	options.SteeringController = []
	options.TorqueController = []
	options.SteeringSubsystem = []
	options.BrakeSubsystem = []
	options.TireRelaxationLength = []
	options.TireSlipStates = []
	options.TirePeakOverSliding = 1
	options.RoadSurface = []
	options.StiffnessReferenceFriction = []
	options.FigNum = []
end

%% Debugging and Input checks

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The shared function called below checks the inputs

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The input checks, the simulation and the plot are all in the shared solver;
% its errors carry this function's name
optionCell = namedargs2cell(options);
[stateTrajectory, t, inputsUsed, results] = fcn_VD_brushVehicleRK4('dt7dof', initialStates, deltaT, ...
	timeInterval, inputsVsTime, vehicleParameters, optionCell{:});

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Nothing more is plotted here

end % Ends main function
