function [stateTrajectory, t, inputsUsed, results] = fcn_VD_st5dofRK4(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, options)
%% fcn_VD_st5dofRK4
% Simulates the 5-DOF single-track (bicycle) model with brush tires, using
% 4th-order Runge-Kutta. Unlike the 2-DOF model, the speed U is a state:
% the vehicle can speed up, brake, and stop. Steering and wheel torques
% are given as values over time, like fcn_VD_st2dofRK4 (W036, D047).
%
% How it works:
%   * The derivative is fcn_VD_st5dofDerivatives (the old
%     fcn_VD_st5dofModel's equations, with no global variables).
%   * Load transfer uses the acceleration from the previous time step, as
%     the old model did.
%   * Wheel spin is "stiff": at highway speed the wheel slip settles in
%     about 2 ms, and faster still as the car slows. A 0.01 s step would
%     make Runge-Kutta blow up, so each step deltaT is split into smaller
%     substeps, chosen from the current speed (Substeps="auto"). The
%     outputs are still given every deltaT.
%   * A braked wheel cannot spin backward: a wheel speed below zero is set
%     to zero (the wheel is locked and the tire slides).
%   * The run ends early when the forward speed U falls below StopSpeed
%     (the tire equations divide by U, so they are not used down to
%     zero): with FlagStopped true if the vehicle has stopped, or with
%     EndReason "spun out" if it is still sliding sideways.
%   * When inputsVsTime gives one total wheel torque, braking is split
%     between the axles in proportion to each axle's load at that moment
%     (the "ideal" split, D053, a stand-in for the 2013 Prius's electronic
%     brake-force distribution): front share = (b + h * deceleration/g)/L.
%     Driving torque goes to the front axle (front-wheel drive) unless
%     DriveFrontShare says otherwise.
%
% FORMAT:
%
%      [stateTrajectory, t, inputsUsed, results] = fcn_VD_st5dofRK4( ...
%          initialStates, deltaT, timeInterval, inputsVsTime, ...
%          vehicleParameters, (FrictionCoefficient=...), (Grade=...), ...
%          (BankAngle=...), (LoadTransfer=...), (StopSpeed=...), ...
%          (DriveFrontShare=...), (Substeps=...), (InputSampling=...), ...
%          (SteeringController=...), (TorqueController=...), ...
%          (SteeringSubsystem=...), (BrakeSubsystem=...), ...
%          (TireRelaxationLength=...), (TirePeakOverSliding=...), ...
%          (RoadSurface=...), (FigNum=...))
%
% INPUTS:
%
%      initialStates: 1 x 8 [U V r omegaFront omegaRear X Y Phi], or 1 x 6
%      [U V r X Y Phi], in which case the wheels start rolling freely
%      (omega = U / rolling radius). Units: m/s, m/s, rad/s, rad/s, rad/s,
%      m, m, rad.
%
%      deltaT: the output time step, in seconds (for example 0.01).
%
%      timeInterval: 1 x 2 [startTime endTime], in seconds.
%
%      inputsVsTime: M x 3 [time steering totalWheelTorque] or M x 4
%      [time steering torqueFront torqueRear], in s, rad (front road-wheel
%      angle), N-m (positive drives, negative brakes). Linearly
%      interpolated at each output time and held for that step; zero
%      outside the given times.
%
%      vehicleParameters: the standard parameter structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat), turned into the
%      brush-model values by fcn_VD_brushModelParameters with its default
%      choices; or a structure already made by fcn_VD_brushModelParameters
%      (Model "st5dof"), to use other choices.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FrictionCoefficient: tire-road friction, one value or [front; rear].
%      Default 0.75 (dry; see fcn_VD_roadFrictionCoefficient).
%
%      Grade, BankAngle: road grade and bank, in radians. Default 0, 0.
%      Grade may instead change along a road (W115, D167): a structure
%      with ReferencePath (N x 2 [X Y], m) and Profile (K x 3 rows
%      [station start, station end, grade in rad], as pathInfo.GradeProfile
%      of fcn_VD_fillStandardReferencePath; level between rows). Once per
%      deltaT the CG's station on ReferencePath gives the grade, held for
%      that step. Positive grade is uphill.
%
%      LoadTransfer: "longitudinal" (default) or "none".
%
%      StopSpeed: m/s; the run ends when U drops below it. Default 0.5.
%
%      DriveFrontShare: share of a positive total torque sent to the front
%      axle (3-column inputs only). Default 1 (front-wheel drive).
%
%      Substeps: "auto" (default: as many as the wheel spin needs, up to
%      2000 per step) or a whole number of substeps per deltaT (1 gives
%      exactly the old model's stepping).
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
%      deltaT and held for that step, steers toward a reference path; the
%      steering column of inputsVsTime is then ignored (the wheel torques
%      are still used). Fields: Type, ReferencePath (N x 2 [X Y], m),
%      Parameters, and optionally InitialStates; the same as in
%      fcn_VD_dt7dofRK4 (W045, D063).
%
%      TorqueController: [] (default: open loop, the total torque comes
%      from inputsVsTime) or a structure that makes the total wheel torque
%      CLOSED LOOP: a driver speed controller (for example
%      fcn_VD_controllerDriverSpeedProportional), called once per deltaT
%      and held for that step; the torque column of inputsVsTime is then
%      ignored, and the total torque is split as an open-loop total torque
%      is. Needs the 3-column inputsVsTime. Fields: Function (a function
%      handle or name, called as [totalTorque, states] =
%      Function(vehicleState, states, Parameters, deltaT, FigNum=-1)),
%      Parameters, and optionally InitialStates; the same as in
%      fcn_VD_dt7dofRK4 (W058, D082).
%
%      SteeringSubsystem: [] (default: none; the steering command, open
%      loop or from the SteeringController, goes straight to the tires) or
%      a structure that puts a steering actuator between the command and
%      the tires (W010, D175). Once per deltaT the command becomes the
%      actuator's input, and the angle it returns is held through the step
%      (also with InputSampling="stage": the steering is then not sampled
%      at each stage). Fields: Function (a function handle or name, called
%      as [steeringAngle, states, outputs] = Function(steeringCommand,
%      states, Parameters, deltaT, FigNum=-1); for example
%      @fcn_VD_controllerSubsystemSteeringFirstOrder), Parameters (for the
%      first-order actuator: fcn_VD_controllerSubsystemSteeringFirstOrder("defaults"),
%      then edited), and optionally InitialStates (default []); the same
%      as in fcn_VD_dt7dofRK4 and fcn_VD_st2dofClosedLoopRK4.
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
%      longitudinal forces do not relax; each lateral force is capped at what
%      the friction circle leaves after them (Q337 A), so the total force
%      never passes mu Fz: when braking starts in a turn, or the friction
%      drops, the lateral force falls at once.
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
%      that gives the friction under each axle from where it is. Once per
%      deltaT, the front and rear contact points (a ahead of and b behind
%      the CG, on the center line: a single-track model has one tire per
%      axle) are found and their mu looked up and held for that step.
%      FrictionCoefficient is then ignored. On a split-mu road the one
%      center-line tire per axle sees only one side, so use fcn_VD_dt7dofRK4
%      for split mu (W048, D067).
%
%      FigNum: a figure number to plot the path, speed and wheel speeds.
%      If -1, skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      stateTrajectory: N x 8 [U V r omegaFront omegaRear X Y Phi], one row
%      per output time (fewer rows than the full interval if it stopped).
%
%      t: N x 1 output times, in seconds.
%
%      inputsUsed: N x 3 [steering torqueFront torqueRear] used in each step
%      (with a SteeringSubsystem, the steering is the actuator's angle).
%
%      results: structure with
%          Acceleration: N x 2 [ax ay] body-frame accelerations, m/s^2
%          TireForcesLongitudinal: N x 2 [front rear] tire force along each
%              wheel (forward +), N, in the wheel's own frame
%          TireForcesLateral: N x 2 [front rear] tire force across each
%              wheel (to its left +), N, in the wheel's own frame
%          TireForcesLateralSteady: the same, from the tire model alone,
%              before relaxation; only with TireRelaxationLength
%              (TireForcesLateral is then the relaxed force on the ground)
%          TorqueCommand: N x 2, the wheel torques asked for, N-m; only
%              with BrakeSubsystem (inputsUsed then has the torques it let
%              through, the mean over each step)
%          WheelSlips: N x 2 slip ratio of each wheel (-0.99: locked);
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
%          FrictionAtWheels: N x 2 mu under [front rear] used in each
%              step; only with RoadSurface
%          SteeringCommand: N x 1 steering command before the actuator,
%              rad; only with SteeringSubsystem
%          SteeringSubsystemOutputs: N x 1 structure array, the actuator's
%              third output at each step (for the first-order actuator: its
%              start and end angles and whether a limit acted); only with
%              SteeringSubsystem, when its Function has a third output
%
% DEPENDENCIES:
%
%      fcn_VD_st5dofDerivatives
%      fcn_VD_brushModelParameters (when given the standard structure)
%      fcn_VD_controllerDriverPath (only with SteeringController)
%      the TorqueController's Function (only with TorqueController)
%      the SteeringSubsystem's Function (only with SteeringSubsystem)
%      fcn_VD_roadSurface (only with RoadSurface)
%      fcn_VD_tireRelaxationLength (only with TireRelaxationLength)
%      fcn_VD_tireBrushStaticRatio (only with TirePeakOverSliding above 1)
%      the BrakeSubsystem's Function (only with BrakeSubsystem)
%
% EXAMPLES:
%
%      % Brake hard from 55 mph on a dry road
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      U0 = 55*0.44704;
%      inputs = [0 0 0; 0.5 0 0; 0.6 0 -6000; 10 0 -6000];   % [t steer totalTorque]
%      [states, t, ~, results] = fcn_VD_st5dofRK4([U0 0 0 0 0 0], 0.01, [0 10], inputs, vehicleParameters);
%
%     See the script: script_test_fcn_VD_st5dofRK4
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * First write (W036, D047, D053). Runge-Kutta is written out here
%   %   rather than calling fcn_VD_simulateRungeKutta, because between
%   %   substeps it must hold the load-transfer memory, keep locked wheels
%   %   from spinning backward, and stop at StopSpeed.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * New option SteeringController (W045, D063 <- Q063 A): closed-loop
%   %   steering toward a reference path. Calls without it are unchanged.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * New option RoadSurface (W048, D067): friction under each axle from
%   %   where it is on the road. Calls without it are unchanged.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * New option TorqueController (W058, D082): closed-loop total wheel
%   %   torque from a driver speed controller. Calls without it are
%   %   unchanged.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * results.TireForcesLongitudinal and results.TireForcesLateral: the
%   %   tire forces at each output time, from the same derivative call that
%   %   records the acceleration (W107). Nothing else changes.
%   % * Grade may be a grade that changes along a road (a structure with
%   %   ReferencePath and Profile), looked up at the CG each step (W115,
%   %   D167). A number works as before.
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * The stop distance and the plot read the states by name, not by
%   %   column number (W006)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * New option InputSampling="stage" (W129, D190): the open-loop
%   %   inputs at each Runge-Kutta stage's time, as Simulink takes them.
%   %   The default "held" is unchanged, bit for bit.
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * New option SteeringSubsystem (W010, D175 <- Q198 A): a steering
%   %   actuator, such as fcn_VD_controllerSubsystemSteeringFirstOrder,
%   %   between the steering command and the tires; results.SteeringCommand
%   %   and results.SteeringSubsystemOutputs with it. Off by default; calls
%   %   without it are unchanged, bit for bit.

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * New option TireRelaxationLength (W131, D261): the tires' lateral
%   %   forces lag over a rolling distance; results.TireForcesLateralSteady
%   %   with it. Off by default; calls without it are unchanged, bit for
%   %   bit.

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * New options BrakeSubsystem, an anti-lock brake controller, and
%   %   TirePeakOverSliding, a friction peak for the tires (W138, D242,
%   %   D265). Off by default; calls without them are unchanged, bit for
%   %   bit.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofRK4
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Vectorize over K runs at once (envelopes, Q049).
% - A relaxation-length tire would remove most of the stiffness and allow
%   large steps (W036 part b).

arguments
	initialStates
	deltaT
	timeInterval
	inputsVsTime
	vehicleParameters
	options.FrictionCoefficient = 0.75
	options.Grade = 0
	options.BankAngle = 0
	options.LoadTransfer = "longitudinal"
	options.StopSpeed = 0.5
	options.DriveFrontShare = 1
	options.Substeps = "auto"
	options.InputSampling = "held"
	options.SteeringController = []
	options.TorqueController = []
	options.SteeringSubsystem = []
	options.BrakeSubsystem = []
	options.TireRelaxationLength = []
	options.TirePeakOverSliding = 1
	options.RoadSurface = []
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

if flag_check_inputs
	if ~isnumeric(initialStates) || ~isrow(initialStates) || ~any(numel(initialStates)==[6 8])
		error('fcn_VD_st5dofRK4:initialStates', 'initialStates must be 1 x 8 [U V r omegaF omegaR X Y Phi] or 1 x 6 [U V r X Y Phi].');
	end
	if ~isnumeric(deltaT) || ~isscalar(deltaT) || deltaT <= 0
		error('fcn_VD_st5dofRK4:deltaT', 'deltaT must be one positive number (s).');
	end
	if ~isnumeric(timeInterval) || ~isequal(size(timeInterval),[1 2]) || timeInterval(2) <= timeInterval(1)
		error('fcn_VD_st5dofRK4:timeInterval', 'timeInterval must be [startTime endTime], end after start.');
	end
	if ~isnumeric(inputsVsTime) || ~any(size(inputsVsTime,2)==[3 4]) || size(inputsVsTime,1) < 2
		error('fcn_VD_st5dofRK4:inputsVsTime', 'inputsVsTime must be M x 3 [t steer totalTorque] or M x 4 [t steer torqueFront torqueRear], M >= 2.');
	end
	if ~isstruct(vehicleParameters)
		error('fcn_VD_st5dofRK4:vehicleParameters', 'vehicleParameters must be a structure.');
	end
	if initialStates(1) <= options.StopSpeed
		error('fcn_VD_st5dofRK4:tooSlow', 'The starting speed U (%.2f m/s) must be above StopSpeed (%.2f m/s).', initialStates(1), options.StopSpeed);
	end
	if ~isempty(options.SteeringController) && (~isstruct(options.SteeringController) || ...
			~all(isfield(options.SteeringController, {'Type','ReferencePath','Parameters'})))
		error('fcn_VD_st5dofRK4:steeringController', 'SteeringController must be [] or a structure with fields Type, ReferencePath and Parameters.');
	end
	if ~isempty(options.TorqueController)
		if ~isstruct(options.TorqueController) || ~all(isfield(options.TorqueController, {'Function','Parameters'}))
			error('fcn_VD_st5dofRK4:torqueController', 'TorqueController must be [] or a structure with fields Function and Parameters.');
		end
		if size(inputsVsTime,2) ~= 3
			error('fcn_VD_st5dofRK4:torqueControllerInputs', 'TorqueController gives one total torque, so inputsVsTime must be M x 3 [t steer totalTorque].');
		end
	end
	if ~isempty(options.SteeringSubsystem) && (~isstruct(options.SteeringSubsystem) || ...
			~all(isfield(options.SteeringSubsystem, {'Function','Parameters'})))
		error('fcn_VD_st5dofRK4:steeringSubsystem', 'SteeringSubsystem must be [] or a structure with fields Function and Parameters.');
	end
	if ~isempty(options.BrakeSubsystem) && (~isstruct(options.BrakeSubsystem) || ...
			~all(isfield(options.BrakeSubsystem, {'Function','Parameters'})))
		error('fcn_VD_st5dofRK4:brakeSubsystem', 'BrakeSubsystem must be [] or a structure with fields Function and Parameters.');
	end
	if ~isempty(options.RoadSurface)
		% A full check of the road, once, before the loop runs it in fast mode
		fcn_VD_roadSurface(options.RoadSurface, initialStates(end-2:end-1));
	end
	if ~any(string(options.InputSampling) == ["held","stage"])
		error('fcn_VD_st5dofRK4:inputSampling', 'InputSampling must be "held" or "stage".');
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

%% Main code starts here
% The brush-model parameters
if isfield(vehicleParameters,'Ca') && isfield(vehicleParameters,'m')
	vehicle = vehicleParameters;
else
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
end
g = 9.81;
rollingRadius = vehicle.Re(:).*ones(2,1);
% The tires' relaxation length (optional, W131): their lateral forces relax,
% as more states after the vehicle's own
flagRelaxation = ~isempty(options.TireRelaxationLength);
if flagRelaxation
	vehicle.TireRelaxationLength = fcn_VD_tireRelaxationLength(options.TireRelaxationLength, rollingRadius);
end
% The friction peak (optional, W138): the static friction is solved for each
% tire at its static load, and again when the friction under it changes
flagFrictionPeak = options.TirePeakOverSliding ~= 1;
if ~flagFrictionPeak && isfield(vehicle, 'BrushStaticRatio')
	vehicle = rmfield(vehicle, 'BrushStaticRatio');   % left in a structure from an earlier run: off means off
end
staticLoads = [vehicle.b; vehicle.a]*vehicle.m*g/vehicle.L;   % N
frictionSolved = [];
% A grade that changes along a road (optional, W115): looked up each step
flagGradeAlongRoad = isstruct(options.Grade);
if flagGradeAlongRoad
	gradeRoad = options.Grade;
	gradeRoad.Stations = [0; cumsum(sqrt(sum(diff(gradeRoad.ReferencePath).^2, 2)))];
	roadProperties = struct('grade', 0, 'bank_angle', options.BankAngle);
else
	roadProperties = struct('grade', options.Grade, 'bank_angle', options.BankAngle);
end
mu = options.FrictionCoefficient(:).*ones(2,1);
loadTransfer = char(options.LoadTransfer);

% Starting states, as a column
if numel(initialStates)==6
	currentStates = [initialStates(1:3)'; initialStates(1)./rollingRadius; initialStates(4:6)'];
else
	currentStates = initialStates(:);
end

% Output times and the inputs at each
simulationTimes = (timeInterval(1):deltaT:timeInterval(2))';
Ntimes = numel(simulationTimes);
steeringAtTimes = interp1(inputsVsTime(:,1), inputsVsTime(:,2), simulationTimes, 'linear', 0);
if size(inputsVsTime,2)==3
	totalTorqueAtTimes = interp1(inputsVsTime(:,1), inputsVsTime(:,3), simulationTimes, 'linear', 0);
else
	frontTorqueAtTimes = interp1(inputsVsTime(:,1), inputsVsTime(:,3), simulationTimes, 'linear', 0);
	rearTorqueAtTimes  = interp1(inputsVsTime(:,1), inputsVsTime(:,4), simulationTimes, 'linear', 0);
end
% Inputs at each Runge-Kutta stage's time (InputSampling="stage", W129)
flagStageInputs = string(options.InputSampling) == "stage";
frontShare = NaN;   % the braking split of 3-column inputs, set each step

% Closed-loop steering (optional): the controller's starting states
flagClosedLoop = ~isempty(options.SteeringController);
if flagClosedLoop
	steeringController = options.SteeringController;
	controllerInfo = fcn_VD_controllerDriverPath(steeringController.Type);
	if isfield(steeringController,'InitialStates') && ~isempty(steeringController.InitialStates)
		controllerStates = reshape(steeringController.InitialStates, 1, []);
	else
		controllerStates = controllerInfo.InitialStates;
	end
	lateralOffsetHistory = nan(Ntimes, 1);
	controllerStateHistory = nan(Ntimes, controllerInfo.NumStates);
end

% Closed-loop torque (optional): the speed controller's starting states
flagTorqueController = ~isempty(options.TorqueController);
if flagTorqueController
	torqueController = options.TorqueController;
	torqueControllerStates = [];
	if isfield(torqueController,'InitialStates')
		torqueControllerStates = torqueController.InitialStates;
	end
end

% The anti-lock brakes (optional, W138): their starting states, and how
% often they run
flagBrakeSubsystem = ~isempty(options.BrakeSubsystem);
flagRecordSlips = flagBrakeSubsystem || flagFrictionPeak;
if flagRecordSlips
	wheelSlipHistory = nan(Ntimes, 2);
end
if flagBrakeSubsystem
	brakeSubsystem = options.BrakeSubsystem;
	brakeSubsystemStates = [];
	if isfield(brakeSubsystem,'InitialStates')
		brakeSubsystemStates = brakeSubsystem.InitialStates;
	end
	brakeSampleTime = deltaT;
	if isfield(brakeSubsystem.Parameters,'SampleTime')
		brakeSampleTime = brakeSubsystem.Parameters.SampleTime;
	end
	torqueCommandHistory = nan(Ntimes, 2);
	torquesHeld = [];
end

% The steering actuator (optional, W010): its starting states, and whether
% its Function gives a third output to record
flagSteeringSubsystem = ~isempty(options.SteeringSubsystem);
if flagSteeringSubsystem
	steeringSubsystem = options.SteeringSubsystem;
	steeringSubsystemStates = [];
	if isfield(steeringSubsystem,'InitialStates')
		steeringSubsystemStates = steeringSubsystem.InitialStates;
	end
	flagSubsystemOutputs = abs(nargout(steeringSubsystem.Function)) >= 3;
	steeringCommandHistory = nan(Ntimes, 1);
	steeringSubsystemOutputHistory = cell(Ntimes, 1);
end

% Friction from the road (optional): the front and rear contact points in
% the body frame (ISO: x forward), on the center line
flagRoadSurface = ~isempty(options.RoadSurface);
if flagRoadSurface
	axleOffsetsBody = [vehicle.a 0; -vehicle.b 0];
	frictionHistory = nan(Ntimes, 2);
end

stateTrajectory = nan(Ntimes, 8);
inputsUsed = nan(Ntimes, 3);
accelerationHistory = nan(Ntimes, 2);
tireForceHistory = nan(Ntimes, 4);   % [FxFront FxRear FyFront FyRear], wheel frame
steadyForceHistory = nan(Ntimes, 2);   % the tire model's Fy, before any relaxation
delayedAcceleration = [0; 0];
maxSubstepsUsed = 0;
flagStopped = false;
stopTime = NaN;
endReason = "end of time";
lastRow = Ntimes;

for ith_time = 1:Ntimes
	stateTrajectory(ith_time,:) = currentStates(1:8)';

	% What the driver controllers see: the vehicle now
	if flagClosedLoop || flagTorqueController
		vehicleState = struct('U', currentStates(1), 'V', currentStates(2), 'r', currentStates(3), ...
			'X', currentStates(6), 'Y', currentStates(7), 'Phi', currentStates(8));
	end

	% Inputs for this step: split one total torque by the current loads
	if size(inputsVsTime,2)==3
		totalTorque = totalTorqueAtTimes(ith_time);
		% Closed-loop torque: the speed controller sets the total torque
		if flagTorqueController
			[totalTorque, torqueControllerStates] = feval(torqueController.Function, vehicleState, ...
				torqueControllerStates, torqueController.Parameters, deltaT, 'FigNum', -1);
		end
		if totalTorque < 0
			deceleration = max(-delayedAcceleration(1), 0);
			frontShare = min(max((vehicle.b + vehicle.h_cg*deceleration/g)/vehicle.L, 0), 1);
		else
			frontShare = options.DriveFrontShare;
		end
		thisInput = [steeringAtTimes(ith_time), frontShare*totalTorque, (1-frontShare)*totalTorque];
	else
		thisInput = [steeringAtTimes(ith_time), frontTorqueAtTimes(ith_time), rearTorqueAtTimes(ith_time)];
	end

	% Closed loop: the driver controller sets the steering for this step,
	% from where the vehicle is now (its speed U included)
	if flagClosedLoop
		controllerStateHistory(ith_time,:) = controllerStates;
		[thisInput(1), controllerStates, controllerOutputs] = fcn_VD_controllerDriverPath(steeringController.Type, vehicleState, ...
			controllerStates, steeringController.ReferencePath, steeringController.Parameters, deltaT, FigNum=-1);
		lateralOffsetHistory(ith_time,1) = controllerOutputs.LateralOffset;
	end

	% The steering actuator (optional): the steering so far is its command;
	% the tires get the angle it returns, held for this step
	if flagSteeringSubsystem
		steeringCommandHistory(ith_time,1) = thisInput(1);
		if flagSubsystemOutputs
			[thisInput(1), steeringSubsystemStates, steeringSubsystemOutputHistory{ith_time}] = feval(steeringSubsystem.Function, ...
				thisInput(1), steeringSubsystemStates, steeringSubsystem.Parameters, deltaT, 'FigNum', -1);
		else
			[thisInput(1), steeringSubsystemStates] = feval(steeringSubsystem.Function, ...
				thisInput(1), steeringSubsystemStates, steeringSubsystem.Parameters, deltaT, 'FigNum', -1);
		end
	end
	inputsUsed(ith_time,:) = thisInput;

	% Road friction: the mu under each axle where it is now, held for this
	% step
	if flagRoadSurface
		heading = currentStates(8);
		rotation = [cos(heading) -sin(heading); sin(heading) cos(heading)];
		axlePositionsXY = currentStates(6:7)' + axleOffsetsBody*rotation';
		[~, ~, mu] = fcn_VD_roadSurface(options.RoadSurface, axlePositionsXY, FigNum=-1);
		frictionHistory(ith_time,:) = mu';
	end

	% The grade under the CG, held for this step (W115)
	if flagGradeAlongRoad
		roadProperties.grade = fcn_INTERNAL_gradeAt(currentStates(6:7)', gradeRoad);
	end

	% The friction peak's static friction, for the friction under each tire
	if flagFrictionPeak && ~isequal(mu, frictionSolved)
		[vehicle.BrushStaticRatio, vehicle.BrushSpeedScale, vehicle.BrushVelocityExponent] = ...
			fcn_VD_tireBrushStaticRatio(vehicle.Cx(:)./(mu(:).*staticLoads), options.TirePeakOverSliding);
		frictionSolved = mu;
	end

	% The relaxed lateral forces start at the tire model's forces at the
	% first instant
	if flagRelaxation && ith_time==1
		[~, ~, ~, steadyForceNow] = fcn_VD_st5dofDerivatives(currentStates, thisInput, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		currentStates = [currentStates; steadyForceNow]; %#ok<AGROW>
	end

	% The acceleration at the start of this step: recorded, and used as the
	% load-transfer memory for the NEXT step (as the old model did)
	[~, accelerationNow, tireForceNow, steadyForceNow, wheelSlipNow] = fcn_VD_st5dofDerivatives(currentStates, thisInput, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
	accelerationHistory(ith_time,:) = accelerationNow(1:2)';
	tireForceHistory(ith_time,:) = [tireForceNow(:,1)' tireForceNow(:,2)'];
	steadyForceHistory(ith_time,:) = steadyForceNow';
	if flagRecordSlips
		wheelSlipHistory(ith_time,:) = wheelSlipNow';
	end
	if flagBrakeSubsystem
		torqueCommandHistory(ith_time,:) = thisInput(2:end);
		if ~isempty(torquesHeld)
			% (kept only for the last row, which takes no step: the brakes'
			% last torques, and never more braking than is asked for now)
			inputsUsed(ith_time,2:end) = max(torquesHeld', thisInput(2:end));
		end
	end

	if ith_time==Ntimes
		break;
	end

	% End when the forward speed U is (nearly) zero. If the vehicle is
	% still sliding sideways, it has spun out, not stopped: the tire
	% equations divide by U, so the run cannot go on either way.
	if currentStates(1) < options.StopSpeed
		lastRow = ith_time;
		if abs(currentStates(2)) < options.StopSpeed
			flagStopped = true;
			stopTime = simulationTimes(ith_time);
			endReason = "stopped";
		else
			endReason = "spun out";
		end
		break;
	end

	% How many substeps: the wheel-slip time constant is
	% Iw * speed / (Re^2 * Cx); Runge-Kutta needs steps below about 2.8 of
	% them, so use 1.5 for a margin
	thisDeltaT = simulationTimes(ith_time+1) - simulationTimes(ith_time);
	if isnumeric(options.Substeps)
		Nsubsteps = options.Substeps;
	else
		speedForStiffness = max(abs(currentStates(1)), options.StopSpeed);
		wheelTimeConstant = min(vehicle.Iw(:).*speedForStiffness./(rollingRadius.^2.*vehicle.Cx(:)));
		% (the relaxed lateral forces have the time constant sigma/speed)
		if flagRelaxation
			wheelTimeConstant = min(wheelTimeConstant, min(vehicle.TireRelaxationLength)/speedForStiffness);
		end
		Nsubsteps = min(max(ceil(thisDeltaT/(1.5*wheelTimeConstant)), 1), 2000);
	end
	% The brakes' controller runs every whole number of substeps
	if flagBrakeSubsystem
		samplesPerStep = max(round(thisDeltaT/brakeSampleTime), 1);
		substepsPerSample = ceil(Nsubsteps/samplesPerStep);
		Nsubsteps = substepsPerSample*samplesPerStep;
		torqueSum = zeros(2, 1);
	end
	maxSubstepsUsed = max(maxSubstepsUsed, Nsubsteps);
	subDeltaT = thisDeltaT/Nsubsteps;

	% Classic Runge-Kutta, 4th order, over the substeps; the load-transfer
	% memory is held for the whole step, and so are the inputs, unless
	% InputSampling is "stage": then the open-loop inputs are taken at each
	% stage's own time (start, middle, end of the substep)
	inputStart = thisInput; inputMiddle = thisInput; inputEnd = thisInput;
	for ith_substep = 1:Nsubsteps
		if flagStageInputs
			substepStart = simulationTimes(ith_time) + (ith_substep - 1)*subDeltaT;
			inputStart = fcn_INTERNAL_stageInput(substepStart, thisInput, inputsVsTime, frontShare, flagClosedLoop || flagSteeringSubsystem, flagTorqueController);
			inputMiddle = fcn_INTERNAL_stageInput(substepStart + subDeltaT/2, thisInput, inputsVsTime, frontShare, flagClosedLoop || flagSteeringSubsystem, flagTorqueController);
			inputEnd = fcn_INTERNAL_stageInput(substepStart + subDeltaT, thisInput, inputsVsTime, frontShare, flagClosedLoop || flagSteeringSubsystem, flagTorqueController);
		end
		% The anti-lock brakes: at each of their samples, the torques asked
		% for and the slips now give the torques to hold until the next one
		if flagBrakeSubsystem
			if ~flagStageInputs
				inputStart = thisInput;
			end
			if mod(ith_substep - 1, substepsPerSample) == 0
				[~, ~, ~, ~, wheelSlipNow] = fcn_VD_st5dofDerivatives(currentStates, inputStart, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
				[torquesHeld, brakeSubsystemStates] = feval(brakeSubsystem.Function, inputStart(2:end)', wheelSlipNow, currentStates(1), ...
					brakeSubsystemStates, brakeSubsystem.Parameters, thisDeltaT/samplesPerStep, 'FigNum', -1);
				torqueSum = torqueSum + torquesHeld;
			end
			inputStart(2:end) = torquesHeld'; inputMiddle(2:end) = torquesHeld'; inputEnd(2:end) = torquesHeld';
		end
		if flagRelaxation
			% (the relaxed lateral forces go on from their capped values)
			[k1, ~, groundForce] = fcn_VD_st5dofDerivatives(currentStates,                  inputStart,  vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
			currentStates(9:10) = groundForce(:,2);
		else
			k1 = fcn_VD_st5dofDerivatives(currentStates,                  inputStart,  vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		end
		k2 = fcn_VD_st5dofDerivatives(currentStates + (subDeltaT/2)*k1, inputMiddle, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		k3 = fcn_VD_st5dofDerivatives(currentStates + (subDeltaT/2)*k2, inputMiddle, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		k4 = fcn_VD_st5dofDerivatives(currentStates + subDeltaT*k3,     inputEnd,    vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		currentStates = currentStates + (subDeltaT/6)*(k1 + 2*k2 + 2*k3 + k4);
		% A braked wheel locks; it does not spin backward
		currentStates(4:5) = max(currentStates(4:5), 0);
	end
	if flagBrakeSubsystem
		inputsUsed(ith_time,2:end) = torqueSum'/samplesPerStep;   % the mean let through in this step
	end
	delayedAcceleration = accelerationNow(1:2);
end

% Trim the unused rows if the run stopped early
stateTrajectory = stateTrajectory(1:lastRow,:);
inputsUsed = inputsUsed(1:lastRow,:);
accelerationHistory = accelerationHistory(1:lastRow,:);
tireForceHistory = tireForceHistory(1:lastRow,:);
steadyForceHistory = steadyForceHistory(1:lastRow,:);
t = simulationTimes(1:lastRow);

% Distance driven, along the path
namedStates = fcn_VD_statesToStruct(stateTrajectory, 'st5dof', FigNum=-1);   % the states by name
pathSteps = sqrt(sum(diff([namedStates.X namedStates.Y]).^2, 2));
if flagStopped
	stopDistance = sum(pathSteps);
else
	stopDistance = NaN;
end

results = struct( ...
	'Acceleration', accelerationHistory, ...
	'TireForcesLongitudinal', tireForceHistory(:,1:2), ...
	'TireForcesLateral', tireForceHistory(:,3:4), ...
	'FlagStopped', flagStopped, ...
	'EndReason', endReason, ...
	'StopTime', stopTime, ...
	'StopDistance', stopDistance, ...
	'MaxSubsteps', maxSubstepsUsed, ...
	'Vehicle', vehicle);
if flagClosedLoop
	results.LateralOffset = lateralOffsetHistory(1:lastRow,:);
	results.ControllerStates = controllerStateHistory(1:lastRow,:);
end
if flagRoadSurface
	results.FrictionAtWheels = frictionHistory(1:lastRow,:);
end
if flagRecordSlips
	results.WheelSlips = wheelSlipHistory(1:lastRow,:);
end
if flagBrakeSubsystem
	results.TorqueCommand = torqueCommandHistory(1:lastRow,:);
end
if flagRelaxation
	results.TireForcesLateralSteady = steadyForceHistory;
end
if flagSteeringSubsystem
	results.SteeringCommand = steeringCommandHistory(1:lastRow,:);
	if flagSubsystemOutputs
		results.SteeringSubsystemOutputs = vertcat(steeringSubsystemOutputHistory{1:lastRow});
	end
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, 2, 2, 'TileSpacing','compact');
	title(tiles, 'fcn\_VD\_st5dofRK4: 5-DOF single-track model with brush tires');
	axesPath = nexttile(tiles, 1, [1 2]);
	plot(axesPath, namedStates.X, namedStates.Y, 'b-', 'LineWidth', 2);
	grid(axesPath,'on'); axis(axesPath,'equal');
	xlabel(axesPath,'Global X position (m)'); ylabel(axesPath,'Global Y position (m)');
	title(axesPath,'Path of the CG');
	axesSpeed = nexttile(tiles, 3);
	plot(axesSpeed, t, namedStates.U, 'b-', t, namedStates.omegaFront.*rollingRadius(1), 'r--', t, namedStates.omegaRear.*rollingRadius(2), 'm:', 'LineWidth', 1.5);
	grid(axesSpeed,'on'); xlabel(axesSpeed,'Time (s)'); ylabel(axesSpeed,'Speed (m/s)');
	legend(axesSpeed, {'Vehicle U','Front wheel R\omega','Rear wheel R\omega'}, 'Location','best');
	title(axesSpeed,'Vehicle and wheel speeds');
	axesAccel = nexttile(tiles, 4);
	plot(axesAccel, t, accelerationHistory/g, 'LineWidth', 1.5);
	grid(axesAccel,'on'); xlabel(axesAccel,'Time (s)'); ylabel(axesAccel,'Acceleration (g)');
	legend(axesAccel, {'Longitudinal a_x','Lateral a_y'}, 'Location','best');
	title(axesAccel,'Body accelerations');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_gradeAt
function grade = fcn_INTERNAL_gradeAt(position, gradeRoad)
% The grade at a position: its station is that of the nearest point on the
% road's reference path (segment k joins path rows k and k+1); the grade is
% the row of the profile holding that station, 0 (level) if none
[~, closestPoint, ~, segmentIndex] = fcn_VD_pathLateralOffset(position, gradeRoad.ReferencePath, FigNum=-1);
station = gradeRoad.Stations(segmentIndex) + norm(closestPoint - gradeRoad.ReferencePath(segmentIndex,:));
grade = 0;
for ith_row = 1:size(gradeRoad.Profile, 1)
	if station >= gradeRoad.Profile(ith_row,1) && station <= gradeRoad.Profile(ith_row,2)
		grade = gradeRoad.Profile(ith_row,3);
		return
	end
end
end % Ends fcn_INTERNAL_gradeAt

%% fcn_INTERNAL_stageInput
function stageInput = fcn_INTERNAL_stageInput(time, heldInput, inputsVsTime, frontShare, flagClosedLoop, flagTorqueController)
% The inputs [steering torqueFront torqueRear] at one Runge-Kutta stage's
% time (InputSampling="stage", W129): the open-loop columns of
% inputsVsTime interpolated at that time, as at the output times (linear,
% zero outside); what a controller set (closed-loop steering, a
% closed-loop total torque) stays as held for the step, and a total
% torque is split with the step's frontShare
stageInput = heldInput;
if ~flagClosedLoop
	stageInput(1) = interp1(inputsVsTime(:,1), inputsVsTime(:,2), time, 'linear', 0);
end
if size(inputsVsTime,2)==3
	if ~flagTorqueController
		totalTorque = interp1(inputsVsTime(:,1), inputsVsTime(:,3), time, 'linear', 0);
		stageInput(2:3) = [frontShare*totalTorque, (1-frontShare)*totalTorque];
	end
else
	stageInput(2:3) = interp1(inputsVsTime(:,1), inputsVsTime(:,3:4), time, 'linear', 0);
end
end % Ends fcn_INTERNAL_stageInput
