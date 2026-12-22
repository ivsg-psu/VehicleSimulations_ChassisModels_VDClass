function [stateTrajectory, t, inputsUsed, results] = fcn_VD_dt7dofRK4(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, options)
%% fcn_VD_dt7dofRK4
% Simulates the 7-DOF double-track (four-wheel) model with brush tires,
% using 4th-order Runge-Kutta. Like fcn_VD_st5dofRK4, the speed U is a
% state, so the vehicle can speed up, brake and stop; unlike it, the left
% and right wheels are separate, so load moves to the outside wheels in a
% turn and each wheel can be braked on its own (W036, D047).
%
% How it works (the same as fcn_VD_st5dofRK4):
%   * The derivative is fcn_VD_dt7dofDerivatives (the old
%     fcn_VD_dt7dofModel's equations, with no global variables).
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
%          (TireRelaxationLength=...), (TirePeakOverSliding=...), ...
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
%      "longitudinal", or "none".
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
%      fcn_VD_dt7dofDerivatives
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

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - StiffnessReferenceFriction in fcn_VD_st5dofRK4 too, if the dt7dof
%   result says it matters.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Vectorize over K runs at once (envelopes, Q049).
% - fcn_VD_st5dofRK4 and this function share most of their code; once
%   both settle, one solver with the derivative passed in could serve both.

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
	options.TirePeakOverSliding = 1
	options.RoadSurface = []
	options.StiffnessReferenceFriction = []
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
	if ~isnumeric(initialStates) || ~isrow(initialStates) || ~any(numel(initialStates)==[6 10])
		error('fcn_VD_dt7dofRK4:initialStates', 'initialStates must be 1 x 10 [U V r omegaFL omegaRL omegaRR omegaFR X Y Phi] or 1 x 6 [U V r X Y Phi].');
	end
	if ~isnumeric(deltaT) || ~isscalar(deltaT) || deltaT <= 0
		error('fcn_VD_dt7dofRK4:deltaT', 'deltaT must be one positive number (s).');
	end
	if ~isnumeric(timeInterval) || ~isequal(size(timeInterval),[1 2]) || timeInterval(2) <= timeInterval(1)
		error('fcn_VD_dt7dofRK4:timeInterval', 'timeInterval must be [startTime endTime], end after start.');
	end
	if ~isnumeric(inputsVsTime) || ~any(size(inputsVsTime,2)==[3 6]) || size(inputsVsTime,1) < 2
		error('fcn_VD_dt7dofRK4:inputsVsTime', 'inputsVsTime must be M x 3 [t steer totalTorque] or M x 6 [t steer torqueFL torqueRL torqueRR torqueFR], M >= 2.');
	end
	if ~isstruct(vehicleParameters)
		error('fcn_VD_dt7dofRK4:vehicleParameters', 'vehicleParameters must be a structure.');
	end
	if initialStates(1) <= options.StopSpeed
		error('fcn_VD_dt7dofRK4:tooSlow', 'The starting speed U (%.2f m/s) must be above StopSpeed (%.2f m/s).', initialStates(1), options.StopSpeed);
	end
	if ~isempty(options.SteeringController) && (~isstruct(options.SteeringController) || ...
			~all(isfield(options.SteeringController, {'Type','ReferencePath','Parameters'})))
		error('fcn_VD_dt7dofRK4:steeringController', 'SteeringController must be [] or a structure with fields Type, ReferencePath and Parameters.');
	end
	if ~isempty(options.TorqueController)
		if ~isstruct(options.TorqueController) || ~all(isfield(options.TorqueController, {'Function','Parameters'}))
			error('fcn_VD_dt7dofRK4:torqueController', 'TorqueController must be [] or a structure with fields Function and Parameters.');
		end
		if size(inputsVsTime,2) ~= 3
			error('fcn_VD_dt7dofRK4:torqueControllerInputs', 'TorqueController gives one total torque, so inputsVsTime must be M x 3 [t steer totalTorque].');
		end
	end
	if ~isempty(options.SteeringSubsystem) && (~isstruct(options.SteeringSubsystem) || ...
			~all(isfield(options.SteeringSubsystem, {'Function','Parameters'})))
		error('fcn_VD_dt7dofRK4:steeringSubsystem', 'SteeringSubsystem must be [] or a structure with fields Function and Parameters.');
	end
	if ~isempty(options.BrakeSubsystem) && (~isstruct(options.BrakeSubsystem) || ...
			~all(isfield(options.BrakeSubsystem, {'Function','Parameters'})))
		error('fcn_VD_dt7dofRK4:brakeSubsystem', 'BrakeSubsystem must be [] or a structure with fields Function and Parameters.');
	end
	if ~isempty(options.RoadSurface)
		% A full check of the road, once, before the loop runs it in fast mode
		fcn_VD_roadSurface(options.RoadSurface, initialStates(end-2:end-1));
	end
	if ~isempty(options.StiffnessReferenceFriction) && (~isnumeric(options.StiffnessReferenceFriction) || ...
			~isscalar(options.StiffnessReferenceFriction) || ~(options.StiffnessReferenceFriction > 0))
		error('fcn_VD_dt7dofRK4:stiffnessReferenceFriction', 'StiffnessReferenceFriction must be [] or one positive number (the mu Ca was measured on).');
	end
	if ~any(string(options.InputSampling) == ["held","stage"])
		error('fcn_VD_dt7dofRK4:inputSampling', 'InputSampling must be "held" or "stage".');
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

%% Main code starts here
% The brush-model parameters
if isfield(vehicleParameters,'Ca') && isfield(vehicleParameters,'m')
	vehicle = vehicleParameters;
	if flag_check_inputs && 4~=numel(vehicle.Ca) && 1~=numel(vehicle.Ca)
		error('fcn_VD_dt7dofRK4:vehicleParameters', 'This brush-model structure is per axle (st5dof); make it with Model="dt7dof".');
	end
else
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
end
g = 9.81;
rollingRadius = vehicle.Re(:).*ones(4,1);
% The tires' relaxation length (optional, W131): their lateral forces lag,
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
staticLoads = 0.5*[vehicle.b; vehicle.a; vehicle.a; vehicle.b]*vehicle.m*g/vehicle.L;   % N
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
mu = options.FrictionCoefficient(:).*ones(4,1);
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
	wheelTorqueAtTimes = interp1(inputsVsTime(:,1), inputsVsTime(:,3:6), simulationTimes, 'linear', 0);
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
	wheelSlipHistory = nan(Ntimes, 4);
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
	torqueCommandHistory = nan(Ntimes, 4);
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

% Friction from the road (optional): each wheel's contact point in the body
% frame (ISO: x forward, y left), wheel order [FL RL RR FR] (README C5)
flagRoadSurface = ~isempty(options.RoadSurface);
if flagRoadSurface
	wheelOffsetsBody = [vehicle.a  vehicle.d/2; -vehicle.b  vehicle.d/2; -vehicle.b -vehicle.d/2; vehicle.a -vehicle.d/2];
	frictionHistory = nan(Ntimes, 4);
end

% Cornering stiffness that follows the friction (optional): Ca as measured,
% per wheel, kept to scale from each step
flagScaleStiffness = ~isempty(options.StiffnessReferenceFriction);
if flagScaleStiffness
	measuredCorneringStiffness = vehicle.Ca(:).*ones(4,1);
	stiffnessHistory = nan(Ntimes, 4);
end

stateTrajectory = nan(Ntimes, 10);
inputsUsed = nan(Ntimes, 5);
accelerationHistory = nan(Ntimes, 2);
tireForceHistory = nan(Ntimes, 8);   % [Fx of FL RL RR FR, Fy of FL RL RR FR], wheel frame
steadyForceHistory = nan(Ntimes, 4);   % the tire model's Fy, before any lag
delayedAcceleration = [0; 0];
maxSubstepsUsed = 0;
flagStopped = false;
stopTime = NaN;
endReason = "end of time";
lastRow = Ntimes;

for ith_time = 1:Ntimes
	stateTrajectory(ith_time,:) = currentStates(1:10)';

	% What the driver controllers see: the vehicle now
	if flagClosedLoop || flagTorqueController
		vehicleState = struct('U', currentStates(1), 'V', currentStates(2), 'r', currentStates(3), ...
			'X', currentStates(8), 'Y', currentStates(9), 'Phi', currentStates(10));
	end

	% Inputs for this step: split one total torque by the current loads,
	% half of each axle's share to each of its wheels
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
		thisInput = [steeringAtTimes(ith_time), fcn_INTERNAL_splitTorque(totalTorque, frontShare)];
	else
		thisInput = [steeringAtTimes(ith_time), wheelTorqueAtTimes(ith_time,:)];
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

	% Road friction: the mu under each wheel where it is now, held for this
	% step
	if flagRoadSurface
		heading = currentStates(10);
		rotation = [cos(heading) -sin(heading); sin(heading) cos(heading)];
		wheelPositionsXY = currentStates(8:9)' + wheelOffsetsBody*rotation';
		[~, ~, mu] = fcn_VD_roadSurface(options.RoadSurface, wheelPositionsXY, FigNum=-1);
		frictionHistory(ith_time,:) = mu';
	end

	% The grade under the CG, held for this step (W115)
	if flagGradeAlongRoad
		roadProperties.grade = fcn_INTERNAL_gradeAt(currentStates(8:9)', gradeRoad);
	end

	% Cornering stiffness in proportion to that friction, held for this step
	if flagScaleStiffness
		vehicle.Ca = measuredCorneringStiffness.*mu(:)/options.StiffnessReferenceFriction;
		stiffnessHistory(ith_time,:) = vehicle.Ca';
	end

	% The friction peak's static friction, for the friction under each tire
	if flagFrictionPeak && ~isequal(mu, frictionSolved)
		[vehicle.BrushStaticRatio, vehicle.BrushSpeedScale, vehicle.BrushVelocityExponent] = ...
			fcn_VD_tireBrushStaticRatio(vehicle.Cx(:)./(mu(:).*staticLoads), options.TirePeakOverSliding);
		frictionSolved = mu;
	end

	% The lagged lateral forces start at the tire model's forces at the
	% first instant
	if flagRelaxation && ith_time==1
		[~, ~, ~, steadyForceNow] = fcn_VD_dt7dofDerivatives(currentStates, thisInput, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		currentStates = [currentStates; steadyForceNow]; %#ok<AGROW>
	end

	% The acceleration at the start of this step: recorded, and used as the
	% load-transfer memory for the NEXT step (as the old model did)
	[~, accelerationNow, tireForceNow, steadyForceNow, wheelSlipNow] = fcn_VD_dt7dofDerivatives(currentStates, thisInput, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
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
		% (the lagged lateral forces have the time constant sigma/speed)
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
		torqueSum = zeros(4, 1);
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
				[~, ~, ~, ~, wheelSlipNow] = fcn_VD_dt7dofDerivatives(currentStates, inputStart, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
				[torquesHeld, brakeSubsystemStates] = feval(brakeSubsystem.Function, inputStart(2:end)', wheelSlipNow, currentStates(1), ...
					brakeSubsystemStates, brakeSubsystem.Parameters, thisDeltaT/samplesPerStep, 'FigNum', -1);
				torqueSum = torqueSum + torquesHeld;
			end
			inputStart(2:end) = torquesHeld'; inputMiddle(2:end) = torquesHeld'; inputEnd(2:end) = torquesHeld';
		end
		if flagRelaxation
			% (the lagged lateral forces go on from their capped values)
			[k1, ~, groundForce] = fcn_VD_dt7dofDerivatives(currentStates,                  inputStart,  vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
			currentStates(11:14) = groundForce(:,2);
		else
			k1 = fcn_VD_dt7dofDerivatives(currentStates,                  inputStart,  vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		end
		k2 = fcn_VD_dt7dofDerivatives(currentStates + (subDeltaT/2)*k1, inputMiddle, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		k3 = fcn_VD_dt7dofDerivatives(currentStates + (subDeltaT/2)*k2, inputMiddle, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		k4 = fcn_VD_dt7dofDerivatives(currentStates + subDeltaT*k3,     inputEnd,    vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
		currentStates = currentStates + (subDeltaT/6)*(k1 + 2*k2 + 2*k3 + k4);
		% A braked wheel locks; it does not spin backward
		currentStates(4:7) = max(currentStates(4:7), 0);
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

% The vehicle as given (Ca as measured), for the results
if flagScaleStiffness
	vehicle.Ca = reshape(measuredCorneringStiffness, size(vehicle.Ca));
end

% Distance driven, along the path
namedStates = fcn_VD_statesToStruct(stateTrajectory, 'dt7dof', FigNum=-1);   % the states by name
pathSteps = sqrt(sum(diff([namedStates.X namedStates.Y]).^2, 2));
if flagStopped
	stopDistance = sum(pathSteps);
else
	stopDistance = NaN;
end

results = struct( ...
	'Acceleration', accelerationHistory, ...
	'TireForcesLongitudinal', tireForceHistory(:,1:4), ...
	'TireForcesLateral', tireForceHistory(:,5:8), ...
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
if flagScaleStiffness
	results.CorneringStiffnessAtWheels = stiffnessHistory(1:lastRow,:);
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, 2, 2, 'TileSpacing','compact');
	title(tiles, 'fcn\_VD\_dt7dofRK4: 7-DOF double-track model with brush tires');
	axesPath = nexttile(tiles, 1, [1 2]);
	plot(axesPath, namedStates.X, namedStates.Y, 'b-', 'LineWidth', 2);
	grid(axesPath,'on'); axis(axesPath,'equal');
	xlabel(axesPath,'Global X position (m)'); ylabel(axesPath,'Global Y position (m)');
	title(axesPath,'Path of the CG');
	axesSpeed = nexttile(tiles, 3);
	wheelSpeeds = [namedStates.omegaFL namedStates.omegaRL namedStates.omegaRR namedStates.omegaFR].*rollingRadius';
	plot(axesSpeed, t, namedStates.U, 'k-', 'LineWidth', 2);
	hold(axesSpeed,'on');
	plot(axesSpeed, t, wheelSpeeds, 'LineWidth', 1);
	grid(axesSpeed,'on'); xlabel(axesSpeed,'Time (s)'); ylabel(axesSpeed,'Speed (m/s)');
	legend(axesSpeed, {'Vehicle U','FL R\omega','RL R\omega','RR R\omega','FR R\omega'}, 'Location','best');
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
% The inputs [steering torqueFL torqueRL torqueRR torqueFR] at one
% Runge-Kutta stage's time (InputSampling="stage", W129): the open-loop
% columns of inputsVsTime interpolated at that time, as at the output
% times (linear, zero outside); what a controller set (closed-loop
% steering, a closed-loop total torque) stays as held for the step, and a
% total torque is split with the step's frontShare
stageInput = heldInput;
if ~flagClosedLoop
	stageInput(1) = interp1(inputsVsTime(:,1), inputsVsTime(:,2), time, 'linear', 0);
end
if size(inputsVsTime,2)==3
	if ~flagTorqueController
		totalTorque = interp1(inputsVsTime(:,1), inputsVsTime(:,3), time, 'linear', 0);
		stageInput(2:5) = fcn_INTERNAL_splitTorque(totalTorque, frontShare);
	end
else
	stageInput(2:5) = interp1(inputsVsTime(:,1), inputsVsTime(:,3:6), time, 'linear', 0);
end
end % Ends fcn_INTERNAL_stageInput

%% fcn_INTERNAL_splitTorque
function wheelTorques = fcn_INTERNAL_splitTorque(totalTorque, frontShare)
% One total torque split to the four wheels [FL RL RR FR] (README C5):
% frontShare of it to the front axle, the rest to the rear, half of each
% axle's share to each of its wheels
frontWheel = 0.5*frontShare*totalTorque;
rearWheel = 0.5*(1-frontShare)*totalTorque;
wheelTorques = [frontWheel, rearWheel, rearWheel, frontWheel];
end % Ends fcn_INTERNAL_splitTorque
