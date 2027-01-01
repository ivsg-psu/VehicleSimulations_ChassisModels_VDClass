function [stateTrajectory, t, inputsUsed, results] = fcn_VD_brushVehicleRK4(modelName, initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, options)
%% fcn_VD_brushVehicleRK4
% Simulates a car with brush tires by 4th-order Runge-Kutta: one solver for
% the single-track model st5dof (2 wheels) and the double-track model
% dt7dof (4 wheels).
%
% To simulate one of the two models, call it by its name,
% fcn_VD_st5dofRK4 or fcn_VD_dt7dofRK4: they are front doors to this
% function, and their help explains every input and output. This help says
% only how the solver works.
%
% How it works:
%   * The derivative is fcn_VD_brushVehicleDerivatives. Where each wheel
%     is comes from fcn_VD_wheelsLayout, and that is all that differs
%     between the two models.
%   * The states are [U V r, each wheel's spin speed, X Y Phi], with N
%     wheels in the order [front rear] or README C5's [FL RL RR FR], and,
%     with a relaxation length, each tire's lateral force after them.
%   * Load transfer uses the acceleration from the previous time step.
%   * Wheel spin is "stiff": at highway speed the wheel slip settles in
%     about 2 ms, and faster still as the car slows. So each step deltaT is
%     split into smaller substeps, chosen from the current speed
%     (Substeps="auto"). The outputs are still given every deltaT.
%   * A braked wheel cannot spin backward: a wheel speed below zero is set
%     to zero (locked; the tire slides).
%   * The run ends early when the forward speed U falls below StopSpeed:
%     the tire equations divide by U. Not so with TireSlipStates (W202):
%     slip is then a state, a run may start from rest, stop, stand on a
%     hill or roll backward, and it always lasts to the end.
%   * With TireSlipStates, a negative torque is a brake that works against
%     the wheel's turning either way, and holds a wheel that stands until
%     the road turns it with more than that torque.
%   * One total wheel torque is split between the axles: braking by load
%     (front share = (b + h * deceleration/g)/L, D053), driving by
%     DriveFrontShare; then evenly between an axle's wheels.
%   * Runge-Kutta is written out here, not called from
%     fcn_VD_simulateRungeKutta, because between substeps it must hold the
%     load-transfer memory, keep locked wheels from spinning backward, and
%     stop at StopSpeed.
%
% FORMAT:
%
%      [stateTrajectory, t, inputsUsed, results] = fcn_VD_brushVehicleRK4( ...
%          modelName, initialStates, deltaT, timeInterval, inputsVsTime, ...
%          vehicleParameters, (Name=Value options of fcn_VD_dt7dofRK4))
%
% INPUTS:
%
%      modelName: 'st5dof' or 'dt7dof'. Errors carry the name of the
%      model's front door, for example 'fcn_VD_st5dofRK4:deltaT'.
%
%      The others: see fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4. LoadTransfer
%      has no default here; each front door gives its own.
%
% OUTPUTS:
%
%      See fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4.
%
% DEPENDENCIES:
%
%      fcn_VD_brushVehicleDerivatives
%      fcn_VD_wheelsLayout
%      fcn_VD_statesToStruct
%      fcn_VD_brushModelParameters (when given the standard structure)
%      fcn_VD_controllerDriverPath (only with SteeringController)
%      the Functions of TorqueController, SteeringSubsystem, BrakeSubsystem
%      fcn_VD_roadSurface (only with RoadSurface)
%      fcn_VD_pathLateralOffset (only with a Grade along a road)
%      fcn_VD_tireRelaxationLength (only with TireRelaxationLength)
%      fcn_VD_tireSlipStates (only with TireSlipStates)
%      fcn_VD_tireBrushStaticRatio (only with TirePeakOverSliding above 1)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_brushVehicleRK4, and the full test
%     suites of the two models, script_test_fcn_VD_st5dofRK4 and
%     script_test_fcn_VD_dt7dofRK4.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude,
% from fcn_VD_dt7dofRK4 (2026_12_04)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushVehicleRK4
%   % * First write (W174, Q391 B): the solver of fcn_VD_dt7dofRK4, for
%   %   any number of wheels, so that it serves fcn_VD_st5dofRK4 too. Same
%   %   answers as both, bit for bit. How the solver grew is in the
%   %   histories of those two.
%   % * An unknown LoadTransfer stops with an error, and so does "both"
%   %   for a single-track car (B021)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushVehicleRK4
%   % * Section titles and header as in the IVSG template; same code (W189)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushVehicleRK4
%   % * New option TireSlipStates (W202, D383, after SAE 950311): slip as a
%   %   state, so a run may start from rest and stop. Off by default;
%   %   runs without it are unchanged, bit for bit

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Vectorize over K runs at once (envelopes, Q049).

arguments
	modelName
	initialStates
	deltaT
	timeInterval
	inputsVsTime
	vehicleParameters
	options.FrictionCoefficient = 0.75
	options.Grade = 0
	options.BankAngle = 0
	options.LoadTransfer = []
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

% The model: how many wheels, and the name its messages go by
if ~any(strcmp(modelName, {'st5dof','dt7dof'}))
	error('fcn_VD_brushVehicleRK4:modelName', 'modelName must be ''st5dof'' or ''dt7dof''.');
end
modelName = char(modelName);
N = 2 + 2*strcmp(modelName, 'dt7dof');
callerName = ['fcn_VD_' modelName 'RK4'];
if N==4
	wheelNames = {'FL','RL','RR','FR'};   % README C5
else
	wheelNames = {'Front','Rear'};
end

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
if flag_check_inputs
	if ~isnumeric(initialStates) || ~isrow(initialStates) || ~any(numel(initialStates)==[6, 6 + N])
		error([callerName ':initialStates'], 'initialStates must be 1 x %d [U V r %s X Y Phi] or 1 x 6 [U V r X Y Phi].', 6 + N, strjoin(strcat('omega', wheelNames), ' '));
	end
	if ~isnumeric(deltaT) || ~isscalar(deltaT) || deltaT <= 0
		error([callerName ':deltaT'], 'deltaT must be one positive number (s).');
	end
	if ~isnumeric(timeInterval) || ~isequal(size(timeInterval),[1 2]) || timeInterval(2) <= timeInterval(1)
		error([callerName ':timeInterval'], 'timeInterval must be [startTime endTime], end after start.');
	end
	if ~isnumeric(inputsVsTime) || ~any(size(inputsVsTime,2)==[3, 2 + N]) || size(inputsVsTime,1) < 2
		error([callerName ':inputsVsTime'], 'inputsVsTime must be M x 3 [t steer totalTorque] or M x %d [t steer %s], M >= 2.', 2 + N, strjoin(strcat('torque', wheelNames), ' '));
	end
	if ~isstruct(vehicleParameters)
		error([callerName ':vehicleParameters'], 'vehicleParameters must be a structure.');
	end
	if initialStates(1) <= options.StopSpeed && isempty(options.TireSlipStates)
		error([callerName ':tooSlow'], 'The starting speed U (%.2f m/s) must be above StopSpeed (%.2f m/s).', initialStates(1), options.StopSpeed);
	end
	if ~isempty(options.SteeringController) && (~isstruct(options.SteeringController) || ...
			~all(isfield(options.SteeringController, {'Type','ReferencePath','Parameters'})))
		error([callerName ':steeringController'], 'SteeringController must be [] or a structure with fields Type, ReferencePath and Parameters.');
	end
	if ~isempty(options.TorqueController)
		if ~isstruct(options.TorqueController) || ~all(isfield(options.TorqueController, {'Function','Parameters'}))
			error([callerName ':torqueController'], 'TorqueController must be [] or a structure with fields Function and Parameters.');
		end
		if size(inputsVsTime,2) ~= 3
			error([callerName ':torqueControllerInputs'], 'TorqueController gives one total torque, so inputsVsTime must be M x 3 [t steer totalTorque].');
		end
	end
	if ~isempty(options.SteeringSubsystem) && (~isstruct(options.SteeringSubsystem) || ...
			~all(isfield(options.SteeringSubsystem, {'Function','Parameters'})))
		error([callerName ':steeringSubsystem'], 'SteeringSubsystem must be [] or a structure with fields Function and Parameters.');
	end
	if ~isempty(options.BrakeSubsystem) && (~isstruct(options.BrakeSubsystem) || ...
			~all(isfield(options.BrakeSubsystem, {'Function','Parameters'})))
		error([callerName ':brakeSubsystem'], 'BrakeSubsystem must be [] or a structure with fields Function and Parameters.');
	end
	if ~isempty(options.RoadSurface)
		% A full check of the road, once, before the loop runs it in fast mode
		fcn_VD_roadSurface(options.RoadSurface, initialStates(end-2:end-1));
	end
	if ~isempty(options.StiffnessReferenceFriction) && (~isnumeric(options.StiffnessReferenceFriction) || ...
			~isscalar(options.StiffnessReferenceFriction) || ~(options.StiffnessReferenceFriction > 0))
		error([callerName ':stiffnessReferenceFriction'], 'StiffnessReferenceFriction must be [] or one positive number (the mu Ca was measured on).');
	end
	if ~any(string(options.InputSampling) == ["held","stage"])
		error([callerName ':inputSampling'], 'InputSampling must be "held" or "stage".');
	end
end

% Checked in fast mode too: a wrong name would give no load transfer without
% a word (B021)
if ~(ischar(options.LoadTransfer) || isstring(options.LoadTransfer)) || ~any(strcmpi(options.LoadTransfer, {'both','longitudinal','none','default'}))
	error([callerName ':loadTransfer'], 'LoadTransfer must be "both" (dt7dof only), "longitudinal" or "none".');
end
if N==2 && strcmpi(options.LoadTransfer, 'both')
	error([callerName ':loadTransfer'], 'A single-track car has no left and right, so LoadTransfer cannot be "both": use "longitudinal" or "none".');
end

% Checked in fast mode too: these would give wrong answers without a word
if ~isempty(options.TireSlipStates) && (~isempty(options.TireRelaxationLength) || options.TirePeakOverSliding ~= 1 || ~isempty(options.BrakeSubsystem))
	error([callerName ':tireSlipStates'], 'TireSlipStates does not work with TireRelaxationLength (it has its own), TirePeakOverSliding or BrakeSubsystem.');
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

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
% The brush-model parameters
if isfield(vehicleParameters,'Ca') && isfield(vehicleParameters,'m')
	vehicle = vehicleParameters;
	if flag_check_inputs && ~any(numel(vehicle.Ca)==[1 N])
		error([callerName ':vehicleParameters'], 'This brush-model structure is for the other model; make it with fcn_VD_brushModelParameters(..., Model="%s").', modelName);
	end
else
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model=modelName, FigNum=-1);
end
g = 9.81;
wheelLayout = fcn_VD_wheelsLayout(N, vehicle, FigNum=-1);   % where each wheel is
isFront = wheelLayout.IsFront;
wheelStates = 4:3+N;       % where the wheel speeds are among the states
indexX = 4 + N; indexY = 5 + N; indexPhi = 6 + N;
relaxedStates = 7+N:6+2*N; % the relaxed lateral forces, if any
rollingRadius = vehicle.Re(:).*ones(N,1);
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
staticLoads = wheelLayout.LoadShare.*(isFront*vehicle.b + ~isFront*vehicle.a)*vehicle.m*g/vehicle.L;   % N
frictionSolved = [];
% Slip as a state (optional, W202): two more states per tire, its stretch
% along and across the wheel; and the natural frequencies that set the step
flagSlipStates = ~isempty(options.TireSlipStates);
if flagSlipStates
	vehicle.TireSlipStates = fcn_VD_tireSlipStates(options.TireSlipStates, vehicle, staticLoads);
	vehicle.TireSlipStates.Locked = false(N,1);
	vehicle.TireSlipStates.SpinDirection = zeros(N,1);
	slipStates = 7+N:6+3*N;    % where they are among the states
end
% A grade that changes along a road (optional, W115): looked up each step
flagGradeAlongRoad = isstruct(options.Grade);
if flagGradeAlongRoad
	gradeRoad = options.Grade;
	gradeRoad.Stations = [0; cumsum(sqrt(sum(diff(gradeRoad.ReferencePath).^2, 2)))];
	roadProperties = struct('grade', 0, 'bank_angle', options.BankAngle);
else
	roadProperties = struct('grade', options.Grade, 'bank_angle', options.BankAngle);
end
mu = options.FrictionCoefficient(:).*ones(N,1);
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
	wheelTorqueAtTimes = interp1(inputsVsTime(:,1), inputsVsTime(:,3:2+N), simulationTimes, 'linear', 0);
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
	wheelSlipHistory = nan(Ntimes, N);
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
	torqueCommandHistory = nan(Ntimes, N);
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
% frame (ISO: x forward, y left)
flagRoadSurface = ~isempty(options.RoadSurface);
if flagRoadSurface
	wheelOffsetsBody = [wheelLayout.X wheelLayout.Y];
	frictionHistory = nan(Ntimes, N);
end

% Cornering stiffness that follows the friction (optional): Ca as measured,
% per wheel, kept to scale from each step
flagScaleStiffness = ~isempty(options.StiffnessReferenceFriction);
if flagScaleStiffness
	measuredCorneringStiffness = vehicle.Ca(:).*ones(N,1);
	stiffnessHistory = nan(Ntimes, N);
end

stateTrajectory = nan(Ntimes, 6 + N);
inputsUsed = nan(Ntimes, 1 + N);
accelerationHistory = nan(Ntimes, 2);
tireForceHistory = nan(Ntimes, 2*N);   % [Fx of each wheel, Fy of each wheel], wheel frame
steadyForceHistory = nan(Ntimes, N);   % the tire model's Fy, before any lag
if flagSlipStates
	slipStateHistory = nan(Ntimes, 2*N);
end
delayedAcceleration = [0; 0];
maxSubstepsUsed = 0;
flagStopped = false;
stopTime = NaN;
endReason = "end of time";
lastRow = Ntimes;

for ith_time = 1:Ntimes
	stateTrajectory(ith_time,:) = currentStates(1:6+N)';

	% What the driver controllers see: the vehicle now
	if flagClosedLoop || flagTorqueController
		vehicleState = struct('U', currentStates(1), 'V', currentStates(2), 'r', currentStates(3), ...
			'X', currentStates(indexX), 'Y', currentStates(indexY), 'Phi', currentStates(indexPhi));
	end

	% Inputs for this step: split one total torque by the current loads,
	% each axle's share evenly between its wheels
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
		thisInput = [steeringAtTimes(ith_time), fcn_INTERNAL_splitTorque(totalTorque, frontShare, wheelLayout)];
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
		heading = currentStates(indexPhi);
		rotation = [cos(heading) -sin(heading); sin(heading) cos(heading)];
		wheelPositionsXY = currentStates(indexX:indexY)' + wheelOffsetsBody*rotation';
		[~, ~, mu] = fcn_VD_roadSurface(options.RoadSurface, wheelPositionsXY, FigNum=-1);
		frictionHistory(ith_time,:) = mu';
	end

	% The grade under the CG, held for this step (W115)
	if flagGradeAlongRoad
		roadProperties.grade = fcn_INTERNAL_gradeAt(currentStates(indexX:indexY)', gradeRoad);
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
		[~, ~, ~, steadyForceNow] = fcn_VD_brushVehicleDerivatives(currentStates, thisInput, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
		currentStates = [currentStates; steadyForceNow]; %#ok<AGROW>
	end

	% The tires' stretches start where steady rolling would hold them
	if flagSlipStates && ith_time==1
		currentStates = [currentStates; fcn_INTERNAL_startingStretches(currentStates, thisInput, vehicle, mu.*staticLoads, wheelLayout)]; %#ok<AGROW>
	end

	% The acceleration at the start of this step: recorded, and used as the
	% load-transfer memory for the NEXT step (as the old model did)
	[~, accelerationNow, tireForceNow, steadyForceNow, wheelSlipNow] = fcn_VD_brushVehicleDerivatives(currentStates, thisInput, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
	accelerationHistory(ith_time,:) = accelerationNow(1:2)';
	tireForceHistory(ith_time,:) = [tireForceNow(:,1)' tireForceNow(:,2)'];
	steadyForceHistory(ith_time,:) = steadyForceNow';
	if flagRecordSlips
		wheelSlipHistory(ith_time,:) = wheelSlipNow';
	end
	if flagSlipStates
		slipStateHistory(ith_time,:) = currentStates(slipStates)';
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
	if currentStates(1) < options.StopSpeed && ~flagSlipStates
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
	elseif flagSlipStates
		% So many steps in each period of the fastest natural frequency, which
		% does not depend on the speed
		Nsubsteps = max(ceil(thisDeltaT/vehicle.TireSlipStates.LongestStep - 1E-9), 1);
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
		torqueSum = zeros(N, 1);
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
			inputStart = fcn_INTERNAL_stageInput(substepStart, thisInput, inputsVsTime, frontShare, flagClosedLoop || flagSteeringSubsystem, flagTorqueController, wheelLayout);
			inputMiddle = fcn_INTERNAL_stageInput(substepStart + subDeltaT/2, thisInput, inputsVsTime, frontShare, flagClosedLoop || flagSteeringSubsystem, flagTorqueController, wheelLayout);
			inputEnd = fcn_INTERNAL_stageInput(substepStart + subDeltaT, thisInput, inputsVsTime, frontShare, flagClosedLoop || flagSteeringSubsystem, flagTorqueController, wheelLayout);
		end
		% The anti-lock brakes: at each of their samples, the torques asked
		% for and the slips now give the torques to hold until the next one
		if flagBrakeSubsystem
			if ~flagStageInputs
				inputStart = thisInput;
			end
			if mod(ith_substep - 1, substepsPerSample) == 0
				[~, ~, ~, ~, wheelSlipNow] = fcn_VD_brushVehicleDerivatives(currentStates, inputStart, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
				[torquesHeld, brakeSubsystemStates] = feval(brakeSubsystem.Function, inputStart(2:end)', wheelSlipNow, currentStates(1), ...
					brakeSubsystemStates, brakeSubsystem.Parameters, thisDeltaT/samplesPerStep, 'FigNum', -1);
				torqueSum = torqueSum + torquesHeld;
			end
			inputStart(2:end) = torquesHeld'; inputMiddle(2:end) = torquesHeld'; inputEnd(2:end) = torquesHeld';
		end
		if flagRelaxation
			% (the lagged lateral forces go on from their capped values)
			[k1, ~, groundForce] = fcn_VD_brushVehicleDerivatives(currentStates,                  inputStart,  vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
			currentStates(relaxedStates) = groundForce(:,2);
		elseif flagSlipStates
			[k1, vehicle.TireSlipStates] = fcn_INTERNAL_firstSlopeWithBrakes(currentStates, inputStart, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout);
		else
			k1 = fcn_VD_brushVehicleDerivatives(currentStates,                  inputStart,  vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
		end
		k2 = fcn_VD_brushVehicleDerivatives(currentStates + (subDeltaT/2)*k1, inputMiddle, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
		k3 = fcn_VD_brushVehicleDerivatives(currentStates + (subDeltaT/2)*k2, inputMiddle, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
		k4 = fcn_VD_brushVehicleDerivatives(currentStates + subDeltaT*k3,     inputEnd,    vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
		currentStates = currentStates + (subDeltaT/6)*(k1 + 2*k2 + 2*k3 + k4);
		% A braked wheel locks; it does not spin backward
		if flagSlipStates
			% (the brake stops it from either side; without a brake it may turn
			% backward)
			spinBefore = vehicle.TireSlipStates.SpinDirection;
			stoppedByBrake = inputStart(2:end)' < 0 & spinBefore.*currentStates(wheelStates) < 0;
			currentStates(wheelStates(stoppedByBrake)) = 0;
		else
			currentStates(wheelStates) = max(currentStates(wheelStates), 0);
		end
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
namedStates = fcn_VD_statesToStruct(stateTrajectory, modelName, FigNum=-1);   % the states by name
pathSteps = sqrt(sum(diff([namedStates.X namedStates.Y]).^2, 2));
if flagSlipStates
	% The run goes on after the car stops: it stopped if it is at rest at the
	% end, and then when it last moved faster than 1 cm/s
	lastMoving = max([0; find(hypot(namedStates.U, namedStates.V) > 0.01, 1, 'last')]);
	flagStopped = lastMoving < lastRow;
	if flagStopped
		stopTime = t(lastMoving + 1);
		pathSteps = pathSteps(1:lastMoving);
	end
end
if flagStopped
	stopDistance = sum(pathSteps);
else
	stopDistance = NaN;
end

results = struct( ...
	'Acceleration', accelerationHistory, ...
	'TireForcesLongitudinal', tireForceHistory(:,1:N), ...
	'TireForcesLateral', tireForceHistory(:,N+1:2*N), ...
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
if flagSlipStates
	results.TireStretchLongitudinal = slipStateHistory(1:lastRow,1:N);
	results.TireStretchLateral = slipStateHistory(1:lastRow,N+1:2*N);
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
	modelTitles = {'5-DOF single-track', '7-DOF double-track'};
	title(tiles, sprintf('%s: %s model with brush tires', strrep(callerName, '_', '\_'), modelTitles{N/2}));
	axesPath = nexttile(tiles, 1, [1 2]);
	plot(axesPath, namedStates.X, namedStates.Y, 'b-', 'LineWidth', 2);
	grid(axesPath,'on'); axis(axesPath,'equal');
	xlabel(axesPath,'Global X position (m)'); ylabel(axesPath,'Global Y position (m)');
	title(axesPath,'Path of the CG');
	axesSpeed = nexttile(tiles, 3);
	wheelSpeeds = stateTrajectory(:,wheelStates).*rollingRadius';
	plot(axesSpeed, t, namedStates.U, 'k-', 'LineWidth', 2);
	hold(axesSpeed,'on');
	plot(axesSpeed, t, wheelSpeeds, 'LineWidth', 1);
	grid(axesSpeed,'on'); xlabel(axesSpeed,'Time (s)'); ylabel(axesSpeed,'Speed (m/s)');
	legend(axesSpeed, [{'Vehicle U'}, strcat(wheelNames, ' R\omega')], 'Location','best');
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
function stageInput = fcn_INTERNAL_stageInput(time, heldInput, inputsVsTime, frontShare, flagClosedLoop, flagTorqueController, wheelLayout)
% The inputs [steering, each wheel's torque] at one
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
		stageInput(2:end) = fcn_INTERNAL_splitTorque(totalTorque, frontShare, wheelLayout);
	end
else
	stageInput(2:end) = interp1(inputsVsTime(:,1), inputsVsTime(:,3:end), time, 'linear', 0);
end
end % Ends fcn_INTERNAL_stageInput

%% fcn_INTERNAL_splitTorque
function wheelTorques = fcn_INTERNAL_splitTorque(totalTorque, frontShare, wheelLayout)
% One total torque split to the wheels: frontShare of it to the front axle,
% the rest to the rear, each axle's share evenly between its wheels
axleShare = frontShare*wheelLayout.IsFront + (1 - frontShare)*~wheelLayout.IsFront;
wheelTorques = (wheelLayout.LoadShare.*axleShare)'*totalTorque;
end % Ends fcn_INTERNAL_splitTorque

%% fcn_INTERNAL_startingStretches
function stretches = fcn_INTERNAL_startingStretches(states, input, vehicle, frictionForce, wheelLayout)
% The tires' stretches at the start (TireSlipStates): those of steady
% rolling or sliding at the starting speeds, and none for a wheel at rest
steeringAngle = input(1)*wheelLayout.Front;
N = numel(wheelLayout.X);
velocityX = states(1) - wheelLayout.Y*states(3);
velocityY = states(2) + wheelLayout.X*states(3);
forwardSpeed = velocityX.*cos(steeringAngle) + velocityY.*sin(steeringAngle);
sidewaysSpeed = velocityY.*cos(steeringAngle) - velocityX.*sin(steeringAngle);
treadSpeed = vehicle.Re(:).*states(4:3+N);
slidingSpeed = treadSpeed - forwardSpeed;
relaxingSpeed = max(abs(treadSpeed), hypot(vehicle.Cx(:).*slidingSpeed, vehicle.Ca(:).*sidewaysSpeed)./max(3*frictionForce, 1));
isMoving = relaxingSpeed > 0.01;   % m/s
stretches = [isMoving.*slidingSpeed./max(relaxingSpeed, 0.01); isMoving.*sidewaysSpeed./max(relaxingSpeed, 0.01)];
end % Ends fcn_INTERNAL_startingStretches

%% fcn_INTERNAL_firstSlopeWithBrakes
function [k1, slipSettings] = fcn_INTERNAL_firstSlopeWithBrakes(states, input, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout)
% The first Runge-Kutta slope with TireSlipStates, after finding which wheels
% the brakes hold: a wheel that stands stays locked until the road turns it
% with more than the brake's torque. The answer is held for the substep
N = numel(wheelLayout.X);
omega = states(4:3+N);
wheelTorque = reshape(input(2:end), N, 1);
slipSettings = vehicle.TireSlipStates;
vehicle.TireSlipStates.SpinDirection = sign(omega);
[k1, ~, tireForce] = fcn_VD_brushVehicleDerivatives(states, input, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
isStanding = omega == 0 & wheelTorque < 0;
slipSettings.Locked = isStanding & abs(vehicle.Re(:).*tireForce(:,1)) <= -wheelTorque;
slipSettings.SpinDirection = sign(omega);
slipSettings.SpinDirection(isStanding) = -sign(tireForce(isStanding,1));
if ~isequal(slipSettings, vehicle.TireSlipStates)
	vehicle.TireSlipStates = slipSettings;
	k1 = fcn_VD_brushVehicleDerivatives(states, input, vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, wheelLayout, -1);
end
end % Ends fcn_INTERNAL_firstSlopeWithBrakes
