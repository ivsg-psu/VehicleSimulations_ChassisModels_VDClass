function [totalTorque, controllerStates, controllerOutputs] = fcn_VD_controllerDriverSpeedProportional(vehicleState, controllerStates, parameters, deltaT, options)
%% fcn_VD_controllerDriverSpeedProportional
% Speed keeping by FEEDBACK: a proportional (P) controller on the forward
% speed. Each time step it looks at the vehicle's speed U and asks for a
% total wheel torque in proportion to the speed error:
%
%      totalWheelTorque = ProportionalGain * (TargetSpeed - U)
%
% limited to what the vehicle can do: no more drive torque than the
% engine's peak power can give at this speed (power = torque * wheel speed,
% so torque <= MaxDrivePower * RollingRadius / U), and no more brake torque
% than MaxBrakeTorque. A P controller alone leaves a small steady speed
% error wherever a steady torque is needed (to hold off drag, say): the
% error is that torque divided by the gain.
%
% This is a driver controller (D082, D083). A chassis model calls it once
% per time step through its TorqueController option (fcn_VD_dt7dofRK4,
% fcn_VD_st5dofRK4), and the model splits the total torque between the
% wheels as it does for an open-loop torque. The law is the one of the
% older fcn_VD_dt7dofVelocityController, but its limits come from the
% vehicle's parameters instead of being fixed numbers, and the model's own
% drive split decides which wheels drive.
%
% FORMAT:
%
%      [totalTorque, controllerStates, controllerOutputs] = ...
%          fcn_VD_controllerDriverSpeedProportional(vehicleState, ...
%          controllerStates, parameters, deltaT, (FigNum=...))
%
%      parameters = fcn_VD_controllerDriverSpeedProportional("defaults", ...
%          vehicleParameters, (TimeConstant=...), ...
%          (MaxBrakeDeceleration=...))
%
% INPUTS:
%
%      vehicleState: a structure with the forward speed U, in m/s (other
%      fields, such as V, r, X, Y, Phi, are allowed and not used). Or the
%      word "defaults" (see below).
%
%      controllerStates: [] (this controller has no memory); passed
%      through, so every driver controller has the same inputs and outputs.
%
%      parameters: a structure with
%          TargetSpeed      : the speed to keep, m/s (must be set)
%          ProportionalGain : N-m of total wheel torque per m/s of error
%          MaxDrivePower    : W, the most power the wheels can be driven
%                             with
%          RollingRadius    : m, to turn power into wheel torque
%          MaxDriveTorque   : N-m, a cap on drive torque at any speed (Inf
%                             for none)
%          MaxBrakeTorque   : N-m, the most total brake torque (a positive
%                             number)
%      The "defaults" call fills every field but TargetSpeed from the
%      vehicle.
%
%      deltaT: the time step, in s (not used by a P controller; passed so
%      every driver controller has the same inputs).
%
%      THE "defaults" CALL: fcn_VD_controllerDriverSpeedProportional(
%      "defaults", vehicleParameters) gives parameters from the standard
%      vehicle structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat):
%          ProportionalGain = m * Re / TimeConstant, so that, while no
%              limit is reached, a speed error dies away with that time
%              constant (dU/dt = error / TimeConstant)
%          MaxDrivePower    = EnginePeakHorsepower * 745.7 W/hp
%          RollingRadius    = Re, the brush-model rolling radius
%          MaxDriveTorque   = Inf (at low speed the tires' grip is the
%                             limit, and the chassis model has that)
%          MaxBrakeTorque   = MaxBrakeDeceleration * m * g * Re
%          TargetSpeed      = NaN (set it before use)
%      with these optional inputs (Name=Value):
%          TimeConstant: s, default 2
%          MaxBrakeDeceleration: in g, default 1.0 (an estimate: brakes
%              are usually sized to lock the wheels on a dry road)
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the controller's torque against
%      speed for these parameters. If -1, skips input checks and plotting
%      (fast mode, as a chassis model calls it). Default [].
%
% OUTPUTS:
%
%      totalTorque: total wheel torque for this step, N-m (positive
%      drives, negative brakes).
%
%      controllerStates: [] (passed through).
%
%      controllerOutputs: structure with SpeedError (m/s), UnlimitedTorque
%      (N-m, before the limits) and FlagLimited (true if a limit cut it).
%
% DEPENDENCIES:
%
%      fcn_VD_brushModelParameters (only for the "defaults" call)
%
% EXAMPLES:
%
%      parameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
%      parameters.TargetSpeed = 25;
%      speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', parameters);
%      times = (0:0.01:10)';
%      states = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 10], ...
%          [times zeros(size(times)) zeros(size(times))], vehicleParameters, ...
%          TorqueController=speedController, FigNum=-1);
%
%     See the script: script_test_fcn_VD_controllerDriverSpeedProportional
%     for a full test suite.
%
% This function was written on 2026_12_08 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedProportional
%   % * First write (W058, D082, D083): the P law of
%   %   fcn_VD_dt7dofVelocityController (Satya Prasad, 2021), with limits
%   %   from the vehicle parameters instead of fixed 200/400 N-m per rear
%   %   wheel (those were set low on purpose for an icy-highway project).
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedProportional
%   % * TO-DO done (W063): the PI version is
%   %   fcn_VD_controllerDriverSpeedProportionalIntegral, which removes the
%   %   steady speed error; this function is unchanged.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedProportional
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	vehicleState
	controllerStates = []
	parameters = []
	deltaT = []
	options.TimeConstant = 2
	options.MaxBrakeDeceleration = 1.0
	options.FigNum = []
end

%% The "defaults" call: parameters from the vehicle
if (ischar(vehicleState) || isstring(vehicleState)) && strcmpi(string(vehicleState), "defaults")
	totalTorque = fcn_INTERNAL_defaults(controllerStates, options.TimeConstant, options.MaxBrakeDeceleration);
	controllerStates = [];
	controllerOutputs = struct();
	return;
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
	if ~isstruct(vehicleState) || ~isfield(vehicleState, 'U')
		error('fcn_VD_controllerDriverSpeedProportional:vehicleState', 'vehicleState must be a structure with the forward speed U (m/s), or the word "defaults".');
	end
	requiredFields = {'TargetSpeed','ProportionalGain','MaxDrivePower','RollingRadius','MaxDriveTorque','MaxBrakeTorque'};
	if ~isstruct(parameters) || ~all(isfield(parameters, requiredFields))
		error('fcn_VD_controllerDriverSpeedProportional:parameters', 'parameters must be a structure with fields %s (the "defaults" call makes one).', strjoin(requiredFields, ', '));
	end
	if parameters.MaxBrakeTorque < 0 || parameters.MaxDrivePower < 0 || parameters.MaxDriveTorque < 0 || parameters.ProportionalGain < 0
		error('fcn_VD_controllerDriverSpeedProportional:negative', 'ProportionalGain, MaxDrivePower, MaxDriveTorque and MaxBrakeTorque must be 0 or more.');
	end
end
% Checked every time, also in fast mode: a target left unset would give
% NaN torque, and the simulation would go on with it silently
if isnan(parameters.TargetSpeed)
	error('fcn_VD_controllerDriverSpeedProportional:noTarget', 'parameters.TargetSpeed is not set (the "defaults" call leaves it NaN).');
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
[totalTorque, controllerOutputs] = fcn_INTERNAL_law(vehicleState.U, parameters);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	speeds = linspace(max(parameters.TargetSpeed - 10, 0.5), parameters.TargetSpeed + 10, 201)';
	torques = nan(size(speeds));
	for ith_speed = 1:numel(speeds)
		torques(ith_speed) = fcn_INTERNAL_law(speeds(ith_speed), parameters);
	end
	plot(axesHandle, speeds, torques, 'b-', 'LineWidth', 2);
	plot(axesHandle, vehicleState.U, totalTorque, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
	xline(axesHandle, parameters.TargetSpeed, 'k--');
	xlabel(axesHandle, 'Forward speed U (m/s)');
	ylabel(axesHandle, 'Total wheel torque (N-m)');
	title(axesHandle, sprintf('fcn\\_VD\\_controllerDriverSpeedProportional: target %.1f m/s, gain %.0f N-m per m/s', ...
		parameters.TargetSpeed, parameters.ProportionalGain));
	legend(axesHandle, {'torque asked for at each speed', 'this call', 'target speed'}, 'Location', 'best');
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

%% fcn_INTERNAL_law
function [totalTorque, controllerOutputs] = fcn_INTERNAL_law(forwardSpeed, parameters)
% The P law, then the limits: drive torque from the power at this speed
% (the speed is kept above 1 m/s here, so the limit stays finite), and the
% brake torque
speedError = parameters.TargetSpeed - forwardSpeed;
unlimitedTorque = parameters.ProportionalGain*speedError;
maxDrive = min(parameters.MaxDriveTorque, parameters.MaxDrivePower*parameters.RollingRadius/max(forwardSpeed, 1));
totalTorque = min(max(unlimitedTorque, -parameters.MaxBrakeTorque), maxDrive);
controllerOutputs = struct('SpeedError', speedError, 'UnlimitedTorque', unlimitedTorque, ...
	'FlagLimited', totalTorque ~= unlimitedTorque);
end % Ends fcn_INTERNAL_law

%% fcn_INTERNAL_defaults
function parameters = fcn_INTERNAL_defaults(vehicleParameters, timeConstant, maxBrakeDeceleration)
% Parameters from the standard vehicle structure (see the header)
if ~isstruct(vehicleParameters) || ~isfield(vehicleParameters, 'EnginePeakHorsepower') || isempty(vehicleParameters.EnginePeakHorsepower)
	error('fcn_VD_controllerDriverSpeedProportional:defaults', ...
		'The "defaults" call needs the standard vehicle structure with EnginePeakHorsepower filled in.');
end
g = 9.81;
wattsPerHorsepower = 745.7;
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
rollingRadius = mean(vehicle.Re(:));
parameters = struct();
parameters.TargetSpeed = NaN;
parameters.ProportionalGain = vehicle.m*rollingRadius/timeConstant;
parameters.MaxDrivePower = vehicleParameters.EnginePeakHorsepower*wattsPerHorsepower;
parameters.RollingRadius = rollingRadius;
parameters.MaxDriveTorque = Inf;
parameters.MaxBrakeTorque = maxBrakeDeceleration*vehicle.m*g*rollingRadius;
end % Ends fcn_INTERNAL_defaults
