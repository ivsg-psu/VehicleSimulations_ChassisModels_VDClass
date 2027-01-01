function [totalTorque, controllerStates, controllerOutputs] = fcn_VD_controllerDriverSpeedProportionalIntegral(vehicleState, controllerStates, parameters, deltaT, options)
%% fcn_VD_controllerDriverSpeedProportionalIntegral
% Speed keeping by FEEDBACK with no steady error: a proportional-integral
% (PI) controller on the forward speed U. Each time step it asks for a
% total wheel torque
%
%      totalWheelTorque = ProportionalGain * (TargetSpeed - U)
%                       + IntegralGain * (the sum of past speed errors x time)
%
% with the same limits as the P controller (drive power, brake torque).
% The P controller alone (fcn_VD_controllerDriverSpeedProportional) settles
% a little below the target, because it needs a speed error to make the
% steady torque that holds off drag and rolling resistance. The integral
% term builds up that torque by itself, so the error goes to zero.
%
% The law and the limits are not copied here: this function calls the P
% controller with the target moved by IntegralGain/ProportionalGain x
% (the integral), which gives exactly the torque above, limited the same
% way. The integral is the controller's one state, carried from step to
% step by the chassis model (controllerStates).
%
% Anti-windup: while a limit cuts the torque (full drive or full brake),
% the integral stops growing in the direction that pushes further into
% that limit. Otherwise a long climb at full power would pile up an
% integral that then overshoots the target for a long time.
%
% This is a driver controller (D082, D083). A chassis model calls it once
% per time step through its TorqueController option (fcn_VD_dt7dofRK4,
% fcn_VD_st5dofRK4).
%
% FORMAT:
%
%      [totalTorque, controllerStates, controllerOutputs] = ...
%          fcn_VD_controllerDriverSpeedProportionalIntegral(vehicleState, ...
%          controllerStates, parameters, deltaT, (FigNum=...))
%
%      parameters = fcn_VD_controllerDriverSpeedProportionalIntegral( ...
%          "defaults", vehicleParameters, (TimeConstant=...), ...
%          (IntegralTime=...), (MaxBrakeDeceleration=...))
%
% INPUTS:
%
%      vehicleState: a structure with the forward speed U, in m/s (other
%      fields are allowed and not used). Or the word "defaults" (below).
%
%      controllerStates: the integral of the speed error so far, in m (m/s
%      x s); [] at the start, which means 0.
%
%      parameters: the P controller's structure (TargetSpeed,
%      ProportionalGain, MaxDrivePower, RollingRadius, MaxDriveTorque,
%      MaxBrakeTorque; see fcn_VD_controllerDriverSpeedProportional) plus
%          IntegralGain : N-m of total wheel torque per m of integrated
%                         speed error (0 gives the P controller)
%
%      deltaT: the time step, in s: how much time each step adds to the
%      integral.
%
%      THE "defaults" CALL: the P controller's defaults (gain
%      m * Re / TimeConstant, limits from the vehicle; TargetSpeed NaN)
%      plus IntegralGain = ProportionalGain / IntegralTime. Optional
%      inputs (Name=Value):
%          TimeConstant: s, default 2 (as the P controller)
%          IntegralTime: s, default 4 x TimeConstant. Why 4: for a vehicle
%              whose speed changes by torque / (m x Re), the PI loop's
%              damping ratio is 0.5 x sqrt(IntegralTime / TimeConstant), so
%              4 x TimeConstant gives 1: two equal poles, the fastest
%              settling without oscillation. A step in the target still
%              overshoots, by at most e^-2 = 13.5% of the step, because
%              the integral collected on the way up must be paid back
%              (the PI law adds a zero to the loop). Measured in dt7dof,
%              20 to 25 m/s: 0.40 m/s (8%; drag helps). A longer
%              IntegralTime overshoots less and removes the steady error
%              more slowly; a shorter one is faster and oscillates.
%          MaxBrakeDeceleration: in g, default 1.0 (as the P controller)
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the torque asked for against speed,
%      for this integral. If -1, skips input checks and plotting (fast
%      mode, as a chassis model calls it). Default [].
%
% OUTPUTS:
%
%      totalTorque: total wheel torque for this step, N-m (positive
%      drives, negative brakes).
%
%      controllerStates: the integral after this step, in m.
%
%      controllerOutputs: structure with SpeedError (m/s), IntegralTorque
%      (N-m, the integral term before the limits), UnlimitedTorque (N-m,
%      both terms before the limits), FlagLimited (true if a limit cut it)
%      and FlagIntegralHeld (true if anti-windup held the integral).
%
% DEPENDENCIES:
%
%      fcn_VD_controllerDriverSpeedProportional
%
% EXAMPLES:
%
%      parameters = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", vehicleParameters);
%      parameters.TargetSpeed = 25;
%      speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportionalIntegral, ...
%          'Parameters', parameters);
%      states = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 20], [0 0 0; 20 0 0], ...
%          vehicleParameters, TorqueController=speedController, FigNum=-1);
%
%     See the script: script_test_fcn_VD_controllerDriverSpeedProportionalIntegral
%     for a full test suite.
%
% This function was written on 2026_12_08 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedProportionalIntegral
%   % * First write (W063, D082, D083): the P controller's TO-DO, an
%   %   integral state that removes its steady speed error
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedProportionalIntegral
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (none)

arguments
	vehicleState
	controllerStates = []
	parameters = []
	deltaT = []
	options.TimeConstant = 2
	options.IntegralTime = []
	options.MaxBrakeDeceleration = 1.0
	options.FigNum = []
end

%% The "defaults" call: the P controller's defaults plus the integral gain
if (ischar(vehicleState) || isstring(vehicleState)) && strcmpi(string(vehicleState), "defaults")
	integralTime = options.IntegralTime;
	if isempty(integralTime)
		integralTime = 4*options.TimeConstant;   % critically damped (see the header)
	end
	totalTorque = fcn_VD_controllerDriverSpeedProportional("defaults", controllerStates, ...
		TimeConstant=options.TimeConstant, MaxBrakeDeceleration=options.MaxBrakeDeceleration);
	totalTorque.IntegralGain = totalTorque.ProportionalGain/integralTime;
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
		error('fcn_VD_controllerDriverSpeedProportionalIntegral:vehicleState', ...
			'vehicleState must be a structure with the forward speed U (m/s), or the word "defaults".');
	end
	requiredFields = {'TargetSpeed','ProportionalGain','IntegralGain','MaxDrivePower','RollingRadius','MaxDriveTorque','MaxBrakeTorque'};
	if ~isstruct(parameters) || ~all(isfield(parameters, requiredFields))
		error('fcn_VD_controllerDriverSpeedProportionalIntegral:parameters', ...
			'parameters must be a structure with fields %s (the "defaults" call makes one).', strjoin(requiredFields, ', '));
	end
	if parameters.IntegralGain < 0 || (parameters.IntegralGain > 0 && parameters.ProportionalGain <= 0)
		error('fcn_VD_controllerDriverSpeedProportionalIntegral:gains', ...
			'IntegralGain must be 0 or more, and ProportionalGain above 0 when IntegralGain is used.');
	end
	if ~isempty(controllerStates) && ~(isnumeric(controllerStates) && isscalar(controllerStates) && isfinite(controllerStates))
		error('fcn_VD_controllerDriverSpeedProportionalIntegral:states', ...
			'controllerStates must be [] or one finite number (the integral of the speed error).');
	end
	if ~(isnumeric(deltaT) && isscalar(deltaT) && deltaT > 0)
		error('fcn_VD_controllerDriverSpeedProportionalIntegral:deltaT', 'deltaT must be one number above 0, in s.');
	end
end
% Checked every time, also in fast mode: a target left unset would give
% NaN torque, and the simulation would go on with it silently
if isnan(parameters.TargetSpeed)
	error('fcn_VD_controllerDriverSpeedProportionalIntegral:noTarget', ...
		'parameters.TargetSpeed is not set (the "defaults" call leaves it NaN).');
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
speedIntegral = 0;   % [] at the start means no error summed yet
if ~isempty(controllerStates)
	speedIntegral = controllerStates;
end
[totalTorque, controllerOutputs] = fcn_INTERNAL_law(vehicleState.U, speedIntegral, parameters);

% The integral for the next step: add this step's error, unless a limit
% is cutting the torque and this error would push further into it
pushesIntoLimit = controllerOutputs.FlagLimited && ...
	sign(controllerOutputs.SpeedError) == sign(controllerOutputs.UnlimitedTorque - totalTorque);
controllerOutputs.FlagIntegralHeld = pushesIntoLimit;
if pushesIntoLimit
	controllerStates = speedIntegral;
else
	controllerStates = speedIntegral + controllerOutputs.SpeedError*deltaT;
end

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
		torques(ith_speed) = fcn_INTERNAL_law(speeds(ith_speed), speedIntegral, parameters);
	end
	plot(axesHandle, speeds, torques, 'b-', 'LineWidth', 2);
	plot(axesHandle, vehicleState.U, totalTorque, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
	xline(axesHandle, parameters.TargetSpeed, 'k--');
	yline(axesHandle, controllerOutputs.IntegralTorque, 'm:', 'LineWidth', 1.5);
	xlabel(axesHandle, 'Forward speed U (m/s)');
	ylabel(axesHandle, 'Total wheel torque (N-m)');
	title(axesHandle, sprintf('fcn\\_VD\\_controllerDriverSpeedProportionalIntegral: target %.1f m/s, integral %.3f m', ...
		parameters.TargetSpeed, speedIntegral));
	legend(axesHandle, {'torque asked for at each speed, this integral', 'this call', 'target speed', ...
		'integral term (torque at the target)'}, 'Location', 'best');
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
function [totalTorque, controllerOutputs] = fcn_INTERNAL_law(forwardSpeed, speedIntegral, parameters)
% The PI law through the P controller: Kp*(target + Ki/Kp*integral - U)
% = Kp*(target - U) + Ki*integral, with the P controller's limits
integralTorque = parameters.IntegralGain*speedIntegral;
shiftedParameters = parameters;
if parameters.IntegralGain > 0
	shiftedParameters.TargetSpeed = parameters.TargetSpeed + integralTorque/parameters.ProportionalGain;
end
[totalTorque, ~, controllerOutputs] = fcn_VD_controllerDriverSpeedProportional(struct('U', forwardSpeed), [], ...
	shiftedParameters, [], FigNum=-1);
% Report the real speed error, not the shifted one
controllerOutputs.SpeedError = parameters.TargetSpeed - forwardSpeed;
controllerOutputs.IntegralTorque = integralTorque;
end % Ends fcn_INTERNAL_law
