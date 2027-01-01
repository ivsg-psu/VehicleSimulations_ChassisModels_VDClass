function [steeringAngle, controllerStates, controllerOutputs] = fcn_VD_controllerSubsystemSteeringFirstOrder(steeringCommand, controllerStates, parameters, deltaT, options)
%% fcn_VD_controllerSubsystemSteeringFirstOrder
% The steering actuator as a FIRST-ORDER SYSTEM: the road wheels do not jump
% to the angle the driver (or a driver controller) asks for, they move
% toward it, covering about 63 % of the gap in one time constant:
%
%      TimeConstant * d(angle)/dt = steeringCommand - angle
%
% The actuator's angle is a state of its own, kept in controllerStates
% between calls, so a chassis model's states stay as they are: the actuator is
% an opt-in subsystem between the driver controller and the vehicle (D082,
% D083, W010).
%
% Each call advances the actuator by one time step, deltaT, with the
% command held constant over the step, using the exact solution of the
% equation above (not a numerical step), so the answer does not depend on
% deltaT. The angle it RETURNS is the actuator's mean angle over that step
% (what the tires see on average while the chassis model takes the step),
% and controllerStates holds the angle at the step's end, for the next
% call. Optional limits: a largest steering rate (rad/s) and a largest
% angle (rad).
%
% FORMAT:
%
%      [steeringAngle, controllerStates, controllerOutputs] = ...
%          fcn_VD_controllerSubsystemSteeringFirstOrder(steeringCommand, ...
%          controllerStates, parameters, deltaT, (FigNum=...))
%
%      parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults")
%
% INPUTS:
%
%      steeringCommand: the road-wheel angle asked for in this step, in
%      rad (a scalar; positive steers left, README C2). Or the word
%      "defaults" (see below).
%
%      controllerStates: [] on the first call (the actuator then starts at
%      parameters.InitialSteeringAngle), afterwards the controllerStates
%      the last call returned: a structure with SteeringAngle, the
%      actuator's angle in rad.
%
%      parameters: a structure with
%          TimeConstant         : s, the actuator's time constant (more than 0)
%          MaxSteeringRate      : rad/s, the fastest the actuator turns the
%                                 wheels (Inf for no limit)
%          MaxSteeringAngle     : rad, the largest road-wheel angle (Inf
%                                 for no limit)
%          InitialSteeringAngle : rad, the actuator's angle before the
%                                 first call
%
%      deltaT: the time step, in s (more than 0).
%
%      THE "defaults" CALL:
%      fcn_VD_controllerSubsystemSteeringFirstOrder("defaults") gives
%          TimeConstant = 0.1 s (E: an estimate for an electric power
%              steering actuator; measured values are not in this repo yet)
%          MaxSteeringRate = Inf, MaxSteeringAngle = Inf,
%          InitialSteeringAngle = 0
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot this actuator's response to a step
%      from its current angle to steeringCommand, over five time constants.
%      If -1, skips input checks and plotting (fast mode, as a chassis
%      model calls it). Default [].
%
% OUTPUTS:
%
%      steeringAngle: the actuator's mean road-wheel angle over this step,
%      rad.
%
%      controllerStates: structure with SteeringAngle, the angle at the end
%      of this step, rad (pass it to the next call).
%
%      controllerOutputs: structure with AngleAtStart and AngleAtEnd (rad),
%      and FlagRateLimited and FlagAngleLimited (true if that limit acted).
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
%      actuatorStates = [];
%      for ith_step = 1:100
%          [angleUsed, actuatorStates] = fcn_VD_controllerSubsystemSteeringFirstOrder( ...
%              5*pi/180, actuatorStates, parameters, 0.01, FigNum=-1);
%      end
%
%     See the script: script_test_fcn_VD_controllerSubsystemSteeringFirstOrder
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerSubsystemSteeringFirstOrder
%   % * First write (W010, from VDCore's W046; names per D083): the
%   %   steering actuator as a first-order lag, an opt-in subsystem with
%   %   its own state.
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerSubsystemSteeringFirstOrder
%   % * No code change. The closed-loop solvers now call it through their
%   %   option SteeringSubsystem= (fcn_VD_st2dofClosedLoopRK4,
%   %   fcn_VD_st5dofRK4, fcn_VD_dt7dofRK4; W010, D175), so that TO-DO
%   %   item is done.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerSubsystemSteeringFirstOrder
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerSubsystemSteeringFirstOrder
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - The pure time delay (...SteeringLag) and the fine-scale actuator
%   (...Steering). Second order is built: ...SteeringSecondOrder.

arguments
	steeringCommand
	controllerStates = []
	parameters = []
	deltaT = []
	options.FigNum = []
end

%% The "defaults" call
if (ischar(steeringCommand) || isstring(steeringCommand)) && strcmpi(string(steeringCommand), "defaults")
	steeringAngle = struct('TimeConstant', 0.1, 'MaxSteeringRate', Inf, 'MaxSteeringAngle', Inf, 'InitialSteeringAngle', 0);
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
	if ~isnumeric(steeringCommand) || ~isscalar(steeringCommand) || ~isfinite(steeringCommand)
		error('fcn_VD_controllerSubsystemSteeringFirstOrder:command', 'steeringCommand must be one finite number (rad), or the word "defaults".');
	end
	requiredFields = {'TimeConstant','MaxSteeringRate','MaxSteeringAngle','InitialSteeringAngle'};
	if ~isstruct(parameters) || ~all(isfield(parameters, requiredFields))
		error('fcn_VD_controllerSubsystemSteeringFirstOrder:parameters', 'parameters must be a structure with fields %s (the "defaults" call makes one).', strjoin(requiredFields, ', '));
	end
	if ~(parameters.TimeConstant > 0) || ~(parameters.MaxSteeringRate > 0) || ~(parameters.MaxSteeringAngle > 0)
		error('fcn_VD_controllerSubsystemSteeringFirstOrder:notPositive', 'TimeConstant, MaxSteeringRate and MaxSteeringAngle must be more than 0.');
	end
	if ~isnumeric(deltaT) || ~isscalar(deltaT) || ~(deltaT > 0)
		error('fcn_VD_controllerSubsystemSteeringFirstOrder:deltaT', 'deltaT must be one number more than 0 (s).');
	end
	if ~isempty(controllerStates) && (~isstruct(controllerStates) || ~isfield(controllerStates, 'SteeringAngle'))
		error('fcn_VD_controllerSubsystemSteeringFirstOrder:states', 'controllerStates must be [] or the structure the last call returned (with SteeringAngle).');
	end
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
if isempty(controllerStates)
	angleAtStart = parameters.InitialSteeringAngle;
else
	angleAtStart = controllerStates.SteeringAngle;
end
[steeringAngle, angleAtEnd, controllerOutputs] = fcn_INTERNAL_step(steeringCommand, angleAtStart, parameters, deltaT);
controllerStates = struct('SteeringAngle', angleAtEnd);

%% Plot the results (for debugging)?
if flag_do_plots
	% The step response from this call's starting angle to the command,
	% over five time constants, at this call's time step
	numberOfSteps = max(ceil(5*parameters.TimeConstant/deltaT), 1);
	stepTimes = (0:numberOfSteps)'*deltaT;
	anglesAtSteps = zeros(numberOfSteps+1,1);
	anglesAtSteps(1) = angleAtStart;
	for ith_step = 1:numberOfSteps
		[~, anglesAtSteps(ith_step+1)] = fcn_INTERNAL_step(steeringCommand, anglesAtSteps(ith_step), parameters, deltaT);
	end
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	plot(axesHandle, stepTimes, anglesAtSteps*180/pi, 'b.-', 'LineWidth', 1.5, 'DisplayName', 'actuator angle');
	yline(axesHandle, steeringCommand*180/pi, 'k--', 'DisplayName', 'command');
	xline(axesHandle, parameters.TimeConstant, 'r:', 'DisplayName', 'one time constant');
	xlabel(axesHandle, 'Time from this call [s]');
	ylabel(axesHandle, 'Road-wheel angle [deg]');
	title(axesHandle, sprintf('fcn\\_VD\\_controllerSubsystemSteeringFirstOrder: time constant %.3g s, step %.3g s', ...
		parameters.TimeConstant, deltaT));
	legend(axesHandle, 'Location', 'best');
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

%% fcn_INTERNAL_step
function [meanAngle, angleAtEnd, stepOutputs] = fcn_INTERNAL_step(steeringCommand, angleAtStart, parameters, deltaT)
% One step of the actuator with the command held constant. The exact solution:
%   angle(t) = command + (angleAtStart - command)*exp(-t/TimeConstant)
% so at the step's end the gap has shrunk by decay = exp(-deltaT/TimeConstant),
% and its mean over the step is command + gap*(1 - decay)*TimeConstant/deltaT.
% If that turns the wheels faster than MaxSteeringRate, the step becomes a
% ramp at that rate instead (its mean is halfway). Last, both angles are
% kept within MaxSteeringAngle.
gapAtStart = angleAtStart - steeringCommand;
decay = exp(-deltaT/parameters.TimeConstant);
angleAtEnd = steeringCommand + gapAtStart*decay;
meanAngle = steeringCommand + gapAtStart*(1 - decay)*parameters.TimeConstant/deltaT;

% The rate limit
flagRateLimited = abs(angleAtEnd - angleAtStart) > parameters.MaxSteeringRate*deltaT;
if flagRateLimited
	angleAtEnd = angleAtStart + sign(angleAtEnd - angleAtStart)*parameters.MaxSteeringRate*deltaT;
	meanAngle = (angleAtStart + angleAtEnd)/2;
end

% The angle limit
flagAngleLimited = abs(angleAtEnd) > parameters.MaxSteeringAngle || abs(meanAngle) > parameters.MaxSteeringAngle;
angleAtEnd = min(max(angleAtEnd, -parameters.MaxSteeringAngle), parameters.MaxSteeringAngle);
meanAngle = min(max(meanAngle, -parameters.MaxSteeringAngle), parameters.MaxSteeringAngle);

stepOutputs = struct('AngleAtStart', angleAtStart, 'AngleAtEnd', angleAtEnd, ...
	'FlagRateLimited', flagRateLimited, 'FlagAngleLimited', flagAngleLimited);
end % Ends fcn_INTERNAL_step
