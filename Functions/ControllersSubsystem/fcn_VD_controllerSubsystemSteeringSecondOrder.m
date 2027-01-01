function [steeringAngle, controllerStates, controllerOutputs] = fcn_VD_controllerSubsystemSteeringSecondOrder(steeringCommand, controllerStates, parameters, deltaT, options)
%% fcn_VD_controllerSubsystemSteeringSecondOrder
% The steering actuator as a SECOND-ORDER position tracker: the road wheels
% are driven toward the angle the driver (or a driver controller) asks for,
% as by a motor under position control:
%
%      angle'' = wn^2 (steeringCommand - angle) - 2 zeta wn angle'
%
% with wn = 2 pi NaturalFrequency [rad/s] and zeta = DampingRatio. It is the
% transfer function wn^2/(s^2 + 2 zeta wn s + wn^2), whose steady gain is 1:
% held long enough, the wheels reach the command. With zeta = 1 (critically
% damped) they get there as fast as they can without overshoot.
%
% It has the same inputs and outputs as the first-order actuator
% (fcn_VD_controllerSubsystemSteeringFirstOrder), so either one can fill
% the closed-loop solvers' option SteeringSubsystem= (D082, D083, D175).
%
% Each call advances the actuator by one time step, deltaT, with the
% command held constant over the step, using the exact solution of the
% equation, so without limits the answer does not depend on deltaT. The
% angle it RETURNS is the mean angle over that step (what the tires see on
% average during the step); controllerStates holds the angle and its rate
% at the step's end, for the next call. Optional limits: a largest steering
% rate, the slew rate (rad/s), and a largest angle (rad).
%
% FORMAT:
%
%      [steeringAngle, controllerStates, controllerOutputs] = ...
%          fcn_VD_controllerSubsystemSteeringSecondOrder(steeringCommand, ...
%          controllerStates, parameters, deltaT, (FigNum=...))
%
%      parameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults")
%
% INPUTS:
%
%      steeringCommand: the road-wheel angle asked for in this step, in
%      rad (a scalar; positive steers left, README C2). Or the word
%      "defaults" (see below).
%
%      controllerStates: [] on the first call (the actuator then starts at
%      rest, at parameters.InitialSteeringAngle), afterwards the
%      controllerStates the last call returned: a structure with
%      SteeringAngle [rad] and SteeringRate [rad/s].
%
%      parameters: a structure with
%          NaturalFrequency     : Hz (cycles per second, not rad/s)
%          DampingRatio         : 1 is critically damped; less overshoots
%          MaxSteeringRate      : rad/s, the slew rate: the fastest the
%                                 actuator turns the wheels (Inf: no limit)
%          MaxSteeringAngle     : rad, the largest road-wheel angle (Inf:
%                                 no limit)
%          InitialSteeringAngle : rad, the angle before the first call
%
%      deltaT: the time step, in s (more than 0).
%
%      THE "defaults" CALL:
%      fcn_VD_controllerSubsystemSteeringSecondOrder("defaults") gives
%          NaturalFrequency = 3.5 Hz and DampingRatio = 1: typical of
%              steering actuators in Sean Brennan's experience
%              (2026-12-22); one of the group's test vehicles has a 7 Hz
%              actuator, which is unusual
%          MaxSteeringRate = Inf, MaxSteeringAngle = Inf,
%          InitialSteeringAngle = 0
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot this actuator's response from its
%      current state to steeringCommand, over two natural periods. If -1,
%      skips input checks and plotting (fast mode, as a chassis model calls
%      it). Default [].
%
% OUTPUTS:
%
%      steeringAngle: the mean road-wheel angle over this step, rad.
%
%      controllerStates: structure with SteeringAngle [rad] and
%      SteeringRate [rad/s] at the end of this step (pass it to the next
%      call).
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
%      parameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
%      parameters.NaturalFrequency = 7;     % Hz
%      parameters.MaxSteeringRate = 0.5;    % rad/s
%      steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', parameters);
%      % then, in a closed-loop solver: SteeringSubsystem=steeringActuator
%
%     See the script: script_test_fcn_VD_controllerSubsystemSteeringSecondOrder
%     for a full test suite.
%
% This function was written on 2026_12_22 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerSubsystemSteeringSecondOrder
%   % * First write (W010): natural frequency, damping ratio and slew rate
%   %   set by the user
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerSubsystemSteeringSecondOrder
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerSubsystemSteeringSecondOrder
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	steeringCommand
	controllerStates = []
	parameters = []
	deltaT = []
	options.FigNum = []
end

%% The "defaults" call
if (ischar(steeringCommand) || isstring(steeringCommand)) && strcmpi(string(steeringCommand), "defaults")
	steeringAngle = struct('NaturalFrequency', 3.5, 'DampingRatio', 1, 'MaxSteeringRate', Inf, ...
		'MaxSteeringAngle', Inf, 'InitialSteeringAngle', 0);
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
		error('fcn_VD_controllerSubsystemSteeringSecondOrder:command', 'steeringCommand must be one finite number (rad), or the word "defaults".');
	end
	requiredFields = {'NaturalFrequency','DampingRatio','MaxSteeringRate','MaxSteeringAngle','InitialSteeringAngle'};
	if ~isstruct(parameters) || ~all(isfield(parameters, requiredFields))
		error('fcn_VD_controllerSubsystemSteeringSecondOrder:parameters', 'parameters must be a structure with fields %s (the "defaults" call makes one).', strjoin(requiredFields, ', '));
	end
	if ~(parameters.NaturalFrequency > 0) || ~(parameters.DampingRatio > 0) || ~(parameters.MaxSteeringRate > 0) || ~(parameters.MaxSteeringAngle > 0)
		error('fcn_VD_controllerSubsystemSteeringSecondOrder:notPositive', 'NaturalFrequency, DampingRatio, MaxSteeringRate and MaxSteeringAngle must be more than 0.');
	end
	if ~isnumeric(deltaT) || ~isscalar(deltaT) || ~(deltaT > 0)
		error('fcn_VD_controllerSubsystemSteeringSecondOrder:deltaT', 'deltaT must be one number more than 0 (s).');
	end
	if ~isempty(controllerStates) && (~isstruct(controllerStates) || ~all(isfield(controllerStates, {'SteeringAngle','SteeringRate'})))
		error('fcn_VD_controllerSubsystemSteeringSecondOrder:states', 'controllerStates must be [] or the structure the last call returned (with SteeringAngle and SteeringRate).');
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
	controllerStates = struct('SteeringAngle', parameters.InitialSteeringAngle, 'SteeringRate', 0);
end
statesAtStart = controllerStates;
[steeringAngle, controllerStates, controllerOutputs] = fcn_INTERNAL_step(steeringCommand, statesAtStart, parameters, deltaT);

%% Plot the results (for debugging)?
if flag_do_plots
	numberOfSteps = max(ceil(2/parameters.NaturalFrequency/deltaT), 1);
	stepTimes = (0:numberOfSteps)'*deltaT;
	anglesAtSteps = zeros(numberOfSteps+1,1);
	anglesAtSteps(1) = statesAtStart.SteeringAngle;
	plotStates = statesAtStart;
	for ith_step = 1:numberOfSteps
		[~, plotStates] = fcn_INTERNAL_step(steeringCommand, plotStates, parameters, deltaT);
		anglesAtSteps(ith_step+1) = plotStates.SteeringAngle;
	end
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	plot(axesHandle, stepTimes, anglesAtSteps, 'b.-', 'LineWidth', 1.5, 'DisplayName', 'actuator angle');
	yline(axesHandle, steeringCommand, 'k--', 'DisplayName', 'command');
	xlabel(axesHandle, 'Time from this call [s]');
	ylabel(axesHandle, 'Road-wheel angle [rad]');
	title(axesHandle, sprintf('Second-order steering actuator: %.3g Hz, damping ratio %.3g', ...
		parameters.NaturalFrequency, parameters.DampingRatio));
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
function [meanAngle, statesAtEnd, stepOutputs] = fcn_INTERNAL_step(steeringCommand, statesAtStart, parameters, deltaT)
% One step with the command held constant. With no slew limit, one exact
% step. With one, the rate may reach its limit partway, so the step is cut
% into short pieces (at most 1/50 of a radian of the natural frequency),
% each exact unless the limit acts in it; then it is a ramp at the limit.
naturalFrequency = 2*pi*parameters.NaturalFrequency;   % rad/s
numberOfPieces = 1;
if isfinite(parameters.MaxSteeringRate)
	numberOfPieces = max(ceil(50*naturalFrequency*deltaT), 1);
end
pieceTime = deltaT/numberOfPieces;
% The exact solution over one piece, for [angle - command; rate]
transition = expm([0 1; -naturalFrequency^2, -2*parameters.DampingRatio*naturalFrequency]*pieceTime);

angle = statesAtStart.SteeringAngle;
rate = statesAtStart.SteeringRate;
angleIntegral = 0;
flagRateLimited = false;
flagAngleLimited = false;
for ith_piece = 1:numberOfPieces
	moved = transition*[angle - steeringCommand; rate];
	nextAngle = steeringCommand + moved(1);
	nextRate = moved(2);
	% The angle's integral, from the equation itself integrated over the piece
	pieceIntegral = steeringCommand*pieceTime - (nextRate - rate ...
		+ 2*parameters.DampingRatio*naturalFrequency*(nextAngle - angle))/naturalFrequency^2;
	if abs(nextRate) > parameters.MaxSteeringRate || abs(nextAngle - angle) > parameters.MaxSteeringRate*pieceTime
		flagRateLimited = true;
		nextRate = min(max(nextRate, -parameters.MaxSteeringRate), parameters.MaxSteeringRate);
		largestMove = parameters.MaxSteeringRate*pieceTime;
		nextAngle = angle + min(max(nextAngle - angle, -largestMove), largestMove);
		pieceIntegral = (angle + nextAngle)/2*pieceTime;
	end
	if abs(nextAngle) > parameters.MaxSteeringAngle
		% At the stop: the wheels rest against it
		flagAngleLimited = true;
		nextAngle = sign(nextAngle)*parameters.MaxSteeringAngle;
		nextRate = 0;
		pieceIntegral = min(max(pieceIntegral, -parameters.MaxSteeringAngle*pieceTime), parameters.MaxSteeringAngle*pieceTime);
	end
	angleIntegral = angleIntegral + pieceIntegral;
	angle = nextAngle;
	rate = nextRate;
end
meanAngle = angleIntegral/deltaT;
stepOutputs = struct('AngleAtStart', statesAtStart.SteeringAngle, 'AngleAtEnd', angle, ...
	'FlagRateLimited', flagRateLimited, 'FlagAngleLimited', flagAngleLimited);
statesAtEnd = struct('SteeringAngle', angle, 'SteeringRate', rate);
end % Ends fcn_INTERNAL_step
