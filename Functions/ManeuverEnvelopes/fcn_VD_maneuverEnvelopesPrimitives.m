function [steeringHistories, targetSteering] = fcn_VD_maneuverEnvelopesPrimitives(capability, times, options)
%% fcn_VD_maneuverEnvelopesPrimitives
% A family of K steering commands (PRIMITIVES) that a vehicle can follow
% from its present steering angle, within its capability: each one turns
% the road wheels, at the largest allowed rate, toward its own target
% angle, and then holds it. The targets are spread evenly from full left
% to full right (design note Documentation_VDClass_ManeuverEnvelopes.md,
% section 2 step 2).
%
% From straight ahead a primitive cannot jump to full lock: it ramps, at
% MaxSteeringRate. This is the upward constraint of D039 in code: the
% primitives only ask for what the steering can do.
%
% All K commands are made at once (no loop), as a matrix with one column
% per primitive, ready for fcn_VD_maneuverEnvelopesSimulate.
%
% FORMAT:
%
%      [steeringHistories, targetSteering] = fcn_VD_maneuverEnvelopesPrimitives( ...
%          capability, times, (NumberOfPrimitives=...), ...
%          (PresentSteering=...), (Shape=...), (FigNum=...))
%
% INPUTS:
%
%      capability: from fcn_VD_maneuverEnvelopesCapability, for ONE speed. Uses its
%      MaxUsableSteeringAngle and MaxSteeringRate.
%
%      times: N x 1 column of times, strictly increasing, in seconds; the
%      primitive starts at times(1).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      NumberOfPrimitives: K, how many. Default 21 (odd, so one goes
%      straight).
%
%      PresentSteering: the road-wheel angle at times(1), rad. Default 0.
%
%      Shape: "ramp" (default: turn at MaxSteeringRate to the target,
%      then hold) or "constant" (the target angle from the start, as if
%      the steering were infinitely fast: constant-radius arcs, the
%      case fcn_VD_forwardReachabilityTreeRK4 computes).
%
%      FigNum: a figure number to plot the commands. If -1, skips input
%      checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      steeringHistories: N x K, road-wheel angle (rad), one column per
%      primitive, one row per time.
%
%      targetSteering: 1 x K, each primitive's final angle (rad), from
%      -MaxUsableSteeringAngle (right) to +MaxUsableSteeringAngle (left).
%
% DEPENDENCIES:
%
%      (none; the ramp is the same as fcn_VD_steeringApplyRateLimit gives,
%      which the test script checks)
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);
%      times = (0:0.01:2)';
%      steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesPrimitives
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverPrimitives
%   % * First write (W040 step 4; design note section 2 step 2)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesPrimitives
%   % * Renamed from fcn_VD_maneuverPrimitives so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesPrimitives
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesPrimitives
%   % * The plot in radians, degrees on a second axis on the right, by
%   %   fcn_VD_plotAddDegreeAxis (card #44, D187)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Other families (for example steer and return, or a lane change).

arguments
	capability
	times
	options.NumberOfPrimitives = 21
	options.PresentSteering = 0
	options.Shape = "ramp"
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
	if ~isstruct(capability) || ~all(isfield(capability, {'MaxUsableSteeringAngle','MaxSteeringRate'}))
		error('fcn_VD_maneuverEnvelopesPrimitives:badCapability', 'capability must come from fcn_VD_maneuverEnvelopesCapability.');
	end
	if numel(capability.MaxUsableSteeringAngle)~=1
		error('fcn_VD_maneuverEnvelopesPrimitives:badCapability', 'capability must be for one speed (it has %d).', numel(capability.MaxUsableSteeringAngle));
	end
	if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || any(diff(times) <= 0)
		error('fcn_VD_maneuverEnvelopesPrimitives:badTimes', 'times must be an N x 1 column, N >= 2, strictly increasing.');
	end
	numberOfPrimitives = options.NumberOfPrimitives;
	if ~isscalar(numberOfPrimitives) || numberOfPrimitives < 1 || numberOfPrimitives~=round(numberOfPrimitives)
		error('fcn_VD_maneuverEnvelopesPrimitives:badNumber', 'NumberOfPrimitives must be a whole number, at least 1.');
	end
	if ~any(options.Shape==["ramp","constant"])
		error('fcn_VD_maneuverEnvelopesPrimitives:badShape', 'Shape must be "ramp" or "constant".');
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
maxAngle = capability.MaxUsableSteeringAngle;
if 1==options.NumberOfPrimitives
	targetSteering = 0;
else
	targetSteering = linspace(-maxAngle, maxAngle, options.NumberOfPrimitives);   % 1 x K
end
Ntimes = numel(times);

if options.Shape=="constant"
	steeringHistories = repmat(targetSteering, Ntimes, 1);
else
	% Ramp: from the present angle toward each target, at most
	% MaxSteeringRate x elapsed time away from the start, then held.
	% (N x 1 times against 1 x K targets: N x K, no loop.)
	largestChange = capability.MaxSteeringRate*(times - times(1));          % N x 1
	wantedChange = targetSteering - options.PresentSteering;                % 1 x K
	steeringHistories = options.PresentSteering + sign(wantedChange).*min(abs(wantedChange), largestChange);
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	% In radians, degrees on the right (card #44, D187)
	plot(axesHandle, times, steeringHistories, 'LineWidth', 1);
	xlabel(axesHandle, 'Time (s)');
	ylabel(axesHandle, 'Road-wheel angle (rad)');
	title(axesHandle, sprintf('%d steering primitives (%s), up to %.3f rad (%.2f deg) at %.2f rad/s (%.0f deg/s)', ...
		numel(targetSteering), options.Shape, maxAngle, maxAngle*180/pi, capability.MaxSteeringRate, ...
		capability.MaxSteeringRate*180/pi));
	fcn_VD_plotAddDegreeAxis(axesHandle, FigNum=-1);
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
