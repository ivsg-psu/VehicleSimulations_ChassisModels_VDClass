function [states, results] = fcn_VD_suspensionHalfCarSimulate(trueRoad, feltRoad, wheelOffsets, speed, times, corners, body, options)
%% fcn_VD_suspensionHalfCarSimulate
% Drives a half-car over a road at a constant speed: the part that the car that
% pitches (fcn_VD_suspensionHalfCarPitch) and the car that rolls
% (fcn_VD_suspensionHalfCarRoll) share. Those two set up the car and the road;
% to simulate one, call them. They differ only in where the two wheels are, and
% in body.Arms:
%
%      pitch : wheelOffsets = [0 t; -wheelbase t]          front, rear
%      roll  : wheelOffsets = [0 t + track/2; 0 t - track/2]   left, right
%
% FORMAT:
%
%      [states, results] = fcn_VD_suspensionHalfCarSimulate(trueRoad, feltRoad, wheelOffsets, speed, times, corners, body, ...
%          (InternalStep=...), (FigNum=...))
%
% INPUTS:
%
%      trueRoad, feltRoad: road structures for fcn_VD_suspensionRoadMotion: the
%      road as it is, and as the tires feel it, for example smoothed
%      (fcn_VD_suspensionRoadAlongLine). They may be the same.
%
%      wheelOffsets: 2 x 2, [station transverse] of each wheel at time 0, m.
%
%      speed: the forward speed, m/s, more than 0.
%
%      times: N x 1, the times to give results at, s, strictly increasing. At
%      times(1) body and wheels ride on the road, at rest on their springs.
%
%      corners, body: the structures fcn_VD_suspensionHalfCarDerivatives uses.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      InternalStep: the longest time step taken inside, s. Default 1E-3
%      (D338).
%
%      FigNum: this function has no plot; -1 is fast mode, which skips the
%      input checks. Default [].
%
% OUTPUTS:
%
%      states: N x 8, [z zDot angle angleDot zt1 zt1Dot zt2 zt2Dot]
%
%      results: a structure with fields, N x 2, one column per wheel, in m or N
%          RoadHeights       : under each wheel, the road as it is
%          BodyHeights       : of the body right above each wheel
%          SpringElongations : positive is longer than at rest
%          SuspensionForces  : of spring and damper, up on the body
%          AntiRollForces    : up on the body; only if body has AntiRollStiffness
%          TireForces        : up on the wheel; 0 in the air
%          IsAirborne        : true where a tire does not touch the road
%      and Corners and Body, the structures given.
%
% DEPENDENCIES:
%
%      fcn_VD_simulateRungeKutta
%      fcn_VD_suspensionHalfCarDerivatives
%      fcn_VD_suspensionRoadMotion
%      fcn_VD_suspensionForces
%      fcn_VD_suspensionAntiRollForces
%      fcn_VD_suspensionTireForces
%
% EXAMPLES:
%
%      % Both wheels side by side, on a level road
%      road = fcn_VD_suspensionRoadAlongLine([0 0; 100 0], [0.76 -0.76]);
%      corners = fcn_VD_fillSuspensionCorners([306; 306]);
%      body = struct('Mass', 612, 'Inertia', 155, 'Arms', [0.76; -0.76]);
%      states = fcn_VD_suspensionHalfCarSimulate(road, road, [0 0.76; 0 -0.76], 10, (0:0.01:1)', corners, body);
%
%     See the script: script_test_fcn_VD_suspensionHalfCarSimulate
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionHalfCarSimulate
%   % * First write (W191), taken out of fcn_VD_suspensionHalfCarPitch, so that
%   %   the car that rolls uses it too

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	trueRoad
	feltRoad
	wheelOffsets
	speed
	times
	corners
	body
	options.InternalStep = 1E-3
	options.FigNum = []
end

%% Debugging and Input checks
figNum = options.FigNum;
flag_max_speed = isequal(figNum,-1);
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
	% The car is checked by the derivatives, below; the roads by themselves
	isPositive = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0;
	fcn_VD_roadSurface(trueRoad, [0 0], InputCoordinates="ST", FigNum=[]);
	fcn_VD_roadSurface(feltRoad, [0 0], InputCoordinates="ST", FigNum=[]);
	if ~isnumeric(wheelOffsets) || ~isequal(size(wheelOffsets), [2 2]) || ~all(isfinite(wheelOffsets(:)))
		error('fcn_VD_suspensionHalfCarSimulate:wheelOffsets', 'wheelOffsets must be 2 x 2 and finite: [station transverse] of each wheel, m.');
	end
	if ~isPositive(speed)
		error('fcn_VD_suspensionHalfCarSimulate:speed', 'speed must be one number of m/s, more than 0.');
	end
	if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || ~all(isfinite(times)) || any(diff(times) <= 0)
		error('fcn_VD_suspensionHalfCarSimulate:times', 'times must be a column of two or more finite, strictly increasing times, in s.');
	end
	if ~isPositive(options.InternalStep)
		error('fcn_VD_suspensionHalfCarSimulate:internalStep', 'InternalStep must be one number of seconds, more than 0.');
	end
	fcn_VD_suspensionHalfCarDerivatives(zeros(8,1), zeros(2,1), zeros(2,1), corners, body);
end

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
wheelPositions = @(t) [speed*t + wheelOffsets(:,1), wheelOffsets(:,2)];

% The small steps: each interval of times is cut into equal steps no longer
% than InternalStep
stepsPerInterval = ceil(diff(times)/options.InternalStep - 1E-9);
sampleIndices = [1; 1 + cumsum(stepsPerInterval)];
smallTimes = interp1(sampleIndices, times, (1:sampleIndices(end))');

% At the start everything rides on the road: the wheels move as the road does,
% and the body with them, its springs as long as at rest
[startHeights, startRates] = fcn_VD_suspensionRoadMotion(trueRoad, wheelPositions(times(1)), [speed 0], FigNum=-1);
heightAndAngle = [ones(2,1) body.Arms]\[startHeights startRates];
startStates = [heightAndAngle(1,:)'; heightAndAngle(2,:)'; startHeights(1); startRates(1); startHeights(2); startRates(2)];

derivatives = @(t, theseStates, ~) fcn_INTERNAL_derivatives(theseStates, wheelPositions(t), speed, feltRoad, corners, body);
stateHistory = fcn_VD_simulateRungeKutta(derivatives, startStates, smallTimes, FigNum=-1);
states = stateHistory(sampleIndices, :);

% The results, wheel by wheel, from the states at the times asked for
results = struct('Corners', corners, 'Body', body);
for ith_wheel = 1:2
	corner = structfun(@(value) value(min(ith_wheel, end),:), corners, 'UniformOutput', false);
	stations = speed*times + wheelOffsets(ith_wheel,1);
	positions = [stations, wheelOffsets(ith_wheel,2)*ones(size(stations))];
	wheelHeights = states(:, 3 + 2*ith_wheel);
	wheelRates = states(:, 4 + 2*ith_wheel);
	bodyHeights = states(:,1) + body.Arms(ith_wheel)*states(:,3);
	bodyRates = states(:,2) + body.Arms(ith_wheel)*states(:,4);
	[feltHeights, feltRates] = fcn_VD_suspensionRoadMotion(feltRoad, positions, [speed 0], FigNum=-1);
	results.RoadHeights(:,ith_wheel) = fcn_VD_suspensionRoadMotion(trueRoad, positions, [speed 0], FigNum=-1);
	results.BodyHeights(:,ith_wheel) = bodyHeights;
	results.SpringElongations(:,ith_wheel) = bodyHeights - wheelHeights;
	results.SuspensionForces(:,ith_wheel) = fcn_VD_suspensionForces(bodyHeights - wheelHeights, bodyRates - wheelRates, corner, FigNum=-1);
	[results.TireForces(:,ith_wheel), ~, results.IsAirborne(:,ith_wheel)] = ...
		fcn_VD_suspensionTireForces(feltHeights - wheelHeights, feltRates - wheelRates, corner, FigNum=-1);
end
if isfield(body, 'AntiRollStiffness')
	results.AntiRollForces = fcn_VD_suspensionAntiRollForces(results.SpringElongations', body.AntiRollStiffness, FigNum=-1)';
end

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
% (nothing to plot)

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

%% fcn_INTERNAL_derivatives
function dStatesDt = fcn_INTERNAL_derivatives(states, wheelPositions, speed, feltRoad, corners, body)
% The road under both tires now, and from it the half-car's derivatives
[roadHeights, roadHeightRates] = fcn_VD_suspensionRoadMotion(feltRoad, wheelPositions, [speed 0], FigNum=-1);
dStatesDt = fcn_VD_suspensionHalfCarDerivatives(states, roadHeights, roadHeightRates, corners, body, FigNum=-1);
end % Ends fcn_INTERNAL_derivatives
