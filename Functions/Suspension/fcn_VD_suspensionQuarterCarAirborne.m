function [bodyStates, results] = fcn_VD_suspensionQuarterCarAirborne(roadMotion, times, options)
%% fcn_VD_suspensionQuarterCarAirborne
% Simulates a quarter of a car going up and down over a road that is rough
% enough to throw it into the air: a quarter of the car's body, held above
% one rigid tire by a spring and a damper whose travel is limited:
%
%            [ body, mass m ]        height z, measured from rest
%               |       |
%             spring  damper         rates k and c; travel between two stops
%               |       |
%         ( rigid tire, mass mt )    height zt, on the road or above it
%
%            ---- road ----          height zr, given over time
%
% It is fcn_VD_suspensionQuarterCarRigidTire with two things added:
%
%    1. The road can push the tire up but not pull it down. Where it would
%       have to pull, the tire leaves the road and flies until it lands.
%    2. The spring gets no shorter and no longer than TravelLimits: there the
%       suspension hits a hard stop.
%
% On the road, away from the stops, both give the same motion. With e = z-zt
% the spring's elongation and F = k*e + c*eDot, all heights from rest:
%
%      body:   m*zDotDot   = -F
%      tire:   mt*ztDotDot =  F - (m + mt)*g + (road's push, 0 or more)
%
% Landing and hitting a stop are taken as sudden and without bounce: the
% tire takes the road's vertical speed at once, and at a stop body and tire
% take one shared speed, as two lumps of clay would. So this model says
% where things are, but not how hard they hit: that needs the tire's own
% spring and the stops' rubber.
%
% The two events make the motion jump, which a Runge-Kutta step cannot
% follow. This function therefore takes very small steps (InternalStep):
% first the speeds, then what road and stops allow, then the heights.
%
% NOT FOR SQUARE EDGES: a tire that takes the road's vertical speed at once
% is thrown far too high by one. At 20 m/s, a 5 cm deep square pothole throws
% this body up 1.9 m. Use fcn_VD_suspensionQuarterCarFlexibleTire there, or
% smooth the road first (fcn_VD_roadSurfaceTireEnvelope).
%
% FORMAT:
%
%      [bodyStates, results] = fcn_VD_suspensionQuarterCarAirborne(roadMotion, times, ...
%          (Mass=...), (NaturalFrequency=...), (DampingRatio=...), ...
%          (TireMass=...), (TravelLimits=...), (InternalStep=...), (FigNum=...))
%
% INPUTS:
%
%      roadMotion: a function handle, called as
%          [roadHeight, roadHeightRate] = roadMotion(t)
%      with t a column of times in s; it gives columns of the road's height
%      under the tire, in m, and of that height's rate of change, in m/s.
%
%      times: N x 1, the times to give results at, in s, strictly
%      increasing. At times(1) body and tire move with the road, and the
%      spring is as long as at rest.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Mass: the body's share on this tire, in kg. Default 306, a quarter
%      of the 2013 Prius' sprung mass (an estimate; Sean, D320).
%
%      NaturalFrequency: of the body on its spring, in Hz. Default 1.5.
%
%      DampingRatio: 0 is no damping, 1 is critical damping. Default 0.45.
%
%      TireMass: tire, wheel and hub together, in kg, more than 0. Default
%      39 (Sean, Q430).
%
%      TravelLimits: [shortest longest] elongation of the spring from rest,
%      in m. Default [-0.11 0.11], about half each of the 0.22 m stroke of
%      the 2013 Prius' rear shock (an estimate; Sean, D323).
%
%      InternalStep: the longest time step taken inside, in s. Default 1E-4.
%
%      FigNum: [] (default) plots nothing. A number plots the heights and
%      the spring's elongation in that figure. -1 is fast mode: input checks
%      are skipped and nothing is plotted.
%
% OUTPUTS:
%
%      bodyStates: N x 2, [height, vertical speed] of the body, in m and
%      m/s, one row per time.
%
%      results: a structure with fields
%          TireStates        : N x 2, the same for the tire
%          RoadHeights       : N x 1, m
%          RoadHeightRates   : N x 1, m/s
%          Clearances        : N x 1, m: the air between tire and road
%          IsAirborne        : N x 1, true while the tire is off the road
%          SpringElongations : N x 1, m: positive is longer than at rest
%          StopSides         : N x 1, -1 on the shortest stop, +1 on the
%                              longest, 0 between them
%          SpringRate        : N/m
%          DamperRate        : N*s/m
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % A road that goes up and down 15 cm, 1.5 times a second
%      roadMotion = @(t) deal(0.15*sin(3*pi*t), 0.15*3*pi*cos(3*pi*t));
%      times = (0:0.01:5)';
%      [bodyStates, results] = fcn_VD_suspensionQuarterCarAirborne(roadMotion, times, FigNum=1);
%
%     See the script: script_test_fcn_VD_suspensionQuarterCarAirborne
%     for a full test suite.
%
% This function was written on 2026_12_28 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionQuarterCarAirborne
%   % * First write (W183, D323): a tire that flies, and limited travel
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionQuarterCarAirborne
%   % * The help warns against square edges (W190); the code is unchanged
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionQuarterCarAirborne
%   % * The wheel's default mass is 39 kg, not 20 (Sean, Q430)

% TO-DO:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu
% - (none: the tire's own spring, which gives the force of a landing, is in
%   % fcn_VD_suspensionQuarterCarFlexibleTire)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	roadMotion
	times
	options.Mass = 306
	options.NaturalFrequency = 1.5
	options.DampingRatio = 0.45
	options.TireMass = 39
	options.TravelLimits = [-0.11 0.11]
	options.InternalStep = 1E-4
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
	isFiniteScalar = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
	if ~isa(roadMotion, 'function_handle')
		error('fcn_VD_suspensionQuarterCarAirborne:roadMotion', ...
			'roadMotion must be a function handle: [roadHeight, roadHeightRate] = roadMotion(t).');
	end
	if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || ~all(isfinite(times)) || any(diff(times) <= 0)
		error('fcn_VD_suspensionQuarterCarAirborne:times', 'times must be a column of two or more finite, strictly increasing times, in s.');
	end
	if ~isFiniteScalar(options.Mass) || options.Mass <= 0
		error('fcn_VD_suspensionQuarterCarAirborne:mass', 'Mass must be one number of kg, more than 0.');
	end
	if ~isFiniteScalar(options.NaturalFrequency) || options.NaturalFrequency <= 0
		error('fcn_VD_suspensionQuarterCarAirborne:naturalFrequency', 'NaturalFrequency must be one number of Hz, more than 0.');
	end
	if ~isFiniteScalar(options.DampingRatio) || options.DampingRatio < 0
		error('fcn_VD_suspensionQuarterCarAirborne:dampingRatio', 'DampingRatio must be one number, 0 or more.');
	end
	if ~isFiniteScalar(options.TireMass) || options.TireMass <= 0
		error('fcn_VD_suspensionQuarterCarAirborne:tireMass', 'TireMass must be one number of kg, more than 0.');
	end
	if ~isnumeric(options.TravelLimits) || numel(options.TravelLimits) ~= 2 || any(isnan(options.TravelLimits)) ...
			|| options.TravelLimits(1) >= 0 || options.TravelLimits(2) <= 0
		error('fcn_VD_suspensionQuarterCarAirborne:travelLimits', 'TravelLimits must be [shortest longest] in m, the first below 0 and the second above.');
	end
	if ~isFiniteScalar(options.InternalStep) || options.InternalStep <= 0
		error('fcn_VD_suspensionQuarterCarAirborne:internalStep', 'InternalStep must be one number of s, more than 0.');
	end
	if ~isempty(figNum) && ~(isFiniteScalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
		error('fcn_VD_suspensionQuarterCarAirborne:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
	end
end

% Does user want to show the plots?
flag_do_plots = ~flag_max_speed && ~isempty(figNum);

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
gravity = 9.81;                                             % m/s^2
bodyMass = options.Mass;
tireMass = options.TireMass;
naturalFrequency = 2*pi*options.NaturalFrequency;           % rad/s
springRate = bodyMass*naturalFrequency^2;                   % N/m
damperRate = 2*options.DampingRatio*bodyMass*naturalFrequency;  % N*s/m
shortestElongation = options.TravelLimits(1);
longestElongation = options.TravelLimits(2);

% The small steps: each interval of times is cut into equal steps no longer
% than InternalStep, and the road is read at all of them at once
numTimes = numel(times);
stepsPerInterval = ceil(diff(times)/options.InternalStep - 1E-9);
sampleIndices = [1; 1 + cumsum(stepsPerInterval)];          % where each of times sits among the small steps
smallTimes = interp1(sampleIndices, times, (1:sampleIndices(end))');
[roadHeights, roadRates] = roadMotion(smallTimes);

% At the start, body and tire move with the road
bodyHeight = roadHeights(1); bodyRate = roadRates(1);
tireHeight = roadHeights(1); tireRate = roadRates(1);
isOnRoad = true;
stopSide = 0;

bodyStates = zeros(numTimes, 2);
tireStates = zeros(numTimes, 2);
isAirborne = false(numTimes, 1);
stopSides = zeros(numTimes, 1);
bodyStates(1,:) = [bodyHeight bodyRate];
tireStates(1,:) = [tireHeight tireRate];

for ith_time = 2:numTimes
	for ith_step = sampleIndices(ith_time - 1) + 1:sampleIndices(ith_time)
		timeStep = smallTimes(ith_step) - smallTimes(ith_step - 1);
		roadHeight = roadHeights(ith_step);
		roadRate = roadRates(ith_step);

		% 1. The speeds, as if there were no road and no stops
		pullTogether = springRate*(bodyHeight - tireHeight) + damperRate*(bodyRate - tireRate);
		bodyRate = bodyRate - timeStep*pullTogether/bodyMass;
		tireRate = tireRate + timeStep*(pullTogether - (bodyMass + tireMass)*gravity)/tireMass;

		% 2. What the road and the stops allow. The road only pushes: a tire
		% on the road moves at least as fast upward as the road does
		isPushed = isOnRoad && tireRate <= roadRate;
		if isPushed
			tireRate = roadRate;
		end
		if (stopSide == -1 && bodyRate < tireRate) || (stopSide == 1 && bodyRate > tireRate)
			% On a stop and moving further into it: one shared speed
			sharedRate = (bodyMass*bodyRate + tireMass*tireRate)/(bodyMass + tireMass);
			isPushed = isOnRoad && sharedRate <= roadRate;
			if isPushed
				tireRate = roadRate;
				if stopSide == -1
					bodyRate = roadRate;            % squeezed between the road and the stop
				else
					bodyRate = sharedRate;
				end
			else
				bodyRate = sharedRate;
				tireRate = sharedRate;
			end
		end

		% 3. The heights
		bodyHeight = bodyHeight + timeStep*bodyRate;
		tireHeight = tireHeight + timeStep*tireRate;
		isOnRoad = isPushed || tireHeight <= roadHeight;
		if isOnRoad
			tireHeight = roadHeight;
		end
		springElongation = bodyHeight - tireHeight;
		if springElongation <= shortestElongation + 1E-12
			stopSide = -1;
			bodyHeight = tireHeight + shortestElongation;
		elseif springElongation >= longestElongation - 1E-12
			stopSide = 1;
			bodyHeight = tireHeight + longestElongation;
		else
			stopSide = 0;
		end
	end
	bodyStates(ith_time,:) = [bodyHeight bodyRate];
	tireStates(ith_time,:) = [tireHeight tireRate];
	isAirborne(ith_time) = ~isOnRoad;
	stopSides(ith_time) = stopSide;
end

results.TireStates = tireStates;
results.RoadHeights = roadHeights(sampleIndices);
results.RoadHeightRates = roadRates(sampleIndices);
results.Clearances = tireStates(:,1) - results.RoadHeights;
results.IsAirborne = isAirborne;
results.SpringElongations = bodyStates(:,1) - tireStates(:,1);
results.StopSides = stopSides;
results.SpringRate = springRate;
results.DamperRate = damperRate;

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
if flag_do_plots
	figHandle = figure(figNum);
	clf(figHandle);
	heightAxes = subplot(2,1,1,'Parent',figHandle);
	hold(heightAxes, 'on');
	grid(heightAxes, 'on');
	plot(heightAxes, times, 100*results.RoadHeights, '-', 'LineWidth', 3, 'Color', [0.55 0.55 0.55], 'DisplayName', 'road');
	plot(heightAxes, times, 100*tireStates(:,1), '-', 'LineWidth', 2, 'Color', [0.2 0.2 0.2], 'DisplayName', 'tire');
	plot(heightAxes, times, 100*bodyStates(:,1), '-', 'LineWidth', 2, 'Color', [0.85 0.33 0.10], 'DisplayName', 'body');
	ylabel(heightAxes, 'Height from rest [cm]');
	legend(heightAxes, 'Location', 'best');
	springAxes = subplot(2,1,2,'Parent',figHandle);
	plot(springAxes, times, 100*results.SpringElongations, '-', 'LineWidth', 2, 'Color', [0 0.4470 0.7410]);
	grid(springAxes, 'on');
	xlabel(springAxes, 'Time [s]');
	ylabel(springAxes, 'Spring elongation [cm]');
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

% (none)
