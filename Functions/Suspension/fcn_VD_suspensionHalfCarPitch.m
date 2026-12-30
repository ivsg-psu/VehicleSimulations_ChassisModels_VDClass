function [states, results] = fcn_VD_suspensionHalfCarPitch(road, speed, times, options)
%% fcn_VD_suspensionHalfCarPitch
% Simulates one side of a car driving at a constant speed over a road: half of
% the body, seen from the side, on its front and its rear wheel. The body moves
% up and down (heave) and turns nose up or down (pitch):
%
%             ____________________
%            [   half the body    ]--> speed      center of mass: height z,
%               |  |        |  |                  pitch positive nose down
%              (    )      (    )
%            --- rear ----- front --- road ---
%                 |<-- b -->|<-a->|               a, b: from the center of mass
%                                                 to the front and rear axle
%
% Both wheels meet the same road, the rear one a wheelbase later. The forces
% are the quarter-car's, for two wheels; the equations are in
% fcn_VD_suspensionHalfCarDerivatives.
%
% STEADY SPEED ONLY: braking and accelerating are left out. They push on the
% tires along the road, and how much of that push lifts or lowers the body
% depends on the suspension's pivot arms, which this model does not have (Sean,
% D341).
%
% FORMAT:
%
%      [states, results] = fcn_VD_suspensionHalfCarPitch(road, speed, times, ...
%          (Mass=...), (FrontDistance=...), (RearDistance=...), (PitchInertia=...), ...
%          (NaturalFrequencies=...), (DampingRatios=...), (TireMass=...), (TireStiffness=...), ...
%          (TireDampingRatio=...), (TireRadius=...), (TravelLimits=...), ...
%          (TireShape=...), (TransversePosition=...), (InternalStep=...), (FigNum=...))
%
% INPUTS:
%
%      road: N x 2, [station height] in m: the road's corners, joined by
%      straight lines, stations strictly increasing; level before and after.
%      Or a road structure, as fcn_VD_roadSurface reads it.
%
%      speed: the forward speed, m/s, more than 0. The FRONT wheel is at
%      station speed*t, the rear wheel one wheelbase behind it.
%
%      times: N x 1, the times to give results at, in s, strictly
%      increasing. At times(1) body and wheels ride on the road, at rest on
%      their springs.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Mass: of half the body, kg. Default 612, twice the quarter-car's 306
%      (Sean, D320).
%
%      FrontDistance, RearDistance: from the center of mass forward to the front
%      axle and back to the rear axle, m. Defaults 1.07 and 1.63, the 2013
%      Prius' (its vehicle file).
%
%      PitchInertia: of half the body, about its center of mass, kg*m^2.
%      Default 750, an estimate: half of the whole car's 1700, times the
%      body's share of the car's mass. It is 0.70 times Mass*FrontDistance*
%      RearDistance; at 1.00 times, front and rear do not feel each other.
%
%      NaturalFrequencies, DampingRatios: of the body on the front and the
%      rear spring, 2 x 1 or one for both: 1.5 Hz and 0.45, as in the
%      quarter-car. Each spring carries its own share of the body.
%
%      TireMass, TireStiffness, TireDampingRatio, TireRadius, TravelLimits: as in
%      fcn_VD_suspensionQuarterCarFlexibleTire: 20 kg, 200000 N/m, 0.04, 0.3 m
%      and [-0.11 0.11] m.
%
%      TireShape: "envelope" (default): one contact point on the road after a
%      circle of the tire's size has rolled over it once (D337); or "point", on
%      the road as it is.
%
%      TransversePosition: where the wheels drive across the road, m to the
%      left of its reference centerline. Default 0. It matters only for a
%      road structure.
%
%      InternalStep: the longest time step taken inside, s. Default 1E-3
%      (D338).
%
%      FigNum: [] (default) plots nothing. A number plots heave, pitch and the
%      tires' forces in that figure. -1 is fast mode: input checks are skipped
%      and nothing is plotted.
%
% OUTPUTS:
%
%      states: N x 8, [z zDot pitch pitchDot zf zfDot zr zrDot]: height and
%      vertical speed of the body's center of mass, its pitch and pitch rate
%      (rad, positive nose down), then the front and the rear wheel, in m and
%      m/s from rest.
%
%      results: a structure with fields, N x 2, [front rear], in m or N
%          RoadHeights       : under each wheel, the road as it is
%          BodyHeights       : of the body right above each wheel
%          SpringElongations : positive is longer than at rest
%          SuspensionForces  : up on the body
%          TireForces        : up on the wheel; 0 in the air
%          IsAirborne        : true where a tire does not touch the road
%      and Corners and Body, the structures the derivatives use.
%
% DEPENDENCIES:
%
%      fcn_VD_simulateRungeKutta
%      fcn_VD_fillSuspensionCorners
%      fcn_VD_suspensionHalfCarDerivatives
%      fcn_VD_suspensionRoadAlongLine
%      fcn_VD_suspensionRoadMotion
%      fcn_VD_suspensionForces
%      fcn_VD_suspensionTireForces
%
% EXAMPLES:
%
%      % A bump 0.3 m long and 5 cm high, at 10 m/s
%      road = [0 0; 3 0; 3.01 0.05; 3.3 0.05; 3.31 0; 40 0];
%      times = (0:0.005:3)';
%      [states, results] = fcn_VD_suspensionHalfCarPitch(road, 10, times, FigNum=1);
%
%     See the script: script_test_fcn_VD_suspensionHalfCarPitch
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionHalfCarPitch
%   % * First write (W187, D341)

% TO-DO:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu
% - Braking and accelerating, with the pivot arms, after the four-wheel model
%   % works at steady speed (D341)
% - The same in Simulink (W155)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	road
	speed
	times
	options.Mass = 612
	options.FrontDistance = 1.07
	options.RearDistance = 1.63
	options.PitchInertia = 750
	options.NaturalFrequencies = 1.5
	options.DampingRatios = 0.45
	options.TireMass = 20
	options.TireStiffness = 200000
	options.TireDampingRatio = 0.04
	options.TireRadius = 0.3
	options.TravelLimits = [-0.11 0.11]
	options.TireShape = "envelope"
	options.TransversePosition = 0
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
	fcn_INTERNAL_checkInputs(speed, times, options);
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
% The car. At rest each spring carries its share of the body: the nearer the
% center of mass is to an axle, the more that axle carries
wheelbase = options.FrontDistance + options.RearDistance;
carriedMasses = options.Mass*[options.RearDistance; options.FrontDistance]/wheelbase;
cornersFigNum = figNum;
if flag_do_plots, cornersFigNum = []; end
corners = fcn_VD_fillSuspensionCorners(carriedMasses, NaturalFrequencies=options.NaturalFrequencies(:), DampingRatios=options.DampingRatios(:), ...
	WheelMasses=options.TireMass, TireStiffnesses=options.TireStiffness, TireDampingRatios=options.TireDampingRatio, ...
	TireRadii=options.TireRadius, TravelLimits=options.TravelLimits(:)', FigNum=cornersFigNum);
body = struct('Mass', options.Mass, 'Inertia', options.PitchInertia, 'Arms', [-options.FrontDistance; options.RearDistance]);

% The road along the wheels' line: as it is, and as the tires feel it
trueRoad = fcn_VD_suspensionRoadAlongLine(road, options.TransversePosition, FigNum=cornersFigNum);
feltRoad = trueRoad;
if strcmp(options.TireShape, "envelope")
	feltRoad = fcn_VD_suspensionRoadAlongLine(road, options.TransversePosition, TireRadius=options.TireRadius, FigNum=-1);
end
% Where both wheels are at time t: front, then rear
wheelPositions = @(t) [speed*t, options.TransversePosition; speed*t - wheelbase, options.TransversePosition];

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
	stations = speed*times - (ith_wheel - 1)*wheelbase;
	positions = [stations, options.TransversePosition*ones(size(stations))];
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
	heaveAxes = subplot(3,1,1,'Parent',figHandle);
	hold(heaveAxes, 'on');
	grid(heaveAxes, 'on');
	plot(heaveAxes, times, 100*states(:,1), '-', 'LineWidth', 2, 'Color', [0.85 0.33 0.10], 'DisplayName', 'center of mass');
	plot(heaveAxes, times, 100*states(:,5), '-', 'LineWidth', 1.5, 'Color', [0.2 0.2 0.2], 'DisplayName', 'front wheel');
	plot(heaveAxes, times, 100*states(:,7), '-', 'LineWidth', 1.5, 'Color', [0.6 0.6 0.6], 'DisplayName', 'rear wheel');
	ylabel(heaveAxes, 'Height from rest [cm]');
	legend(heaveAxes, 'Location', 'best');
	pitchAxes = subplot(3,1,2,'Parent',figHandle);
	plot(pitchAxes, times, 180/pi*states(:,3), '-', 'LineWidth', 2, 'Color', [0 0.4470 0.7410]);
	grid(pitchAxes, 'on');
	ylabel(pitchAxes, 'Pitch, nose down [deg]');
	forceAxes = subplot(3,1,3,'Parent',figHandle);
	hold(forceAxes, 'on');
	grid(forceAxes, 'on');
	plot(forceAxes, times, results.TireForces(:,1)/1000, '-', 'LineWidth', 2, 'Color', [0.2 0.2 0.2], 'DisplayName', 'front tire');
	plot(forceAxes, times, results.TireForces(:,2)/1000, '-', 'LineWidth', 2, 'Color', [0.6 0.6 0.6], 'DisplayName', 'rear tire');
	xlabel(forceAxes, 'Time [s]');
	ylabel(forceAxes, 'Tire force, up [kN]');
	legend(forceAxes, 'Location', 'best');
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

%% fcn_INTERNAL_checkInputs
function fcn_INTERNAL_checkInputs(speed, times, options)
% Every check that no other function makes, with a message that says what is
% expected. The road is checked by fcn_VD_suspensionRoadAlongLine, the springs
% and tires by fcn_VD_fillSuspensionCorners
stopWith = @(id, message) error(['fcn_VD_suspensionHalfCarPitch:' id], message);
isPositive = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0;
if ~isPositive(speed)
	stopWith('speed', 'speed must be one number of m/s, more than 0.');
end
if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || ~all(isfinite(times)) || any(diff(times) <= 0)
	stopWith('times', 'times must be a column of two or more finite, strictly increasing times, in s.');
end
for positiveName = ["Mass" "FrontDistance" "RearDistance" "PitchInertia" "TireRadius" "InternalStep"]
	if ~isPositive(options.(positiveName))
		stopWith('positive', char(positiveName + " must be one number, more than 0."));
	end
end
if ~(ischar(options.TireShape) || (isstring(options.TireShape) && isscalar(options.TireShape))) || ~any(strcmp(options.TireShape, ["point" "envelope"]))
	stopWith('tireShape', 'TireShape must be "point" or "envelope".');
end
if ~isempty(options.FigNum) && ~(isPositive(options.FigNum) && mod(options.FigNum,1) == 0)
	stopWith('figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
end
end % Ends fcn_INTERNAL_checkInputs

%% fcn_INTERNAL_derivatives
function dStatesDt = fcn_INTERNAL_derivatives(states, wheelPositions, speed, feltRoad, corners, body)
% The road under both tires now, and from it the half-car's derivatives
[roadHeights, roadHeightRates] = fcn_VD_suspensionRoadMotion(feltRoad, wheelPositions, [speed 0], FigNum=-1);
dStatesDt = fcn_VD_suspensionHalfCarDerivatives(states, roadHeights, roadHeightRates, corners, body, FigNum=-1);
end % Ends fcn_INTERNAL_derivatives
