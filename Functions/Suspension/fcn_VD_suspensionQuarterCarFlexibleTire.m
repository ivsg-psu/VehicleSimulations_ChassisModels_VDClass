function [states, results] = fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, speed, times, options)
%% fcn_VD_suspensionQuarterCarFlexibleTire
% Simulates a quarter of a car driving at a constant speed over a road with
% sharp edges (potholes, curbs, ramps), on a tire that can be compressed:
%
%            [ body, mass m ]       height z, measured from rest
%               |       |
%             spring  damper        rates k and c; rubber stops at the ends
%               |       |           of the travel
%            ( wheel, mass mt )     height zt, measured from rest
%               |       |
%         the tire: a stiff spring  rates kt and ct; it can only push
%         and a weak damper
%            ---- road ----         height zr, given over distance
%
%      body:   m*zDotDot   = -k*(z - zt) - c*(zDot - ztDot)
%      wheel:  mt*ztDotDot = +(the same) + tire force - (m + mt)*g
%      tire force = the larger of 0 and kt*compression + ct*(its rate)
%
% So the suspension is now 4th order: two masses, each with a height and a
% speed. The wheel can bounce between road and spring ("wheel hop"), and it
% leaves the road by itself where the tire force reaches 0.
%
% Two options add detail, one at a time, so runs can be compared:
%
%    TireShape="point"  : the road acts at one point, below the wheel's
%                         center (default)
%    TireShape="envelope": one point too, but on the road that a circle of the
%                         tire's size has rolled over once, before the drive
%                         (fcn_VD_roadSurfaceTireEnvelope). Nearly as good as
%                         "circle" for the tire's force, and as quick as
%                         "point"
%    TireShape="circle" : the tire is round. It touches the road where the
%                         road comes nearest to the wheel's center: ahead of
%                         it when it meets a bump, behind it when it leaves.
%                         The tire's force points from there to the center,
%                         so it also pushes the wheel backward, then forward
%
%    ArmLength=Inf      : the wheel moves straight up and down (default)
%    ArmLength=0.45     : the wheel hangs on an arm that turns about a pivot
%                         on the body, this far IN FRONT of the wheel and, at
%                         rest, as high as its center. The wheel then moves
%                         on an arc, a little forward as it goes up or down
%
% FORMAT:
%
%      [states, results] = fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, speed, times, ...
%          (TireShape=...), (ArmLength=...), (TransversePosition=...), (Mass=...), (NaturalFrequency=...), ...
%          (DampingRatio=...), (TireMass=...), (TireStiffness=...), (TireDampingRatio=...), ...
%          (TireRadius=...), (TravelLimits=...), (InternalStep=...), (FigNum=...))
%
% INPUTS:
%
%      roadPath: N x 2, [station height] in m: the road's corners, joined by
%      straight lines. Stations must increase; a vertical edge is two
%      stations close together (for example 1 cm). Before the first corner
%      and after the last, the road goes on level. Or a road structure, as
%      fcn_VD_roadSurface reads it (for example from
%      fcn_VD_fillStandardRoadSurface), with a grid of heights along and
%      across the road.
%
%      speed: the forward speed, m/s, more than 0. The body is at station
%      speed*t.
%
%      times: N x 1, the times to give results at, in s, strictly
%      increasing. At times(1) everything is at rest, riding on the road.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      TireShape: "point" (default), "envelope" or "circle", see above.
%
%      TransversePosition: where the tire drives across the road, m to the
%      left of its reference centerline. Default 0. It matters only for a
%      road structure.
%
%      ArmLength: from the wheel's center forward to the pivot, m, or Inf
%      (default) for a wheel that moves straight up and down.
%
%      Mass, NaturalFrequency, DampingRatio: the body, 306 kg, 1.5 Hz and
%      0.45 (Sean, D320). They set k and c as in
%      fcn_VD_suspensionQuarterCarRigidTire.
%
%      TireMass: tire, wheel and hub together, kg. Default 20 (Sean, Q410).
%
%      TireStiffness: kt, N/m. Default 200000 (Sean, D326; passenger tires
%      are about 150000 to 300000).
%
%      TireDampingRatio: of the wheel alone on its tire: ct = 2*ratio*sqrt(kt*mt).
%      Default 0.04 (Sean, D326; vertical, 0.02 to 0.06), which gives 160 N*s/m.
%
%      TireRadius: of the tire when it carries no load, m. Default 0.3.
%
%      TravelLimits: [shortest longest] elongation of the spring from rest,
%      m, where the rubber stops begin. Default [-0.11 0.11] (Sean, D323).
%      The rubber gives a little: 1000 kN/m (an estimate).
%
%      InternalStep: the longest time step taken inside, s. Default 1E-3, the
%      same as in fcn_VD_suspensionQuarterCarRigidTire. With TireShape
%      "point" on square edges at 20 m/s or more, 2.5E-4 is more exact.
%
%      FigNum: [] (default) plots nothing. A number plots the heights and
%      the tire's force in that figure. -1 is fast mode: input checks are
%      skipped and nothing is plotted.
%
% OUTPUTS:
%
%      states: N x 4, [z zDot zt ztDot]: height and vertical speed of the
%      body, then of the wheel, in m and m/s from rest.
%
%      results: a structure with fields, one row per time
%          TireForces        : [forward up], N, on the wheel
%          TireCompressions  : m, from the tire's unloaded radius; 0 in the
%                              air
%          IsAirborne        : true where the tire does not touch the road
%          ContactOffsets    : m, how far ahead of the wheel's center the
%                              tire touches; negative is behind
%          SpringElongations : m, wheel to body; positive is longer than at
%                              rest
%          RoadHeights       : m, straight below the wheel's center
%          WheelShifts       : m, how far the arc moved the wheel forward
%          RestCompression   : one number, m: the tire's compression at rest
%          SpringRate, DamperRate, TireDamperRate : N/m, N*s/m, N*s/m
%
% DEPENDENCIES:
%
%      fcn_VD_simulateRungeKutta
%      fcn_VD_fillSuspensionCorners
%      fcn_VD_suspensionQuarterCarDerivatives
%      fcn_VD_suspensionForces
%      fcn_VD_suspensionTireForces
%      fcn_VD_suspensionWheelAccelerations
%      fcn_VD_suspensionRoadMotion
%      fcn_VD_roadSurfaceTireEnvelope
%      fcn_VD_roadSurface
%
% EXAMPLES:
%
%      % A pothole 0.5 m long and 5 cm deep, at 10 m/s
%      roadPath = [0 0; 2 0; 2.01 -0.05; 2.50 -0.05; 2.51 0; 10 0];
%      times = (0:0.001:1)';
%      [states, results] = fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, 10, times, FigNum=1);
%
%      % The pothole of the standard roads, 90 m along and 6.3 m to the right
%      % of the centerline, at 20 m/s: the drive is shown from 80 m on
%      road = fcn_VD_fillStandardRoadSurface('pothole');
%      times = (4:0.001:6)';
%      [states, results] = fcn_VD_suspensionQuarterCarFlexibleTire(road, 20, times, ...
%          TransversePosition=-6.3, TireShape="envelope", FigNum=2);
%
%     See the script: script_test_fcn_VD_suspensionQuarterCarFlexibleTire
%     for a full test suite.
%
% This function was written on 2026_12_28 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionQuarterCarFlexibleTire
%   % * First write (W186, D326)
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionQuarterCarFlexibleTire
%   % * The forces, the wheel's motion and the road come from functions shared
%   %   with the other suspension models (W190, D336); same answers
%   % * The road may be a road structure with a grid of heights (D332); new
%   %   option TransversePosition
%   % * New TireShape "envelope": one point on a road that the tire's circle
%   %   has rolled over (D337)
%   % * Faster (Q422): InternalStep is 1 ms (was 0.25 ms), and only the line
%   %   the tire drives on is taken from the road, so only that line is rolled
%   %   over. Answers change a little, most with one point on square edges

% TO-DO:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu
% - The same in Simulink (W155)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	roadPath
	speed
	times
	options.TireShape = "point"
	options.ArmLength = Inf
	options.TransversePosition = 0
	options.Mass = 306
	options.NaturalFrequency = 1.5
	options.DampingRatio = 0.45
	options.TireMass = 20
	options.TireStiffness = 200000
	options.TireDampingRatio = 0.04
	options.TireRadius = 0.3
	options.TravelLimits = [-0.11 0.11]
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
	fcn_INTERNAL_checkInputs(roadPath, speed, times, options);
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
% The car: one corner, and what only this model needs
corner = fcn_VD_fillSuspensionCorners(options.Mass, NaturalFrequencies=options.NaturalFrequency, DampingRatios=options.DampingRatio, ...
	WheelMasses=options.TireMass, TireStiffnesses=options.TireStiffness, TireDampingRatios=options.TireDampingRatio, ...
	TireRadii=options.TireRadius, TravelLimits=options.TravelLimits(:)', FigNum=-1);
car.Corner = corner;
car.Speed = speed;
car.TransversePosition = options.TransversePosition;
car.ArmLength = options.ArmLength;
car.IsArm = isfinite(options.ArmLength);
car.IsCircle = strcmp(options.TireShape, "circle");

% The road, apart from the car: a structure with a grid of heights. This tire
% drives along one line, so of a road structure only that line is taken; a road
% with 100 lines across would take 100 times longer to roll the tire over
if isstruct(roadPath)
	car.RoadPath = fcn_INTERNAL_roadPath(roadPath, options.TransversePosition);
else
	% Level pieces before the first corner and after the last
	car.RoadPath = [roadPath(1,1) - 1000, roadPath(1,2); roadPath; roadPath(end,1) + 1000, roadPath(end,2)];
end
% Two transverse lines with the same heights
trueRoad = struct('Type', 'stGrid', 'Stations', car.RoadPath(:,1)', ...
	'Transverse', options.TransversePosition + [-1 1], 'Heights', repmat(car.RoadPath(:,2)', 2, 1));
car.Road = trueRoad;                                         % the road the tire feels
if strcmp(options.TireShape, "envelope")
	car.Road = fcn_VD_roadSurfaceTireEnvelope(trueRoad, options.TireRadius, FigNum=-1);
end

% The small steps: each interval of times is cut into equal steps no longer
% than InternalStep
stepsPerInterval = ceil(diff(times)/options.InternalStep - 1E-9);
sampleIndices = [1; 1 + cumsum(stepsPerInterval)];
smallTimes = interp1(sampleIndices, times, (1:sampleIndices(end))');

% At the start, body and wheel ride on the road: the road as it is, for every
% TireShape, so that their runs start alike. With an arm, the wheel's
% states are the arm's angle (positive is wheel up) and its rate
[startHeight, startRate] = fcn_VD_suspensionRoadMotion(trueRoad, [speed*times(1), car.TransversePosition], [speed 0], FigNum=-1);
if car.IsArm
	solverStates = [startHeight; startRate; 0; 0];
else
	solverStates = [startHeight; startRate; startHeight; startRate];
end
stateHistory = fcn_VD_simulateRungeKutta(@(t, theseStates, ~) fcn_INTERNAL_derivatives(t, theseStates, car), solverStates, smallTimes, FigNum=-1);
stateHistory = stateHistory(sampleIndices, :);

% The results, from the states at the times asked for
numTimes = numel(times);
states = zeros(numTimes, 4);
[results.TireForces, results.ContactOffsets, results.TireCompressions, results.RoadHeights, results.WheelShifts] = ...
	deal(zeros(numTimes, 2), zeros(numTimes, 1), zeros(numTimes, 1), zeros(numTimes, 1), zeros(numTimes, 1));
if ~car.IsArm && ~car.IsCircle
	% The simple model: all times in one call
	states = stateHistory;
	[results.TireForces, results.ContactOffsets, results.TireCompressions] = fcn_INTERNAL_tirePush(speed*times, speed, states(:,3), states(:,4), car);
	timesOneByOne = [];
else
	timesOneByOne = 1:numTimes;
end
for ith_time = timesOneByOne
	[wheelHeight, wheelRate, wheelShift, shiftRate] = fcn_INTERNAL_wheelMotion(stateHistory(ith_time,:)', car);
	states(ith_time,:) = [stateHistory(ith_time,1:2), wheelHeight, wheelRate];
	wheelStation = speed*times(ith_time) + wheelShift;
	[tireForce, contactOffset, compression] = fcn_INTERNAL_tirePush(wheelStation, speed + shiftRate, wheelHeight, wheelRate, car);
	results.TireForces(ith_time,:) = tireForce;
	results.ContactOffsets(ith_time) = contactOffset;
	results.TireCompressions(ith_time) = compression;
	results.WheelShifts(ith_time) = wheelShift;
end
wheelStations = speed*times + results.WheelShifts;
results.RoadHeights = fcn_VD_suspensionRoadMotion(trueRoad, [wheelStations, options.TransversePosition*ones(numTimes,1)], [speed 0], FigNum=-1);
results.IsAirborne = results.TireCompressions <= 0;
results.SpringElongations = states(:,1) - states(:,3);
results.RestCompression = corner.TireRestCompressions;
results.SpringRate = corner.SpringRates;
results.DamperRate = corner.DamperRates;
results.TireDamperRate = corner.TireDamperRates;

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
	plot(heightAxes, times, 100*states(:,3), '-', 'LineWidth', 2, 'Color', [0.2 0.2 0.2], 'DisplayName', 'wheel');
	plot(heightAxes, times, 100*states(:,1), '-', 'LineWidth', 2, 'Color', [0.85 0.33 0.10], 'DisplayName', 'body');
	ylabel(heightAxes, 'Height from rest [cm]');
	legend(heightAxes, 'Location', 'best');
	forceAxes = subplot(2,1,2,'Parent',figHandle);
	hold(forceAxes, 'on');
	grid(forceAxes, 'on');
	plot(forceAxes, times, results.TireForces(:,2)/1000, '-', 'LineWidth', 2, 'Color', [0.49 0.18 0.56], 'DisplayName', 'tire force, up');
	plot(forceAxes, times, results.TireForces(:,1)/1000, '-', 'LineWidth', 2, 'Color', [0.90 0 0], 'DisplayName', 'tire force, forward');
	xlabel(forceAxes, 'Time [s]');
	ylabel(forceAxes, 'Force [kN]');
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
function fcn_INTERNAL_checkInputs(roadPath, speed, times, options)
% Every check, with a message that says what is expected
stopWith = @(id, message) error(['fcn_VD_suspensionQuarterCarFlexibleTire:' id], message);
isFiniteScalar = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
isPositive = @(value) isFiniteScalar(value) && value > 0;
if ~isstruct(roadPath) && (~isnumeric(roadPath) || size(roadPath,1) < 2 || size(roadPath,2) ~= 2 || ~all(isfinite(roadPath(:))) || any(diff(roadPath(:,1)) <= 0))
	stopWith('roadPath', 'roadPath must be N x 2, [station height] in m, with two or more rows and strictly increasing stations; or a road structure (see fcn_VD_roadSurface).');
end
if isstruct(roadPath)
	fcn_VD_roadSurface(roadPath, [0 0], InputCoordinates="ST", FigNum=[]);          % the road checks itself
end
if ~isFiniteScalar(options.TransversePosition)
	stopWith('transversePosition', 'TransversePosition must be one finite number of meters.');
end
if ~isPositive(speed)
	stopWith('speed', 'speed must be one number of m/s, more than 0.');
end
if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || ~all(isfinite(times)) || any(diff(times) <= 0)
	stopWith('times', 'times must be a column of two or more finite, strictly increasing times, in s.');
end
if ~(ischar(options.TireShape) || (isstring(options.TireShape) && isscalar(options.TireShape))) || ~any(strcmp(options.TireShape, ["point" "envelope" "circle"]))
	stopWith('tireShape', 'TireShape must be "point", "envelope" or "circle".');
end
if ~isnumeric(options.ArmLength) || ~isscalar(options.ArmLength) || isnan(options.ArmLength) || options.ArmLength < 0.2
	stopWith('armLength', 'ArmLength must be one number of meters, 0.2 or more, or Inf for no arm.');
end
positiveNames = ["Mass" "NaturalFrequency" "TireMass" "TireStiffness" "TireRadius" "InternalStep"];
for positiveName = positiveNames
	if ~isPositive(options.(positiveName))
		stopWith('positive', char(positiveName + " must be one number, more than 0."));
	end
end
for ratioName = ["DampingRatio" "TireDampingRatio"]
	if ~isFiniteScalar(options.(ratioName)) || options.(ratioName) < 0
		stopWith('ratio', char(ratioName + " must be one number, 0 or more."));
	end
end
limits = options.TravelLimits;
if ~isnumeric(limits) || numel(limits) ~= 2 || any(isnan(limits)) || limits(1) >= 0 || limits(2) <= 0
	stopWith('travelLimits', 'TravelLimits must be [shortest longest] in m, the first below 0 and the second above.');
end
if ~isempty(options.FigNum) && ~(isFiniteScalar(options.FigNum) && options.FigNum >= 1 && mod(options.FigNum,1) == 0)
	stopWith('figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
end
end % Ends fcn_INTERNAL_checkInputs

%% fcn_INTERNAL_derivatives
function dStatesDt = fcn_INTERNAL_derivatives(t, solverStates, car)
% The rates of the solver's states: [z zDot zt ztDot], or with an arm
% [z zDot angle angleDot]
if ~car.IsArm && ~car.IsCircle
	% The simple model: the road under the tire now, then the shared equations
	[roadHeight, roadHeightRate] = fcn_VD_suspensionRoadMotion(car.Road, [car.Speed*t, car.TransversePosition], [car.Speed 0], FigNum=-1);
	dStatesDt = fcn_VD_suspensionQuarterCarDerivatives(solverStates, roadHeight, roadHeightRate, car.Corner, FigNum=-1);
	return
end

% A round tire or a pivot arm: the same forces of suspension and tire
corner = car.Corner;
[wheelHeight, wheelRate, wheelShift, shiftRate] = fcn_INTERNAL_wheelMotion(solverStates, car);
tireForce = fcn_INTERNAL_tirePush(car.Speed*t + wheelShift, car.Speed + shiftRate, wheelHeight, wheelRate, car);
suspensionForce = fcn_VD_suspensionForces(solverStates(1) - wheelHeight, solverStates(2) - wheelRate, corner, FigNum=-1);

if ~car.IsArm
	% The wheel moves straight up and down: a push along the road does not
	% move it, since the arms hold it
	bodyAcceleration = suspensionForce/corner.BodyMasses - corner.Gravity;
	wheelAcceleration = fcn_VD_suspensionWheelAccelerations(suspensionForce, tireForce(2), corner, FigNum=-1);
	dStatesDt = [solverStates(2); bodyAcceleration; solverStates(4); wheelAcceleration];
else
	% The wheel turns about its pivot on the body, which moves up and down.
	% Two equations for the two accelerations: of body and wheel together,
	% up and down; and of the arm about its pivot
	armLength = car.ArmLength;
	cosAngle = cos(solverStates(3));
	sinAngle = sin(solverStates(3));
	coupling = corner.WheelMasses*armLength*cosAngle;
	inertias = [corner.BodyMasses + corner.WheelMasses, coupling; coupling, corner.WheelMasses*armLength^2];
	efforts = [tireForce(2) - corner.TireRestForces + corner.WheelMasses*armLength*sinAngle*solverStates(4)^2; ...
		armLength*cosAngle*(tireForce(2) - corner.WheelMasses*corner.Gravity - suspensionForce) + armLength*sinAngle*tireForce(1)];
	accelerations = inertias\efforts;
	dStatesDt = [solverStates(2); accelerations(1); solverStates(4); accelerations(2)];
end
end % Ends fcn_INTERNAL_derivatives

%% fcn_INTERNAL_wheelMotion
function [wheelHeight, wheelRate, wheelShift, shiftRate] = fcn_INTERNAL_wheelMotion(solverStates, car)
% Where the wheel is and how fast it moves, up and (on an arm) forward
if car.IsArm
	armLength = car.ArmLength;
	angle = solverStates(3);
	angleRate = solverStates(4);
	wheelHeight = solverStates(1) + armLength*sin(angle);
	wheelRate = solverStates(2) + armLength*cos(angle)*angleRate;
	wheelShift = armLength*(1 - cos(angle));
	shiftRate = armLength*sin(angle)*angleRate;
else
	wheelHeight = solverStates(3);
	wheelRate = solverStates(4);
	wheelShift = 0;
	shiftRate = 0;
end
end % Ends fcn_INTERNAL_wheelMotion

%% fcn_INTERNAL_tirePush
function [tireForce, contactOffset, compression] = fcn_INTERNAL_tirePush(wheelStation, forwardRate, wheelHeight, wheelRate, car)
% The tire's push on the wheel, [forward up] in N, with one contact point or a
% round tire. How hard it pushes is the shared fcn_VD_suspensionTireForces
if ~car.IsCircle
	% One point, straight below the wheel's center. Many moments at once work
	% too, as columns
	contactOffset = zeros(size(wheelStation));
	[roadHeight, roadHeightRate] = fcn_VD_suspensionRoadMotion(car.Road, [wheelStation, car.TransversePosition + contactOffset], [forwardRate 0], FigNum=-1);
	[push, compression] = fcn_VD_suspensionTireForces(roadHeight - wheelHeight, roadHeightRate - wheelRate, car.Corner, FigNum=-1);
	pushDirection = [0 1];
else
	% The road point nearest to the wheel's center. On each straight piece of
	% road within reach, the nearest point is the foot of the perpendicular,
	% or an end of the piece
	tireRadius = car.Corner.TireRadii;
	restCompression = car.Corner.TireRestCompressions;
	centerHeight = tireRadius - restCompression + wheelHeight;
	roadPath = car.RoadPath;
	firstPiece = find(roadPath(:,1) <= wheelStation - tireRadius, 1, 'last');
	lastPiece = find(roadPath(:,1) >= wheelStation + tireRadius, 1) - 1;
	pieces = (firstPiece:lastPiece)';
	pieceStarts = roadPath(pieces,:) - [wheelStation centerHeight];      % seen from the wheel's center
	pieceVectors = roadPath(pieces + 1,:) - roadPath(pieces,:);
	fractions = min(1, max(0, -sum(pieceStarts.*pieceVectors, 2)./sum(pieceVectors.^2, 2)));
	nearestPoints = pieceStarts + fractions.*pieceVectors;
	[distance, nearestPiece] = min(sqrt(sum(nearestPoints.^2, 2)));
	contact = nearestPoints(nearestPiece,:);
	pushDirection = -contact/distance;
	contactOffset = contact(1);
	% The touched point stands still, so the distance changes with the
	% wheel's own motion toward it
	compressionRate = -(pushDirection(1)*forwardRate + pushDirection(2)*wheelRate);
	[push, compression, isAirborne] = fcn_VD_suspensionTireForces(tireRadius - distance - restCompression, compressionRate, car.Corner, FigNum=-1);
	if isAirborne, contactOffset = 0; end
end
tireForce = push*pushDirection;
end % Ends fcn_INTERNAL_tirePush

%% fcn_INTERNAL_roadPath
function roadPath = fcn_INTERNAL_roadPath(roadSurface, transversePosition)
% The road's corners along one line of travel, [station height]; level far
% past both ends
stations = 0;
if isfield(roadSurface, 'Stations')
	stations = roadSurface.Stations(:);
end
stations = [stations(1) - 1000; stations; stations(end) + 1000];
heights = fcn_VD_roadSurface(roadSurface, [stations, transversePosition*ones(numel(stations),1)], InputCoordinates="ST", FigNum=-1);
roadPath = [stations heights];
end % Ends fcn_INTERNAL_roadPath
