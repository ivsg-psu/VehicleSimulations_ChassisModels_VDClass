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
%          (TireShape=...), (ArmLength=...), (Mass=...), (NaturalFrequency=...), ...
%          (DampingRatio=...), (TireMass=...), (TireStiffness=...), (TireDampingRatio=...), ...
%          (TireRadius=...), (TravelLimits=...), (InternalStep=...), (FigNum=...))
%
% INPUTS:
%
%      roadPath: N x 2, [station height] in m: the road's corners, joined by
%      straight lines. Stations must increase; a vertical edge is two
%      stations close together (for example 1 cm). Before the first corner
%      and after the last, the road goes on level.
%
%      speed: the forward speed, m/s, more than 0. The body is at station
%      speed*t.
%
%      times: N x 1, the times to give results at, in s, strictly
%      increasing. At times(1) everything is at rest, riding on the road.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      TireShape: "point" (default) or "circle", see above.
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
%      InternalStep: the longest time step taken inside, s. Default 2.5E-4.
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
%
% EXAMPLES:
%
%      % A pothole 0.5 m long and 5 cm deep, at 10 m/s
%      roadPath = [0 0; 2 0; 2.01 -0.05; 2.50 -0.05; 2.51 0; 10 0];
%      times = (0:0.001:1)';
%      [states, results] = fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, 10, times, FigNum=1);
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
	options.Mass = 306
	options.NaturalFrequency = 1.5
	options.DampingRatio = 0.45
	options.TireMass = 20
	options.TireStiffness = 200000
	options.TireDampingRatio = 0.04
	options.TireRadius = 0.3
	options.TravelLimits = [-0.11 0.11]
	options.InternalStep = 2.5E-4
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
% Everything the derivatives need, in one structure
naturalFrequency = 2*pi*options.NaturalFrequency;            % rad/s
car.Gravity = 9.81;                                          % m/s^2
car.BodyMass = options.Mass;
car.TireMass = options.TireMass;
car.SpringRate = options.Mass*naturalFrequency^2;            % N/m
car.DamperRate = 2*options.DampingRatio*options.Mass*naturalFrequency;   % N*s/m
car.TireStiffness = options.TireStiffness;
car.TireDamperRate = 2*options.TireDampingRatio*sqrt(options.TireStiffness*options.TireMass);
car.TireRadius = options.TireRadius;
car.RestCompression = (options.Mass + options.TireMass)*car.Gravity/options.TireStiffness;   % m
car.TravelLimits = options.TravelLimits;
car.StopStiffness = 1E6;                                     % N/m, of the rubber stops (an estimate)
car.StopDamperRate = 2000;                                   % N*s/m, while moving into a stop (an estimate)
car.ArmLength = options.ArmLength;
car.IsArm = isfinite(options.ArmLength);
car.IsCircle = strcmp(options.TireShape, "circle");
car.Speed = speed;
% The road, level before its first corner and after its last
car.RoadPath = [roadPath(1,1) - 1000, roadPath(1,2); roadPath; roadPath(end,1) + 1000, roadPath(end,2)];

% The small steps: each interval of times is cut into equal steps no longer
% than InternalStep
stepsPerInterval = ceil(diff(times)/options.InternalStep - 1E-9);
sampleIndices = [1; 1 + cumsum(stepsPerInterval)];
smallTimes = interp1(sampleIndices, times, (1:sampleIndices(end))');

% At the start, body and wheel ride on the road. With an arm, the wheel's
% states are the arm's angle (positive is wheel up) and its rate
[startHeight, startSlope] = fcn_INTERNAL_roadBelow(speed*times(1), car.RoadPath);
if car.IsArm
	solverStates = [startHeight; startSlope*speed; 0; 0];
else
	solverStates = [startHeight; startSlope*speed; startHeight; startSlope*speed];
end
stateHistory = fcn_VD_simulateRungeKutta(@(t, theseStates, ~) fcn_INTERNAL_derivatives(t, theseStates, car), solverStates, smallTimes, FigNum=-1);
stateHistory = stateHistory(sampleIndices, :);

% The results, from the states at the times asked for
numTimes = numel(times);
states = zeros(numTimes, 4);
[results.TireForces, results.ContactOffsets, results.TireCompressions, results.RoadHeights, results.WheelShifts] = ...
	deal(zeros(numTimes, 2), zeros(numTimes, 1), zeros(numTimes, 1), zeros(numTimes, 1), zeros(numTimes, 1));
for ith_time = 1:numTimes
	[wheelHeight, wheelRate, wheelShift, shiftRate] = fcn_INTERNAL_wheelMotion(stateHistory(ith_time,:)', car);
	states(ith_time,:) = [stateHistory(ith_time,1:2), wheelHeight, wheelRate];
	wheelStation = speed*times(ith_time) + wheelShift;
	[tireForce, contactOffset, compression] = fcn_INTERNAL_tireForce(wheelStation, speed + shiftRate, wheelHeight, wheelRate, car);
	results.TireForces(ith_time,:) = tireForce;
	results.ContactOffsets(ith_time) = contactOffset;
	results.TireCompressions(ith_time) = compression;
	results.RoadHeights(ith_time) = fcn_INTERNAL_roadBelow(wheelStation, car.RoadPath);
	results.WheelShifts(ith_time) = wheelShift;
end
results.IsAirborne = results.TireCompressions <= 0;
results.SpringElongations = states(:,1) - states(:,3);
results.RestCompression = car.RestCompression;
results.SpringRate = car.SpringRate;
results.DamperRate = car.DamperRate;
results.TireDamperRate = car.TireDamperRate;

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
if ~isnumeric(roadPath) || size(roadPath,1) < 2 || size(roadPath,2) ~= 2 || ~all(isfinite(roadPath(:))) || any(diff(roadPath(:,1)) <= 0)
	stopWith('roadPath', 'roadPath must be N x 2, [station height] in m, with two or more rows and strictly increasing stations.');
end
if ~isPositive(speed)
	stopWith('speed', 'speed must be one number of m/s, more than 0.');
end
if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || ~all(isfinite(times)) || any(diff(times) <= 0)
	stopWith('times', 'times must be a column of two or more finite, strictly increasing times, in s.');
end
if ~(ischar(options.TireShape) || (isstring(options.TireShape) && isscalar(options.TireShape))) || ~any(strcmp(options.TireShape, ["point" "circle"]))
	stopWith('tireShape', 'TireShape must be "point" or "circle".');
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
[wheelHeight, wheelRate, wheelShift, shiftRate] = fcn_INTERNAL_wheelMotion(solverStates, car);
tireForce = fcn_INTERNAL_tireForce(car.Speed*t + wheelShift, car.Speed + shiftRate, wheelHeight, wheelRate, car);

% What spring, damper and stops pull body and wheel together with, on top of
% the spring's push at rest, which carries the body
elongation = solverStates(1) - wheelHeight;
elongationRate = solverStates(2) - wheelRate;
pullTogether = car.SpringRate*elongation + car.DamperRate*elongationRate;
if elongation > car.TravelLimits(2)
	pullTogether = pullTogether + car.StopStiffness*(elongation - car.TravelLimits(2)) + car.StopDamperRate*max(0, elongationRate);
elseif elongation < car.TravelLimits(1)
	pullTogether = pullTogether + car.StopStiffness*(elongation - car.TravelLimits(1)) + car.StopDamperRate*min(0, elongationRate);
end

totalWeight = (car.BodyMass + car.TireMass)*car.Gravity;
if ~car.IsArm
	% The wheel moves straight up and down: a push along the road does not
	% move it, since the arms hold it
	bodyAcceleration = -pullTogether/car.BodyMass;
	wheelAcceleration = (pullTogether + tireForce(2) - totalWeight)/car.TireMass;
	dStatesDt = [solverStates(2); bodyAcceleration; solverStates(4); wheelAcceleration];
else
	% The wheel turns about its pivot on the body, which moves up and down.
	% Two equations for the two accelerations: of body and wheel together,
	% up and down; and of the arm about its pivot
	armLength = car.ArmLength;
	cosAngle = cos(solverStates(3));
	sinAngle = sin(solverStates(3));
	springPush = car.BodyMass*car.Gravity - pullTogether;    % up on the body, down on the wheel
	coupling = car.TireMass*armLength*cosAngle;
	inertias = [car.BodyMass + car.TireMass, coupling; coupling, car.TireMass*armLength^2];
	efforts = [tireForce(2) - totalWeight + car.TireMass*armLength*sinAngle*solverStates(4)^2; ...
		armLength*cosAngle*(tireForce(2) - car.TireMass*car.Gravity - springPush) + armLength*sinAngle*tireForce(1)];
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

%% fcn_INTERNAL_tireForce
function [tireForce, contactOffset, compression] = fcn_INTERNAL_tireForce(wheelStation, forwardRate, wheelHeight, wheelRate, car)
% The tire's push on the wheel, [forward up] in N: a stiff spring and a weak
% damper that can push but not pull
if ~car.IsCircle
	% One point, straight below the wheel's center
	[roadHeight, roadSlope] = fcn_INTERNAL_roadBelow(wheelStation, car.RoadPath);
	compression = car.RestCompression + roadHeight - wheelHeight;
	compressionRate = roadSlope*forwardRate - wheelRate;
	pushDirection = [0 1];
	contactOffset = 0;
else
	% The road point nearest to the wheel's center. On each straight piece of
	% road within reach, the nearest point is the foot of the perpendicular,
	% or an end of the piece
	centerHeight = car.TireRadius - car.RestCompression + wheelHeight;
	roadPath = car.RoadPath;
	firstPiece = find(roadPath(:,1) <= wheelStation - car.TireRadius, 1, 'last');
	lastPiece = find(roadPath(:,1) >= wheelStation + car.TireRadius, 1) - 1;
	pieces = (firstPiece:lastPiece)';
	pieceStarts = roadPath(pieces,:) - [wheelStation centerHeight];      % seen from the wheel's center
	pieceVectors = roadPath(pieces + 1,:) - roadPath(pieces,:);
	fractions = min(1, max(0, -sum(pieceStarts.*pieceVectors, 2)./sum(pieceVectors.^2, 2)));
	nearestPoints = pieceStarts + fractions.*pieceVectors;
	[distance, nearestPiece] = min(sqrt(sum(nearestPoints.^2, 2)));
	contact = nearestPoints(nearestPiece,:);
	pushDirection = -contact/distance;
	compression = car.TireRadius - distance;
	% The touched point stands still, so the distance changes with the
	% wheel's own motion toward it
	compressionRate = -(pushDirection(1)*forwardRate + pushDirection(2)*wheelRate);
	contactOffset = contact(1);
end
if compression > 0
	push = max(0, car.TireStiffness*compression + car.TireDamperRate*compressionRate);
else
	compression = 0;
	push = 0;
	contactOffset = 0;
end
tireForce = push*pushDirection;
end % Ends fcn_INTERNAL_tireForce

%% fcn_INTERNAL_roadBelow
function [roadHeight, roadSlope] = fcn_INTERNAL_roadBelow(station, roadPath)
% The road's height and slope at a station
piece = find(roadPath(:,1) <= station, 1, 'last');
piece = min(piece, size(roadPath,1) - 1);
roadSlope = (roadPath(piece+1,2) - roadPath(piece,2))/(roadPath(piece+1,1) - roadPath(piece,1));
roadHeight = roadPath(piece,2) + roadSlope*(station - roadPath(piece,1));
end % Ends fcn_INTERNAL_roadBelow
