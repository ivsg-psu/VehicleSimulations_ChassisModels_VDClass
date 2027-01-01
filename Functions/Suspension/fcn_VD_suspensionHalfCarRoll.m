function [states, results] = fcn_VD_suspensionHalfCarRoll(road, speed, times, options)
%% fcn_VD_suspensionHalfCarRoll
% Simulates a car seen from the rear, driving at a constant speed over a road
% that may differ from left to right: half of the body on a left and a right
% wheel. The body moves up and down (heave) and leans (roll):
%
%             ______________________
%            [    half the body     ]        center of mass: height z,
%              |  |            |  |          roll positive right side down
%             (    )          (    )
%            - left ---------- right -  road
%               |<---- track ---->|
%
% It is fcn_VD_suspensionHalfCarPitch seen from another side: 4 degrees of
% freedom, 8 states, the same equations (fcn_VD_suspensionHalfCarDerivatives).
% The center of mass is midway between the wheels.
%
% An anti-roll bar, a spring between the two sides, may be added.
%
% STRAIGHT AHEAD ONLY: cornering is left out. The tires' side force rolls the
% body too, by an amount that depends on the suspension's arms (its roll
% center), which this model does not have.
%
% FORMAT:
%
%      [states, results] = fcn_VD_suspensionHalfCarRoll(road, speed, times, ...
%          (Mass=...), (TrackWidth=...), (RollInertia=...), (AntiRollStiffness=...), ...
%          (NaturalFrequencies=...), (DampingRatios=...), (TireMass=...), (TireStiffness=...), ...
%          (TireDampingRatio=...), (TireRadius=...), (TravelLimits=...), ...
%          (TireShape=...), (TransversePosition=...), (InternalStep=...), (FigNum=...))
%
% INPUTS:
%
%      road: N x 3, [station, height under the left wheel, height under the right
%      wheel] in m: the road's corners, joined by straight lines, stations
%      strictly increasing; level before and after. N x 2, [station height], is
%      the same on both sides. Or a road structure, as fcn_VD_roadSurface reads
%      it.
%
%      speed: the forward speed, m/s, more than 0. Both wheels are at station
%      speed*t.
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
%      TrackWidth: between the wheels' centers, m. Default 1.52, the 2013 Prius'
%      (its vehicle file).
%
%      RollInertia: of half the body, about its center of mass, kg*m^2. Default
%      155, an estimate: half of the whole car's 350 (its vehicle file), times
%      the body's share of the car's mass. It is 0.44 times Mass*(TrackWidth/2)^2;
%      at 1.00 times, and without a bar, left and right do not feel each other.
%
%      AntiRollStiffness: of a bar between the two sides, N/m: the force at each
%      wheel per meter that one suspension is shorter than the other
%      (fcn_VD_suspensionAntiRollForces). Default 0, no bar.
%
%      NaturalFrequencies, DampingRatios: of the body on the left and the right
%      spring, without a bar, 2 x 1 or one for both: 1.5 Hz and 0.45, as in the
%      quarter-car.
%
%      TireMass, TireStiffness, TireDampingRatio, TireRadius, TravelLimits: as in
%      fcn_VD_suspensionQuarterCarFlexibleTire: 39 kg, 200000 N/m, 0.04, 0.3 m
%      and [-0.11 0.11] m.
%
%      TireShape: "envelope" (default): one contact point on the road after a
%      circle of the tire's size has rolled over it once (D337); or "point", on
%      the road as it is.
%
%      TransversePosition: where the middle of the car drives across the road, m
%      to the left of its reference centerline. Default 0. It matters only for a
%      road structure.
%
%      InternalStep: the longest time step taken inside, s. Default 1E-3
%      (D338).
%
%      FigNum: [] (default) plots nothing. A number plots heave, roll and the
%      tires' forces in that figure. -1 is fast mode: input checks are skipped
%      and nothing is plotted.
%
% OUTPUTS:
%
%      states: N x 8, [z zDot roll rollDot zl zlDot zr zrDot]: height and
%      vertical speed of the body's center of mass, its roll and roll rate
%      (rad, positive right side down), then the left and the right wheel, in m
%      and m/s from rest.
%
%      results: a structure with fields, N x 2, [left right], in m or N
%          RoadHeights       : under each wheel, the road as it is
%          BodyHeights       : of the body right above each wheel
%          SpringElongations : positive is longer than at rest
%          SuspensionForces  : of spring and damper, up on the body
%          AntiRollForces    : of the bar, up on the body
%          TireForces        : up on the wheel; 0 in the air
%          IsAirborne        : true where a tire does not touch the road
%      and Corners and Body, the structures the derivatives use.
%
% DEPENDENCIES:
%
%      fcn_VD_fillSuspensionCorners
%      fcn_VD_suspensionHalfCarSimulate
%      fcn_VD_suspensionRoadAlongLine
%
% EXAMPLES:
%
%      % A bump 1 m long and 5 cm high, under the right wheel only, at 10 m/s
%      road = [0 0 0; 3 0 0; 3.5 0 0.05; 4 0 0; 50 0 0];     % [station left right]
%      times = (0:0.005:3)';
%      [states, results] = fcn_VD_suspensionHalfCarRoll(road, 10, times, FigNum=1);
%
%     See the script: script_test_fcn_VD_suspensionHalfCarRoll
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionHalfCarRoll
%   % * First write (W191, Q427, Q428)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionHalfCarRoll
%   % * The wheel's default mass is 39 kg, not 20 (Sean, Q430)

% TO-DO:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu
% - Cornering, with the roll center, after the four-wheel model works at steady
%   % speed (D341)
% - The same in Simulink (W155)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	road
	speed
	times
	options.Mass = 612
	options.TrackWidth = 1.52
	options.RollInertia = 155
	options.AntiRollStiffness = 0
	options.NaturalFrequencies = 1.5
	options.DampingRatios = 0.45
	options.TireMass = 39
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
% The car. Its center of mass is in the middle, so each spring carries half
halfTrack = options.TrackWidth/2;
checkFigNum = figNum;
if flag_do_plots, checkFigNum = []; end
corners = fcn_VD_fillSuspensionCorners(options.Mass/2*[1; 1], NaturalFrequencies=options.NaturalFrequencies(:), DampingRatios=options.DampingRatios(:), ...
	WheelMasses=options.TireMass, TireStiffnesses=options.TireStiffness, TireDampingRatios=options.TireDampingRatio, ...
	TireRadii=options.TireRadius, TravelLimits=options.TravelLimits(:)', FigNum=checkFigNum);
body = struct('Mass', options.Mass, 'Inertia', options.RollInertia, 'Arms', halfTrack*[1; -1], 'AntiRollStiffness', options.AntiRollStiffness);

% The road along each wheel's line: as it is, and as the tires feel it
wheelLines = options.TransversePosition + halfTrack*[1 -1];              % left, right
trueRoad = fcn_VD_suspensionRoadAlongLine(road, wheelLines, FigNum=checkFigNum);
feltRoad = trueRoad;
if strcmp(options.TireShape, "envelope")
	feltRoad = fcn_VD_suspensionRoadAlongLine(road, wheelLines, TireRadius=options.TireRadius, FigNum=-1);
end

[states, results] = fcn_VD_suspensionHalfCarSimulate(trueRoad, feltRoad, [zeros(2,1) wheelLines'], speed, times, corners, body, ...
	InternalStep=options.InternalStep, FigNum=-1);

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
	plot(heaveAxes, times, 100*states(:,5), '-', 'LineWidth', 1.5, 'Color', [0.6 0.6 0.6], 'DisplayName', 'left wheel');
	plot(heaveAxes, times, 100*states(:,7), '-', 'LineWidth', 1.5, 'Color', [0.2 0.2 0.2], 'DisplayName', 'right wheel');
	ylabel(heaveAxes, 'Height from rest [cm]');
	legend(heaveAxes, 'Location', 'best');
	rollAxes = subplot(3,1,2,'Parent',figHandle);
	plot(rollAxes, times, 180/pi*states(:,3), '-', 'LineWidth', 2, 'Color', [0 0.4470 0.7410]);
	grid(rollAxes, 'on');
	ylabel(rollAxes, 'Roll, right side down [deg]');
	forceAxes = subplot(3,1,3,'Parent',figHandle);
	hold(forceAxes, 'on');
	grid(forceAxes, 'on');
	plot(forceAxes, times, results.TireForces(:,1)/1000, '-', 'LineWidth', 2, 'Color', [0.6 0.6 0.6], 'DisplayName', 'left tire');
	plot(forceAxes, times, results.TireForces(:,2)/1000, '-', 'LineWidth', 2, 'Color', [0.2 0.2 0.2], 'DisplayName', 'right tire');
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
stopWith = @(id, message) error(['fcn_VD_suspensionHalfCarRoll:' id], message);
isPositive = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0;
if ~isPositive(speed)
	stopWith('speed', 'speed must be one number of m/s, more than 0.');
end
if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || ~all(isfinite(times)) || any(diff(times) <= 0)
	stopWith('times', 'times must be a column of two or more finite, strictly increasing times, in s.');
end
for positiveName = ["Mass" "TrackWidth" "RollInertia" "TireRadius" "InternalStep"]
	if ~isPositive(options.(positiveName))
		stopWith('positive', char(positiveName + " must be one number, more than 0."));
	end
end
if ~isPositive(options.AntiRollStiffness) && ~isequal(options.AntiRollStiffness, 0)
	stopWith('antiRollStiffness', 'AntiRollStiffness must be one number of N/m, 0 (no bar) or more.');
end
if ~(ischar(options.TireShape) || (isstring(options.TireShape) && isscalar(options.TireShape))) || ~any(strcmp(options.TireShape, ["point" "envelope"]))
	stopWith('tireShape', 'TireShape must be "point" or "envelope".');
end
if ~isempty(options.FigNum) && ~(isPositive(options.FigNum) && mod(options.FigNum,1) == 0)
	stopWith('figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
end
end % Ends fcn_INTERNAL_checkInputs
