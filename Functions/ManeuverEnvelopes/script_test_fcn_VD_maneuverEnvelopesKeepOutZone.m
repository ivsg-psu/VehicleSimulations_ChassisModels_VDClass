% script_test_fcn_VD_maneuverEnvelopesKeepOutZone.m
% tests fcn_VD_maneuverEnvelopesKeepOutZone.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesKeepOutZone
%   % * First write (W159, D299, D300)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a car parked 1.2 m into the lane, on a straight road
figNum = 10001;
titleString = sprintf('DEMO case: a parked car');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);   % one speed, m/s
fprintf(1,'Making a table of swerves (about 30 s)...\n');
swerveTable = fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters);
parkedCar = [0 4.48 -4.145 -2.4];               % [near station, far station, right side T, left side T], m
places = linspace(-2.7, -1.3, 40)';             % where the car may be in its lane, T in m
zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, FigNum=figNum);

% Check variable types
assert(isstruct(zone));

% Check variable sizes
assert(isequal(size(zone.LastStations), [40 1]));
assert(isequal(size(zone.SwerveTransverse), [71 40]));

% Check variable values
hasLast = ~isnan(zone.LastStations);
assert(isequal(hasLast, zone.FlagNeedsSwerve));
assert(all(diff(zone.LastStations(hasLast)) > 0));     % further left in the lane: the last moment comes later
assert(~any(zone.FlagImpossible));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: the real car clears the object from the last moment, and hits it when it starts later
% The check shares nothing with the shortcut: st5dof simulated again, and
% the car's real, turning rectangle against the object itself
figNum = 20001;
titleString = sprintf('TEST case: against the real car');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

smallBox = [0 0.1 -1.85 -1.75];
testPlaces = [-2.7; -2.3; -1.9];
for roadCurvature = [0 1/250 -1/250]
	for ith_object = 1:2
		objects = {smallBox, parkedCar};
		zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, objects{ith_object}, testPlaces, RoadCurvature=roadCurvature);
		for ith_place = 1:3
			start = [zone.LastStations(ith_place) testPlaces(ith_place)];
			swerve = [zone.Amplitudes(ith_place) zone.Periods(ith_place)];
			flagHit = fcn_INTERNAL_realCarHits(start, swerve, roadCurvature, objects{ith_object}, swerveTable, vehicleParameters);
			flagHitLater = fcn_INTERNAL_realCarHits(start + [5 0], swerve, roadCurvature, objects{ith_object}, swerveTable, vehicleParameters);
			assert(~flagHit, 'Road %.4f, object %d, place %d: touched.', roadCurvature, ith_object, ith_place);
			assert(flagHitLater, 'Road %.4f, object %d, place %d: 5 m later still clear.', roadCurvature, ith_object, ith_place);
		end
	end
end

%% TEST case: no swerve goes past the limit on the left
figNum = 20002;
titleString = sprintf('TEST case: FarthestLeft');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

toCenter = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, places);
noLimit = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, places, FarthestLeft=Inf);
inLane = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, places, FarthestLeft=-swerveTable.HalfWidth);
assert(max(toCenter.SwerveTransverse(:)) < 0.01);
assert(max(noLimit.SwerveTransverse(:)) > 0.1);
assert(all(toCenter.BumperDistances >= noLimit.BumperDistances - 1E-9));    % a limit can only bring the last moment forward
assert(all(inLane.FlagImpossible) && isempty(inLane.ZonePath));             % the box in mid-lane cannot be passed within the lane

%% TEST case: a wider object needs an earlier swerve; beside the object none is needed
figNum = 20003;
titleString = sprintf('TEST case: width, and beside the object');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

distances = nan(1,3);
for ith_width = 1:3
	zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, [0 0.1 -1.85 -1.85+0.25*ith_width], [-1.8; 1]);
	distances(ith_width) = zone.BumperDistances(1);
	assert(~zone.FlagNeedsSwerve(2) && isnan(zone.LastStations(2)));
end
assert(all(diff(distances) > 0));

%% TEST case: bad inputs
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesKeepOutZone(struct('a',1), smallBox, places), 'badTable'; ...
	@() fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, [1 0 0 1], places), 'badObject'; ...
	@() fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, [0; -1]), 'badPositions'; ...
	@() fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, places, RoadCurvature=NaN), 'badCurvature'; ...
	@() fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, places, SideSpace=-1), 'badLimits'; ...
	@() fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, places, RoadCurvature=1/50), 'outsideTable'};
for ith_call = 1:size(badCalls,1)
	errorFound = '';
	try
		badCalls{ith_call,1}();
	catch thisError
		errorFound = thisError.identifier;
	end
	assert(endsWith(errorFound, badCalls{ith_call,2}), 'Bad call %d gave "%s".', ith_call, errorFound);
end


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, FigNum=[]);
assert(any(zone.FlagNeedsSwerve));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

fastZone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, FigNum=-1);
assert(isequaln(fastZone, zone));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Speed: one zone of 40 places
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode timing\n',figNum);
figure(figNum); close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, RoadCurvature=1/250, FigNum=-1);
end
fprintf(1,'   one zone of 40 places: %.1f ms\n', 1000*toc/Niterations);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG

%% Fail conditions
if 1==0
	% A curve tighter than the table holds
	fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, RoadCurvature=1/20);
end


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

%% fcn_INTERNAL_realCarHits
function flagHit = fcn_INTERNAL_realCarHits(start, swerve, roadCurvature, objectBox, swerveTable, vehicleParameters)
% Simulates the swerve from start = [station T], and looks whether the
% car's rectangle ever touches the object. swerve = [amplitude period]
steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, swerveTable.Speed, roadCurvature/(1 - roadCurvature*start(2)));
times = (0:0.01:swerve(2)+1)';
steering = steadyTurn.Steering + swerve(1)*sin(2*pi*times/swerve(2)).*(times < swerve(2));
states = fcn_VD_st5dofRK4(steadyTurn.InitialStates, 0.01, [0 times(end)], ...
	[times steering repmat([steadyTurn.FrontTorque 0], numel(times), 1)], vehicleParameters, FrictionCoefficient=0.75);

% Put the car on the road, moving along it
[startX, startY, roadHeading] = fcn_INTERNAL_roadToMap(start(1), start(2), roadCurvature);
turned = roadHeading - atan2(states(1,2), states(1,1));
X = startX + cos(turned)*states(:,6) - sin(turned)*states(:,7);
Y = startY + sin(turned)*states(:,6) + cos(turned)*states(:,7);
heading = turned + states(:,8);

% Points 2 cm apart along the object's edge: is one inside the car?
% (The object is smaller than the car, so its edge always shows a touch)
Npoints = 2 + ceil(max(objectBox([2 4]) - objectBox([1 3]))/0.02);
along = linspace(0, 1, Npoints)';
stations = objectBox(1) + (objectBox(2)-objectBox(1))*[along; along; 0*along; 0*along+1];
transverse = objectBox(3) + (objectBox(4)-objectBox(3))*[0*along; 0*along+1; along; along];
[edgeX, edgeY] = fcn_INTERNAL_roadToMap(stations, transverse, roadCurvature);
ahead = cos(heading).*(edgeX' - X) + sin(heading).*(edgeY' - Y);
left = -sin(heading).*(edgeX' - X) + cos(heading).*(edgeY' - Y);
flagInCar = ahead < swerveTable.CGToFrontBumper & ahead > -swerveTable.CGToRearBumper & abs(left) < swerveTable.HalfWidth;
flagHit = any(flagInCar, 'all');
end % Ends fcn_INTERNAL_realCarHits

%% fcn_INTERNAL_roadToMap
function [X, Y, heading] = fcn_INTERNAL_roadToMap(stations, transverse, curvature)
% From station and T to the map; the road starts at the origin along +X
heading = curvature*stations;
if curvature==0
	X = stations;
	Y = transverse;
else
	X = (1/curvature - transverse).*sin(heading);
	Y = 1/curvature - (1/curvature - transverse).*cos(heading);
end
end % Ends fcn_INTERNAL_roadToMap
