% script_test_fcn_VD_maneuverEnvelopesKeepOutZone.m
% tests fcn_VD_maneuverEnvelopesKeepOutZone.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesKeepOutZone
%   % * First write (W159, D299, D300)
%   % * Several objects: against the real car and a plain search (W159, D284)
%   % * A road whose radius changes, against the simulated car (W159, D308)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesKeepOutZone
%   % * Section titles and header as in the IVSG template; same code (W189)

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


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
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
	@() fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, places, LookAhead=-1), 'badLookAhead'; ...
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

%% TEST case: the same object twice gives the same answer as once
figNum = 20005;
titleString = sprintf('TEST case: the same object twice');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for roadCurvature = [0 1/250 -1/250]
	once = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, RoadCurvature=roadCurvature);
	twice = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, [parkedCar; parkedCar], places, RoadCurvature=roadCurvature);
	assert(isequal(isnan(once.LastStations), isnan(twice.LastStations)));
	assert(max(abs(once.LastStations - twice.LastStations)) < 1E-9);
	assert(isequaln(once.Spans, twice.Spans));
end

%% TEST case: a parked car with a truck behind it, against the real car
% The swerve that just clears the first object runs into the second, so the
% last moment must come earlier than for each object alone
figNum = 20006;
titleString = sprintf('TEST case: two objects, against the real car');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

carAndTruck = [parkedCar; 5.5 13.5 -3.9 -1.2];
for roadCurvature = [0 1/250 -1/250]
	both = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, carAndTruck, testPlaces, RoadCurvature=roadCurvature);
	alone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, carAndTruck(1,:), testPlaces, RoadCurvature=roadCurvature);
	assert(all(both.FirstObject==1) && ~any(both.FlagImpossible));
	assert(all(both.LastStations < alone.LastStations - 0.5));
	for ith_place = 1:3
		start = [both.LastStations(ith_place) testPlaces(ith_place)];
		swerve = [both.Amplitudes(ith_place) both.Periods(ith_place)];
		for ith_object = 1:2
			assert(~fcn_INTERNAL_realCarHits(start, swerve, roadCurvature, carAndTruck(ith_object,:), swerveTable, vehicleParameters));
		end
		% The first object's own last swerve hits the truck
		start = [alone.LastStations(ith_place) testPlaces(ith_place)];
		swerve = [alone.Amplitudes(ith_place) alone.Periods(ith_place)];
		assert(fcn_INTERNAL_realCarHits(start, swerve, roadCurvature, carAndTruck(2,:), swerveTable, vehicleParameters));
	end
end

%% TEST case: Spans against a search over starts, periods and widths
figNum = 20007;
titleString = sprintf('TEST case: the zone against a plain search');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stoppedCar = [2 6.5 0.95 2.7];              % in the other lane, across the center line's left
scenes = {carAndTruck, [parkedCar; 14 18.5 0.95 2.7], [parkedCar; 150 154.5 -4.145 -2.4], [parkedCar; stoppedCar]};
expectedRows = [1 1 2 1];
for ith_scene = 1:numel(scenes)
	startT = -1.829;
	zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, scenes{ith_scene}, startT);
	assert(size(zone.Spans,1)==expectedRows(ith_scene), 'Scene %d: %d rows.', ith_scene, size(zone.Spans,1));
	latest = fcn_INTERNAL_searchLatest(swerveTable, zone.GrownBox, startT);
	assert(zone.LastStations > latest - 1.0, 'Scene %d: the search finds a start %.2f m later.', ith_scene, latest - zone.LastStations);
	assert(zone.LastStations < latest + 1.5, 'Scene %d: the search finds none within %.2f m.', ith_scene, zone.LastStations - latest);
end

%% TEST case: a wall across the road behind the object; a gap between two objects
figNum = 20008;
titleString = sprintf('TEST case: wall, and gap');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

middle = -1.829;
alone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, middle);
stopDistance = swerveTable.Speed^2/(2*9.81*swerveTable.AccelerationLimit);

% No swerve passes the wall. Passing the parked car needs room to stop after it
wall = [20 21 -4 4];
withWall = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, [parkedCar; wall], middle);
assert(withWall.FlagImpossible);
swerveEnd = find(swerveTable.TimesAfter <= 0, 1, 'last');
assert(abs(withWall.SwerveStations(swerveEnd) + stopDistance - withWall.GrownBox(2,1)) < 0.01);     % it stops just in front of the wall
assert(fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, wall, middle).FlagImpossible);
assert(isempty(fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, wall, middle).Spans));

% Beyond the look-ahead distance the wall does not change the last moment
farWall = [parkedCar; 200 201 -4 4];
assert(abs(fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, farWall, middle).LastStations - alone.LastStations) < 0.01);
assert(fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, farWall, middle, LookAhead=250).LastStations < alone.LastStations - 10);

% A long object on the left: the swerve must be smaller, and stay between
gap = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, [parkedCar; 0 60 0.6 2], middle);
assert(~gap.FlagImpossible);
assert(max(gap.SwerveTransverse(gap.SwerveStations > gap.GrownBox(2,1))) < gap.GrownBox(2,3));
assert(max(alone.SwerveTransverse) > gap.GrownBox(2,3));
assert(gap.LastStations < alone.LastStations - 0.1);


%% TEST case: a road whose radius changes
figNum = 20009;
titleString = sprintf('TEST case: a road whose radius changes, against the simulated car');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The same curvature everywhere gives what one number gives
sameEverywhere = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, testPlaces, RoadCurvature=[-200 1/250; 200 1/250], SideSpace=0.1);
oneNumber = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, testPlaces, RoadCurvature=1/250);
assert(max(abs(sameEverywhere.LastStations - oneNumber.LastStations)) < 0.51);        % its steps are 0.5 m
assert(all(sameEverywhere.LastStations <= oneNumber.LastStations + 1E-6));

% Into a left curve within 40 m, with the object before, in and after the
% change; and from a left curve to a right curve
intoLeft = @(where) [where 0; where+40 1/250];
leftToRight = @(where) [where 1/250; where+60 -1/250];
roadTables = {intoLeft(60), intoLeft(-20), intoLeft(-40), intoLeft(-150), leftToRight(-30), leftToRight(-60)};
curvedDistances = nan(1, numel(roadTables));
for ith_road = 1:numel(roadTables)
	zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, testPlaces, RoadCurvature=roadTables{ith_road});
	assert(~any(zone.FlagImpossible) && size(zone.Spans,1)==3);
	curvedDistances(ith_road) = zone.BumperDistances(2);
	for ith_place = 1:2:3
		start = [zone.LastStations(ith_place) testPlaces(ith_place)];
		swerve = [zone.Amplitudes(ith_place) zone.Periods(ith_place)];
		[gap, laneError] = fcn_INTERNAL_driveWinding(start, swerve, roadTables{ith_road}, parkedCar, swerveTable, vehicleParameters);
		gapLater = fcn_INTERNAL_driveWinding(start + [8 0], swerve, roadTables{ith_road}, parkedCar, swerveTable, vehicleParameters);
		assert(laneError < 0.1);                         % the test's own driver keeps the lane
		assert(gap > 0.1, 'Road %d, place %d: %.2f m.', ith_road, ith_place, gap);
		assert(gapLater==0, 'Road %d, place %d: 8 m later still clear.', ith_road, ith_place);
	end
end
straightDistance = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, testPlaces, SideSpace=0.3).BumperDistances(2);
curveDistance = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, testPlaces, RoadCurvature=1/250, SideSpace=0.3).BumperDistances(2);
assert(abs(curvedDistances(1) - straightDistance) < 0.51);                               % the curve comes after the swerve
assert(abs(curvedDistances(4) - curveDistance) < 0.51);                                  % the change is long past
assert(curvedDistances(2) > straightDistance - 0.51 && curvedDistances(2) < curveDistance + 0.51);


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
tic;
for ith_test = 1:5
	fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, carAndTruck, places, RoadCurvature=1/250, FigNum=-1);
end
fprintf(1,'   the same with two objects: %.1f ms\n', 1000*toc/5);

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

%% fcn_INTERNAL_searchLatest
function latest = fcn_INTERNAL_searchLatest(swerveTable, grownBox, startT)
% The latest start on a straight road, by trying every start (0.1 m apart),
% period and size, with none of the function's shortcuts
swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, 0);
Ninstants = size(swerves.Offsets, 1);
periods = linspace(swerves.Periods(1), swerves.Periods(end), 81);
sizes = linspace(0, 1, 121);
distances = reshape(interpn(1:Ninstants, swerves.Periods, swerves.AmplitudeShares, swerves.Distances, (1:Ninstants)', periods, sizes), Ninstants, []);
offsets = startT + reshape(interpn(1:Ninstants, swerves.Periods, swerves.AmplitudeShares, swerves.Offsets, (1:Ninstants)', periods, sizes), Ninstants, []);
firstNear = min(grownBox(startT > grownBox(:,3) & startT < grownBox(:,4), 1));
firstLeft = grownBox(grownBox(:,1)==firstNear & startT < grownBox(:,4), 4);
isAllowed = max(offsets,[],1) <= 0 & offsets(end,:) >= firstLeft(1);
distances = distances(:,isAllowed);
offsets = offsets(:,isAllowed);

% After the swerve, the car keeps its place for the distance to stop
lookAhead = swerveTable.Speed^2/(2*9.81*swerveTable.AccelerationLimit);
swerveEnd = find(swerveTable.TimesAfter <= 0, 1, 'last');
distances = [distances; distances(swerveEnd,:) + (0.02:0.02:1)'*lookAhead];
offsets = [offsets; repmat(offsets(end,:), 50, 1)];
latest = -Inf;
for start = firstNear:-0.1:firstNear-150
	flagTouches = false(1, size(distances,2));
	for ith_object = 1:size(grownBox,1)
		flagTouches = flagTouches | any(start + distances > grownBox(ith_object,1) & start + distances < grownBox(ith_object,2) & ...
			offsets > grownBox(ith_object,3) & offsets < grownBox(ith_object,4), 1);
	end
	if ~all(flagTouches)
		latest = start;
		return
	end
end
end % Ends fcn_INTERNAL_searchLatest

%% fcn_INTERNAL_driveWinding
function [gap, laneError, body] = fcn_INTERNAL_driveWinding(start, swerve, roadTable, objectBox, table, vehicle)
% The simulated car on a road whose radius changes. A simple look-ahead
% driver keeps it in its lane from 60 m before the start; that steering is
% recorded, driven again with the swerve added, and the car's rectangle is
% compared with the object. start = [station T], swerve = [amplitude period],
% roadTable = rows of [station curvature]
stations = (start(1)-70:0.1:start(1)+220)';
curvatures = interp1(roadTable(:,1), roadTable(:,2), min(max(stations, roadTable(1,1)), roadTable(end,1)));
headings = cumtrapz(stations, curvatures);
road = [cumtrapz(stations, cos(headings)) cumtrapz(stations, sin(headings)) headings];     % X, Y, heading of its center
steeringFor = @(curvature) sign(curvature).*interp1(table.CurveCurvatures, table.CurveSteering, abs(curvature), 'linear', 'extrap');

deltaT = 0.01;
Nblock = 5;                         % the driver looks every 0.05 s
Ntimes = Nblock*ceil((60/table.Speed + swerve(2) + 1)/(Nblock*deltaT)) + 1;
times = deltaT*(0:Ntimes-1)';
station = start(1) - 60;
here = interp1(stations, road, station);
curvatureHere = interp1(stations, curvatures, station);
steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, table.Speed, curvatureHere/(1 - curvatureHere*start(2)), FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
states = steadyTurn.InitialStates;
turned = here(3) - atan2(states(2), states(1));
origin = here(1:2) + start(2)*[-sin(here(3)) cos(here(3))];
toMap = @(x) [origin(1) + cos(turned)*x(:,6) - sin(turned)*x(:,7), origin(2) + sin(turned)*x(:,6) + cos(turned)*x(:,7), turned + x(:,8)];
torques = repmat([steadyTurn.FrontTorque 0], Ntimes, 1);
steering = steadyTurn.Steering + zeros(Ntimes, 1);
startTime = NaN;
laneError = 0;
lookDistance = 16;                  % m
steeringPerCurvature = steeringFor(0.004)/0.004;
for first = 1:Nblock:Ntimes-Nblock
	place = toMap(states);
	for ith_pass = 1:3              % the nearest point of the road's center
		here = interp1(stations, road, station);
		station = station + cos(here(3))*(place(1) - here(1)) + sin(here(3))*(place(2) - here(2));
	end
	offset = -sin(here(3))*(place(1) - here(1)) + cos(here(3))*(place(2) - here(2)) - start(2);
	laneError = max(laneError, abs(offset));
	if isnan(startTime) && station >= start(1)
		startTime = times(first) - (station - start(1))/table.Speed;
	end
	course = place(3) + atan2(states(2), states(1)) - here(3);
	curvatureAhead = interp1(stations, curvatures, station + 5);
	wanted = steeringFor(curvatureAhead/(1 - curvatureAhead*start(2))) - steeringPerCurvature*2/lookDistance^2*(offset + lookDistance*sin(course));
	block = first:first+Nblock;
	steering(block) = linspace(steering(first), wanted, Nblock+1)';
	blockStates = fcn_VD_st5dofRK4(states, deltaT, [0 Nblock*deltaT], [times(1:Nblock+1) steering(block) torques(1:Nblock+1,:)], vehicle, FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
	states = blockStates(end,:);
end

swerveTimes = times - startTime;
steering = steering + swerve(1)*sin(2*pi*swerveTimes/swerve(2)).*(swerveTimes >= 0 & swerveTimes < swerve(2));
allStates = fcn_VD_st5dofRK4(steadyTurn.InitialStates, deltaT, [0 times(end)], [times steering torques], vehicle, FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
body = toMap(allStates);
body = body(swerveTimes >= 0, :);

% Points 5 cm apart along the object's edges, against the car's rectangle
along = linspace(objectBox(1), objectBox(2), 2 + ceil((objectBox(2) - objectBox(1))/0.05))';
across = linspace(objectBox(3), objectBox(4), 2 + ceil((objectBox(4) - objectBox(3))/0.05))';
edges = [along objectBox(3)+0*along; along objectBox(4)+0*along; objectBox(1)+0*across across; objectBox(2)+0*across across];
center = interp1(stations, road, edges(:,1));
edgeX = center(:,1) - edges(:,2).*sin(center(:,3));
edgeY = center(:,2) + edges(:,2).*cos(center(:,3));
ahead = cos(body(:,3)).*(edgeX' - body(:,1)) + sin(body(:,3)).*(edgeY' - body(:,2));
left = -sin(body(:,3)).*(edgeX' - body(:,1)) + cos(body(:,3)).*(edgeY' - body(:,2));
outsideAlong = max(max(ahead - table.CGToFrontBumper, -table.CGToRearBumper - ahead), 0);
gap = min(hypot(outsideAlong, max(abs(left) - table.HalfWidth, 0)), [], 'all');
end % Ends fcn_INTERNAL_driveWinding
