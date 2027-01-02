%% script_demo_VD_lastMomentSwerve
% Demo: the last moment to swerve around an object on the right side of
% the lane, found by looking up paths instead of simulating them (W159;
% design note Documents/Documentation_VDClass_ManeuverTrees.md):
%
%   Main ideas      the car shrunk to a point and the object grown; a tree of paths simulated once; what changes when the
%                   road curves; looking the change up from the curvature
%   The swerve      hard steering against a lane change (one period of a
%                   sine), and its two numbers: amplitude and period
%   The object      the corner to miss; the last-moment outline and
%                   the keep-out zone, for a 10 cm box and a parked car,
%                   on a straight road and on curves
%   Checks          looked-up paths against simulated ones; the outline
%                   against the real car; the work, against a search that
%                   simulates
%   The answer      a last panel: does this method work, generally?
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_lastMomentSwerve
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 10; script_demo_VD_lastMomentSwerve
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in mph, distances in m, times in s, steering in deg, and
% accelerations in g.
%
% This script was written on 2026_12_23 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lastMomentSwerve
%   % * First write (W159, D298 to D301)
%   % * After Sean's look (T009, D302): equal axes, a real road and stick-figure
%   %   cars; new panel, the car shrunk to a point; the two numbers of the
%   %   lane change with their equations; check 1 over the whole table, with
%   %   the stored turns shown; the tradeoffs panel removed
%   % * The outlines run across the whole front of the object, as in
%   %   script_demo_VD_severalObjects (W165, D311)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lastMomentSwerve
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts
%   %   with its number, a unit on every number, and the axes' units in
%   %   square brackets

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
% The conditions the method is tried in. The panels show number mainCondition.
conditionNames = ["35 mph, dry" "55 mph, dry" "75 mph, dry" "55 mph, wet" "55 mph, dry, near the grip limit"];
speedsMph = [35 55 75 55 55];
surfaces = ["dry" "dry" "dry" "wet" "dry"];
accelerationLimits = [0.5 0.5 0.5 0.3 0.65];     % g, for the curve and the swerve together
mainCondition = 2;

% The road and the objects. T is measured from the center of the pavement,
% positive to the left; an object is [near station, far station, right T, left T]
laneWidth = 12*0.3048;                           % m, 12 ft
curveRadius = 250;                               % m
smallBox = [0 0.1 -laneWidth/2 + [-0.05 0.05]];     % 10 cm, in the middle of the right lane
parkedCar = [0 4.48 -4.145 -2.4];                % the same car, parked half on the shoulder
secondsPerStep = 5;                              % how long each still panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_maneuverEnvelopesKeepOutZone','file') || ~exist('fcn_VD_demoPanels','file')
	error('Run script_demo_VD first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', num2str(demoMenuChoice));
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: the last moment to swerve around an object, looked up instead of simulated', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');

% The slow part is done once and kept in Data/demoData_lastMomentSwerve.mat,
% so the demo opens at once (fcn_VD_demoStoredResults). It is done again when
% a setting or the vehicle changes, or after typing demoRecompute = true
% before running this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_lastMomentSwerve.mat');
resultSettings = struct('speeds', speedsMph*0.44704, 'surfaces', surfaces, 'accelerationLimits', accelerationLimits, ...
	'mainCondition', mainCondition, 'laneWidth', laneWidth, 'curveRadius', curveRadius, 'smallBox', smallBox, ...
	'parkedCar', parkedCar, 'vehicleParameters', vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 5 minutes");

% What the drawing functions need, in one structure. The outlines are
% looked up here, each time the demo runs: that is the point of the method
sceneData = storedResults;
sceneData.ConditionNames = conditionNames;
sceneData.MainName = conditionNames(mainCondition);
sceneData.LaneWidth = laneWidth;
sceneData.CurveRadius = curveRadius;
sceneData.SmallBox = smallBox;
sceneData.ParkedCar = parkedCar;
sceneData.VehicleParameters = vehicleParameters;
sceneData.FollowedPath = 9;                      % of the 11 paths, right to left: one that swerves left
sceneData.TreePeriod = 5;                        % which stored period the tree of lane changes shows: 1.6 s
swerveTable = storedResults.SwerveTable;
rightmostPlace = -laneWidth + swerveTable.HalfWidth;          % the car just inside the lane
places = linspace(rightmostPlace, -0.6, 60)';
roadCurvatures = [0 1 -1]/curveRadius;
% The outlines run across the whole front of the object, from the right edge
% to the left edge of the grown box, also where it stands on the shoulder
boxPlaces = fcn_INTERNAL_acrossFront(smallBox, swerveTable);
carPlaces = fcn_INTERNAL_acrossFront(parkedCar, swerveTable);
for ith_road = 1:3
	sceneData.BoxZones(ith_road) = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, boxPlaces, RoadCurvature=roadCurvatures(ith_road));
	sceneData.CarZones(ith_road) = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, carPlaces, RoadCurvature=roadCurvatures(ith_road));
end

% How long the two basic steps take on this computer
sceneData.SecondsPerSimulation = fcn_INTERNAL_timeOneSimulation(swerveTable, vehicleParameters);
repeats = 20;
startTime = tic;
for ith_repeat = 1:repeats
	fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, RoadCurvature=1/curveRadius, FigNum=-1);
end
sceneData.SecondsPerLookUp = toc(startTime)/repeats;

% The work for one outline, in simulations: a search tries starts and
% swerves for each place in the lane
Nplaces = numel(places);
sceneData.SimulationsBySearch = Nplaces*mean(storedResults.SearchCounts);
sceneData.SimulationsPerOutline = numel(swerveTable.Periods);       % each swerve once, then slid by hand
sceneData.SimulationsForTable = swerveTable.NumberOfSimulations;
pathCheck = storedResults.PathCheck;
allPeriods = [vertcat(sceneData.BoxZones.Periods); vertcat(sceneData.CarZones.Periods)];      % the swerves in the outlines
allPlaces = [vertcat(sceneData.BoxZones.Transverse); vertcat(sceneData.CarZones.Transverse)];
usedPeriods = allPeriods(allPlaces >= rightmostPlace);                                        % from places in the lane
slowestUsed = max(allPeriods);                                                                % from the shoulder: further to go
shoulderError = max(pathCheck.Errors(:, 1:find(swerveTable.Periods >= slowestUsed, 1)), [], 'all');
speedUp = sceneData.SimulationsBySearch*sceneData.SecondsPerSimulation/sceneData.SecondsPerLookUp;

% The check against the real car, all conditions together
checks = storedResults.Checks;
isCompared = ~isnan(checks.Early);
isMissed = checks.FlagSwerve & ~isCompared;                          % the real car misses the object anyway
Ncompared = nnz(isCompared);
Nlate = nnz(checks.Early(isCompared) < 0);
Nimpossible = nnz(checks.FlagImpossible);
largestEarly = max(checks.Early(isCompared));
smallestEarly = min(checks.Early(isCompared));

% The hard-left swerve against the lane change
hard = storedResults.Hard;
hardRow = find(hard.Transverse - hard.Transverse(1) >= hard.NeededForBox, 1);     % where it reaches the grown box's left side
hardHeading = hard.Heading(hardRow)*180/pi;
boxMiddle = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, -laneWidth/2);
carMiddle = arrayfun(@(k) fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, -laneWidth/2, RoadCurvature=k).BumperDistances, roadCurvatures);
sceneData.HardShift = hard.Station(hardRow);
sceneData.BoxMiddle = boxMiddle;

%% The panels: one per step of the story
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1 (goal): a car (blue) is driving on a road, approaching a car parked half on the shoulder, half in the travel lane. Where is the last place ' ...
	'the blue car can start to swerve to the left, with a given acceleration limit, and still avoid hitting the parked car?'], ...
	['This "last moment to swerve" is useful to automated driving systems, which must avoid passing this boundary at any time. ' ...
	'This demo investigates a fast method to find this boundary in practice.']}, ...
	1, secondsPerStep + 3, @(a,s) fcn_INTERNAL_drawGoal(a, sceneData)); ...
	fcn_INTERNAL_makePanel({['Panel 2: a simpler, equal problem: shrink the moving car to one point, its center of gravity (CG), and grow the object by the same amounts. ' ...
	'While the car points along the road, it touches the object exactly when the point touches the grown object.']}, ...
	2, secondsPerStep + 1, @(a,s) fcn_INTERNAL_drawShrinkAndGrow(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: Idea 1: simulate once. All the paths of a car going straight, one for each steering command: the template. ' ...
	'(2013 Prius, st5dof with brush tires, %s.)'], sceneData.MainName)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawTemplate(a, sceneData)); ...
	fcn_INTERNAL_makePanel({['Panel 4: Idea 2: on a curve the car is already turning, so its paths differ. Simulate the same commands from five steady turns ' ...
	'(reds, darker is tighter), and keep only the differences, point by point.']}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawCorrections(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: Idea 3: on the road, the curvature says which two stored turns to blend. Template plus differences gives the paths for this ' ...
	'curve, here of %.0f m radius; turning and shifting them puts them anywhere on it. Nothing is simulated.'], curveRadius)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawOnCurve(a, sceneData)); ...
	fcn_INTERNAL_makePanel({['Panel 6: there is no requirement that the steering has to be a constant input. A lane-change input may be preferred, because it keeps the ' ...
	'swerving car from departing the road suddenly after missing an object. The next panels explore how a lane change is specified.'], ...
	sprintf('(Here: %.1f s lane changes, left and right, from gentle up to %.1f g in all.)', swerveTable.Periods(sceneData.TreePeriod), swerveTable.AccelerationLimit)}, ...
	1, secondsPerStep + 2, @(a,s) fcn_INTERNAL_drawSwerveTree(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7: which swerve? Hard steering clears a 10 cm box, but then the car points %.0f deg to the left and crosses the whole road. ' ...
	'One period of a sine, a lane change, ends along the road again, no further left than the dashed center line, and it may even start a little later.'], hardHeading)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawHardOrSine(a, sceneData)); ...
	fcn_INTERNAL_makePanel({['Panel 8: the lane change is set by 2 values: the period P and the amplitude A. P mostly sets how far the car moves over; ' ...
	'A mostly sets the largest acceleration and the steering rate.']}, ...
	3, secondsPerStep + 2, @(a,s) fcn_INTERNAL_drawPeriods(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({['Panel 9: the target: with the car shrunk to its CG and the 10 cm box grown by the car''s size, only one point matters. ' ...
	'The CG must pass to the left of the circled corner.']}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawOutline(a, sceneData, 1, 1, 0)); ...
	fcn_INTERNAL_makePanel({['Panel 10: slide the shortest swerve up to that corner until it barely misses: where it starts is the last moment. Repeat from other places in the lane, ' ...
	'and the starts draw the last-moment outline.']}, ...
	6, [3 1.5 1.5 1.5 1.5 5], @(a,s) fcn_INTERNAL_drawOutline(a, sceneData, 1, 1, s)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 11: the parked car, %.1f m of it in the lane: the same steps, the same few milliseconds. From the middle of the lane, the front bumper ' ...
	'is %.0f m from the parked car at the last moment: about %.1f s.'], parkedCar(4) + laneWidth, carMiddle(1), carMiddle(1)/swerveTable.Speed)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawOutline(a, sceneData, 2, 1, 6)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 12: now on curves of %.0f m radius. The parked car is at the same offset position in the lane. To stay on the curve, the moving car must ' ...
	'already use some of its %.1f g, and the smaller remainder limits how hard it can swerve.'], curveRadius, swerveTable.AccelerationLimit)}, ...
	2, secondsPerStep, @(a,s) fcn_INTERNAL_drawMap(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 13: the last moment to swerve, for different curves, can be compared by plotting all of them in station-transverse (st) coordinates. ' ...
	'On a curve it comes earlier. From the middle of the lane: %.1f m straight, %.1f m on the left curve, %.1f m on the right curve.'], carMiddle)}, ...
	1, secondsPerStep + 1, @(a,s) fcn_INTERNAL_drawThreeRoads(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 14: Check 1: are the looked-up paths right? The worst agreement is expected as far as possible from any stored turn: halfway between two. ' ...
	'Of all such places in the table, this one is the worst for the swerves used. Looked up and simulated still agree within %.0f cm.'], ...
	100*pathCheck.LargestShort), ...
	sprintf('From places in the lane, the outlines use swerves of %.1f s to %.1f s. From the shoulder they are slower, up to %.1f s, and agree within %.0f cm.', ...
	min(usedPeriods), max(usedPeriods), slowestUsed, 100*shoulderError)}, ...
	1, secondsPerStep + 3, @(a,s) fcn_INTERNAL_drawPathCheck(a, sceneData)); ...
	fcn_INTERNAL_makePanel({['Panel 15: Check 2: is the outline right? The car''s real, turning body is simulated, and slid up to the parked car until it touches ' ...
	'(circles). The outline comes a little earlier: that is the safe side.']}, ...
	3, secondsPerStep, @(a,s) fcn_INTERNAL_drawRealCar(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 16: Check 3: the work to draw one last-moment outline, from %d places across the lane. A search that simulates every try needs about %.0f ' ...
	'simulations; looking up needs none, and is about %s times faster on this computer.'], Nplaces, sceneData.SimulationsBySearch, fcn_INTERNAL_roundText(speedUp)), ...
	sprintf('Its price: the table must be made beforehand, once for each car, speed, friction and acceleration limit. This one took %.0f simulations.', sceneData.SimulationsForTable)}, ...
	1, secondsPerStep + 2, @(a,s) fcn_INTERNAL_drawWork(a, sceneData)); ...
	fcn_INTERNAL_makePanel(fcn_INTERNAL_verdict(checks, conditionNames, isMissed, Ncompared, Nlate, Nimpossible, smallestEarly, largestEarly), ...
	1, secondsPerStep + 5, @(a,s) fcn_INTERNAL_drawSummary(a, sceneData))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_lastMomentSwerve', StartPanel=startPanel);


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

%% fcn_INTERNAL_acrossFront
function places = fcn_INTERNAL_acrossFront(objectBox, table)
% Places for the car's CG, across the whole front of an object as grown by
% the car's size (0.1 m is left free beside it)
growth = table.HalfWidth + 0.1;
places = linspace(objectBox(3) - growth + 0.001, objectBox(4) + growth - 0.001, 60)';
end % Ends fcn_INTERNAL_acrossFront

%% fcn_INTERNAL_computeResults
function results = fcn_INTERNAL_computeResults(settings)
% Everything that needs simulations: the tables, and the checks
vehicleParameters = settings.vehicleParameters;
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
main = settings.mainCondition;
results = struct;

% The template and its corrections, for the first panels
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, settings.speeds(main), ...
	FrictionCoefficient=fcn_VD_roadFrictionCoefficient(settings.surfaces(main)), FigNum=-1);
results.MaxSteeringRate = capability.MaxSteeringRate;
results.TurnTable = fcn_VD_maneuverEnvelopesTurnTable(capability, (0:0.02:2)', vehicleParameters, NumberOfPrimitives=11, FigNum=-1);

% The table of swerves in each condition, and the real car against it
objects = {settings.smallBox, settings.parkedCar};
checks = struct('Condition', [], 'Road', [], 'Object', [], 'Place', [], 'LookedUp', [], 'Real', [], 'FlagSwerve', [], 'FlagImpossible', []);
for ith_condition = 1:numel(settings.speeds)
	speed = settings.speeds(ith_condition);
	limit = settings.accelerationLimits(ith_condition);
	friction = fcn_VD_roadFrictionCoefficient(settings.surfaces(ith_condition));
	capabilityHere = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speed, FrictionCoefficient=friction, FigNum=-1);
	if ith_condition==main
		table = fcn_VD_maneuverEnvelopesSwerveTable(capabilityHere, vehicleParameters, AccelerationLimit=limit, FigNum=-1);
		results.SwerveTable = table;
	else
		table = fcn_VD_maneuverEnvelopesSwerveTable(capabilityHere, vehicleParameters, AccelerationLimit=limit, ...
			NumberOfTurns=3, Periods=[0.8 1.1 1.4 1.8 2.3 2.9 3.5 4], FigNum=-1);
	end
	% A straight road, and curves that use half of the acceleration limit
	roadCurvatures = 0.5*limit*9.81/speed^2*[0 1 -1];
	for ith_road = 1:3
		for ith_object = 1:2
			objectBox = objects{ith_object};
			places = linspace(-settings.laneWidth + table.HalfWidth, objectBox(4) + table.HalfWidth, 5)';
			zone = fcn_VD_maneuverEnvelopesKeepOutZone(table, objectBox, places, RoadCurvature=roadCurvatures(ith_road), FigNum=-1);
			for ith_place = 1:numel(places)
				realDistance = NaN;
				if ~isnan(zone.LastStations(ith_place))
					swerve = [zone.Amplitudes(ith_place) zone.Periods(ith_place)];
					body = fcn_INTERNAL_realCar(places(ith_place), swerve, roadCurvatures(ith_road), table, vehicle);
					realDistance = fcn_INTERNAL_slideToTouch(body, objectBox, roadCurvatures(ith_road), table);
				end
				checks.Condition(end+1) = ith_condition;
				checks.Road(end+1) = ith_road;
				checks.Object(end+1) = ith_object;
				checks.Place(end+1) = places(ith_place);
				checks.LookedUp(end+1) = zone.BumperDistances(ith_place);
				checks.Real(end+1) = realDistance;
				checks.FlagSwerve(end+1) = zone.FlagNeedsSwerve(ith_place) && ~zone.FlagImpossible(ith_place);
				checks.FlagImpossible(end+1) = zone.FlagImpossible(ith_place);
			end
		end
	end
end
checks.FlagSwerve = logical(checks.FlagSwerve);
checks.FlagImpossible = logical(checks.FlagImpossible);
checks.Early = checks.LookedUp - checks.Real;     % positive: the outline comes earlier than the real car needs
results.Checks = checks;

% Check 2's circles: the parked car, on the demo's three roads
table = results.SwerveTable;
roadCurvatures = [0 1 -1]/settings.curveRadius;
circlePlaces = linspace(settings.parkedCar(3) - table.HalfWidth, -1.6, 9)';     % from its right side, on the shoulder
results.CirclePlaces = circlePlaces;
results.CircleDistances = nan(9, 3);
for ith_road = 1:3
	zone = fcn_VD_maneuverEnvelopesKeepOutZone(table, settings.parkedCar, circlePlaces, RoadCurvature=roadCurvatures(ith_road), FigNum=-1);
	for ith_place = find(~isnan(zone.LastStations))'
		body = fcn_INTERNAL_realCar(circlePlaces(ith_place), [zone.Amplitudes(ith_place) zone.Periods(ith_place)], roadCurvatures(ith_road), table, vehicle);
		results.CircleDistances(ith_place, ith_road) = fcn_INTERNAL_slideToTouch(body, settings.parkedCar, roadCurvatures(ith_road), table);
	end
end

% Check 1: paths on curves halfway between two stored ones, in every gap of
% the table and for every period. The demo shows the gap that is worst for
% the quick swerves, which are the ones the outlines use
shortPeriod = 2.3;       % s, about the slowest an outline uses
isShort = table.Periods <= shortPeriod + 1E-9;
chosen = [2 4 6 8];      % the periods drawn
middleSteering = (table.HoldingSteering(1:end-1) + table.HoldingSteering(2:end))/2;
gapCurvatures = sign(middleSteering).*interp1(table.CurveSteering, table.CurveCurvatures, abs(middleSteering));
Ngaps = numel(gapCurvatures);
Nperiods = numel(table.Periods);
errors = zeros(Ngaps, Nperiods);
simulatedPaths = cell(Ngaps, Nperiods);
for ith_gap = 1:Ngaps
	swerves = fcn_VD_maneuverEnvelopesSwervePaths(table, gapCurvatures(ith_gap), FigNum=-1);
	for ith_period = 1:Nperiods
		period = table.Periods(ith_period);
		body = fcn_INTERNAL_realCar(0, [swerves.FullAmplitudes(ith_period) period], gapCurvatures(ith_gap), table, vehicle);
		[stations, transverse] = fcn_INTERNAL_mapToRoad(body(:,1), body(:,2), gapCurvatures(ith_gap));
		instants = min(table.PeriodShares*period + table.TimesAfter, 0.02*(size(body,1)-1));
		simulated = interp1(0.02*(0:size(body,1)-1)', [stations transverse], instants);
		simulatedPaths{ith_gap, ith_period} = simulated;
		errors(ith_gap, ith_period) = max(vecnorm([swerves.Distances(:,ith_period,end) swerves.Offsets(:,ith_period,end)] - simulated, 2, 2));
	end
end
[~, shownGap] = max(max(errors(:,isShort), [], 2));
swerves = fcn_VD_maneuverEnvelopesSwervePaths(table, gapCurvatures(shownGap), FigNum=-1);
neighbors = cell(1, 2);      % the same swerve from the two stored turns on either side
steadyDistances = table.Speed*(table.PeriodShares*table.Periods(chosen(3)) + table.TimesAfter);
for ith_neighbor = 1:2
	storedPath = table.Paths(:, 1:2, chosen(3), end, shownGap + ith_neighbor - 1);
	neighbors{ith_neighbor} = [steadyDistances + storedPath(:,1), storedPath(:,2)];
end
pathCheck = struct('Curvature', gapCurvatures(shownGap), 'NeighborCurvatures', table.Curvatures(shownGap + [0 1]), 'Neighbors', {neighbors}, ...
	'Periods', table.Periods(chosen), 'LookedUp', {cell(1,4)}, 'Simulated', {simulatedPaths(shownGap, chosen)}, 'Errors', errors, 'GapCurvatures', gapCurvatures, ...
	'ShortPeriod', shortPeriod, 'LargestShort', max(errors(:,isShort), [], 'all'), 'LargestError', max(errors, [], 'all'));
for ith_swerve = 1:4
	pathCheck.LookedUp{ith_swerve} = [swerves.Distances(:,chosen(ith_swerve),end) swerves.Offsets(:,chosen(ith_swerve),end)];
end
results.PathCheck = pathCheck;

% The steady gain: how much sideways acceleration one radian of steering
% gives in a slow, gentle turn (for the equations of the lane change)
gentleTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, table.Speed, 0.0005, FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
results.SteadyGain = table.Speed^2*0.0005/gentleTurn.Steering;

% Check 3: a search that simulates every try. For one place, halve the
% range of starts until it is 0.1 m; at each start, try the stored swerves
% (their amplitudes are given to it) until one clears the parked car
searchPlaces = [-2.6 -2.2 -settings.laneWidth/2];
swerves = fcn_VD_maneuverEnvelopesSwervePaths(table, 1/settings.curveRadius, FigNum=-1);
results.SearchCounts = zeros(1,3);
results.SearchDistances = nan(1,3);
for ith_place = 1:3
	tooFar = 60;      % a start that surely clears, front bumper to object, m
	tooNear = 0;      % one that surely does not
	while tooFar - tooNear > 0.1
		distance = (tooFar + tooNear)/2;
		flagClear = false;
		for ith_period = 1:numel(table.Periods)
			body = fcn_INTERNAL_realCar(searchPlaces(ith_place), [swerves.FullAmplitudes(ith_period) table.Periods(ith_period)], 1/settings.curveRadius, table, vehicle);
			results.SearchCounts(ith_place) = results.SearchCounts(ith_place) + 1;
			[~, transverse] = fcn_INTERNAL_mapToRoad(body(:,1), body(:,2), 1/settings.curveRadius);
			if max(transverse) <= 0.01 && ~fcn_INTERNAL_touches(body, settings.parkedCar, distance + table.CGToFrontBumper, 1/settings.curveRadius, table)
				flagClear = true;
				break
			end
		end
		if flagClear
			tooFar = distance;
		else
			tooNear = distance;
		end
	end
	results.SearchDistances(ith_place) = tooFar;
end

% Hard steering: straight to the steering that holds the acceleration
% limit, and kept there. From the middle of the lane, on a straight road
hardTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, table.Speed, settings.accelerationLimits(main)*9.81/table.Speed^2, ...
	FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
straight = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, table.Speed, 0, FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
times = (0:0.01:3)';
steering = min(hardTurn.Steering, capability.MaxSteeringRate*times);
states = fcn_VD_st5dofRK4(straight.InitialStates, 0.01, [0 3], [times steering repmat([straight.FrontTorque 0], numel(times), 1)], ...
	vehicle, FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
hard = struct('Times', times, 'Steering', steering, 'Station', states(:,6), 'Transverse', -settings.laneWidth/2 + states(:,7), 'Heading', states(:,8));
hard.NeededForBox = settings.smallBox(4) + table.HalfWidth + 0.1 + settings.laneWidth/2;
results.Hard = hard;
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_realCar
function body = fcn_INTERNAL_realCar(startT, swerve, roadCurvature, table, vehicle)
% One swerve simulated with st5dof: [X Y heading] on the map every 0.02 s.
% The road's center starts at the origin along +X, and the car starts
% beside it, at startT. swerve = [amplitude period]
steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, table.Speed, roadCurvature/(1 - roadCurvature*startT), ...
	FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
times = 0.01*(0:ceil((swerve(2) + 1)/0.01))';
steering = steadyTurn.Steering + swerve(1)*sin(2*pi*times/swerve(2)).*(times < swerve(2));
states = fcn_VD_st5dofRK4(steadyTurn.InitialStates, 0.01, [0 times(end)], ...
	[times steering repmat([steadyTurn.FrontTorque 0], numel(times), 1)], vehicle, FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
turned = -atan2(states(1,2), states(1,1));     % so that the car starts out moving along the road
body = [cos(turned)*states(:,6) - sin(turned)*states(:,7), startT + sin(turned)*states(:,6) + cos(turned)*states(:,7), turned + states(:,8)];
body = body(1:2:end,:);
end % Ends fcn_INTERNAL_realCar

%% fcn_INTERNAL_slideToTouch
function distance = fcn_INTERNAL_slideToTouch(body, objectBox, roadCurvature, table)
% The object is slid along the road toward the car until the car's real
% body touches it. Gives the front bumper to object distance at the start,
% in steps of 0.02 m; NaN when they never touch
distance = NaN;
for coarse = 120:-0.5:0
	if fcn_INTERNAL_touches(body, objectBox, coarse, roadCurvature, table)
		for fine = coarse + (0.02:0.02:0.5)
			if ~fcn_INTERNAL_touches(body, objectBox, fine, roadCurvature, table)
				distance = fine - table.CGToFrontBumper;
				return
			end
		end
	end
end
end % Ends fcn_INTERNAL_slideToTouch

%% fcn_INTERNAL_touches
function flagTouches = fcn_INTERNAL_touches(body, objectBox, nearStation, roadCurvature, table)
% Whether the car's rectangle touches the object at any instant, with the
% object's near face at nearStation. Points 5 cm apart along the object's
% edge are looked for inside the car
objectLength = objectBox(2) - objectBox(1);
alongLength = linspace(0, objectLength, 2 + ceil(objectLength/0.05))';
alongWidth = linspace(objectBox(3), objectBox(4), 2 + ceil((objectBox(4) - objectBox(3))/0.05))';
stations = nearStation + [alongLength; 0*alongWidth; objectLength + 0*alongWidth];
transverse = [objectBox(4) + 0*alongLength; alongWidth; alongWidth];
[edgeX, edgeY] = fcn_INTERNAL_roadToMap(stations, transverse, roadCurvature);
near = body(:,1) > min(edgeX) - 6 & body(:,1) < max(edgeX) + 6;
body = body(near,:);
ahead = cos(body(:,3)).*(edgeX' - body(:,1)) + sin(body(:,3)).*(edgeY' - body(:,2));
left = -sin(body(:,3)).*(edgeX' - body(:,1)) + cos(body(:,3)).*(edgeY' - body(:,2));
flagTouches = any(ahead < table.CGToFrontBumper & ahead > -table.CGToRearBumper & abs(left) < table.HalfWidth, 'all');
end % Ends fcn_INTERNAL_touches

%% fcn_INTERNAL_roadToMap
function [X, Y] = fcn_INTERNAL_roadToMap(stations, transverse, curvature)
% From station and T to the map; the road's center starts at the origin along +X
if curvature==0
	X = stations;
	Y = transverse + 0*stations;
else
	X = (1/curvature - transverse).*sin(curvature*stations);
	Y = 1/curvature - (1/curvature - transverse).*cos(curvature*stations);
end
end % Ends fcn_INTERNAL_roadToMap

%% fcn_INTERNAL_mapToRoad
function [stations, transverse] = fcn_INTERNAL_mapToRoad(X, Y, curvature)
% The way back
if curvature==0
	stations = X;
	transverse = Y;
else
	radius = 1/curvature;
	stations = radius*atan2(sign(radius)*X, sign(radius)*(radius - Y));
	transverse = radius - sign(radius)*hypot(X, radius - Y);
end
end % Ends fcn_INTERNAL_mapToRoad

%% fcn_INTERNAL_timeOneSimulation
function seconds = fcn_INTERNAL_timeOneSimulation(table, vehicleParameters)
% How long one swerve takes to simulate here: the middle of five
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
straight = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, table.Speed, 0, FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
times = (0:0.01:3)';
inputs = [times 0.05*sin(2*pi*times/2).*(times < 2) repmat([straight.FrontTorque 0], numel(times), 1)];
allSeconds = zeros(1,5);
for ith_repeat = 1:5
	startTime = tic;
	fcn_VD_st5dofRK4(straight.InitialStates, 0.01, [0 3], inputs, vehicle, FrictionCoefficient=table.FrictionCoefficient, FigNum=-1);
	allSeconds(ith_repeat) = toc(startTime);
end
seconds = median(allSeconds);
end % Ends fcn_INTERNAL_timeOneSimulation

%% fcn_INTERNAL_roundText
function text = fcn_INTERNAL_roundText(number)
% A large number, rounded to one digit, with commas: 23456 gives 20,000
digits = sprintf('%.0f', round(number, 1, 'significant'));
text = fliplr(regexprep(fliplr(digits), '(\d{3})(?=\d)', '$1,'));
end % Ends fcn_INTERNAL_roundText

%% fcn_INTERNAL_verdict
function lines = fcn_INTERNAL_verdict(checks, conditionNames, isMissed, Ncompared, Nlate, Nimpossible, smallestEarly, largestEarly)
% The last panel's words, from the numbers
if Nlate==0
	answer = sprintf('Yes, in every case tried. In %d cases, over %d conditions, the outline is always on the safe side: %.1f m to %.1f m early.', ...
		Ncompared, numel(conditionNames), smallestEarly, largestEarly);
else
	lateConditions = unique(checks.Condition(checks.Early < 0));
	answer = sprintf('Mostly. In %d of %d cases the outline is on the safe side. It is late in %d, by up to %.1f m, all in: %s.', ...
		Ncompared - Nlate, Ncompared, Nlate, -smallestEarly, strjoin(conditionNames(lateConditions), '; '));
end
lines = {['Panel 17 (summary): does this method work, generally? ' answer]};
if Nimpossible > 0 || any(isMissed)
	lines{end+1} = sprintf('In %d more the real car misses the object without the room to spare; in %d no such swerve exists, and the car must brake.', nnz(isMissed), Nimpossible);
end
end % Ends fcn_INTERNAL_verdict

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_colors
function colors = fcn_INTERNAL_colors
% One color for one thing, through all panels
colors.Template = [0 0.35 0.85];
colors.Result = [0 0.55 0.2];
colors.Hard = [0.90 0.45 0];
colors.Outline = [0.85 0.15 0.1];
colors.Zone = [1 0.70 0.62];
colors.Grown = [0.55 0.35 0.2];
colors.Object = [0.25 0.25 0.25];
colors.Edge = [0.6 0.6 0.6];
colors.Gray = [0.78 0.78 0.78];
colors.Pavement = [0.84 0.84 0.84];
colors.Shoulder = [0.76 0.76 0.76];
colors.Grass = [0.90 0.94 0.86];
colors.YellowPaint = [0.95 0.72 0];
colors.WhitePaint = [1 1 1];
colors.Turns = [linspace(0.98,0.6,5)' linspace(0.75,0.05,5)' linspace(0.6,0.05,5)'];
colors.Roads = [0.2 0.2 0.2; 0.55 0.2 0.7; 0.1 0.6 0.6];     % straight, left, right
colors.Conditions = [0.3 0.75 0.93; 0 0.35 0.85; 0.1 0.1 0.45; 0.1 0.6 0.6; 0.85 0.4 0.1];
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_makeTiles
function tiles = fcn_INTERNAL_makeTiles(demoAxes, numberOfRows, numberOfColumns)
% Axes in rows and columns in the place of the navigator's axes, which
% deletes every axes tagged 'demoPanels_tile' before the next step
% (fcn_VD_demoPanels, DrawFcn). Numbered along the rows.
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
rowGap = 0.20*plotBox(4)*(numberOfRows > 1);
columnGap = 0.13*(numberOfColumns > 1);
tileWidth = (plotBox(3) - 0.04 - (numberOfColumns - 1)*columnGap)/numberOfColumns;
tileHeight = (0.96*plotBox(4) - (numberOfRows - 1)*rowGap)/numberOfRows;
tiles = gobjects(1, numberOfRows*numberOfColumns);
for ith_tile = 1:numel(tiles)
	column = mod(ith_tile - 1, numberOfColumns);
	row = floor((ith_tile - 1)/numberOfColumns);
	tiles(ith_tile) = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', ...
		[plotBox(1) + column*(tileWidth + columnGap), plotBox(2) + (numberOfRows - 1 - row)*(tileHeight + rowGap), tileWidth, tileHeight]);
	hold(tiles(ith_tile), 'on'); grid(tiles(ith_tile), 'on'); box(tiles(ith_tile), 'on');
end
end % Ends fcn_INTERNAL_makeTiles

%% fcn_INTERNAL_label
function fcn_INTERNAL_label(axesHandle, xText, yText, titleText)
xlabel(axesHandle, xText, 'Interpreter', 'none');
ylabel(axesHandle, yText, 'Interpreter', 'none');
if nargin > 3
	title(axesHandle, titleText, 'Interpreter', 'none', 'FontWeight', 'normal');
end
end % Ends fcn_INTERNAL_label

%% fcn_INTERNAL_equalView
function fcn_INTERNAL_equalView(axesHandle, xLimits, yMiddle)
% The same scale both ways, so shapes look as they are: shows xLimits, and
% as much above and below yMiddle as fills the plot box
pixels = getpixelposition(axesHandle);
halfHeight = 0.5*diff(xLimits)*pixels(4)/pixels(3);
set(axesHandle, 'XLim', xLimits, 'YLim', yMiddle + halfHeight*[-1 1], 'DataAspectRatio', [1 1 1], 'Layer', 'top');
grid(axesHandle, 'off');
end % Ends fcn_INTERNAL_equalView

%% fcn_INTERNAL_drawRoad
function fcn_INTERNAL_drawRoad(axesHandle, sceneData, stationLimits, curvature)
% The road, seen from above: two 12 ft lanes in one direction, 4 ft
% shoulders, solid yellow on the left, solid white on the right, and a white
% line between the lanes painted 10 ft on, 20 ft off. T = 0 is that line.
% Set the view first (fcn_INTERNAL_equalView): the grass fills it
colors = fcn_INTERNAL_colors;
foot = 0.3048;
laneWidth = sceneData.LaneWidth;
shoulderEdge = laneWidth + 4*foot;
xLimits = xlim(axesHandle); yLimits = ylim(axesHandle);
fill(axesHandle, xLimits([1 2 2 1]), yLimits([1 1 2 2]), colors.Grass, 'EdgeColor', 'none', 'HandleVisibility', 'off');
fcn_INTERNAL_fillStrip(axesHandle, stationLimits, shoulderEdge*[-1 1], curvature, colors.Shoulder);
fcn_INTERNAL_fillStrip(axesHandle, stationLimits, laneWidth*[-1 1], curvature, colors.Pavement);
stations = linspace(stationLimits(1), stationLimits(2), 200)';
[X, Y] = fcn_INTERNAL_roadToMap(stations, laneWidth, curvature);
plot(axesHandle, X, Y, '-', 'Color', colors.YellowPaint, 'LineWidth', 2, 'HandleVisibility', 'off');
[X, Y] = fcn_INTERNAL_roadToMap(stations, -laneWidth, curvature);
plot(axesHandle, X, Y, '-', 'Color', colors.WhitePaint, 'LineWidth', 2, 'HandleVisibility', 'off');
stripeStarts = 30*foot*(ceil(stationLimits(1)/(30*foot)):floor(stationLimits(2)/(30*foot)));
stripes = [stripeStarts; stripeStarts + 5*foot; stripeStarts + 10*foot; nan(size(stripeStarts))];
[X, Y] = fcn_INTERNAL_roadToMap(stripes(:), 0, curvature);
plot(axesHandle, X, Y, '-', 'Color', colors.WhitePaint, 'LineWidth', 2.5, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawRoad

%% fcn_INTERNAL_fillStrip
function fcn_INTERNAL_fillStrip(axesHandle, stationLimits, transverseLimits, curvature, color)
% One colored strip along the road
stations = linspace(stationLimits(1), stationLimits(2), 200)';
[rightX, rightY] = fcn_INTERNAL_roadToMap(stations, transverseLimits(1), curvature);
[leftX, leftY] = fcn_INTERNAL_roadToMap(stations, transverseLimits(2), curvature);
fill(axesHandle, [rightX; flipud(leftX)], [rightY; flipud(leftY)], color, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_fillStrip

%% fcn_INTERNAL_drawTarget
function fcn_INTERNAL_drawTarget(axesHandle, station)
% Says what the dashed center line means for the swerve
text(axesHandle, station, 0.35, 'center line: the farthest left the CG may go', 'FontSize', 8, 'Color', [0.35 0.35 0.35], 'VerticalAlignment', 'bottom');
end % Ends fcn_INTERNAL_drawTarget

%% fcn_INTERNAL_drawBox
function fcn_INTERNAL_drawBox(axesHandle, box, curvature, isFilled, color, nameText)
% A box given in station and T, drawn on the map
along = linspace(0, 1, 20)';
stations = [box(1) + (box(2)-box(1))*along; box(2) + 0*along; box(2) - (box(2)-box(1))*along; box(1) + 0*along];
transverse = [box(3) + 0*along; box(3) + (box(4)-box(3))*along; box(4) + 0*along; box(4) - (box(4)-box(3))*along];
[X, Y] = fcn_INTERNAL_roadToMap(stations, transverse, curvature);
if isFilled
	fill(axesHandle, X, Y, color, 'EdgeColor', color, 'LineWidth', 1.5, 'DisplayName', nameText);
else
	plot(axesHandle, X, Y, '-', 'Color', color, 'LineWidth', 1.5, 'DisplayName', nameText);
end
end % Ends fcn_INTERNAL_drawBox

%% fcn_INTERNAL_drawCar
function fcn_INTERNAL_drawCar(axesHandle, sceneData, pose, curvature, color, nameText)
% A car as the library's stick figure, the one drawing every demo uses.
% pose = [station T heading], the CG's, with the heading from the road's
% direction. nameText '' leaves it out of the legend
[X, Y] = fcn_INTERNAL_roadToMap(pose(1), pose(2), curvature);
heading = pose(3) + curvature*pose(1);
carStates = struct('X', X, 'Y', Y, 'Phi', heading);
carDetails = struct('BodyType', "doubleTrack", 'Color', color, 'AxesHandle', axesHandle, 'BodyHeading', heading);
[~, points] = fcn_VD_plotVehicleStickFigure(sceneData.VehicleParameters, carStates, PlotDetails=carDetails, FigNum=-1);
fill(axesHandle, points.Body(:,1), points.Body(:,2), 0.25*color + 0.75, 'EdgeColor', 'none', 'HandleVisibility', 'off');
stickHandles = fcn_VD_plotVehicleStickFigure(sceneData.VehicleParameters, carStates, PlotDetails=carDetails);
set(struct2array(rmfield(stickHandles, 'Axes')), 'HandleVisibility', 'off');
if ~isempty(nameText)
	plot(axesHandle, NaN, NaN, '-', 'Color', color, 'LineWidth', 2.5, 'DisplayName', nameText);
end
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_drawParkedCar
function fcn_INTERNAL_drawParkedCar(axesHandle, sceneData, curvature)
% The parked car: its rear bumper at station 0, half on the shoulder
colors = fcn_INTERNAL_colors;
parkedCar = sceneData.ParkedCar;
fcn_INTERNAL_drawCar(axesHandle, sceneData, [parkedCar(1) + sceneData.SwerveTable.CGToRearBumper, mean(parkedCar(3:4)), 0], curvature, colors.Object, 'parked car');
end % Ends fcn_INTERNAL_drawParkedCar

%% fcn_INTERNAL_drawPoint
function fcn_INTERNAL_drawPoint(axesHandle, X, Y, nameText)
% The moving car as a point: its CG
colors = fcn_INTERNAL_colors;
plot(axesHandle, X, Y, 'o', 'Color', 'w', 'MarkerFaceColor', colors.Template, 'MarkerSize', 9, 'LineWidth', 1, 'DisplayName', nameText);
end % Ends fcn_INTERNAL_drawPoint

%% fcn_INTERNAL_drawMeasure
function fcn_INTERNAL_drawMeasure(axesHandle, from, to, measureText)
% A distance marked with a line between two short bars, and its name
direction = (to - from)/norm(to - from);
across = 0.3*[-direction(2) direction(1)];
bars = [from - across; from + across; NaN NaN; from; to; NaN NaN; to - across; to + across];
plot(axesHandle, bars(:,1), bars(:,2), '-', 'Color', 'k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
middle = (from + to)/2;
if abs(direction(1)) > 0.5
	text(axesHandle, middle(1), middle(2) + 0.35, measureText, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
else
	text(axesHandle, middle(1) + 0.4, middle(2), measureText, 'VerticalAlignment', 'middle', 'FontSize', 9);
end
end % Ends fcn_INTERNAL_drawMeasure

%% fcn_INTERNAL_drawGoal
function stepLines = fcn_INTERNAL_drawGoal(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
fcn_INTERNAL_equalView(demoAxes, [-38 12], 0);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-60 30], 0);
fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
fcn_INTERNAL_drawCar(demoAxes, sceneData, [-32 -sceneData.LaneWidth/2 0], 0, colors.Template, 'the moving car');
quiver(demoAxes, -29, -sceneData.LaneWidth/2, 6, 0, 0, 'Color', colors.Template, 'LineWidth', 2, 'MaxHeadSize', 0.8, 'HandleVisibility', 'off');
text(demoAxes, -37, 1.8, 'fast lane', 'Color', [0.4 0.4 0.4], 'FontSize', 9);
text(demoAxes, -12, -1.8, 'slow lane', 'Color', [0.4 0.4 0.4], 'FontSize', 9);
text(demoAxes, -37, -6, 'shoulder, 4 ft', 'Color', [0.4 0.4 0.4], 'FontSize', 9);
fcn_INTERNAL_label(demoAxes, 'Station along the road, from the parked car [m]', 'Transverse T [m]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawGoal

%% fcn_INTERNAL_drawShrinkAndGrow
function stepLines = fcn_INTERNAL_drawShrinkAndGrow(demoAxes, sceneData, stepIndex)
% Left: the two cars as they are. Right: step 1, the moving car without its
% width; step 2, without its length too, so that it is a point
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
table = sceneData.SwerveTable;
parkedCar = sceneData.ParkedCar;
grownBox = sceneData.CarZones(1).GrownBox;
carStation = -8;
carT = -sceneData.LaneWidth/2;
halfWidth = table.HalfWidth;
for ith_tile = 1:2
	fcn_INTERNAL_equalView(tiles(ith_tile), [-12 8.5], -1);
	fcn_INTERNAL_drawRoad(tiles(ith_tile), sceneData, [-30 30], 0);
end

% Before
fcn_INTERNAL_drawParkedCar(tiles(1), sceneData, 0);
fcn_INTERNAL_drawCar(tiles(1), sceneData, [carStation carT 0], 0, colors.Template, '');
fcn_INTERNAL_drawPoint(tiles(1), carStation, carT, 'CG');
fcn_INTERNAL_drawMeasure(tiles(1), [carStation + 2.6, carT], [carStation + 2.6, carT + halfWidth], 'W/2');
fcn_INTERNAL_drawMeasure(tiles(1), [carStation, carT + halfWidth + 0.7], [carStation + table.CGToFrontBumper, carT + halfWidth + 0.7], 'L');
fcn_INTERNAL_label(tiles(1), 'Station [m]', 'Transverse T [m]', 'Before: two cars');

% After
if stepIndex==1
	grownNow = [parkedCar(1:2) grownBox(3:4)];
	titleText = 'After, step 1: a line and a wider object';
	stepLines = {sprintf('Step 1, sideways: take half the width, W/2 = %.2f m, off each side of the car; add it (and 0.1 m to spare) to each side of the object.', halfWidth)};
else
	grownNow = grownBox;
	titleText = 'After, step 2: a point and a grown object';
	stepLines = {sprintf('Step 2, along the road: take the distance from the CG to the front bumper, L = %.2f m, off the car; add it to the object''s near side. (The far side grows by the CG to rear bumper, %.2f m.)', ...
		table.CGToFrontBumper, table.CGToRearBumper)};
end
fill(tiles(2), grownNow([1 2 2 1]), grownNow([3 3 4 4]), 0.35*colors.Grown + 0.65, 'EdgeColor', colors.Grown, 'LineWidth', 2);
fcn_INTERNAL_drawParkedCar(tiles(2), sceneData, 0);
fcn_INTERNAL_drawMeasure(tiles(2), [parkedCar(2) + 0.6, parkedCar(4)], [parkedCar(2) + 0.6, grownBox(4)], 'W/2');
if stepIndex==1
	plot(tiles(2), carStation + [-table.CGToRearBumper table.CGToFrontBumper], [carT carT], '-', 'Color', colors.Template, 'LineWidth', 3);
else
	fcn_INTERNAL_drawMeasure(tiles(2), [grownBox(1), grownBox(4) + 0.7], [parkedCar(1), grownBox(4) + 0.7], 'L');
end
fcn_INTERNAL_drawPoint(tiles(2), carStation, carT, 'CG');
fcn_INTERNAL_label(tiles(2), 'Station [m]', 'Transverse T [m]', titleText);
end % Ends fcn_INTERNAL_drawShrinkAndGrow

%% fcn_INTERNAL_drawTemplate
function stepLines = fcn_INTERNAL_drawTemplate(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
followed = sceneData.FollowedPath;
laneT = -sceneData.LaneWidth/2;
poses = sceneData.TurnTable.BaseEnvelope.Poses;
fcn_INTERNAL_equalView(demoAxes, [-5 52], laneT);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-20 80], 0);
plot(demoAxes, squeeze(poses(:,1,:)), laneT + squeeze(poses(:,2,:)), '-', 'Color', 0.7*colors.Edge, 'LineWidth', 1.2, 'HandleVisibility', 'off');
plot(demoAxes, poses(:,1,followed), laneT + poses(:,2,followed), '-', 'Color', colors.Template, 'LineWidth', 3, 'DisplayName', 'one path, followed through the next panels');
fcn_INTERNAL_drawCar(demoAxes, sceneData, [0 laneT 0], 0, colors.Object, 'the car, at the start');
fcn_INTERNAL_label(demoAxes, 'Station along the road [m]', 'Transverse T [m]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawTemplate

%% fcn_INTERNAL_drawCorrections
function stepLines = fcn_INTERNAL_drawCorrections(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
followed = sceneData.FollowedPath;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
turnTable = sceneData.TurnTable;
base = turnTable.BaseEnvelope.Poses(:,:,followed);
distances = turnTable.BaseEnvelope.Speed*turnTable.BaseEnvelope.Times;
for ith_turn = 1:5
	corrections = turnTable.Corrections(:,:,followed,ith_turn+1);
	X = base(:,1) + cos(base(:,3)).*corrections(:,1) - sin(base(:,3)).*corrections(:,2);
	Y = base(:,2) + sin(base(:,3)).*corrections(:,1) + cos(base(:,3)).*corrections(:,2);
	plot(tiles(1), X, Y, '-', 'Color', colors.Turns(ith_turn,:), 'LineWidth', 1.8);
	plot(tiles(2), distances, corrections(:,2), '-', 'Color', colors.Turns(ith_turn,:), 'LineWidth', 1.8);
end
plot(tiles(1), base(:,1), base(:,2), '-', 'Color', colors.Template, 'LineWidth', 3);
plot(tiles(2), distances, 0*distances, '-', 'Color', colors.Template, 'LineWidth', 3);
xlim(tiles, [0 50]);
fcn_INTERNAL_label(tiles(1), 'Ahead [m]', 'Left [m] (stretched)', 'The blue path, from each stored turn');
fcn_INTERNAL_label(tiles(2), 'Distance along the path [m]', 'Moved to the left [m]', 'What is stored: the difference');
end % Ends fcn_INTERNAL_drawCorrections

%% fcn_INTERNAL_drawOnCurve
function stepLines = fcn_INTERNAL_drawOnCurve(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
followed = sceneData.FollowedPath;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
radius = sceneData.CurveRadius;
laneT = -sceneData.LaneWidth/2;
base = sceneData.TurnTable.BaseEnvelope;
tree = fcn_VD_maneuverEnvelopesCorrectForCurve(sceneData.TurnTable, 1/(radius - laneT), FigNum=-1);     % the middle of the right lane
plot(tiles(1), squeeze(base.Poses(:,1,:)), squeeze(base.Poses(:,2,:)), '-', 'Color', colors.Gray, 'LineWidth', 1, 'HandleVisibility', 'off');
plot(tiles(1), squeeze(tree.Poses(:,1,:)), squeeze(tree.Poses(:,2,:)), '-', 'Color', colors.Result, 'LineWidth', 1.2, 'HandleVisibility', 'off');
plot(tiles(1), base.Poses(:,1,followed), base.Poses(:,2,followed), '-', 'Color', colors.Template, 'LineWidth', 3, 'DisplayName', 'template');
plot(tiles(1), tree.Poses(:,1,followed), tree.Poses(:,2,followed), '-', 'Color', colors.Result, 'LineWidth', 3, 'DisplayName', 'on the curve');
xlim(tiles(1), [0 50]);
legend(tiles(1), 'Location', 'northwest');
fcn_INTERNAL_widenRight(tiles);
fcn_INTERNAL_equalView(tiles(2), [-6 158], 32);
fcn_INTERNAL_drawRoad(tiles(2), sceneData, [-30 260], 1/radius);
for station = [0 55 110]
	[X, Y] = fcn_INTERNAL_roadToMap(station, laneT, 1/radius);
	pose = [X Y station/radius];
	placed = fcn_VD_maneuverEnvelopesPlace(tree, pose, FigNum=-1);
	placedBase = fcn_VD_maneuverEnvelopesPlace(base, pose, FigNum=-1);
	plot(tiles(2), squeeze(placed.Poses(:,1,:)), squeeze(placed.Poses(:,2,:)), '-', 'Color', colors.Result, 'LineWidth', 0.8);
	plot(tiles(2), placedBase.Poses(:,1,followed), placedBase.Poses(:,2,followed), '-', 'Color', 0.55*colors.Template + 0.45, 'LineWidth', 1.8);
	fcn_INTERNAL_drawCar(tiles(2), sceneData, [station laneT 0], 1/radius, colors.Object, '');
end
fcn_INTERNAL_label(tiles(1), 'Ahead [m]', 'Left [m] (stretched)', sprintf('On a %.0f m radius', radius));
fcn_INTERNAL_label(tiles(2), 'X [m]', 'Y [m]', sprintf('The same tree, placed 3 times on that curve (%.0f m radius)', radius));
end % Ends fcn_INTERNAL_drawOnCurve

%% fcn_INTERNAL_widenRight
function fcn_INTERNAL_widenRight(tiles)
% The road needs more width than the tree alone
leftBox = get(tiles(1), 'InnerPosition'); rightBox = get(tiles(2), 'InnerPosition');
moved = 0.25*leftBox(3);
set(tiles(1), 'InnerPosition', leftBox - [0 0 moved 0]);
set(tiles(2), 'InnerPosition', rightBox + [-moved 0 moved 0]);
end % Ends fcn_INTERNAL_widenRight

%% fcn_INTERNAL_swerveTree
function [distances, offsets] = fcn_INTERNAL_swerveTree(sceneData, curvature)
% Lane changes of one period, one per column, from hardest right to hardest
% left, along the car's own lane line. The table holds swerves to the left;
% one to the right is the mirror image of one to the left on the opposite curve
table = sceneData.SwerveTable;
rows = table.TimesAfter <= 0.4 + 1E-9;        % the swerve, and a little after it
left = fcn_VD_maneuverEnvelopesSwervePaths(table, curvature, FigNum=-1);
right = fcn_VD_maneuverEnvelopesSwervePaths(table, -curvature, FigNum=-1);
pick = @(values) reshape(values(rows, sceneData.TreePeriod, :), nnz(rows), []);
leftDistances = pick(left.Distances); leftOffsets = pick(left.Offsets);
rightDistances = pick(right.Distances); rightOffsets = pick(right.Offsets);
distances = [fliplr(rightDistances(:,2:end)) leftDistances];
offsets = [-fliplr(rightOffsets(:,2:end)) leftOffsets];
end % Ends fcn_INTERNAL_swerveTree

%% fcn_INTERNAL_drawSwerveTree
function stepLines = fcn_INTERNAL_drawSwerveTree(demoAxes, sceneData)
% The panel before, with lane changes in place of constant steering
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
radius = sceneData.CurveRadius;
laneT = -sceneData.LaneWidth/2;
laneCurvature = 1/(radius - laneT);           % the middle of the right lane
[baseX, baseY] = fcn_INTERNAL_swerveTree(sceneData, 0);
[distances, offsets] = fcn_INTERNAL_swerveTree(sceneData, laneCurvature);
[treeX, treeY] = fcn_INTERNAL_roadToMap(distances, offsets, laneCurvature);
followed = size(baseX, 2) - 1;                % the next to hardest, to the left
plot(tiles(1), baseX, baseY, '-', 'Color', colors.Gray, 'LineWidth', 1, 'HandleVisibility', 'off');
plot(tiles(1), treeX, treeY, '-', 'Color', colors.Result, 'LineWidth', 1.2, 'HandleVisibility', 'off');
plot(tiles(1), baseX(:,followed), baseY(:,followed), '-', 'Color', colors.Template, 'LineWidth', 3, 'DisplayName', 'template');
plot(tiles(1), treeX(:,followed), treeY(:,followed), '-', 'Color', colors.Result, 'LineWidth', 3, 'DisplayName', 'on the curve');
xlim(tiles(1), [0 50]);
legend(tiles(1), 'Location', 'northwest');
fcn_INTERNAL_widenRight(tiles);
fcn_INTERNAL_equalView(tiles(2), [-6 158], 32);
fcn_INTERNAL_drawRoad(tiles(2), sceneData, [-30 260], 1/radius);
for station = [0 55 110]
	[startX, startY] = fcn_INTERNAL_roadToMap(station, laneT, 1/radius);
	heading = station/radius;
	place = @(X, Y) deal(startX + cos(heading)*X - sin(heading)*Y, startY + sin(heading)*X + cos(heading)*Y);
	[placedX, placedY] = place(treeX, treeY);
	plot(tiles(2), placedX, placedY, '-', 'Color', colors.Result, 'LineWidth', 0.8);
	[placedX, placedY] = place(baseX(:,followed), baseY(:,followed));
	plot(tiles(2), placedX, placedY, '-', 'Color', 0.55*colors.Template + 0.45, 'LineWidth', 1.8);
	fcn_INTERNAL_drawCar(tiles(2), sceneData, [station laneT 0], 1/radius, colors.Object, '');
end
fcn_INTERNAL_label(tiles(1), 'Ahead [m]', 'Left [m] (stretched)', sprintf('On a %.0f m radius', radius));
fcn_INTERNAL_label(tiles(2), 'X [m]', 'Y [m]', sprintf('The same tree, placed 3 times on that curve (%.0f m radius)', radius));
end % Ends fcn_INTERNAL_drawSwerveTree

%% fcn_INTERNAL_drawHardOrSine
function stepLines = fcn_INTERNAL_drawHardOrSine(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 1);
hard = sceneData.Hard;
zone = sceneData.BoxMiddle;
% The road needs more height than the steering
lowerBox = get(tiles(2), 'InnerPosition'); upperBox = get(tiles(1), 'InnerPosition');
moved = 0.22*upperBox(4);
set(tiles(1), 'InnerPosition', upperBox + [0 moved 0 -moved]);
set(tiles(2), 'InnerPosition', lowerBox + [0 0 0 moved]);
times = linspace(0, 3, 300)';
plot(tiles(1), hard.Times, hard.Steering*180/pi, '-', 'Color', colors.Hard, 'LineWidth', 2.5, 'DisplayName', 'hard steering');
plot(tiles(1), times, zone.Amplitudes*180/pi*sin(2*pi*times/zone.Periods).*(times < zone.Periods), '-', 'Color', colors.Result, 'LineWidth', 2.5, 'DisplayName', 'lane change (one sine)');
legend(tiles(1), 'Location', 'northeast');
fcn_INTERNAL_equalView(tiles(2), [-28 34], 0.5);
fcn_INTERNAL_drawRoad(tiles(2), sceneData, [-60 60], 0);
hardStations = zone.GrownBox(1) - sceneData.HardShift + hard.Station;
endStation = 27;
hardEnd = interp1(hardStations, [hard.Transverse hard.Heading], endStation);
fcn_INTERNAL_drawCar(tiles(2), sceneData, [zone.LastStations -sceneData.LaneWidth/2 0], 0, colors.Template, '');
fcn_INTERNAL_drawCar(tiles(2), sceneData, [endStation hardEnd], 0, colors.Hard, '');
fcn_INTERNAL_drawCar(tiles(2), sceneData, [endStation zone.SwerveTransverse(end) 0], 0, colors.Result, '');
fcn_INTERNAL_drawBox(tiles(2), zone.GrownBox, 0, false, colors.Grown, 'box, grown');
fcn_INTERNAL_drawBox(tiles(2), sceneData.SmallBox, 0, true, colors.Object, 'box');
plot(tiles(2), hardStations, hard.Transverse, '-', 'Color', colors.Hard, 'LineWidth', 2.5);
plot(tiles(2), [zone.SwerveStations; 60], [zone.SwerveTransverse; zone.SwerveTransverse(end)], '-', 'Color', colors.Result, 'LineWidth', 2.5);
fcn_INTERNAL_label(tiles(1), 'Time [s]', 'Steering [deg]');
fcn_INTERNAL_label(tiles(2), 'Station from the box [m]', 'T [m]');
end % Ends fcn_INTERNAL_drawHardOrSine

%% fcn_INTERNAL_drawPeriods
function stepLines = fcn_INTERNAL_drawPeriods(demoAxes, sceneData, stepIndex)
% Step 1: only the period changes. Step 2: only the amplitude. Step 3: the
% largest amplitude allowed for each period, which is what the table stores
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 1);
table = sceneData.SwerveTable;
swerves = fcn_VD_maneuverEnvelopesSwervePaths(table, 0, FigNum=-1);
straight = find(table.Curvatures==0);
toDegrees = 180/pi;
greens = [0.6 0.85 0.5; 0.2 0.65 0.3; 0 0.35 0.15];
if stepIndex==1
	periods = [1.4 2.0 2.6]; amplitudes = [2 2 2]/toDegrees;
	stepLines = {'Step 1: the same A, three periods. The distance moved over grows with P squared.'};
elseif stepIndex==2
	periods = [2.0 2.0 2.0]; amplitudes = [1 2 3]/toDegrees;
	stepLines = {'Step 2: the same P, three amplitudes. Everything grows with A.'};
else
	periods = [1.2 1.8 2.6]; amplitudes = interp1(swerves.Periods, swerves.FullAmplitudes, periods);
	stepLines = {sprintf(['Step 3, this demo''s choice: for each P, the largest A that keeps the sideways acceleration within %.1f g and the steering rate within %.0f deg/s. ' ...
		'Both are settings, not fixed: the last panel also tries 0.3 g and 0.65 g.'], table.AccelerationLimit, sceneData.MaxSteeringRate*toDegrees)};
end
times = linspace(0, 3.2, 400)';
for ith_swerve = 1:3
	period = periods(ith_swerve);
	amplitude = amplitudes(ith_swerve);
	[~, whichPeriod] = min(abs(swerves.Periods - period));
	share = amplitude/swerves.FullAmplitudes(whichPeriod);
	atShare = @(values) interp1(swerves.AmplitudeShares, squeeze(values(:,whichPeriod,:))', min(share, 1))';
	distances = atShare(swerves.Distances);
	offsets = atShare(swerves.Offsets);
	largestAcceleration = share*table.PeakAccelerations(whichPeriod, straight);
	plot(tiles(1), times, amplitude*toDegrees*sin(2*pi*times/period).*(times < period), '-', 'Color', greens(ith_swerve,:), 'LineWidth', 2.5);
	plot(tiles(2), distances, offsets, '-', 'Color', greens(ith_swerve,:), 'LineWidth', 2.5, 'DisplayName', ...
		sprintf('P %.1f s, A %.1f deg: moves %.1f m, %.2f g, %.0f deg/s', period, amplitude*toDegrees, offsets(end), largestAcceleration, 2*pi*amplitude/period*toDegrees));
end
xlim(tiles(1), [0 3.2]); ylim(tiles(1), [-6 6]);
xlim(tiles(2), [0 90]); ylim(tiles(2), [-0.3 11]);
fcn_INTERNAL_label(tiles(1), 'Time [s]', 'Steering [deg]');
fcn_INTERNAL_label(tiles(2), 'Distance along the road [m]', 'Moved left [m] (stretched)');
% The equations, beside the curves: both plots give up their right part
for ith_tile = 1:2
	set(tiles(ith_tile), 'InnerPosition', get(tiles(ith_tile), 'InnerPosition').*[1 1 0.60 1]);
end
upperBox = get(tiles(1), 'InnerPosition'); lowerBox = get(tiles(2), 'InnerPosition');
textAxes = axes(ancestor(demoAxes, 'figure'), 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', ...
	[upperBox(1) + upperBox(3) + 0.02, lowerBox(2), 0.33, upperBox(2) + upperBox(4) - lowerBox(2)]);
set(textAxes, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
gain = sceneData.SteadyGain/toDegrees/9.81;                              % g per degree
quickGain = table.PeakAccelerations(3, straight)/(table.FullAmplitudes(3, straight)*toDegrees);
equations = {'\bfThe steering\rm', '\delta(t) = A sin(2\pi t / P)', '', '\bfLargest steering rate\rm', '2\pi A / P', '', ...
	'\bfMoves over, about\rm', 'G A P^2 / (2\pi)', '', '\bfLargest acceleration\rm', 'H(P) A', '', ...
	sprintf('G = %.2f g per deg: a steady turn', gain), 'H(P): less than G, since the car', 'cannot follow quick steering:', sprintf('%.2f g per deg at P = %.1f s', quickGain, table.Periods(3))};
text(textAxes, 0.02, 1, equations, 'Interpreter', 'tex', 'VerticalAlignment', 'top', 'FontSize', 10);
legendHandle = legend(tiles(2), 'Units', 'normalized', 'FontSize', 8);
set(legendHandle, 'Location', 'northwest');
end % Ends fcn_INTERNAL_drawPeriods

%% fcn_INTERNAL_drawOutline
function stepLines = fcn_INTERNAL_drawOutline(demoAxes, sceneData, whichObject, whichRoad, stepIndex)
% Step 0: only the corner to miss. Steps 1 to 5: the swerves appear one by
% one, each just missing it. Step 6: the whole outline and the zone
stepLines = {};
colors = fcn_INTERNAL_colors;
if whichObject==1
	zone = sceneData.BoxZones(whichRoad); viewLimits = [-34 12];
else
	zone = sceneData.CarZones(whichRoad); viewLimits = [-46 12];
end
grownBox = zone.GrownBox;
hasLast = find(~isnan(zone.LastStations));
[~, middle] = min(abs(zone.Transverse(hasLast) + sceneData.LaneWidth/2));
shown = hasLast(round([middle, 1, 0.5*middle, 0.5*(middle + 0.9*numel(hasLast)), 0.9*numel(hasLast)]));     % the middle of the lane first
fcn_INTERNAL_equalView(demoAxes, viewLimits, 0);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-90 40], 0);
carNow = shown(min(max(stepIndex, 1), 5));
if stepIndex==6
	carNow = shown(1);
	% The zone closed all around by a thin line, thinner than the outline
	patch(demoAxes, 'XData', zone.ZonePath(:,1), 'YData', zone.ZonePath(:,2), 'FaceColor', colors.Zone, 'FaceAlpha', 0.75, 'EdgeColor', colors.Outline, 'LineWidth', 1, ...
		'DisplayName', 'keep-out zone for the CG');
end
fcn_INTERNAL_drawCar(demoAxes, sceneData, [zone.LastStations(carNow) zone.Transverse(carNow) 0], 0, 0.5*colors.Template + 0.5, '');
if whichObject==1
	fcn_INTERNAL_drawBox(demoAxes, sceneData.SmallBox, 0, true, colors.Object, '10 cm box');
else
	fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
end
fcn_INTERNAL_drawBox(demoAxes, grownBox, 0, false, colors.Grown, 'grown by the car''s size');
for ith_swerve = 1:min(stepIndex, 5)
	thisHandle = plot(demoAxes, zone.SwerveStations(:,shown(ith_swerve)), zone.SwerveTransverse(:,shown(ith_swerve)), '-', 'Color', colors.Result, ...
		'LineWidth', 1.5, 'DisplayName', 'shortest swerves');
	if ith_swerve > 1
		set(thisHandle, 'HandleVisibility', 'off');
	end
end
if stepIndex==6
	plot(demoAxes, zone.LastStations, zone.Transverse, '-', 'Color', colors.Outline, 'LineWidth', 3.5, 'DisplayName', 'last-moment outline');
elseif stepIndex > 0
	plot(demoAxes, zone.LastStations(shown(1:stepIndex)), zone.Transverse(shown(1:stepIndex)), 'o', 'Color', colors.Outline, 'MarkerFaceColor', colors.Outline, ...
		'MarkerSize', 7, 'DisplayName', 'last moments');
	stepLines = {sprintf('Path %d of 5: started %.1f m before the box (front bumper), the CG just misses the corner.', stepIndex, zone.BumperDistances(shown(stepIndex)))};
else
	fcn_INTERNAL_drawPoint(demoAxes, zone.LastStations(carNow), zone.Transverse(carNow), 'the car as a point, its CG');
end
if stepIndex==6
	stepLines = {['The thick red line is not a path: it joins the last places to start, across the whole front of the object. Behind it, closed by the thin line, ' ...
		'is the keep-out zone: a CG that enters it while following the road can no longer swerve past.']};
else
	plot(demoAxes, grownBox(1), grownBox(4), 'o', 'Color', [0.55 0 0.6], 'LineWidth', 2.5, 'MarkerSize', 13, 'DisplayName', 'the corner to miss');
end
fcn_INTERNAL_drawTarget(demoAxes, viewLimits(1) + 0.5);
fcn_INTERNAL_label(demoAxes, 'Station from the object [m]', 'Transverse T [m]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawOutline

%% fcn_INTERNAL_drawMap
function stepLines = fcn_INTERNAL_drawMap(demoAxes, sceneData, stepIndex)
% The parked car on the left curve, then on the right one, seen from above
colors = fcn_INTERNAL_colors;
zone = sceneData.CarZones(stepIndex + 1);
curvature = (3 - 2*stepIndex)/sceneData.CurveRadius;
hasLast = ~isnan(zone.LastStations);
fcn_INTERNAL_equalView(demoAxes, [-62 18], sign(curvature)*4);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-90 50], curvature);
[X, Y] = fcn_INTERNAL_roadToMap(fcn_INTERNAL_finer(zone.ZonePath(:,1)), fcn_INTERNAL_finer(zone.ZonePath(:,2)), curvature);
patch(demoAxes, 'XData', X, 'YData', Y, 'FaceColor', colors.Zone, 'FaceAlpha', 0.75, 'EdgeColor', colors.Outline, 'LineWidth', 1, 'DisplayName', 'keep-out zone for the CG');
[~, middle] = min(abs(zone.Transverse + sceneData.LaneWidth/2));
fcn_INTERNAL_drawCar(demoAxes, sceneData, [zone.LastStations(middle) zone.Transverse(middle) 0], curvature, colors.Template, 'the moving car');
fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, curvature);
[X, Y] = fcn_INTERNAL_roadToMap(zone.SwerveStations(:,middle), zone.SwerveTransverse(:,middle), curvature);
plot(demoAxes, X, Y, '-', 'Color', colors.Result, 'LineWidth', 1.5, 'DisplayName', 'its swerve');
[X, Y] = fcn_INTERNAL_roadToMap(zone.LastStations(hasLast), zone.Transverse(hasLast), curvature);
plot(demoAxes, X, Y, '-', 'Color', colors.Outline, 'LineWidth', 3.5, 'DisplayName', 'last-moment outline');
fcn_INTERNAL_label(demoAxes, 'X [m]', 'Y [m]');
legend(demoAxes);
sides = {'left', 'right'};
stepLines = {sprintf('Now: a %s curve.', sides{stepIndex})};
end % Ends fcn_INTERNAL_drawMap

%% fcn_INTERNAL_finer
function values = fcn_INTERNAL_finer(values)
% More points along a line, so that it bends with the road
values = interp1((1:numel(values))', values, linspace(1, numel(values), 20*numel(values))');
end % Ends fcn_INTERNAL_finer

%% fcn_INTERNAL_drawThreeRoads
function stepLines = fcn_INTERNAL_drawThreeRoads(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
names = {'straight road', 'left curve', 'right curve'};
fcn_INTERNAL_equalView(demoAxes, [-62 8], -1);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-90 40], 0);
fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
for ith_road = [2 3 1]
	zone = sceneData.CarZones(ith_road);
	plot(demoAxes, zone.LastStations, zone.Transverse, '-', 'Color', colors.Roads(ith_road,:), 'LineWidth', 3, 'DisplayName', names{ith_road});
end
fcn_INTERNAL_label(demoAxes, 'Station from the parked car [m]', 'Transverse T [m]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawThreeRoads

%% fcn_INTERNAL_drawPathCheck
function stepLines = fcn_INTERNAL_drawPathCheck(demoAxes, sceneData)
% Left: one swerve, with the two stored ones it is blended from. Right: four
% swerves on the same curve, looked up and simulated
stepLines = {};
colors = fcn_INTERNAL_colors;
pathCheck = sceneData.PathCheck;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
stored = colors.Turns([2 4],:);      % darker is tighter, as before
if abs(pathCheck.NeighborCurvatures(1)) > abs(pathCheck.NeighborCurvatures(2))
	stored = flipud(stored);
end
for ith_neighbor = 1:2
	plot(tiles(1), pathCheck.Neighbors{ith_neighbor}(:,1), pathCheck.Neighbors{ith_neighbor}(:,2), '-', 'Color', stored(ith_neighbor,:), 'LineWidth', 2.5, ...
		'DisplayName', ['stored: ' fcn_INTERNAL_turnText(pathCheck.NeighborCurvatures(ith_neighbor))]);
end
for ith_tile = 1:2
	if ith_tile==1
		swervesHere = 3;
	else
		swervesHere = 1:4;
	end
	for ith_swerve = swervesHere
		simulated = pathCheck.Simulated{ith_swerve}; lookedUp = pathCheck.LookedUp{ith_swerve};
		wide = plot(tiles(ith_tile), simulated(:,1), simulated(:,2), '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 6, 'DisplayName', 'simulated');
		thin = plot(tiles(ith_tile), lookedUp(:,1), lookedUp(:,2), '-', 'Color', colors.Result, 'LineWidth', 1.8, 'DisplayName', 'looked up');
		if ith_swerve > swervesHere(1)
			set([wide thin], 'HandleVisibility', 'off');
		end
		if ith_tile==2
			text(tiles(2), lookedUp(end,1) + 2, lookedUp(end,2), sprintf('P %.1f s', pathCheck.Periods(ith_swerve)));
		end
	end
	legend(tiles(ith_tile), 'Location', 'northwest');
end
top = max(pathCheck.LookedUp{4}(:,2));
ylim(tiles(2), [-0.5 1.4*top]); xlim(tiles(2), [0 1.3*pathCheck.LookedUp{4}(end,1)]);
ylim(tiles(1), [-0.5 1.9*max(pathCheck.LookedUp{3}(:,2))]);
fcn_INTERNAL_label(tiles(1), 'Distance along the road [m]', 'Moved left [m] (stretched)', ['Halfway: ' fcn_INTERNAL_turnText(pathCheck.Curvature)]);
fcn_INTERNAL_label(tiles(2), 'Distance along the road [m]', 'Moved left [m] (stretched)', 'Four swerves on that halfway curve');
end % Ends fcn_INTERNAL_drawPathCheck

%% fcn_INTERNAL_turnText
function text = fcn_INTERNAL_turnText(curvature)
% A curvature in words
if curvature==0
	text = 'straight';
elseif curvature > 0
	text = sprintf('left, radius %.0f m', 1/curvature);
else
	text = sprintf('right, radius %.0f m', -1/curvature);
end
end % Ends fcn_INTERNAL_turnText

%% fcn_INTERNAL_drawRealCar
function stepLines = fcn_INTERNAL_drawRealCar(demoAxes, sceneData, stepIndex)
colors = fcn_INTERNAL_colors;
names = {'a straight road', 'a left curve', 'a right curve'};
zone = sceneData.CarZones(stepIndex);
fcn_INTERNAL_equalView(demoAxes, [-62 8], -1);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-90 40], 0);
fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
plot(demoAxes, zone.LastStations, zone.Transverse, '-', 'Color', colors.Outline, 'LineWidth', 3.5, 'DisplayName', 'last-moment outline');
plot(demoAxes, -sceneData.CircleDistances(:,stepIndex) - sceneData.SwerveTable.CGToFrontBumper, sceneData.CirclePlaces, 'o', 'Color', 'k', ...
	'MarkerFaceColor', 'w', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'last moment of the real car');
fcn_INTERNAL_label(demoAxes, 'Station from the parked car [m]', 'Transverse T [m]');
legend(demoAxes);
stepLines = {sprintf('Now: %s.', names{stepIndex})};
end % Ends fcn_INTERNAL_drawRealCar

%% fcn_INTERNAL_drawWork
function stepLines = fcn_INTERNAL_drawWork(demoAxes, sceneData)
% The time for one outline, three ways. A log scale: each line is ten times
stepLines = {};
colors = fcn_INTERNAL_colors;
% Axes of its own: a log scale set on the shared axes would stay for the next panel
barAxes = fcn_INTERNAL_makeTiles(demoAxes, 1, 1);
perSimulation = sceneData.SecondsPerSimulation;
seconds = [sceneData.SimulationsBySearch*perSimulation, sceneData.SimulationsPerOutline*perSimulation, sceneData.SecondsPerLookUp];
names = {'Search, simulating every try', 'Each swerve simulated once, then slid', 'Looked up (this method)'};
details = {sprintf('%.0f simulations', sceneData.SimulationsBySearch), sprintf('%.0f simulations (amplitudes given)', sceneData.SimulationsPerOutline), 'no simulation'};
barColors = [colors.Hard; colors.Edge; colors.Result];
lowest = 0.0005;
xlim(barAxes, [lowest 50*max(seconds)]); ylim(barAxes, [-3.5 -0.2]);
set(barAxes, 'XScale', 'log', 'YTick', [], 'XTick', 10.^(-3:4));
for ith_bar = 1:3
	fill(barAxes, [lowest seconds(ith_bar) seconds(ith_bar) lowest], -ith_bar + 0.3*[-1 -1 1 1], barColors(ith_bar,:), 'EdgeColor', 'none');
	text(barAxes, 1.15*lowest, -ith_bar + 0.42, names{ith_bar}, 'FontWeight', 'bold');
	if seconds(ith_bar) < 1
		timeText = sprintf('%.0f ms', 1000*seconds(ith_bar));
	else
		timeText = sprintf('%.0f s', seconds(ith_bar));
	end
	text(barAxes, 1.2*seconds(ith_bar), -ith_bar, {timeText, details{ith_bar}});
end
fcn_INTERNAL_label(barAxes, 'Time for one outline on this computer [s] (each mark is ten times the last)', '');
end % Ends fcn_INTERNAL_drawWork

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, sceneData)
% Left: outline against real car, every case. Right: how early, by condition
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
checks = sceneData.Checks;
largest = 1.08*max(checks.LookedUp);
plot(tiles(1), [0 largest], [0 largest], '-', 'Color', 'k', 'LineWidth', 1.5);
text(tiles(1), 0.08*largest, 0.92*largest, 'above the line: early, safe');
text(tiles(1), 0.40*largest, 0.08*largest, 'below: too late');
Nconditions = numel(sceneData.ConditionNames);
plot(tiles(2), [0 Nconditions + 1], [0 0], '-', 'Color', 'k', 'LineWidth', 1.5);
labels = cell(1, Nconditions);
for ith_condition = 1:Nconditions
	isHere = checks.Condition==ith_condition & ~isnan(checks.Early);
	plot(tiles(1), checks.Real(isHere), checks.LookedUp(isHere), 'o', 'Color', colors.Conditions(ith_condition,:), 'LineWidth', 1.5);
	spread = linspace(-0.25, 0.25, nnz(isHere));
	plot(tiles(2), ith_condition + spread, checks.Early(isHere), 'o', 'Color', colors.Conditions(ith_condition,:), 'LineWidth', 1.5);
	labels{ith_condition} = char(strrep(strrep(sceneData.ConditionNames(ith_condition), ', near the grip limit', ' limit'), ', ', ' '));
end
xlim(tiles(1), [0 largest]); ylim(tiles(1), [0 largest]);
set(tiles(2), 'XTick', 1:Nconditions, 'XTickLabel', labels, 'XTickLabelRotation', 25);
xlim(tiles(2), [0.4 Nconditions + 0.6]); ylim(tiles(2), [min(-1, min(checks.Early)) 1.1*max(checks.Early)]);
fcn_INTERNAL_label(tiles(1), 'Real car, simulated: bumper to object [m]', 'Outline, looked up [m]', 'Every case at its last moment');
fcn_INTERNAL_label(tiles(2), '', 'Outline earlier than needed [m]', 'By condition (above 0 m is safe)');
end % Ends fcn_INTERNAL_drawSummary
