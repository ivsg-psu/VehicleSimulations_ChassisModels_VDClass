%% script_demo_VD_lastMomentSwerve
% Demo: the last moment to swerve around an object on the right side of
% the lane, found by looking up paths instead of simulating them (W159;
% design note Documents/Documentation_VDClass_ManeuverTrees.md):
%
%   Main ideas      a tree of paths simulated once; what changes when the
%                   road curves; looking the change up from the curvature
%   The swerve      hard steering against a lane change (one period of a
%                   sine), and its two numbers: amplitude and period
%   The object      grown by the car's size; the last-moment outline and
%                   the keep-out zone, for a 10 cm box and a parked car,
%                   on a straight road and on curves
%   Checks          looked-up paths against simulated ones; the outline
%                   against the real car; the work, against a search that
%                   simulates
%   Tradeoffs       and a last panel: does this method work, generally?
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
%
% This script was written on 2026_12_23 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.0 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lastMomentSwerve
%   % * First write (W159, D298 to D301)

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

% The road and the objects. T is measured from the centre of the pavement,
% positive to the left; an object is [near station, far station, right T, left T]
laneWidth = 3.6;                                 % m
curveRadius = 250;                               % m
smallBox = [0 0.1 -1.85 -1.75];                  % 10 cm, in the middle of the right lane
parkedCar = [0 4.48 -4.145 -2.4];                % the same car, 1.2 m of it in the lane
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
	Recompute=flagRecompute, ComputeTime="about 3 minutes");

% What the drawing functions need, in one structure. The outlines are
% looked up here, each time the demo runs: that is the point of the method
sceneData = storedResults;
sceneData.ConditionNames = conditionNames;
sceneData.MainName = conditionNames(mainCondition);
sceneData.LaneWidth = laneWidth;
sceneData.CurveRadius = curveRadius;
sceneData.SmallBox = smallBox;
sceneData.ParkedCar = parkedCar;
swerveTable = storedResults.SwerveTable;
rightmostPlace = -laneWidth + swerveTable.HalfWidth;          % the car just inside the lane
places = linspace(rightmostPlace, -0.6, 60)';
roadCurvatures = [0 1 -1]/curveRadius;
for ith_road = 1:3
	sceneData.BoxZones(ith_road) = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, places, RoadCurvature=roadCurvatures(ith_road));
	sceneData.CarZones(ith_road) = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, RoadCurvature=roadCurvatures(ith_road));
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
boxMiddle = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, smallBox, -1.8);
carMiddle = arrayfun(@(k) fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, -1.8, RoadCurvature=k).BumperDistances, roadCurvatures);
sceneData.HardShift = hard.Station(hardRow);
sceneData.BoxMiddle = boxMiddle;

%% The panels: one per step of the story
panels = [ ...
	fcn_INTERNAL_makePanel({['Goal: a car comes up behind an object that is partly in its lane. Where is the last place it can still start ' ...
	'a swerve to the left? A control system must know this at once, anywhere on the road, so there is no time to simulate.']}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawGoal(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Idea 1: simulate once. All the paths of a car going straight, one for each steering command: the template. ' ...
	'(2013 Prius, st5dof with brush tires, %s.)'], sceneData.MainName)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawTemplate(a, sceneData)); ...
	fcn_INTERNAL_makePanel({['Idea 2: on a curve the car is already turning, so its paths differ. Simulate the same commands from five steady turns ' ...
	'(reds, darker is tighter), and keep only the differences, point by point.']}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawCorrections(a, sceneData)); ...
	fcn_INTERNAL_makePanel({['Idea 3: on the road, the curvature says which two stored turns to blend. Template plus differences gives the paths for this ' ...
	'curve; turning and shifting them puts them anywhere on it. Nothing is simulated.']}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawOnCurve(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Which swerve? Hard steering clears the 10 cm box, but then the car points %.0f deg to the left and crosses the whole road. ' ...
	'One period of a sine, a lane change, ends along the road again, no further left than the centre line, and it may even start a little later.'], hardHeading)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawHardOrSine(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['The lane change has two numbers. The period sets how far the car moves over; the amplitude is then the largest that keeps ' ...
	'the sideways acceleration within %.1f g and the steering within its fastest rate.'], swerveTable.AccelerationLimit)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawPeriods(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Grow the object by the car''s size: half its width (and %.1f m to spare) to the sides, and the distance from CG to bumper ' ...
	'along the road. Now the car is one point, its CG, and only the corner matters.'], 0.1)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawGrown(a, sceneData)); ...
	fcn_INTERNAL_makePanel({['Slide the shortest swerve up to that corner: where it starts is the last moment. Do this for every place in the lane, ' ...
	'and the starts draw the last-moment outline. Behind it lies the keep-out zone.']}, ...
	6, [2 1.5 1.5 1.5 1.5 4], @(a,s) fcn_INTERNAL_drawOutline(a, sceneData, 1, 1, s)); ...
	fcn_INTERNAL_makePanel({sprintf(['A parked car, 1.2 m of it in the lane: the same steps, the same few milliseconds. From the middle of the lane, the front bumper ' ...
	'is %.0f m from the parked car at the last moment: about %.1f s.'], carMiddle(1), carMiddle(1)/swerveTable.Speed)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawOutline(a, sceneData, 2, 1, 6)); ...
	fcn_INTERNAL_makePanel({sprintf(['The same parked car on curves of %.0f m radius. The car keeps its place in the lane; the curve uses part of the %.1f g, ' ...
	'so less is left for the swerve, and the last moment comes earlier.'], curveRadius, swerveTable.AccelerationLimit)}, ...
	2, secondsPerStep, @(a,s) fcn_INTERNAL_drawMap(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({sprintf('The three outlines laid out along the road. From the middle of the lane: %.1f m straight, %.1f m on the left curve, %.1f m on the right curve.', carMiddle)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawThreeRoads(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Check 1: are the looked-up paths right? Swerves on a curve that lies halfway between two stored ones, where the error is largest: ' ...
	'looked up (thin) and simulated (wide). They differ by at most %.2f m.'], storedResults.PathCheck.LargestError)}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawPathCheck(a, sceneData)); ...
	fcn_INTERNAL_makePanel({['Check 2: is the outline right? The car''s real, turning body is simulated, and slid up to the parked car until it touches ' ...
	'(circles). The outline comes a little earlier: that is the safe side.']}, ...
	3, secondsPerStep, @(a,s) fcn_INTERNAL_drawRealCar(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({sprintf(['Check 3: the work for one outline of %d places. A search that simulates every try needs about %.0f simulations; looking up needs none, ' ...
	'and is about %s times faster on this computer.'], Nplaces, sceneData.SimulationsBySearch, fcn_INTERNAL_roundText(speedUp))}, ...
	1, secondsPerStep, @(a,s) fcn_INTERNAL_drawWork(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Tradeoffs. Left: the less room on the left the car may use, the earlier it must act. Right: the table costs %.0f simulations first; ' ...
	'it pays after %.0f outlines against simulating each swerve once per outline, and within one against the search.'], sceneData.SimulationsForTable, ...
	ceil(sceneData.SimulationsForTable/sceneData.SimulationsPerOutline)); ...
	'Each table is for one car, one speed, one friction and one acceleration limit.'}, ...
	1, secondsPerStep + 3, @(a,s) fcn_INTERNAL_drawTradeoffs(a, sceneData)); ...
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
circlePlaces = linspace(-settings.laneWidth + table.HalfWidth, -1.6, 7)';
results.CirclePlaces = circlePlaces;
results.CircleDistances = nan(7, 3);
for ith_road = 1:3
	zone = fcn_VD_maneuverEnvelopesKeepOutZone(table, settings.parkedCar, circlePlaces, RoadCurvature=roadCurvatures(ith_road), FigNum=-1);
	for ith_place = find(~isnan(zone.LastStations))'
		body = fcn_INTERNAL_realCar(circlePlaces(ith_place), [zone.Amplitudes(ith_place) zone.Periods(ith_place)], roadCurvatures(ith_road), table, vehicle);
		results.CircleDistances(ith_place, ith_road) = fcn_INTERNAL_slideToTouch(body, settings.parkedCar, roadCurvatures(ith_road), table);
	end
end

% Check 1: paths on a curve halfway between two stored ones
curvature = interp1(table.CurveSteering, table.CurveCurvatures, mean(table.HoldingSteering(end-2:end-1)));
swerves = fcn_VD_maneuverEnvelopesSwervePaths(table, curvature, FigNum=-1);
chosen = [2 4 7 10];
pathCheck = struct('Curvature', curvature, 'Periods', table.Periods(chosen), 'LookedUp', {cell(1,4)}, 'Simulated', {cell(1,4)}, 'LargestError', 0);
for ith_swerve = 1:4
	period = table.Periods(chosen(ith_swerve));
	body = fcn_INTERNAL_realCar(0, [swerves.FullAmplitudes(chosen(ith_swerve)) period], curvature, table, vehicle);
	[stations, transverse] = fcn_INTERNAL_mapToRoad(body(:,1), body(:,2), curvature);
	instants = min(table.PeriodShares*period + table.TimesAfter, 0.02*(size(body,1)-1));
	simulated = interp1(0.02*(0:size(body,1)-1)', [stations transverse], instants);
	lookedUp = [swerves.Distances(:,chosen(ith_swerve),end) swerves.Offsets(:,chosen(ith_swerve),end)];
	pathCheck.LookedUp{ith_swerve} = lookedUp;
	pathCheck.Simulated{ith_swerve} = simulated;
	pathCheck.LargestError = max(pathCheck.LargestError, max(vecnorm(lookedUp - simulated, 2, 2)));
end
results.PathCheck = pathCheck;

% Check 3: a search that simulates every try. For one place, halve the
% range of starts until it is 0.1 m; at each start, try the stored swerves
% (their amplitudes are given to it) until one clears the parked car
searchPlaces = [-2.6 -2.2 -1.8];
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
hard = struct('Times', times, 'Steering', steering, 'Station', states(:,6), 'Transverse', -1.8 + states(:,7), 'Heading', states(:,8));
hard.NeededForBox = settings.smallBox(4) + table.HalfWidth + 0.1 + 1.8;
results.Hard = hard;
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_realCar
function body = fcn_INTERNAL_realCar(startT, swerve, roadCurvature, table, vehicle)
% One swerve simulated with st5dof: [X Y heading] on the map every 0.02 s.
% The road's centre starts at the origin along +X, and the car starts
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
% From station and T to the map; the road's centre starts at the origin along +X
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
	answer = sprintf('Yes, in every case tried. In %d cases, over %d conditions, the outline is always on the safe side: %.1f to %.1f m early.', ...
		Ncompared, numel(conditionNames), smallestEarly, largestEarly);
else
	lateConditions = unique(checks.Condition(checks.Early < 0));
	answer = sprintf('Mostly. In %d of %d cases the outline is on the safe side. It is late in %d, by up to %.1f m, all in: %s.', ...
		Ncompared - Nlate, Ncompared, Nlate, -smallestEarly, strjoin(conditionNames(lateConditions), '; '));
end
lines = {['Does this method work, generally? ' answer]};
if Nimpossible > 0 || any(isMissed)
	lines{end+1} = sprintf('In %d more the real car misses the object without the room to spare; in %d no such swerve exists, and the car must brake.', nnz(isMissed), Nimpossible);
end
lines{end+1} = 'Not tried: braking while swerving, curves that change radius, a car that is not yet steady when it starts, other cars.';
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
colors.Zone = [1 0.85 0.8];
colors.Grown = [0.55 0.35 0.2];
colors.Object = [0.3 0.3 0.3];
colors.Centre = [0.95 0.75 0];
colors.Edge = [0.6 0.6 0.6];
colors.Gray = [0.78 0.78 0.78];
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

%% fcn_INTERNAL_drawRoad
function fcn_INTERNAL_drawRoad(axesHandle, sceneData, stationLimits, curvature)
% The centre of the pavement and the right edge of the lane
colors = fcn_INTERNAL_colors;
stations = linspace(stationLimits(1), stationLimits(2), 100)';
[X, Y] = fcn_INTERNAL_roadToMap(stations, 0, curvature);
plot(axesHandle, X, Y, '-', 'Color', colors.Centre, 'LineWidth', 2, 'DisplayName', 'centre of the pavement');
[X, Y] = fcn_INTERNAL_roadToMap(stations, -sceneData.LaneWidth, curvature);
plot(axesHandle, X, Y, '-', 'Color', colors.Edge, 'LineWidth', 2, 'DisplayName', 'right edge of the lane');
end % Ends fcn_INTERNAL_drawRoad

%% fcn_INTERNAL_drawBox
function fcn_INTERNAL_drawBox(axesHandle, box, curvature, isFilled, color, nameText)
% A box given in station and T, drawn on the map
along = linspace(0, 1, 20)';
stations = [box(1) + (box(2)-box(1))*along; box(2) + 0*along; box(2) - (box(2)-box(1))*along; box(1) + 0*along];
transverse = [box(3) + 0*along; box(3) + (box(4)-box(3))*along; box(4) + 0*along; box(4) - (box(4)-box(3))*along];
[X, Y] = fcn_INTERNAL_roadToMap(stations, transverse, curvature);
if isFilled
	fill(axesHandle, X, Y, color, 'EdgeColor', color, 'DisplayName', nameText);
else
	plot(axesHandle, X, Y, '-', 'Color', color, 'LineWidth', 1.5, 'DisplayName', nameText);
end
end % Ends fcn_INTERNAL_drawBox

%% fcn_INTERNAL_drawCar
function fcn_INTERNAL_drawCar(axesHandle, station, transverse, table, color, nameText)
% The car's outline along the road, with its CG as a triangle
fcn_INTERNAL_drawBox(axesHandle, [station - table.CGToRearBumper, station + table.CGToFrontBumper, transverse - table.HalfWidth, transverse + table.HalfWidth], ...
	0, false, color, nameText);
plot(axesHandle, station, transverse, '>', 'Color', color, 'MarkerFaceColor', color, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_drawGoal
function stepLines = fcn_INTERNAL_drawGoal(demoAxes, sceneData)
set(demoAxes, 'DataAspectRatioMode', 'auto');    % the map panels set it; do not keep it
stepLines = {};
colors = fcn_INTERNAL_colors;
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-50 15], 0);
fcn_INTERNAL_drawBox(demoAxes, sceneData.ParkedCar, 0, true, colors.Object, 'parked car');
fcn_INTERNAL_drawCar(demoAxes, -38, -1.8, sceneData.SwerveTable, colors.Template, 'the car');
xlim(demoAxes, [-50 15]); ylim(demoAxes, [-5 2]);
fcn_INTERNAL_label(demoAxes, 'Station along the road (m)', 'Transverse T (m, stretched)');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawGoal

%% fcn_INTERNAL_drawTemplate
function stepLines = fcn_INTERNAL_drawTemplate(demoAxes, sceneData)
set(demoAxes, 'DataAspectRatioMode', 'auto');    % the map panels set it; do not keep it
stepLines = {};
colors = fcn_INTERNAL_colors;
poses = sceneData.TurnTable.BaseEnvelope.Poses;
plot(demoAxes, squeeze(poses(:,1,:)), squeeze(poses(:,2,:)), '-', 'Color', colors.Edge, 'LineWidth', 1.2, 'HandleVisibility', 'off');
plot(demoAxes, poses(:,1,3), poses(:,2,3), '-', 'Color', colors.Template, 'LineWidth', 3, 'DisplayName', 'one path, followed through the next panels');
plot(demoAxes, 0, 0, 'k>', 'MarkerFaceColor', 'k', 'MarkerSize', 9, 'DisplayName', 'the car''s CG');
xlim(demoAxes, [-1 51]); ylim(demoAxes, [-12 12]);
fcn_INTERNAL_label(demoAxes, 'Ahead (m)', 'Left (m)');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawTemplate

%% fcn_INTERNAL_drawCorrections
function stepLines = fcn_INTERNAL_drawCorrections(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
turnTable = sceneData.TurnTable;
base = turnTable.BaseEnvelope.Poses(:,:,3);
distances = turnTable.BaseEnvelope.Speed*turnTable.BaseEnvelope.Times;
for ith_turn = 1:5
	corrections = turnTable.Corrections(:,:,3,ith_turn+1);
	X = base(:,1) + cos(base(:,3)).*corrections(:,1) - sin(base(:,3)).*corrections(:,2);
	Y = base(:,2) + sin(base(:,3)).*corrections(:,1) + cos(base(:,3)).*corrections(:,2);
	plot(tiles(1), X, Y, '-', 'Color', colors.Turns(ith_turn,:), 'LineWidth', 1.8);
	plot(tiles(2), distances, corrections(:,2), '-', 'Color', colors.Turns(ith_turn,:), 'LineWidth', 1.8);
end
plot(tiles(1), base(:,1), base(:,2), '-', 'Color', colors.Template, 'LineWidth', 3);
plot(tiles(2), distances, 0*distances, '-', 'Color', colors.Template, 'LineWidth', 3);
xlim(tiles, [0 50]);
fcn_INTERNAL_label(tiles(1), 'Ahead (m)', 'Left (m)', 'The blue path, from each stored turn');
fcn_INTERNAL_label(tiles(2), 'Distance along the path (m)', 'Moved to the left (m)', 'What is stored: the difference');
end % Ends fcn_INTERNAL_drawCorrections

%% fcn_INTERNAL_drawOnCurve
function stepLines = fcn_INTERNAL_drawOnCurve(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
radius = sceneData.CurveRadius;
base = sceneData.TurnTable.BaseEnvelope.Poses;
tree = fcn_VD_maneuverEnvelopesCorrectForCurve(sceneData.TurnTable, 1/radius, FigNum=-1);
plot(tiles(1), squeeze(base(:,1,:)), squeeze(base(:,2,:)), '-', 'Color', colors.Gray, 'LineWidth', 1);
plot(tiles(1), squeeze(tree.Poses(:,1,:)), squeeze(tree.Poses(:,2,:)), '-', 'Color', colors.Result, 'LineWidth', 1.2);
plot(tiles(1), base(:,1,3), base(:,2,3), '-', 'Color', colors.Template, 'LineWidth', 3);
plot(tiles(1), tree.Poses(:,1,3), tree.Poses(:,2,3), '-', 'Color', colors.Result, 'LineWidth', 3);
xlim(tiles(1), [0 50]);
angles = linspace(0, 0.8, 100);
plot(tiles(2), radius*sin(angles), radius*(1-cos(angles)), '-', 'Color', colors.Centre, 'LineWidth', 2);
for angle = [0 0.25 0.5]
	placed = fcn_VD_maneuverEnvelopesPlace(tree, [radius*sin(angle) radius*(1-cos(angle)) angle], FigNum=-1);
	plot(tiles(2), squeeze(placed.Poses(:,1,:)), squeeze(placed.Poses(:,2,:)), '-', 'Color', colors.Result, 'LineWidth', 1);
end
axis(tiles(2), 'equal');
xlim(tiles(2), [-5 180]);
fcn_INTERNAL_label(tiles(1), 'Ahead, along the road (m)', 'Left (m)', sprintf('Gray: template. Green: on a %.0f m curve', radius));
fcn_INTERNAL_label(tiles(2), 'X (m)', 'Y (m)', 'The same tree, placed three times');
end % Ends fcn_INTERNAL_drawOnCurve

%% fcn_INTERNAL_drawHardOrSine
function stepLines = fcn_INTERNAL_drawHardOrSine(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 1);
hard = sceneData.Hard;
zone = sceneData.BoxMiddle;
times = linspace(0, 3, 300)';
plot(tiles(1), hard.Times, hard.Steering*180/pi, '-', 'Color', colors.Hard, 'LineWidth', 2.5, 'DisplayName', 'hard steering');
plot(tiles(1), times, zone.Amplitudes*180/pi*sin(2*pi*times/zone.Periods).*(times < zone.Periods), '-', 'Color', colors.Result, 'LineWidth', 2.5, 'DisplayName', 'lane change (one sine)');
legend(tiles(1), 'Location', 'northeast');
fcn_INTERNAL_drawRoad(tiles(2), sceneData, [-40 40], 0);
plot(tiles(2), [-40 40], sceneData.LaneWidth*[1 1], '-', 'Color', colors.Edge, 'LineWidth', 2);
fcn_INTERNAL_drawBox(tiles(2), zone.GrownBox, 0, false, colors.Grown, 'box, grown');
fcn_INTERNAL_drawBox(tiles(2), sceneData.SmallBox, 0, true, colors.Object, 'box');
plot(tiles(2), zone.GrownBox(1) - sceneData.HardShift + hard.Station, hard.Transverse, '-', 'Color', colors.Hard, 'LineWidth', 2.5);
plot(tiles(2), [zone.SwerveStations; 40], [zone.SwerveTransverse; zone.SwerveTransverse(end)], '-', 'Color', colors.Result, 'LineWidth', 2.5);
xlim(tiles(2), [-30 40]); ylim(tiles(2), [-4 6]);
fcn_INTERNAL_label(tiles(1), 'Time (s)', 'Steering (deg)');
fcn_INTERNAL_label(tiles(2), 'Station from the box (m)', 'T (m, stretched)');
end % Ends fcn_INTERNAL_drawHardOrSine

%% fcn_INTERNAL_drawPeriods
function stepLines = fcn_INTERNAL_drawPeriods(demoAxes, sceneData)
stepLines = {};
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 1);
swerves = fcn_VD_maneuverEnvelopesSwervePaths(sceneData.SwerveTable, 0, FigNum=-1);
greens = [0.6 0.85 0.5; 0.2 0.65 0.3; 0 0.35 0.15];
chosen = [3 6 9];
for ith_swerve = 1:3
	period = swerves.Periods(chosen(ith_swerve));
	amplitude = swerves.FullAmplitudes(chosen(ith_swerve))*180/pi;
	times = linspace(0, 3.5, 400)';
	plot(tiles(1), times, amplitude*sin(2*pi*times/period).*(times < period), '-', 'Color', greens(ith_swerve,:), 'LineWidth', 2.5, ...
		'DisplayName', sprintf('period %.1f s, amplitude %.1f deg', period, amplitude));
	plot(tiles(2), swerves.Distances(:,chosen(ith_swerve),end), swerves.Offsets(:,chosen(ith_swerve),end), '-', 'Color', greens(ith_swerve,:), 'LineWidth', 2.5);
end
legend(tiles(1), 'Location', 'northeast');
fcn_INTERNAL_label(tiles(1), 'Time (s)', 'Steering (deg)');
fcn_INTERNAL_label(tiles(2), 'Distance along the road (m)', 'Moved left (m)');
end % Ends fcn_INTERNAL_drawPeriods

%% fcn_INTERNAL_drawGrown
function stepLines = fcn_INTERNAL_drawGrown(demoAxes, sceneData)
set(demoAxes, 'DataAspectRatioMode', 'auto');    % the map panels set it; do not keep it
stepLines = {};
colors = fcn_INTERNAL_colors;
zone = sceneData.BoxMiddle;
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-15 10], 0);
fcn_INTERNAL_drawBox(demoAxes, zone.GrownBox, 0, false, colors.Grown, 'box, grown by the car''s size');
fcn_INTERNAL_drawBox(demoAxes, sceneData.SmallBox, 0, true, colors.Object, '10 cm box');
fcn_INTERNAL_drawCar(demoAxes, -10, -1.8, sceneData.SwerveTable, colors.Template, 'the car, and its CG');
plot(demoAxes, zone.GrownBox(1), zone.GrownBox(4), 'o', 'Color', colors.Result, 'LineWidth', 2.5, 'MarkerSize', 11, 'DisplayName', 'the corner the CG must clear');
xlim(demoAxes, [-14 8]); ylim(demoAxes, [-5 2]);
fcn_INTERNAL_label(demoAxes, 'Station from the box (m)', 'Transverse T (m, stretched)');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawGrown

%% fcn_INTERNAL_drawOutline
function stepLines = fcn_INTERNAL_drawOutline(demoAxes, sceneData, whichObject, whichRoad, stepIndex)
% The swerves appear one by one (steps 1 to 5), then the whole outline
set(demoAxes, 'DataAspectRatioMode', 'auto');    % the map panels set it; do not keep it
stepLines = {};
colors = fcn_INTERNAL_colors;
if whichObject==1
	zone = sceneData.BoxZones(whichRoad); objectBox = sceneData.SmallBox; objectName = '10 cm box';
else
	zone = sceneData.CarZones(whichRoad); objectBox = sceneData.ParkedCar; objectName = 'parked car';
end
hasLast = find(~isnan(zone.LastStations));
if stepIndex==6
	fill(demoAxes, zone.ZonePath(:,1), zone.ZonePath(:,2), colors.Zone, 'EdgeColor', 'none', 'DisplayName', 'keep-out zone for the CG');
end
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-50 15], 0);
fcn_INTERNAL_drawBox(demoAxes, zone.GrownBox, 0, false, colors.Grown, 'grown by the car''s size');
fcn_INTERNAL_drawBox(demoAxes, objectBox, 0, true, colors.Object, objectName);
shown = hasLast(round(linspace(1, 0.85*numel(hasLast), 5)));
for ith_swerve = 1:min(stepIndex, 5)
	thisHandle = plot(demoAxes, zone.SwerveStations(:,shown(ith_swerve)), zone.SwerveTransverse(:,shown(ith_swerve)), '-', 'Color', colors.Result, ...
		'LineWidth', 1.5, 'DisplayName', 'shortest swerves');
	if ith_swerve > 1
		set(thisHandle, 'HandleVisibility', 'off');
	end
end
if stepIndex==6
	plot(demoAxes, zone.LastStations, zone.Transverse, '-', 'Color', colors.Outline, 'LineWidth', 3, 'DisplayName', 'last-moment outline');
else
	plot(demoAxes, zone.LastStations(shown(1:stepIndex)), zone.Transverse(shown(1:stepIndex)), 'o', 'Color', colors.Outline, 'MarkerFaceColor', colors.Outline, ...
		'DisplayName', 'last moments');
end
xlim(demoAxes, [-45 15]); ylim(demoAxes, [-5 2]);
fcn_INTERNAL_label(demoAxes, 'Station from the object (m)', 'Transverse T (m, stretched)');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawOutline

%% fcn_INTERNAL_drawMap
function stepLines = fcn_INTERNAL_drawMap(demoAxes, sceneData, stepIndex)
% The parked car on the left curve, then on the right one, seen from above
colors = fcn_INTERNAL_colors;
zone = sceneData.CarZones(stepIndex + 1);
curvature = (3 - 2*stepIndex)/sceneData.CurveRadius;
hasLast = ~isnan(zone.LastStations);
[X, Y] = fcn_INTERNAL_roadToMap(fcn_INTERNAL_finer(zone.ZonePath(:,1)), fcn_INTERNAL_finer(zone.ZonePath(:,2)), curvature);
fill(demoAxes, X, Y, colors.Zone, 'EdgeColor', 'none', 'DisplayName', 'keep-out zone for the CG');
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-60 30], curvature);
fcn_INTERNAL_drawBox(demoAxes, sceneData.ParkedCar, curvature, true, colors.Object, 'parked car');
[~, middle] = min(abs(zone.Transverse + 1.8));
[X, Y] = fcn_INTERNAL_roadToMap(zone.SwerveStations(:,middle), zone.SwerveTransverse(:,middle), curvature);
plot(demoAxes, X, Y, '-', 'Color', colors.Result, 'LineWidth', 1.5, 'DisplayName', 'swerve from the middle of the lane');
[X, Y] = fcn_INTERNAL_roadToMap(zone.LastStations(hasLast), zone.Transverse(hasLast), curvature);
plot(demoAxes, X, Y, '-', 'Color', colors.Outline, 'LineWidth', 3, 'DisplayName', 'last-moment outline');
axis(demoAxes, 'equal');
xlim(demoAxes, [-45 25]);
fcn_INTERNAL_label(demoAxes, 'X (m)', 'Y (m)');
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
set(demoAxes, 'DataAspectRatioMode', 'auto');    % the map panels set it; do not keep it
stepLines = {};
colors = fcn_INTERNAL_colors;
names = {'straight road', 'left curve', 'right curve'};
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-50 15], 0);
fcn_INTERNAL_drawBox(demoAxes, sceneData.ParkedCar, 0, true, colors.Object, 'parked car');
for ith_road = [2 3 1]
	zone = sceneData.CarZones(ith_road);
	plot(demoAxes, zone.LastStations, zone.Transverse, '-', 'Color', colors.Roads(ith_road,:), 'LineWidth', 3, 'DisplayName', names{ith_road});
end
xlim(demoAxes, [-45 15]); ylim(demoAxes, [-5 2]);
fcn_INTERNAL_label(demoAxes, 'Station from the parked car (m)', 'Transverse T (m, stretched)');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawThreeRoads

%% fcn_INTERNAL_drawPathCheck
function stepLines = fcn_INTERNAL_drawPathCheck(demoAxes, sceneData)
set(demoAxes, 'DataAspectRatioMode', 'auto');    % the map panels set it; do not keep it
stepLines = {};
colors = fcn_INTERNAL_colors;
pathCheck = sceneData.PathCheck;
for ith_swerve = 1:4
	wide = plot(demoAxes, pathCheck.Simulated{ith_swerve}(:,1), pathCheck.Simulated{ith_swerve}(:,2), '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 7, 'DisplayName', 'simulated');
	thin = plot(demoAxes, pathCheck.LookedUp{ith_swerve}(:,1), pathCheck.LookedUp{ith_swerve}(:,2), '-', 'Color', colors.Result, 'LineWidth', 1.8, 'DisplayName', 'looked up');
	if ith_swerve > 1
		set([wide thin], 'HandleVisibility', 'off');
	end
	text(demoAxes, pathCheck.LookedUp{ith_swerve}(end,1) + 1, pathCheck.LookedUp{ith_swerve}(end,2), sprintf('%.1f s', pathCheck.Periods(ith_swerve)));
end
xlim(demoAxes, [0 1.1*pathCheck.LookedUp{4}(end,1)]); ylim(demoAxes, [-0.5 1.1*max(pathCheck.LookedUp{4}(:,2))]);
fcn_INTERNAL_label(demoAxes, 'Distance along the road (m)', 'Moved left (m)');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawPathCheck

%% fcn_INTERNAL_drawRealCar
function stepLines = fcn_INTERNAL_drawRealCar(demoAxes, sceneData, stepIndex)
set(demoAxes, 'DataAspectRatioMode', 'auto');    % the map panels set it; do not keep it
colors = fcn_INTERNAL_colors;
names = {'a straight road', 'a left curve', 'a right curve'};
zone = sceneData.CarZones(stepIndex);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-50 15], 0);
fcn_INTERNAL_drawBox(demoAxes, sceneData.ParkedCar, 0, true, colors.Object, 'parked car');
plot(demoAxes, zone.LastStations, zone.Transverse, '-', 'Color', colors.Outline, 'LineWidth', 3, 'DisplayName', 'last-moment outline');
plot(demoAxes, -sceneData.CircleDistances(:,stepIndex) - sceneData.SwerveTable.CGToFrontBumper, sceneData.CirclePlaces, 'o', 'Color', 'k', ...
	'MarkerFaceColor', 'w', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'last moment of the real car');
xlim(demoAxes, [-45 15]); ylim(demoAxes, [-5 2]);
fcn_INTERNAL_label(demoAxes, 'Station from the parked car (m)', 'Transverse T (m, stretched)');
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
fcn_INTERNAL_label(barAxes, 'Time for one outline on this computer (s, each mark is ten times the last)', '');
end % Ends fcn_INTERNAL_drawWork

%% fcn_INTERNAL_drawTradeoffs
function stepLines = fcn_INTERNAL_drawTradeoffs(demoAxes, sceneData)
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
% How far left the car may go, against the last moment
farthest = linspace(-1.4, 1, 60);
objects = {sceneData.ParkedCar, sceneData.SmallBox};
names = {'parked car', '10 cm box'};
objectColors = [colors.Object; colors.Grown];
for ith_object = 1:2
	distances = arrayfun(@(limit) fcn_VD_maneuverEnvelopesKeepOutZone(sceneData.SwerveTable, objects{ith_object}, -1.8, FarthestLeft=limit, FigNum=-1).BumperDistances, farthest);
	plot(tiles(1), farthest, distances, '-', 'Color', objectColors(ith_object,:), 'LineWidth', 2.5, 'DisplayName', names{ith_object});
end
plot(tiles(1), [0 0], [0 40], '-', 'Color', colors.Centre, 'LineWidth', 2, 'DisplayName', 'centre line');
ylim(tiles(1), [0 40]); xlim(tiles(1), farthest([1 end]));
legend(tiles(1), 'Location', 'northeast');
fcn_INTERNAL_label(tiles(1), 'Farthest left the CG may go, T (m)', 'Bumper to object (m)', 'From the middle of the lane');
% The table's cost against the number of outlines
outlines = [1 300];
plot(tiles(2), 0:outlines(2), sceneData.SimulationsPerOutline*(0:outlines(2)), '-', 'Color', colors.Edge, 'LineWidth', 2.5, 'DisplayName', 'each swerve once per outline');
plot(tiles(2), [0 outlines(2)], sceneData.SimulationsForTable*[1 1], '-', 'Color', colors.Result, 'LineWidth', 2.5, 'DisplayName', 'one table, made once');
plot(tiles(2), [0 1], [0 sceneData.SimulationsBySearch], '-', 'Color', colors.Hard, 'LineWidth', 2.5, 'DisplayName', 'search');
ylim(tiles(2), [0 2*sceneData.SimulationsForTable]);
xlim(tiles(2), [0 2.2*sceneData.SimulationsForTable/sceneData.SimulationsPerOutline]);
legend(tiles(2), 'Location', 'northeast');
fcn_INTERNAL_label(tiles(2), 'Outlines needed', 'Simulations in all', 'When the table pays');
end % Ends fcn_INTERNAL_drawTradeoffs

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
fcn_INTERNAL_label(tiles(1), 'Real car, simulated: bumper to object (m)', 'Outline, looked up (m)', 'Every case at its last moment');
fcn_INTERNAL_label(tiles(2), '', 'Outline earlier than needed (m)', 'By condition (above 0 is safe)');
end % Ends fcn_INTERNAL_drawSummary
