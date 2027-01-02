%% script_demo_VD_severalObjects
% Demo: the last moment to swerve around several objects at once, looked
% up instead of simulated (W159; design note
% Documents/Documentation_VDClass_ManeuverTrees.md, part 4). It goes on
% from script_demo_VD_lastMomentSwerve, which explains the method for one
% object:
%
%   The rule        a swerve that clears the first object but touches
%                   another starts further back until it clears both
%   Fitting         a smaller swerve may fit between two objects
%   Stopping        the road beyond the swerve must be free to stop
%   Odd shapes      one object given as many boxes
%   Curves          the same objects on a left and a right curve, and the
%                   parked car on a road whose radius changes
%   Checks          the simulated car driving past, and random scenes: does
%                   this work, generally?
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_severalObjects
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_severalObjects
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: distances in m (the closest ones in cm), times in s, and
% accelerations in g; the car drives at 55 mph.
%
% This script was written on 2026_12_23 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_severalObjects
%   % * First write (W159, D307). The drawing functions are copies of those
%   %   in script_demo_VD_lastMomentSwerve
%   % * After Sean's look (T010, D309): the last-moment outline runs across
%   %   the whole front of the objects, the keep-out zone is closed around
%   %   them, and panel 2 shows swerves that start on the outline
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_severalObjects
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts
%   %   with its number, a unit on every number, and the axes' units in
%   %   square brackets

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
% The road and the objects. T is measured from the center of the pavement,
% positive to the left; an object is [near station, far station, right T, left T]
speedMph = 55;
accelerationLimit = 0.5;                         % g, for the curve and the swerve together
laneWidth = 12*0.3048;                           % m, 12 ft
curveRadius = 250;                               % m
parkedCar = [0 4.48 -4.145 -2.4];                % the same car, parked half on the shoulder
van = [5.7 11.3 -3.3 -1.2];                      % just behind it, further into the lane
queueStarts = [-13 -6.5 0 6.5];                  % rear bumpers of four cars standing in the left lane
queueRight = 0.03;                               % their right sides, T in m: close to the center line
truck = [55 63 -3.5 0.5];                        % stands across the right lane, further on
angledCar = [2.4 -4.0 40*pi/180];                % a car at an angle: [station T heading] of its middle
numberOfBoxes = 8;                               % that car, cut into boxes
curveStarts = -35;                               % m, where a straight road starts to bend, for the panel on changing radius
curveFull = 5;                                   % m, where it has reached curveRadius
scenesPerRoad = 40;                              % random scenes for the last panel, on each of three roads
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
goalText = sprintf('%s: the last moment to swerve around several objects', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');

% The slow part is done once and kept in Data/demoData_severalObjects.mat,
% so the demo opens at once (fcn_VD_demoStoredResults). It is done again when
% a setting or the vehicle changes, or after typing demoRecompute = true
% before running this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_severalObjects.mat');
resultSettings = struct('speed', speedMph*0.44704, 'accelerationLimit', accelerationLimit, 'laneWidth', laneWidth, ...
	'curveRadius', curveRadius, 'scenesPerRoad', scenesPerRoad, 'parkedCar', parkedCar, ...
	'changingRoad', [curveStarts 0; curveFull 1/curveRadius], 'vehicleParameters', vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 2 minutes");
swerveTable = storedResults.SwerveTable;

% What the drawing functions need, in one structure. The outlines are
% looked up here, each time the demo runs
sceneData = storedResults;
sceneData.LaneWidth = laneWidth;
sceneData.CurveRadius = curveRadius;
sceneData.ParkedCar = parkedCar;
sceneData.Van = van;
sceneData.Truck = truck;
sceneData.AngledCar = angledCar;
sceneData.VehicleParameters = vehicleParameters;
carLength = swerveTable.CGToFrontBumper + swerveTable.CGToRearBumper;
sceneData.Queue = [queueStarts' queueStarts'+carLength repmat(queueRight + [0 2*swerveTable.HalfWidth], numel(queueStarts), 1)];
[sceneData.AngledBoxes, sceneData.AngledOneBox] = fcn_INTERNAL_cutIntoBoxes(angledCar, carLength, 2*swerveTable.HalfWidth, numberOfBoxes);
middle = -laneWidth/2;
roadCurvatures = [0 1 -1]/curveRadius;
sceneData.Middle = middle;
sceneData.RoadCurvatures = roadCurvatures;
sceneData.StopDistance = swerveTable.Speed^2/(2*9.81*swerveTable.AccelerationLimit);
sceneData.SwerveEnd = find(swerveTable.TimesAfter <= 0, 1, 'last');     % the row of a path where its swerve ends

% Every scene: from the middle of the lane, and the whole outline
scenes = struct('Alone', parkedCar, 'WithVan', [parkedCar; van], 'WithQueue', [parkedCar; sceneData.Queue], ...
	'WithTruck', [parkedCar; truck], 'OneBox', sceneData.AngledOneBox, 'ManyBoxes', sceneData.AngledBoxes);
for sceneName = string(fieldnames(scenes))'
	sceneData.FromMiddle.(sceneName) = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, scenes.(sceneName), middle);
	% The outline runs across the whole front of the objects the car can
	% pass on their left: from their right edge to their left edge, grown
	sceneData.Outline.(sceneName) = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, scenes.(sceneName), fcn_INTERNAL_acrossFront(scenes.(sceneName), swerveTable, 0.1));
end
clear vanFromMiddle   % another demo run from the same menu may have left its own (B025)
for ith_road = 1:3
	sceneData.VanOnRoads(ith_road) = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, scenes.WithVan, ...
		fcn_INTERNAL_acrossFront(scenes.WithVan, swerveTable, 0.1), RoadCurvature=roadCurvatures(ith_road));
	vanFromMiddle(ith_road) = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, scenes.WithVan, middle, RoadCurvature=roadCurvatures(ith_road)); %#ok<SAGROW>
end
fromMiddle = sceneData.FromMiddle;

% The parked car where the road goes from straight to a left curve, and the
% two roads it lies between, all with the wider margin of a changing radius
sceneData.ChangingRoad = resultSettings.changingRoad;
places = fcn_INTERNAL_acrossFront(parkedCar, swerveTable, 0.3);
sceneData.ChangingZones = [ ...
	fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, SideSpace=0.3), ...
	fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, RoadCurvature=sceneData.ChangingRoad), ...
	fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, places, RoadCurvature=1/curveRadius, SideSpace=0.3)];
sceneData.ChangingFromMiddle = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, middle, RoadCurvature=sceneData.ChangingRoad);

% The simulated car, driving the looked-up swerves of three scenes
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
driveScenes = {scenes.WithVan, scenes.WithQueue, scenes.ManyBoxes};
driveZones = [fromMiddle.WithVan, fromMiddle.WithQueue, fromMiddle.ManyBoxes];
for ith_drive = 1:3
	body = fcn_INTERNAL_realCar(middle, [driveZones(ith_drive).Amplitudes driveZones(ith_drive).Periods], 0, swerveTable, vehicle);
	body(:,1) = body(:,1) + driveZones(ith_drive).LastStations;
	sceneData.Drives{ith_drive} = body;
	sceneData.DriveGaps(ith_drive) = fcn_INTERNAL_closest(body, driveScenes{ith_drive}, 0, swerveTable);
end

%% The panels: one per step of the story
checks = storedResults.Checks;
hasReserve = ~isnan(checks.Reserve);
Ntouched = nnz(checks.Gap <= 0);
if Ntouched==0
	answer = sprintf('Yes, in every case tried. In %d random cases the simulated car never touches an object; the closest it comes is %.0f cm. In %d more, no swerve gets past: the car must brake.', numel(checks.Gap), 100*min(checks.Gap), storedResults.Nimpossible);
else
	answer = sprintf('Mostly. In %d of %d random cases the simulated car touches an object.', Ntouched, numel(checks.Gap));
end
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1 (goal): several objects stand in the way. Where is the last place the blue car can start to swerve to the left, and still miss all of them? ' ...
	'The demo before this one answers it for one object.']}, ...
	2, secondsPerStep, @(a,s) fcn_INTERNAL_drawGoal(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({['Panel 2: the shift rule: slide the swerve up to the first object. If it touches another one, slide it further back until it clears that one too. ' ...
	'Each slide is calculated; nothing is searched or simulated.']}, ...
	3, secondsPerStep, @(a,s) fcn_INTERNAL_drawShift(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({['Panel 3: objects on the left count too. Four cars stand in the left lane, close to the center line. With one object the largest swerve allowed is always ' ...
	'the best; with several, smaller ones are tried as well.']}, ...
	3, secondsPerStep, @(a,s) fcn_INTERNAL_drawQueue(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: the swerve must not end in a trap: beyond its end, the road must be free for the distance to stop, here %.0f m at %.1f g. ' ...
	'A truck stands across the lane further on, so the car must swerve %.0f m earlier.'], sceneData.StopDistance, accelerationLimit, ...
	fromMiddle.WithTruck.BumperDistances - fromMiddle.Alone.BumperDistances)}, ...
	1, secondsPerStep + 3, @(a,s) fcn_INTERNAL_drawTrap(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: an odd shape is given as many boxes. A car standing at an angle: one box around it is simple, but asks for the swerve %.1f m earlier than ' ...
	'%d boxes that follow its shape.'], fromMiddle.ManyBoxes.LastStations - fromMiddle.OneBox.LastStations, numberOfBoxes)}, ...
	2, secondsPerStep, @(a,s) fcn_INTERNAL_drawBoxes(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: the parked car and the van on curves of %.0f m radius. As with one object, the last moment comes earlier on a curve. ' ...
	'From the middle of the lane, bumper to parked car: %.1f m straight, %.1f m on the left curve, %.1f m on the right curve.'], curveRadius, vanFromMiddle.BumperDistances)}, ...
	1, secondsPerStep + 1, @(a,s) fcn_INTERNAL_drawRoads(a, sceneData)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7: a road whose radius changes: it is straight, and bends to %.0f m radius within %.0f m, just before the parked car. The curvature changes during the ' ...
	'swerve, so the swerve is looked up at the mean over its length.'], curveRadius, curveFull - curveStarts), ...
	sprintf(['This is less exact, so 0.3 m is left free beside the car instead of 0.1 m. Simulated from %d places in the lane, the car never comes closer than %.0f cm.'], ...
	numel(storedResults.ChangingGaps), 100*min(storedResults.ChangingGaps))}, ...
	1, secondsPerStep + 4, @(a,s) fcn_INTERNAL_drawChanging(a, sceneData)); ...
	fcn_INTERNAL_makePanel({'Panel 8: Check: the car itself, simulated (st5dof), started at the last moment. Its turning body is drawn every 0.3 s.'}, ...
	3, secondsPerStep, @(a,s) fcn_INTERNAL_drawDrive(a, sceneData, s)); ...
	fcn_INTERNAL_makePanel({['Panel 9 (summary): does this work, generally? ' answer], ...
	sprintf('How early? In %d cases the last moment comes from an object, not from the room to stop: the same swerve could start %.1f m to %.1f m later before the car touches.', ...
	nnz(hasReserve), min(checks.Reserve(hasReserve)), max(checks.Reserve(hasReserve)))}, ...
	1, secondsPerStep + 5, @(a,s) fcn_INTERNAL_drawSummary(a, sceneData))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_severalObjects', StartPanel=startPanel);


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
% Everything that needs simulations: the table of swerves, and the random
% scenes with the simulated car
vehicle = fcn_VD_brushModelParameters(settings.vehicleParameters, Model="st5dof", FigNum=-1);
capability = fcn_VD_maneuverEnvelopesCapability(settings.vehicleParameters, settings.speed, FrictionCoefficient=fcn_VD_roadFrictionCoefficient("dry"), FigNum=-1);
table = fcn_VD_maneuverEnvelopesSwerveTable(capability, settings.vehicleParameters, AccelerationLimit=settings.accelerationLimit, FigNum=-1);
results.SwerveTable = table;

% Random scenes of 2 to 6 boxes, up to 1.7 m wide and 4.5 m long. The first
% stands in the right lane; the others anywhere on the road, from 10 m
% before it to 70 m after it. The same numbers each time (its own stream)
stream = RandStream('mt19937ar', 'Seed', 24);
checks = struct('Road', [], 'Nobjects', [], 'Gap', [], 'Reserve', []);
Nimpossible = 0;
roadCurvatures = [0 1 -1]/settings.curveRadius;
for ith_road = 1:3
	for ith_scene = 1:settings.scenesPerRoad
		Nobjects = randi(stream, [2 6]);
		nearStations = [0; -10 + 80*rand(stream, Nobjects-1, 1)];
		lengths = 0.1 + 4.4*rand(stream, Nobjects, 1);
		widths = 0.1 + 1.6*rand(stream, Nobjects, 1);
		middles = [-2.4 + 1.2*rand(stream); -4.2 + 6.5*rand(stream, Nobjects-1, 1)];
		boxes = [nearStations nearStations+lengths middles-widths/2 middles+widths/2];
		startPlaces = sort(-2.7 + 1.8*rand(stream, 3, 1));
		zone = fcn_VD_maneuverEnvelopesKeepOutZone(table, boxes, startPlaces, RoadCurvature=roadCurvatures(ith_road), FigNum=-1);
		noStop = fcn_VD_maneuverEnvelopesKeepOutZone(table, boxes, startPlaces, RoadCurvature=roadCurvatures(ith_road), LookAhead=0, FigNum=-1);
		for ith_place = find(zone.FlagNeedsSwerve)'
			lastStation = zone.LastStations(ith_place);
			if isnan(lastStation)
				Nimpossible = Nimpossible + 1;
				continue
			end
			body = fcn_INTERNAL_realCar(startPlaces(ith_place), [zone.Amplitudes(ith_place) zone.Periods(ith_place)], roadCurvatures(ith_road), table, vehicle);
			checks.Road(end+1) = ith_road;
			checks.Nobjects(end+1) = Nobjects;
			checks.Gap(end+1) = fcn_INTERNAL_closest(body, boxes - lastStation*[1 1 0 0], roadCurvatures(ith_road), table);

			% How much later could this swerve start? Only where the last
			% moment comes from an object, not from the room to stop
			reserve = NaN;
			if abs(noStop.LastStations(ith_place) - lastStation) < 1E-6
				for later = 0.1:0.1:20
					if fcn_INTERNAL_closest(body, boxes - (lastStation + later)*[1 1 0 0], roadCurvatures(ith_road), table) <= 0
						reserve = later - 0.1;
						break
					end
				end
			end
			checks.Reserve(end+1) = reserve;
		end
	end
end
% The parked car on the road whose radius changes, from 7 places in the lane
changingPlaces = linspace(-2.7, -1.4, 7)';
zone = fcn_VD_maneuverEnvelopesKeepOutZone(table, settings.parkedCar, changingPlaces, RoadCurvature=settings.changingRoad, FigNum=-1);
results.ChangingGaps = zeros(1, 7);
for ith_place = 1:7
	results.ChangingGaps(ith_place) = fcn_INTERNAL_driveWinding([zone.LastStations(ith_place) changingPlaces(ith_place)], ...
		[zone.Amplitudes(ith_place) zone.Periods(ith_place)], settings.changingRoad, settings.parkedCar, table, vehicle);
end
results.Checks = checks;
results.Nimpossible = Nimpossible;
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_acrossFront
function places = fcn_INTERNAL_acrossFront(objects, table, sideSpace)
% Places for the car's CG, across the whole front of the objects as grown by
% the car's size: from their right edge to their left edge. Objects that
% reach over the center line have no swerve to their left, and are left out
growth = table.HalfWidth + sideSpace;
canPass = objects(:,4) + growth < 0;
if ~any(canPass)
	error('script_demo_VD_severalObjects:nothingToPass', 'Every object reaches the center line: no swerve to the left passes them.');
end
places = linspace(min(objects(canPass,3)) - growth + 0.001, max(objects(canPass,4)) + growth - 0.001, 60)';
end % Ends fcn_INTERNAL_acrossFront

%% fcn_INTERNAL_cutIntoBoxes
function [boxes, oneBox] = fcn_INTERNAL_cutIntoBoxes(pose, carLength, carWidth, numberOfBoxes)
% A turned rectangle cut into slices across the road, each given as the
% box around it. pose = [station T heading] of its middle
corners = [1 1; 1 -1; -1 -1; -1 1].*[carLength carWidth]/2*[cos(pose(3)) sin(pose(3)); -sin(pose(3)) cos(pose(3))] + pose(1:2);
edges = linspace(min(corners(:,1)), max(corners(:,1)), numberOfBoxes + 1);

% The sides of the rectangle, as points close together, sorted into slices
along = linspace(0, 1, 2001)';
nextCorners = corners([2 3 4 1],:);
outline = zeros(0, 2);
for ith_side = 1:4
	outline = [outline; corners(ith_side,:) + along.*(nextCorners(ith_side,:) - corners(ith_side,:))]; %#ok<AGROW>
end
boxes = zeros(numberOfBoxes, 4);
for ith_box = 1:numberOfBoxes
	isHere = outline(:,1) >= edges(ith_box) - 0.003 & outline(:,1) <= edges(ith_box+1) + 0.003;
	boxes(ith_box,:) = [edges(ith_box) edges(ith_box+1) min(outline(isHere,2)) max(outline(isHere,2))];
end
oneBox = [min(corners(:,1)) max(corners(:,1)) min(corners(:,2)) max(corners(:,2))];
end % Ends fcn_INTERNAL_cutIntoBoxes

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

%% fcn_INTERNAL_closest
function gap = fcn_INTERNAL_closest(body, boxes, roadCurvature, table)
% How close the car's real, turning rectangle comes to any of the objects,
% m; 0 when it touches. Looks at points 5 cm apart along their edges
gap = Inf;
for ith_object = 1:size(boxes, 1)
	box = boxes(ith_object,:);
	along = linspace(box(1), box(2), 2 + ceil((box(2) - box(1))/0.05))';
	across = linspace(box(3), box(4), 2 + ceil((box(4) - box(3))/0.05))';
	[edgeX, edgeY] = fcn_INTERNAL_roadToMap([along; along; box(1) + 0*across; box(2) + 0*across], [box(3) + 0*along; box(4) + 0*along; across; across], roadCurvature);
	near = body(:,1) > min(edgeX) - 8 & body(:,1) < max(edgeX) + 8;
	X = body(near,1); Y = body(near,2); heading = body(near,3);
	ahead = cos(heading).*(edgeX' - X) + sin(heading).*(edgeY' - Y);
	left = -sin(heading).*(edgeX' - X) + cos(heading).*(edgeY' - Y);
	outsideAlong = max(max(ahead - table.CGToFrontBumper, -table.CGToRearBumper - ahead), 0);
	outsideAcross = max(abs(left) - table.HalfWidth, 0);
	gap = min([gap; reshape(hypot(outsideAlong, outsideAcross), [], 1)]);
end
end % Ends fcn_INTERNAL_closest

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

%% fcn_INTERNAL_drawSolid
function fcn_INTERNAL_drawSolid(axesHandle, box, curvature, nameText)
% A van or a truck: a filled box
fcn_INTERNAL_drawBox(axesHandle, box, curvature, true, [0.42 0.42 0.42], nameText);
end % Ends fcn_INTERNAL_drawSolid

%% fcn_INTERNAL_drawQueueCars
function fcn_INTERNAL_drawQueueCars(axesHandle, sceneData)
% The cars standing in the left lane
nameText = 'cars standing in the left lane';
for ith_car = 1:size(sceneData.Queue, 1)
	thisCar = sceneData.Queue(ith_car,:);
	fcn_INTERNAL_drawCar(axesHandle, sceneData, [thisCar(1) + sceneData.SwerveTable.CGToRearBumper, mean(thisCar(3:4)), 0], 0, [0.5 0.5 0.5], nameText);
	nameText = '';
end
end % Ends fcn_INTERNAL_drawQueueCars

%% fcn_INTERNAL_drawAngledCar
function fcn_INTERNAL_drawAngledCar(axesHandle, sceneData)
% The car standing at an angle, given by its middle
colors = fcn_INTERNAL_colors;
pose = sceneData.AngledCar;
toCG = (sceneData.SwerveTable.CGToRearBumper - sceneData.SwerveTable.CGToFrontBumper)/2;      % from the middle to the CG
fcn_INTERNAL_drawCar(axesHandle, sceneData, [pose(1) + toCG*cos(pose(3)), pose(2) + toCG*sin(pose(3)), pose(3)], 0, colors.Object, 'car at an angle');
end % Ends fcn_INTERNAL_drawAngledCar

%% fcn_INTERNAL_drawGrown
function fcn_INTERNAL_drawGrown(axesHandle, grownBoxes, curvature)
% The objects grown by the car's size, one entry in the legend
colors = fcn_INTERNAL_colors;
for ith_object = 1:size(grownBoxes, 1)
	before = numel(axesHandle.Children);
	fcn_INTERNAL_drawBox(axesHandle, grownBoxes(ith_object,:), curvature, false, colors.Grown, 'grown by the car''s size');
	if ith_object > 1
		set(axesHandle.Children(1:end-before), 'HandleVisibility', 'off');
	end
end
end % Ends fcn_INTERNAL_drawGrown

%% fcn_INTERNAL_drawZone
function fcn_INTERNAL_drawZone(axesHandle, zone)
% The keep-out zone, closed all around by a thin line, and the last-moment
% outline along its front. The zone reaches from the last moment, at each
% place across the road, to the far end of the last object there
colors = fcn_INTERNAL_colors;
stations = [zone.Spans(:,2); flipud(zone.Spans(:,3))];
transverse = [zone.Spans(:,1); flipud(zone.Spans(:,1))];
patch(axesHandle, 'XData', stations, 'YData', transverse, 'FaceColor', colors.Zone, 'FaceAlpha', 0.75, 'EdgeColor', colors.Outline, 'LineWidth', 1, ...
	'DisplayName', 'keep-out zone for the CG');
plot(axesHandle, zone.LastStations, zone.Transverse, '-', 'Color', colors.Outline, 'LineWidth', 3.5, 'DisplayName', 'last-moment outline: where swerves must start');
end % Ends fcn_INTERNAL_drawZone

%% fcn_INTERNAL_drawSwerve
function fcn_INTERNAL_drawSwerve(axesHandle, sceneData, zone, color, nameText)
% One swerve from the middle of the lane, with the car where it starts
fcn_INTERNAL_drawCar(axesHandle, sceneData, [zone.LastStations sceneData.Middle 0], 0, 0.5*color + 0.5, '');
plot(axesHandle, zone.SwerveStations, zone.SwerveTransverse, '-', 'Color', color, 'LineWidth', 2.5, 'DisplayName', nameText);
end % Ends fcn_INTERNAL_drawSwerve

%% fcn_INTERNAL_finish
function fcn_INTERNAL_finish(axesHandle)
fcn_INTERNAL_label(axesHandle, 'Station from the parked car [m]', 'Transverse T [m]');
legend(axesHandle);
end % Ends fcn_INTERNAL_finish

%% fcn_INTERNAL_drawGoal
function stepLines = fcn_INTERNAL_drawGoal(demoAxes, sceneData, stepIndex)
% Step 1: the scene. Step 2: the same with the car as a point
colors = fcn_INTERNAL_colors;
fcn_INTERNAL_equalView(demoAxes, [-52 18], 0);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-80 40], 0);
fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
fcn_INTERNAL_drawSolid(demoAxes, sceneData.Van, 0, 'van');
if stepIndex==1
	fcn_INTERNAL_drawCar(demoAxes, sceneData, [-40 sceneData.Middle 0], 0, colors.Template, 'moving car');
	stepLines = {};
else
	fcn_INTERNAL_drawCar(demoAxes, sceneData, [-40 sceneData.Middle 0], 0, 0.5*colors.Template + 0.5, '');
	fcn_INTERNAL_drawGrown(demoAxes, sceneData.FromMiddle.WithVan.GrownBox, 0);
	fcn_INTERNAL_drawPoint(demoAxes, -40, sceneData.Middle, 'the car as a point, its CG');
	stepLines = {'As before, the car is shrunk to a point, its CG, and every object is grown by the car''s size. The point must stay out of all the brown boxes.'};
end
fcn_INTERNAL_finish(demoAxes);
end % Ends fcn_INTERNAL_drawGoal

%% fcn_INTERNAL_drawShift
function stepLines = fcn_INTERNAL_drawShift(demoAxes, sceneData, stepIndex)
% Step 1: the first object's last swerve. Step 2: slid back. Step 3: outline
colors = fcn_INTERNAL_colors;
alone = sceneData.FromMiddle.Alone;
both = sceneData.FromMiddle.WithVan;
fcn_INTERNAL_equalView(demoAxes, [-52 18], 0);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-80 40], 0);
if stepIndex==3
	fcn_INTERNAL_drawZone(demoAxes, sceneData.Outline.WithVan);
end
fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
fcn_INTERNAL_drawSolid(demoAxes, sceneData.Van, 0, 'van');
fcn_INTERNAL_drawGrown(demoAxes, both.GrownBox, 0);
switch stepIndex
	case 1
		fcn_INTERNAL_drawSwerve(demoAxes, sceneData, alone, colors.Hard, 'last swerve for the parked car alone');
		inVan = alone.SwerveStations > both.GrownBox(2,1) & alone.SwerveStations < both.GrownBox(2,2) & alone.SwerveTransverse < both.GrownBox(2,4);
		plot(demoAxes, alone.SwerveStations(inVan), alone.SwerveTransverse(inVan), '-', 'Color', colors.Outline, 'LineWidth', 6, 'DisplayName', 'touches the van');
		stepLines = {sprintf('Step 1: started %.1f m before the parked car (front bumper), the swerve just clears it, but then touches the van.', alone.BumperDistances)};
	case 2
		plot(demoAxes, alone.SwerveStations, alone.SwerveTransverse, '-', 'Color', colors.Hard, 'LineWidth', 1.5, 'DisplayName', 'last swerve for the parked car alone');
		fcn_INTERNAL_drawSwerve(demoAxes, sceneData, both, colors.Result, 'started earlier, clears both');
		plot(demoAxes, both.GrownBox(2,1), both.GrownBox(2,4), 'o', 'Color', [0.55 0 0.6], 'LineWidth', 2.5, 'MarkerSize', 13, 'DisplayName', 'the corner that decides');
		stepLines = {sprintf('Step 2: started %.1f m before the parked car, it clears both. Now the van''s corner decides.', both.BumperDistances)};
	otherwise
		outline = sceneData.Outline.WithVan;
		shown = round(linspace(6, numel(outline.Transverse) - 6, 5));
		sampleHandles = plot(demoAxes, outline.SwerveStations(:,shown), outline.SwerveTransverse(:,shown), '-', 'Color', colors.Result, 'LineWidth', 1.5, 'DisplayName', 'swerves that start on it');
		set(sampleHandles(2:end), 'HandleVisibility', 'off');
		plot(demoAxes, outline.LastStations(shown), outline.Transverse(shown), 'o', 'Color', colors.Outline, 'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'MarkerSize', 6, 'HandleVisibility', 'off');
		stepLines = {['Step 3: the same from every place across both objects. The thick red line is not a path: it joins the last places to start. ' ...
			'Every swerve that starts on it (green) clears both. A CG inside the shaded zone can no longer swerve past.']};
end
fcn_INTERNAL_finish(demoAxes);
end % Ends fcn_INTERNAL_drawShift

%% fcn_INTERNAL_drawQueue
function stepLines = fcn_INTERNAL_drawQueue(demoAxes, sceneData, stepIndex)
% Step 1: the largest swerve touches the queue. Step 2: a smaller one fits.
% Step 3: the outline
colors = fcn_INTERNAL_colors;
alone = sceneData.FromMiddle.Alone;
both = sceneData.FromMiddle.WithQueue;
fcn_INTERNAL_equalView(demoAxes, [-52 18], 0);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-80 40], 0);
if stepIndex==3
	fcn_INTERNAL_drawZone(demoAxes, sceneData.Outline.WithQueue);
end
fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
fcn_INTERNAL_drawQueueCars(demoAxes, sceneData);
if stepIndex < 3
	fcn_INTERNAL_drawGrown(demoAxes, both.GrownBox, 0);
end
switch stepIndex
	case 1
		fcn_INTERNAL_drawSwerve(demoAxes, sceneData, alone, colors.Hard, 'last swerve for the parked car alone');
		inQueue = alone.SwerveStations < max(both.GrownBox(2:end,2)) & alone.SwerveTransverse > both.GrownBox(2,3);
		plot(demoAxes, alone.SwerveStations(inQueue), alone.SwerveTransverse(inQueue), '-', 'Color', colors.Outline, 'LineWidth', 6, 'DisplayName', 'touches the queue');
		stepLines = {sprintf('Step 1: the best swerve for the parked car alone (%.1f m before it) goes to the center line, and touches the queue.', alone.BumperDistances)};
	case 2
		plot(demoAxes, alone.SwerveStations, alone.SwerveTransverse, '-', 'Color', colors.Hard, 'LineWidth', 1.5, 'DisplayName', 'last swerve for the parked car alone');
		fcn_INTERNAL_drawSwerve(demoAxes, sceneData, both, colors.Result, 'smaller, fits between');
		stepLines = {sprintf('Step 2: a smaller swerve fits between the queue and the parked car. It moves over more slowly, so it must start earlier: %.1f m.', both.BumperDistances)};
	otherwise
		plot(demoAxes, sceneData.Outline.Alone.LastStations, sceneData.Outline.Alone.Transverse, '-', 'Color', colors.Hard, 'LineWidth', 1.5, 'DisplayName', 'the parked car alone');
		later = sceneData.Outline.Alone.LastStations - sceneData.Outline.WithQueue.LastStations;
		marks = [both.LastStations alone.LastStations];
		plot(demoAxes, marks, sceneData.Middle*[1 1], 'o', 'Color', 'k', 'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'MarkerSize', 6, 'HandleVisibility', 'off');
		plot(demoAxes, [marks; marks], [-2.3 -6; -2.3 -6]', '-', 'Color', 'k', 'LineWidth', 1, 'HandleVisibility', 'off');
		text(demoAxes, mean(marks), -6.2, sprintf('%.1f m', diff(marks)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 9);
		stepLines = {sprintf('Step 3: the outline. Looking at each object by itself would miss this: %.1f m too late in the middle of the lane, up to %.1f m elsewhere.', diff(marks), max(later))};
end
fcn_INTERNAL_finish(demoAxes);
end % Ends fcn_INTERNAL_drawQueue

%% fcn_INTERNAL_drawTrap
function stepLines = fcn_INTERNAL_drawTrap(demoAxes, sceneData)
% Top: the last swerve for the parked car alone cannot stop for the truck.
% Bottom: the one that can
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 1);
zones = [sceneData.FromMiddle.Alone sceneData.FromMiddle.WithTruck];
swerveColors = [colors.Hard; colors.Result];
grownTruck = sceneData.FromMiddle.WithTruck.GrownBox(2,:);
for ith_tile = 1:2
	zone = zones(ith_tile);
	fcn_INTERNAL_equalView(tiles(ith_tile), [-62 76], 0);
	fcn_INTERNAL_drawRoad(tiles(ith_tile), sceneData, [-90 100], 0);
	fcn_INTERNAL_drawParkedCar(tiles(ith_tile), sceneData, 0);
	fcn_INTERNAL_drawSolid(tiles(ith_tile), sceneData.Truck, 0, 'truck');
	fcn_INTERNAL_drawGrown(tiles(ith_tile), sceneData.FromMiddle.WithTruck.GrownBox, 0);
	fcn_INTERNAL_drawCar(tiles(ith_tile), sceneData, [zone.LastStations sceneData.Middle 0], 0, 0.5*swerveColors(ith_tile,:) + 0.5, '');
	plot(tiles(ith_tile), zone.SwerveStations(1:sceneData.SwerveEnd), zone.SwerveTransverse(1:sceneData.SwerveEnd), '-', 'Color', swerveColors(ith_tile,:), 'LineWidth', 2.5);
	swerveEnd = [zone.SwerveStations(sceneData.SwerveEnd) zone.SwerveTransverse(sceneData.SwerveEnd)];
	plot(tiles(ith_tile), swerveEnd(1) + [0 sceneData.StopDistance], swerveEnd(2)*[1 1], '-', 'Color', swerveColors(ith_tile,:), 'LineWidth', 1.2);
	fcn_INTERNAL_drawMeasure(tiles(ith_tile), [swerveEnd(1) 1.9], [swerveEnd(1) + sceneData.StopDistance 1.9], sprintf('%.0f m to stop', sceneData.StopDistance));
	if ith_tile==1
		titleText = sprintf('Started %.1f m before the parked car: clears it, but cannot stop before the truck (%.0f m left)', zone.BumperDistances, grownTruck(1) - swerveEnd(1));
	else
		titleText = sprintf('Started %.1f m before the parked car: clears it, and can still stop before the truck', zone.BumperDistances);
	end
	fcn_INTERNAL_label(tiles(ith_tile), 'Station from the parked car [m]', 'T [m]', titleText);
end
end % Ends fcn_INTERNAL_drawTrap

%% fcn_INTERNAL_drawBoxes
function stepLines = fcn_INTERNAL_drawBoxes(demoAxes, sceneData, stepIndex)
% Step 1: one box. Step 2: many
colors = fcn_INTERNAL_colors;
fcn_INTERNAL_equalView(demoAxes, [-64 18], 0);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-80 40], 0);
if stepIndex==1
	boxes = sceneData.AngledOneBox;
	fcn_INTERNAL_drawZone(demoAxes, sceneData.Outline.OneBox);
	stepLines = {sprintf('One box: from the middle of the lane, the last moment is at station %.1f m.', sceneData.FromMiddle.OneBox.LastStations)};
else
	boxes = sceneData.AngledBoxes;
	fcn_INTERNAL_drawZone(demoAxes, sceneData.Outline.ManyBoxes);
	plot(demoAxes, sceneData.Outline.OneBox.LastStations, sceneData.Outline.OneBox.Transverse, '-', 'Color', colors.Hard, 'LineWidth', 1.5, 'DisplayName', 'with one box');
	stepLines = {sprintf('%d boxes: at station %.1f m.', size(boxes, 1), sceneData.FromMiddle.ManyBoxes.LastStations)};
end
fcn_INTERNAL_drawAngledCar(demoAxes, sceneData);
for ith_box = 1:size(boxes, 1)
	fcn_INTERNAL_drawBox(demoAxes, boxes(ith_box,:), 0, false, colors.Grown, '');
	set(demoAxes.Children(1), 'HandleVisibility', 'off');
end
plot(demoAxes, NaN, NaN, '-', 'Color', colors.Grown, 'LineWidth', 1.5, 'DisplayName', 'boxes given (not grown)');
fcn_INTERNAL_label(demoAxes, 'Station [m]', 'Transverse T [m]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawBoxes

%% fcn_INTERNAL_drawRoads
function stepLines = fcn_INTERNAL_drawRoads(demoAxes, sceneData)
% The outlines on three roads, in station-transverse coordinates
stepLines = {};
colors = fcn_INTERNAL_colors;
fcn_INTERNAL_equalView(demoAxes, [-76 18], 0);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-100 40], 0);
fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
fcn_INTERNAL_drawSolid(demoAxes, sceneData.Van, 0, 'van');
names = {'straight road', sprintf('left curve, %.0f m radius', sceneData.CurveRadius), sprintf('right curve, %.0f m radius', sceneData.CurveRadius)};
for ith_road = 1:3
	zone = sceneData.VanOnRoads(ith_road);
	plot(demoAxes, zone.LastStations, zone.Transverse, '-', 'Color', colors.Roads(ith_road,:), 'LineWidth', 3, 'DisplayName', names{ith_road});
end
fcn_INTERNAL_finish(demoAxes);
end % Ends fcn_INTERNAL_drawRoads

%% fcn_INTERNAL_drawChanging
function stepLines = fcn_INTERNAL_drawChanging(demoAxes, sceneData)
% Top: the road's curvature, and its mean over one swerve. Bottom: the
% outline, between those of a straight road and of the full curve
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 1);
viewLimits = [-64 18];
road = sceneData.ChangingRoad;
zone = sceneData.ChangingFromMiddle;
swerveSpan = zone.LastStations + [0 sceneData.SwerveTable.Speed*zone.Periods];
highest = 1.25*max(road(:,2));
patch(tiles(1), swerveSpan([1 2 2 1]), [0 0 highest highest], [0.80 0.92 0.80], 'EdgeColor', 'none');
plot(tiles(1), [viewLimits(1); road(:,1); viewLimits(2)], [road(1,2); road(:,2); road(end,2)], '-', 'Color', 'k', 'LineWidth', 2.5);
plot(tiles(1), swerveSpan, zone.UsedCurvatures*[1 1], '-', 'Color', colors.Result, 'LineWidth', 3);
text(tiles(1), viewLimits(1) + 1, 0.17*highest, 'straight');
text(tiles(1), viewLimits(2) - 1, 0.70*highest, sprintf('%.0f m radius', sceneData.CurveRadius), 'HorizontalAlignment', 'right');
text(tiles(1), swerveSpan(1) + 0.5, 0.97*highest, sprintf('mean over the swerve: %.0f m radius', 1/zone.UsedCurvatures), 'Color', colors.Result, 'VerticalAlignment', 'top');
set(tiles(1), 'XLim', viewLimits, 'YLim', [0 highest]);
fcn_INTERNAL_label(tiles(1), '', 'Curvature [1/m]', 'The road''s curvature; shaded: the swerve from the middle of the lane');

fcn_INTERNAL_equalView(tiles(2), viewLimits, -1);
fcn_INTERNAL_drawRoad(tiles(2), sceneData, [-100 40], 0);
fcn_INTERNAL_drawParkedCar(tiles(2), sceneData, 0);
lineColors = [colors.Roads(1,:); colors.Outline; colors.Roads(2,:)];
lineWidths = [2 3.5 2];
handles = gobjects(1, 3);
for ith_zone = 1:3
	handles(ith_zone) = plot(tiles(2), sceneData.ChangingZones(ith_zone).LastStations, sceneData.ChangingZones(ith_zone).Transverse, '-', ...
		'Color', lineColors(ith_zone,:), 'LineWidth', lineWidths(ith_zone));
end
legend(tiles(2), handles, {'straight road', 'this road', 'full curve'}, 'Location', 'northeast', 'Orientation', 'horizontal', 'FontSize', 8);
fcn_INTERNAL_label(tiles(2), 'Station from the parked car [m]', 'T [m]', 'The last-moment outline lies between those of the two roads');
end % Ends fcn_INTERNAL_drawChanging

%% fcn_INTERNAL_drawDrive
function stepLines = fcn_INTERNAL_drawDrive(demoAxes, sceneData, stepIndex)
% The simulated car's body along its way, in three scenes
colors = fcn_INTERNAL_colors;
body = sceneData.Drives{stepIndex};
fcn_INTERNAL_equalView(demoAxes, [-30 26], 0);
fcn_INTERNAL_drawRoad(demoAxes, sceneData, [-60 50], 0);
switch stepIndex
	case 1
		fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
		fcn_INTERNAL_drawSolid(demoAxes, sceneData.Van, 0, 'van');
		sceneText = 'The parked car and the van';
	case 2
		fcn_INTERNAL_drawParkedCar(demoAxes, sceneData, 0);
		fcn_INTERNAL_drawQueueCars(demoAxes, sceneData);
		sceneText = 'The parked car and the queue';
	otherwise
		fcn_INTERNAL_drawAngledCar(demoAxes, sceneData);
		sceneText = 'The car at an angle';
end
table = sceneData.SwerveTable;
corners = [table.CGToFrontBumper table.HalfWidth; table.CGToFrontBumper -table.HalfWidth; -table.CGToRearBumper -table.HalfWidth; -table.CGToRearBumper table.HalfWidth];
for ith_row = 1:15:size(body, 1)
	heading = body(ith_row,3);
	here = corners*[cos(heading) sin(heading); -sin(heading) cos(heading)] + body(ith_row,1:2);
	fill(demoAxes, here(:,1), here(:,2), colors.Template, 'FaceAlpha', 0.12, 'EdgeColor', colors.Template, 'LineWidth', 1, 'HandleVisibility', 'off');
end
plot(demoAxes, NaN, NaN, '-', 'Color', colors.Template, 'LineWidth', 1.5, 'DisplayName', 'simulated car');
plot(demoAxes, body(:,1), body(:,2), '-', 'Color', colors.Result, 'LineWidth', 2, 'DisplayName', 'its CG');
stepLines = {sprintf('%s: it passes with %.0f cm to spare.', sceneText, 100*sceneData.DriveGaps(stepIndex))};
fcn_INTERNAL_label(demoAxes, 'Station [m]', 'Transverse T [m]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawDrive

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, sceneData)
% Left: how close the simulated car comes. Right: how much later the same
% swerve could have started
stepLines = {};
colors = fcn_INTERNAL_colors;
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
checks = sceneData.Checks;
names = {'straight', 'left curve', 'right curve'};
quantities = {100*min(checks.Gap, 1), checks.Reserve};
for ith_tile = 1:2
	for ith_road = 1:3
		isHere = checks.Road==ith_road & ~isnan(quantities{ith_tile});
		spread = 0.7*(mod((1:nnz(isHere))*0.618, 1) - 0.5);        % so the circles do not hide each other
		plot(tiles(ith_tile), ith_road + spread, quantities{ith_tile}(isHere), 'o', 'Color', colors.Roads(ith_road,:), 'LineWidth', 1.2, 'MarkerSize', 5);
	end
	plot(tiles(ith_tile), [0 4], [0 0], '-', 'Color', colors.Outline, 'LineWidth', 2.5);
	set(tiles(ith_tile), 'XLim', [0.4 3.6], 'XTick', 1:3, 'XTickLabel', names);
end
ylim(tiles(1), [-8 105]);
ylim(tiles(2), [-0.08 1.05]*max(checks.Reserve));
text(tiles(1), 0.5, -4, 'touches', 'Color', colors.Outline, 'FontSize', 9);
fcn_INTERNAL_label(tiles(1), '', 'Closest to any object [cm] (over 1 m: at 100 cm)', 'Started at the last moment: does it touch?');
fcn_INTERNAL_label(tiles(2), '', 'The same swerve could start later by [m]', 'How early is the last moment?');
end % Ends fcn_INTERNAL_drawSummary

