%% script_demo_VD_osmRouteDrive
% Demo: from a map to a drive. Take OpenStreetMap data of the Penn State
% campus, find the road route from the Reber Building to the Berkey
% Creamery, and drive it with the dt7dof model as fast as the tires allow
% (a simulation only: the posted limit is 15 mph, and the plots show it).
%
%   1. Read the map and find the two places
%   2. Find the shortest route a car may drive, and its speed limits
%   3. Turn the route into a reference path in meters
%   4. Plan the speed: the tires' friction circle and the engine's power
%   5. Drive it: steering by look-ahead, speed by following the plan
%   6. Play the drive, three ways at once: along the whole route, under a
%      camera that follows the car, and as speed against distance; first
%      red (slow) to green (fast), then blue to white
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs: GPSClass, PlotRoad, PlotTire, and puts its
% folders on the path), then either choose this demo from its menu, or
% type:
%       script_demo_VD_osmRouteDrive
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_VD_osmRouteDrive
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
%
% The drive is drawn live, one moment per step, by fcn_VD_plotDriveOnMap
% in the navigator's own figure (its option Axes): the two maps and the
% speed panel are made once, then only the car moves, so the map pictures
% are fetched once per view, not at every step. The map pictures need the
% internet; without it the drive is drawn on a blank background.
%
% Explained in Documents/Documentation_VD_DemoExplanation_osmRouteDrive.md.
% Map data (c) OpenStreetMap contributors, Open Database License (ODbL):
% see Data/OSM_PennStateUniversityPark/LICENSE.txt.
% Units: speeds in mph, as on the road signs, distances in m, and times in s.
%
% This script was written on 2026_12_11 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_osmRouteDrive
%   % * First write (W096), from the scratch prototypes claudeRun_osm_route,
%   %   claudeRun_osm_drive and claudeRun_osm_driveViews
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_osmRouteDrive
%   % * The drive is now played live, in one window with three linked views,
%   %   in both color schemes; every window has a name and stays where the
%   %   user put it when the demo is run again (W105, B014)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_osmRouteDrive
%   % * Its windows are figures 8001 to 8003, so it never draws into the
%   %   demo menu's window (MF12); the toy car's front wheels are drawn at
%   %   4x their angle, so they can be seen to turn (MF13) (W128)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W110, D190): one figure of panels
%   % played by fcn_VD_demoPanels, instead of three windows: the goal, the
%   % route, its speed limits, the speed plan, the drive's speed, then the
%   % drive itself, once in each color scheme, one step per half second of
%   % driving, drawn live by fcn_VD_plotDriveOnMap in the navigator's
%   % figure (its new option Axes; not from GIF frames, which once took
%   % MATLAB past 12 GB, L025), with marks at the top speed and the most
%   % steering; then a summary. Its figure is the navigator's, never the
%   % demo menu's (MF12); the front wheels are still drawn at 4x (MF13).
%   % The results are told in the panels, not printed. The route panels
%   % (1 to 3) are drawn on a street map (Sean, T006, 11:27 PM: "the maps
%   % are missing"; they were drawn in meters at first); the speed plan
%   % panels are speed against distance.

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The slow part is computed once and kept in
%   % Data/demoData_osmRouteDrive.mat, so the demo opens at once (Sean, 2026-12-23
%   % 5:27 AM); a changed setting or vehicle computes it again

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, the axes' units of panels 4 and 5 in
%   % square brackets, and the summary names the panels

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (none)


%% Settings for this demo (EDIT HERE)
osmFile = fullfile('Data','OSM_PennStateUniversityPark','OSM_PennStateUniversityPark_2026_12_11.osm');
startName = "Reber Building";
endName = "Berkey Creamery";
frictionCoefficient = 0.75;     % dry road
frictionUse = 0.85;             % share of the grip the plan may use
lookAheadDistance = 15;         % m, the best of a 12-run sweep of look-ahead and gain (W096)
steeringGain = 0.08;            % rad of steering per m of look-ahead error
deltaT = 0.01;                  % s
playSpeed = 3;                  % the drive plays this many times faster than real time
frameStep = 0.5;                % s of driving between the drive's steps
colorSchemes = ["redgreen" "blue"];   % played in this order
secondsPerStep = 5;             % how long each still panel shows while playing
steeringDrawGain = 4;           % the toy car's front wheels drawn at 4x their angle, so they can be seen to turn (MF13)
% A folder to write the animations to as GIF files, one per color scheme,
% or '' for none (about 2 minutes more). Set it before running this script
% to change it.
if ~exist('gifFolder', 'var')
	gifFolder = '';
end
metersPerSecondPerMph = 0.44704;

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_osmRead','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: from a map to a drive across campus, as fast as the tires allow', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
% The map file's size and a sum over its bytes: another map computes again
mapBytes = double(char(fileread(osmFile)));
mapFingerprint = [numel(mapBytes) sum(mapBytes.*mod(1:numel(mapBytes), 65521))];
clear mapBytes
% The slow part is done once and kept in Data/demoData_osmRouteDrive.mat, so the
% demo opens at once (fcn_VD_demoStoredResults). It is done again when a
% setting or the vehicle changes, or after typing demoRecompute = true
% before running this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_osmRouteDrive.mat');
resultSettings = struct('osmFile', osmFile, 'mapFingerprint', mapFingerprint, 'startName', startName, 'endName', endName, ...
	'frictionCoefficient', frictionCoefficient, 'frictionUse', frictionUse, 'lookAheadDistance', lookAheadDistance, ...
	'steeringGain', steeringGain, 'deltaT', deltaT, 'vehicleParameters', vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 10 s");
startName = storedResults.startName;
endName = storedResults.endName;
placesShown = storedResults.placesShown;
route = storedResults.route;
referencePath = storedResults.referencePath;
speedLimits = storedResults.speedLimits;
referenceLLA = storedResults.referenceLLA;
speedPlan = storedResults.speedPlan;
drive = storedResults.drive;
timeHistory = storedResults.timeHistory;
runResults = storedResults.runResults;
postedLimitTime = storedResults.postedLimitTime;
driveStation = storedResults.driveStation;
pathOffset = storedResults.pathOffset;
results = runResults;   % how the run ended

% The drive's steps: one per frameStep of driving, the end included
frameTimes = (timeHistory(1):frameStep:timeHistory(end))';
if frameTimes(end) < timeHistory(end)
	frameTimes(end+1) = timeHistory(end);
end

% Moments worth jumping to in the drive: the top speed, and the most steering
[topSpeed, topSpeedRow] = max(drive.U);
[mostSteering, mostSteeringRow] = max(abs(drive.SteeringAngles));
[~, topSpeedStep] = min(abs(frameTimes - timeHistory(topSpeedRow)));
[~, mostSteeringStep] = min(abs(frameTimes - timeHistory(mostSteeringRow)));
driveMarks = unique([topSpeedStep mostSteeringStep]);

% The same animations as files, if a folder was named
if ~isempty(gifFolder)
	for thisScheme = colorSchemes
		fprintf(1, 'Writing the %s animation to %s (about 1 minute)...\n', thisScheme, gifFolder);
		fcn_VD_plotDriveOnMap(drive, referenceLLA, View="all", ColorScheme=thisScheme, FrameStep=1, TileWait=0.2, ...
			SpeedPlan=speedPlan, SpeedLimits=speedLimits, VehicleParameters=vehicleParameters, RouteLatLon=route.LatLon, ...
			Places=placesShown, SteeringDrawGain=steeringDrawGain, ...
			GifFile=fullfile(gifFolder, "osmRouteDrive_" + thisScheme + ".gif"));
	end
end

% What the drawing functions need, in one structure
referenceLatLon = fcn_GPS_enu2lla([referencePath zeros(size(referencePath,1),1)], [referenceLLA(1:2) 0]);
sceneData.ReferenceLatLon = referenceLatLon(:,1:2);   % the reference path's points on the map
sceneData.ReferencePath = referencePath;
sceneData.SpeedLimits = speedLimits;
sceneData.StartXY = speedPlan.Path(1,:);
sceneData.EndXY = speedPlan.Path(end,:);
sceneData.StartName = startName;
sceneData.EndName = endName;
sceneData.SpeedPlan = speedPlan;
sceneData.Drive = drive;
sceneData.DriveStation = driveStation;
sceneData.ReferenceLLA = referenceLLA;
sceneData.RouteLatLon = route.LatLon;
sceneData.Places = placesShown;
sceneData.VehicleParameters = vehicleParameters;
sceneData.SteeringDrawGain = steeringDrawGain;
sceneData.FrameTimes = frameTimes;
sceneData.Credit = ['Map data ' char(169) ' OpenStreetMap contributors (ODbL)'];
sceneData.MphPerMps = 1/metersPerSecondPerMph;

%% The panels: one per step of the story
% Each panel's drawing function draws its scene from scratch (the drive's
% maps are kept between its steps by fcn_VD_plotDriveOnMap), so any panel,
% at any step, can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
drawDrive = @(scheme) @(demoAxes, stepIndex) fcn_INTERNAL_drawDrive(demoAxes, sceneData, scheme, stepIndex);
mphPerMps = sceneData.MphPerMps;
numFrames = numel(frameTimes);
secondsPerFrame = frameStep/playSpeed;
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 1 (goal): can an ordinary map give a vehicle a path to follow, from the %s to the %s, ' ...
	'and how fast could the 7-degree-of-freedom model (dt7dof) drive it? A simulation only: the posted limit is 15 mph, ' ...
	'and the plots show it.'], startName, endName)}, ...
	1, secondsPerStep, drawStage(1), []); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: the shortest route a car may drive (one-way streets and roads closed to cars respected): ' ...
	'%.0f m, %s. A building''s middle is not on a road, so each end moves to the nearest road point: %.0f m from the start, ' ...
	'%.0f m from the end. Turned into meters, east and north, it is the reference path the car will follow.'], ...
	route.Length, route.RoadSummary, route.StartGap, route.EndGap)}, ...
	1, secondsPerStep, drawStage(1), []); ...
	fcn_INTERNAL_makePanel({fcn_INTERNAL_limitsLine(speedLimits*mphPerMps)}, ...
	1, secondsPerStep, drawStage(2), []); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: the fastest speed plan the tires allow (%.0f%% of a %.2f grip). It touches the cornering ' ...
	'limit (gray) only in the curves, and brakes before them: grip used for cornering is not left for braking. ' ...
	'Its climbs flatten where the engine''s power, not the tires, is the limit. It takes %.1f s, top %.0f mph.'], ...
	100*frictionUse, frictionCoefficient, speedPlan.PlanTime, max(speedPlan.Speed)*mphPerMps)}, ...
	1, secondsPerStep, drawStage(3), []); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: dt7dof drives it, steering by look-ahead (%g m, %.2f rad/m), speed by following the plan: ' ...
	'%.1f s, to a full stop, top %.0f mph, a little under the plan (the speed controller looks 1 s ahead and takes the lowest ' ...
	'planned speed it sees). It stays within %.1f m of the path. At the posted limits it would take %.0f s.'], ...
	lookAheadDistance, steeringGain, timeHistory(end), topSpeed*mphPerMps, max(pathOffset), postedLimitTime)}, ...
	1, secondsPerStep, drawStage(4), []); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: the drive, three ways at once, %gx real time: the whole route (left), a camera that follows ' ...
	'the car over a satellite picture (right; the car to scale, its front wheels drawn at %gx their angle), and speed against ' ...
	'distance (below), red (slow) to green (fast). Blue ticks on the bar: the top speed, and the most steering, ' ...
	'%.3f rad (%.1f deg) at %.0f s.'], playSpeed, steeringDrawGain, mostSteering, mostSteering*180/pi, timeHistory(mostSteeringRow))}, ...
	numFrames, secondsPerFrame, drawDrive(colorSchemes(1)), driveMarks); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7: the same drive in one blue hue, dark (slow) to light (fast), for readers who cannot tell red ' ...
	'from green (the colorbar and the speed panel give the numbers too), %gx real time. Under the camera the car can look off ' ...
	'the road''s center: the map''s line and the satellite picture do not line up exactly.'], playSpeed)}, ...
	numFrames, secondsPerFrame, drawDrive(colorSchemes(end)), driveMarks); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 8 (summary): an ordinary map is enough to give a vehicle model a path (panel 2) and its speed limits (panel 3); dt7dof ' ...
	'drives the %.0f m route in %.1f s, against %.0f s at the posted limits (panel 5). Once the path has curves, how fast it can be driven is ' ...
	'decided by the tires in the curves, and by the braking before them (panel 4).'], route.Length, timeHistory(end), postedLimitTime)}, ...
	1, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawDrive(demoAxes, sceneData, colorSchemes(end), numFrames), [])];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_osmRouteDrive', StartPanel=startPanel);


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
% Steps 1 to 5: from the map to the drive
osmFile = settings.osmFile;
startName = settings.startName;
endName = settings.endName;
frictionCoefficient = settings.frictionCoefficient;
frictionUse = settings.frictionUse;
lookAheadDistance = settings.lookAheadDistance;
steeringGain = settings.steeringGain;
deltaT = settings.deltaT;
vehicleParameters = settings.vehicleParameters;

% 1. Read the map and find the two places
osmData = fcn_VD_osmRead(osmFile);
[startLatLon, startName, startPlace] = fcn_VD_osmFindPlace(osmData, startName);
[endLatLon, endName, endPlace] = fcn_VD_osmFindPlace(osmData, endName);

% 2. The shortest drivable route, and its speed limits
roadNetwork = fcn_VD_osmRoadGraph(osmData);
route = fcn_VD_osmRoute(osmData, roadNetwork, startLatLon, endLatLon, FigNum=-1);

% 3. The route as a reference path in meters, with its speed limits
[referencePath, speedLimits, referenceLLA] = fcn_VD_osmRouteToPath(route);

% 4. The fastest speed plan the tires allow
speedPlan = fcn_VD_planSpeedFrictionLimited(referencePath, vehicleParameters, ...
	FrictionCoefficient=frictionCoefficient, FrictionUse=frictionUse, FigNum=-1);

% 5. Drive it with dt7dof
steeringController = struct('Type', 'lookAheadP', 'ReferencePath', speedPlan.Path, 'Parameters', ...
	struct('LookAheadDistance', lookAheadDistance, 'ProportionalGain', steeringGain, 'MaxSteeringAngle', 30*pi/180));
torqueController = struct('Function', @fcn_VD_controllerDriverSpeedPlan, 'InitialStates', 1, ...
	'Parameters', fcn_VD_controllerDriverSpeedPlan("defaults", vehicleParameters, speedPlan));
startHeading = atan2(speedPlan.Path(6,2)-speedPlan.Path(1,2), speedPlan.Path(6,1)-speedPlan.Path(1,1));
endTime = ceil(1.3*speedPlan.PlanTime + 15);   % room to spare; the run ends when the car stops
[states, timeHistory, inputsUsed, results] = fcn_VD_dt7dofRK4([speedPlan.Speed(1) 0 0 speedPlan.Path(1,:) startHeading], ...
	deltaT, [0 endTime], [0 0 0; endTime 0 0], vehicleParameters, FrictionCoefficient=frictionCoefficient, StopSpeed=0.3, ...
	SteeringController=steeringController, TorqueController=torqueController, FigNum=-1);
drive = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
drive.Time = timeHistory;
drive.SteeringAngles = inputsUsed(:,1);
postedLimitTime = sum(diff(speedPlan.Station)./speedLimits(1:end-1), 'omitnan');

% Where the car was along the plan's path, and how far off it
[driveStation, pathOffset] = fcn_INTERNAL_stationAlong(speedPlan.Path, speedPlan.Station, [drive.X(:) drive.Y(:)]);
placesShown = osmData.Places([startPlace endPlace]);
results = struct('EndReason', results.EndReason);   % all the demo and its test need of them
runResults = results;

% What the panels need
results = struct;
results.startName = startName;
results.endName = endName;
results.placesShown = osmData.Places([startPlace endPlace]);
results.route = route;
results.referencePath = referencePath;
results.speedLimits = speedLimits;
results.referenceLLA = referenceLLA;
results.speedPlan = speedPlan;
results.drive = drive;
results.timeHistory = timeHistory;
results.runResults = runResults;
results.postedLimitTime = postedLimitTime;
results.driveStation = driveStation;
results.pathOffset = pathOffset;
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction, markSteps)
% One panel, with the fields fcn_VD_demoPanels reads; markSteps are the
% steps worth jumping to ([] for none), shown as blue ticks on the bar
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
panel.Marks = markSteps;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_limitsLine
function lineText = fcn_INTERNAL_limitsLine(limitsMph)
% The narration of the speed-limit panel, from the limits themselves: a
% route with one limit all the way says so, since its colors cannot
limitsMph = round(limitsMph(~isnan(limitsMph)));
uniqueLimits = unique(limitsMph);
if isempty(uniqueLimits)
	lineText = 'Panel 3: the map gives no speed limit along this route.';
elseif isscalar(uniqueLimits)
	lineText = sprintf(['Panel 3: the route colored by the speed limits written in the map itself: %.0f mph all the way, ' ...
		'so it has one color.'], uniqueLimits);
else
	lineText = sprintf('Panel 3: the route colored by the speed limits written in the map itself: from %.0f mph to %.0f mph.', ...
		min(uniqueLimits), max(uniqueLimits));
end
end % Ends fcn_INTERNAL_limitsLine

%% fcn_INTERNAL_stationAlong
function [driveStation, pathOffset] = fcn_INTERNAL_stationAlong(pathPoints, pathStation, positions)
% Distance along the path of each position, and how far the position is
% from it: the nearest path point, searched forward from the last one
% found (80 m at a time)
driveStation = zeros(size(positions,1),1);
pathOffset = zeros(size(positions,1),1);
lastIndex = 1;
for ith_row = 1:size(positions,1)
	searchEnd = find(pathStation <= pathStation(lastIndex) + 80, 1, 'last');
	searchRows = lastIndex:max(searchEnd, lastIndex);
	[squaredDistance, best] = min((pathPoints(searchRows,1) - positions(ith_row,1)).^2 + (pathPoints(searchRows,2) - positions(ith_row,2)).^2);
	lastIndex = searchRows(best);
	driveStation(ith_row) = pathStation(lastIndex);
	pathOffset(ith_row) = sqrt(squaredDistance);
end
end % Ends fcn_INTERNAL_stationAlong

%% fcn_INTERNAL_drawDrive
function stepLines = fcn_INTERNAL_drawDrive(demoAxes, sceneData, colorScheme, stepIndex)
% One moment of the drive, in the space between the narration and the
% control strip: fcn_VD_plotDriveOnMap hides the navigator's axes and
% draws the two maps and the speed panel there. It keeps them between
% steps (they are geographic axes and plain axes not tagged
% 'demoPanels_tile', so the navigator leaves them), and only moves the
% car; the still panels delete them (fcn_INTERNAL_drawScene).
stepLines = {};
demoFigure = ancestor(demoAxes, 'figure');
delete(findall(demoFigure, 'Tag', 'script_demo_VD_osmRouteDrive_routeMap'));   % the still panels' street map, if shown before
figurePixels = getpixelposition(demoFigure);
bottomShare = (170 + 2 + 6)/figurePixels(4);   % just above the navigator's control strip and its line
region = [0.01 bottomShare 0.98 0.78 - bottomShare];   % up to the narration at the top
fcn_VD_plotDriveOnMap(sceneData.Drive, sceneData.ReferenceLLA, View="all", ColorScheme=colorScheme, ...
	SpeedPlan=sceneData.SpeedPlan, SpeedLimits=sceneData.SpeedLimits, VehicleParameters=sceneData.VehicleParameters, ...
	RouteLatLon=sceneData.RouteLatLon, Places=sceneData.Places, SteeringDrawGain=sceneData.SteeringDrawGain, ...
	Axes=demoAxes, Region=region, ShowTime=sceneData.FrameTimes(stepIndex));
end % Ends fcn_INTERNAL_drawDrive

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, ~)
% Draws one still step into cleared axes: 1 the route between the two
% places, on a street map; 2 the route colored by its speed limits, on
% the map; 3 the speed plan against distance, with the cornering and
% posted limits; 4 the same, with the speed dt7dof drove. The drive's maps
% and the street map, if an earlier step left them, are deleted first
% (they are geographic axes, which the navigator does not delete).
stepLines = {};
demoFigure = ancestor(demoAxes, 'figure');
delete(findall(demoFigure, 'Tag', 'fcn_VD_plotDriveOnMap_view'));
delete(findall(demoFigure, 'Tag', 'script_demo_VD_osmRouteDrive_routeMap'));
grid(demoAxes, 'on');
axis(demoAxes, 'normal');
xlim(demoAxes, 'auto'); ylim(demoAxes, 'auto');
switch stage
	case {1, 2}
		% The route on a street map, in the navigator's plot box (Sean,
		% T006, 2026-12-17: "the maps are missing"). The navigator's own
		% axes are hidden; they keep only empty lines named like the map's,
		% so the navigator places their legend under the plot as usual.
		set(demoAxes, 'Units', 'normalized');
		mapAxes = geoaxes(demoFigure, 'Position', get(demoAxes, 'InnerPosition'), 'Tag', 'script_demo_VD_osmRouteDrive_routeMap');
		geobasemap(mapAxes, 'streets-light');
		hold(mapAxes, 'on');
		set(demoAxes, 'Visible', 'off');
		routeLatLon = sceneData.ReferenceLatLon;
		if stage == 1
			fcn_INTERNAL_mapLine(mapAxes, demoAxes, routeLatLon, {'-', 'Color', [0.3 0.3 0.3], 'LineWidth', 3}, 'the route');
		else
			% Each piece colored by its posted limit, one legend entry per limit
			limitsMph = round(sceneData.SpeedLimits*sceneData.MphPerMps);
			uniqueLimits = unique(limitsMph(~isnan(limitsMph)));
			limitColors = lines(max(numel(uniqueLimits),1));
			for ith_limit = 1:numel(uniqueLimits)
				pieceLatLon = routeLatLon;
				pieceLatLon(limitsMph ~= uniqueLimits(ith_limit),:) = NaN;
				fcn_INTERNAL_mapLine(mapAxes, demoAxes, pieceLatLon, {'-', 'Color', limitColors(ith_limit,:), 'LineWidth', 4}, ...
					sprintf('posted limit %.0f mph', uniqueLimits(ith_limit)));
			end
		end
		fcn_INTERNAL_mapLine(mapAxes, demoAxes, routeLatLon(1,:), {'o', 'Color', [0 0.5 0], 'MarkerFaceColor', 'g', 'MarkerSize', 9}, ...
			sprintf('start: %s', sceneData.StartName));
		fcn_INTERNAL_mapLine(mapAxes, demoAxes, routeLatLon(end,:), {'s', 'Color', [0.6 0 0], 'MarkerFaceColor', 'r', 'MarkerSize', 9}, ...
			sprintf('end: %s', sceneData.EndName));
		pad = 0.0008;   % degrees around the route
		geolimits(mapAxes, [min(routeLatLon(:,1))-pad max(routeLatLon(:,1))+pad], [min(routeLatLon(:,2))-pad max(routeLatLon(:,2))+pad]);
		mapAxes.LatitudeLabel.String = '';
		mapAxes.LongitudeLabel.String = sceneData.Credit;
	case {3, 4}
		% Speed against distance along the plan's path
		speedPlan = sceneData.SpeedPlan;
		toMph = sceneData.MphPerMps;
		if isfield(speedPlan, 'CorneringSpeed')
			plot(demoAxes, speedPlan.Station, speedPlan.CorneringSpeed*toMph, '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 1.5, ...
				'DisplayName', 'cornering limit (the grip, in each curve)');
		end
		plot(demoAxes, speedPlan.Station, sceneData.SpeedLimits*toMph, 'k-', 'LineWidth', 1, 'DisplayName', 'posted limit');
		plot(demoAxes, speedPlan.Station, speedPlan.Speed*toMph, '-', 'Color', [0 0.45 0.74], 'LineWidth', 2.5, ...
			'DisplayName', 'the speed plan');
		if stage >= 4
			plot(demoAxes, sceneData.DriveStation, sceneData.Drive.U*toMph, '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.5, ...
				'DisplayName', 'dt7dof''s speed');
		end
		ylim(demoAxes, [0 1.2*max(speedPlan.Speed*toMph)]);
		xlim(demoAxes, [0 speedPlan.Station(end)]);
		xlabel(demoAxes, 'Distance along the route [m]'); ylabel(demoAxes, 'Speed [mph]');
end
legend(demoAxes); % fcn_VD_demoPanels places it under the plot, centered
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_mapLine
function fcn_INTERNAL_mapLine(mapAxes, demoAxes, latLon, lineStyle, displayName)
% A line (or marker) on the street map, and an empty line of the same
% style and name in the navigator's hidden axes, for the legend
geoplot(mapAxes, latLon(:,1), latLon(:,2), lineStyle{:});
plot(demoAxes, NaN, NaN, lineStyle{:}, 'DisplayName', displayName);
end % Ends fcn_INTERNAL_mapLine
