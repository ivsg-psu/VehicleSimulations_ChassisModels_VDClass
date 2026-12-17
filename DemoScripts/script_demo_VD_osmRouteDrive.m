% script_demo_VD_osmRouteDrive.m
% From a map to a drive: take OpenStreetMap data of the Penn State campus,
% find the road route from the Reber Building to the Berkey Creamery, and
% drive it with the dt7dof model as fast as the tires allow (a simulation
% only: the posted limit is 15 mph, and the plots show it).
%
%   1. Read the map and find the two places
%   2. Find the shortest route a car may drive, and its speed limits
%   3. Turn the route into a reference path in meters
%   4. Plan the speed: the tires' friction circle and the engine's power
%   5. Drive it: steering by look-ahead, speed by following the plan
%   6. Play the drive live, three ways at once in one window: along the
%      whole route, under a camera that follows the car, and as speed
%      against distance; first red (slow) to green (fast), then blue to
%      white
%
% It opens three windows. Put them where you like: running the demo again
% draws in the same windows and does not move them.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs (GPSClass, PlotRoad, PlotTire) and puts the
% functions on the path. The map pictures need the internet.
%
% Explained in Documents/Documentation_VDClass_DemoExplanation_OSMRouteDrive.md.
% Map data (c) OpenStreetMap contributors, Open Database License (ODbL):
% see Data/OSM_PennStateUniversityPark/LICENSE.txt.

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

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Settings (EDIT HERE)
osmFile = fullfile('Data','OSM_PennStateUniversityPark','OSM_PennStateUniversityPark_2026_12_11.osm');
startName = "Reber Building";
endName = "Berkey Creamery";
frictionCoefficient = 0.75;     % dry road
frictionUse = 0.85;             % share of the grip the plan may use
lookAheadDistance = 15;         % m, the best of a 12-run sweep of look-ahead and gain (W096)
steeringGain = 0.08;            % rad of steering per m of look-ahead error
deltaT = 0.01;                  % s
playSpeed = 3;                  % times faster than real time (the drive takes about a minute)
colorSchemes = ["redgreen" "blue"];   % played in this order; the last one stays on the screen
% A folder to write the animations to as GIF files, one per color scheme,
% or '' for none (about 2 minutes more). Set it before running this script
% to change it.
if ~exist('gifFolder', 'var')
	gifFolder = '';
end
metersPerSecondPerMph = 0.44704;
% The three windows' figure numbers: high enough never to be the demo
% menu's own window (MF12, Sean 2026-12-17: with figures 1 to 3 the map was
% drawn on top of the menu, which MATLAB had numbered 1)
routeFigNum = 8001;
planFigNum = 8002;
driveFigNum = 8003;
steeringDrawGain = 4;           % the toy car's front wheels drawn at 4x their angle, so they can be seen to turn (MF13)

%% 1. Read the map and find the two places
osmData = fcn_VD_osmRead(osmFile);
[startLatLon, startName, startPlace] = fcn_VD_osmFindPlace(osmData, startName);
[endLatLon, endName, endPlace] = fcn_VD_osmFindPlace(osmData, endName);

%% 2. The shortest drivable route, on a street map colored by speed limit
roadNetwork = fcn_VD_osmRoadGraph(osmData);
set(figure(routeFigNum), 'Name', 'OSM route', 'NumberTitle', 'off');
% The demo menu's "starting" window, if open, has done its job
delete(findall(groot, 'Type', 'figure', 'Tag', 'demoMenu_loading'));
route = fcn_VD_osmRoute(osmData, roadNetwork, startLatLon, endLatLon, FigNum=routeFigNum);
fprintf(1, 'Route: %.0f m, %s\n', route.Length, route.RoadSummary);

%% 3. The route as a reference path in meters, with its speed limits
[referencePath, speedLimits, referenceLLA] = fcn_VD_osmRouteToPath(route);

%% 4. The fastest speed plan the tires allow
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
set(figure(planFigNum), 'Name', 'Speed plan, limited by the tires', 'NumberTitle', 'off');
speedPlan = fcn_VD_planSpeedFrictionLimited(referencePath, vehicleParameters, ...
	FrictionCoefficient=frictionCoefficient, FrictionUse=frictionUse, FigNum=planFigNum);
fprintf(1, 'Plan: %.1f s, top %.0f mph\n', speedPlan.PlanTime, max(speedPlan.Speed)/metersPerSecondPerMph);

%% 5. Drive it with dt7dof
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
fprintf(1, 'Drive: %.1f s (%.0f s at the posted limits), top %.0f mph; the run ended: %s\n', timeHistory(end), ...
	sum(diff(speedPlan.Station)./speedLimits(1:end-1), 'omitnan'), max(drive.U)/metersPerSecondPerMph, results.EndReason);

%% 6. The drive, played live: on the route, from above the car, and against distance
fcn_VD_plotDriveOnMap(drive, referenceLLA, View="all", Animate=true, PlaySpeed=playSpeed, ColorScheme=colorSchemes, ...
	SpeedPlan=speedPlan, SpeedLimits=speedLimits, VehicleParameters=vehicleParameters, RouteLatLon=route.LatLon, ...
	Places=osmData.Places([startPlace endPlace]), SteeringDrawGain=steeringDrawGain, ...
	WindowName="Path following: dt7dof drives the route", FigNum=driveFigNum);

% The same animations as files, if a folder was named
if ~isempty(gifFolder)
	for thisScheme = colorSchemes
		fcn_VD_plotDriveOnMap(drive, referenceLLA, View="all", ColorScheme=thisScheme, FrameStep=1, TileWait=0.2, ...
			SpeedPlan=speedPlan, SpeedLimits=speedLimits, VehicleParameters=vehicleParameters, RouteLatLon=route.LatLon, ...
			Places=osmData.Places([startPlace endPlace]), SteeringDrawGain=steeringDrawGain, GifFile=fullfile(gifFolder, "osmRouteDrive_" + thisScheme + ".gif"));
	end
end
