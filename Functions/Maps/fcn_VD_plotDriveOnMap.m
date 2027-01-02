function plotInfo = fcn_VD_plotDriveOnMap(drive, referenceLLA, options)
%% fcn_VD_plotDriveOnMap
% Draws a simulated drive on a map (MATLAB geographic axes, a street or
% satellite map behind), in one of three views, as a still picture, an
% animated GIF, played live in the figure, or one moment at a time in
% axes the caller gives (Axes=, for a demo's panels):
%
%   View = "speed"  : the whole route seen from above, the vehicle's trace
%                     colored by its speed (red slow to green fast, or one
%                     blue hue), with a panel below of speed against
%                     distance (and the speed plan and the speed limits,
%                     if given).
%   View = "follow" : the camera follows the vehicle, which is drawn to
%                     scale (body outline and four wheels, the front ones
%                     turned by the steering) over a satellite map, with a
%                     speed-colored trail behind it.
%   View = "all"    : both maps side by side, and the speed panel under
%                     them, in one figure; the vehicle moves through all
%                     three together.
%
% The vehicle's X and Y (m, east and north) are turned into latitude and
% longitude about referenceLLA, the same origin used to make its
% reference path (fcn_VD_osmRouteToPath).
%
% The map tiles come over the internet; without it the vehicle is drawn
% on a blank background. The maps are drawn like PlotRoad's
% fcn_plotRoad_plotLL (geographic axes, satellite by default), but in
% axes made here, so a hidden figure works (tests, matlab -batch).
%
% FORMAT:
%
%      plotInfo = fcn_VD_plotDriveOnMap(drive, referenceLLA, ...
%          (View=...), (ColorScheme=...), (Basemap=...), ...
%          (RouteLatLon=...), (Places=...), (SpeedPlan=...), ...
%          (SpeedLimits=...), (VehicleParameters=...), (WindowSize=...), ...
%          (FrameStep=...), (FrameDelay=...), (TileWait=...), ...
%          (ShowTime=...), (TitleString=...), (GifFile=...), ...
%          (PngFile=...), (Animate=...), (PlaySpeed=...), ...
%          (StationStep=...), (WindowName=...), (Visible=...), ...
%          (Axes=...), (Region=...), (FigNum=...))
%
% INPUTS:
%
%      drive: a structure with N x 1 Time (s), X, Y (m, ENU), Phi (rad,
%      heading), U (m/s, forward speed), and, for the follow view's
%      wheels, SteeringAngles (N x 1 or N x 2, front road-wheel angle in
%      the first column, rad; zero if left out). fcn_VD_statesToStruct
%      gives X, Y, Phi, U from a model's states.
%
%      referenceLLA: 1 x 3 [latitude longitude altitude] (or 1 x 2) of the
%      point X = 0, Y = 0, degrees.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      View: "speed" (default), "follow" or "all" (see above).
%
%      ColorScheme: "redgreen" (default; red slow, green fast) or "blue"
%      (one hue, dark slow to light fast). Red against green is hard to
%      tell apart for red-green colorblind viewers: the colorbar and the
%      speed panel give the numbers too. Several, such as ["redgreen"
%      "blue"]: Animate plays the drive once in each, and the last one
%      stays; a GIF or PNG uses the first.
%
%      Basemap: the map behind (geobasemap name). Default "" gives
%      "streets-dark" for the speed view and "satellite" for the follow
%      view.
%
%      RouteLatLon: [] (default) or M x 2 [latitude longitude] of the
%      route, drawn thin under the vehicle.
%
%      Places: [] (default) or a structure array with Name and LatLon (for
%      example osmData.Places([i j]) from fcn_VD_osmRead), labelled on the
%      speed view.
%
%      StationStep: meters between the light distance labels along the
%      plan's path, on the map of the whole route, and the same marks on
%      the speed panel. Default []: a round number giving 5 to 10 labels.
%      0: none. Needs SpeedPlan.
%
%      SpeedPlan: [] (default) or the structure from
%      fcn_VD_planSpeedFrictionLimited (Path, Station, Speed): the speed
%      panel's distance is then distance along that path, and the plan is
%      drawn blue under the vehicle's speed (and the cornering limit,
%      gray, if the structure has CorneringSpeed).
%
%      SpeedLimits: [] (default), one speed limit in m/s, or one per point
%      of SpeedPlan; drawn black on the speed panel.
%
%      VehicleParameters: the standard parameter structure, needed by the
%      follow view (a, b, track width and tire radius set the drawing).
%
%      WindowSize: the follow view's window, m from west to east. Default
%      44. The picture is taller than wide, so it shows more from south to
%      north (about 61 m for 44).
%
%      FrameStep: s between frames. Default: 50 frames over the drive for
%      the speed view, 0.5 s for the follow view and "all". (Animate draws
%      as many frames as the computer manages.)
%
%      FrameDelay: s each GIF frame is shown. Default 0.1 (the last frame
%      is held 3 s).
%
%      TileWait: s to wait after each frame for the map tiles to arrive.
%      Default 0 for the speed view (the map does not move), 1 for the
%      follow view and "all". The first frame always waits 3 s.
%
%      ShowTime: the time of the still picture (PngFile, or the figure
%      left open). Default: the end for the speed view; the moment of the
%      largest steering angle for the follow view. After Animate: the end.
%
%      TitleString: the title. Default: made from the drive.
%
%      GifFile: "" (default: no GIF) or the GIF file to write.
%
%      PngFile: "" (default: no PNG) or a PNG file for the still picture.
%
%      Animate: true plays the drive in the figure FigNum, then leaves the
%      still picture there. Closing the figure stops it. Default false.
%
%      PlaySpeed: how many times faster than real time Animate plays.
%      Default 1, real time, as PlotRoad's (it was 4 until 2026-12-23). It is slower if the computer cannot keep up; a hidden
%      figure plays without waiting.
%
%      SteeringDrawGain: the front wheels in the follow view are drawn
%      turned this many times their true angle, so a few degrees of
%      steering can be seen (the angle written beside the car stays the
%      true one). Default 1.
%
%      WindowName: the name on the figure's window, in place of "Figure 3".
%      Default "": not changed.
%
%      Axes: [] (default) or an axes handle. Draws ONE moment of the drive
%      (ShowTime; default the end) in the place of these axes, which are
%      hidden, in their figure: no figure of its own, no animation, no
%      file. The views are made at the first call and kept (in the axes'
%      application data); a later call with the same drive, view and
%      place only moves the vehicle and recolors, so the map pictures are
%      fetched once, not at every moment, and a moment draws quickly. This
%      is how a demo's panels play the drive one step per frame
%      (fcn_VD_demoPanels; script_demo_VD_osmRouteDrive). Every axes made
%      has the Tag 'fcn_VD_plotDriveOnMap_view': delete them, for example
%      delete(findall(fig, 'Tag', 'fcn_VD_plotDriveOnMap_view')), to show
%      something else there. Not with Animate, GifFile or PngFile.
%
%      Region: with Axes, the place to draw in, [left bottom width height]
%      in the normalized units of the axes' parent. Default []: the axes'
%      own plot box (InnerPosition).
%
%      Visible: true to show the figure while drawing. Default: true when
%      FigNum is given, unless figures are hidden by default
%      (DefaultFigureVisible 'off', as in hidden test runs).
%
%      FigNum: the figure to draw in; it is left open, showing the still
%      picture. If [] (default) or -1, a hidden figure of its own is used
%      and closed at the end (use with GifFile or PngFile). -1 also skips
%      input checks. A figure already open keeps its place, size and
%      docking, so windows stay where the user put them.
%
% OUTPUTS:
%
%      plotInfo: a structure with
%          DriveLatLon  : N x 2 [latitude longitude] of the vehicle
%          DriveStation : N x 1 distance along SpeedPlan.Path, m ([] if no
%                         plan was given)
%          FrameTimes   : F x 1 times drawn into the GIF, s ([] if none)
%          FrameCount   : F
%          GifFile, PngFile : the files written ("" if none)
%          Axes         : with Axes, the axes it made (maps and speed
%                         panel); otherwise []
%          ShowRow      : the row of the drive drawn last
%
% DEPENDENCIES:
%
%      fcn_GPS_enu2lla (GPSClass), fcn_VD_brushModelParameters (follow
%      view)
%
% EXAMPLES:
%
%      % drive, referenceLLA, speedPlan, route: see
%      % script_demo_VD_osmRouteDrive
%      fcn_VD_plotDriveOnMap(drive, referenceLLA, View="speed", ...
%          SpeedPlan=speedPlan, RouteLatLon=route.LatLon, FigNum=1);
%      fcn_VD_plotDriveOnMap(drive, referenceLLA, View="follow", ...
%          VehicleParameters=vehicleParameters, GifFile=fullfile(tempdir,'follow.gif'));
%
%     See the script: script_test_fcn_VD_plotDriveOnMap
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotDriveOnMap
%   % * First write (W096): from the prototype claudeRun_osm_driveViews
%   %   (Sean, 2026-12-11 2:19 PM: color by speed, and a camera that
%   %   follows the vehicle on the map; 2:21 PM red to green; 2:22 PM keep
%   %   the blue hue too).
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotDriveOnMap
%   % * Bug fix (B012): in the follow view the map's width and the colorbar
%   %   jumped from frame to frame, because MATLAB fitted them again each
%   %   time the longitude labels changed. Their places, the tick spacing
%   %   and the number of decimals are now fixed.
%   % * View "all": the route, the camera on the car and the speed against
%   %   distance in one figure; Animate plays it live; light distance
%   %   labels on the route match the speed panel's marks (W105, Sean,
%   %   2026-12-12 3:38 AM)
%   % * An open figure keeps its place and size when drawn again (B014)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotDriveOnMap
%   % * Option SteeringDrawGain: the follow view's front wheels drawn at a
%   %   multiple of their true angle, so the steering can be seen (W128,
%   %   MF13, Sean 2026-12-17: "it would be nice to be able to see the
%   %   wheels change direction")
%   % * Options Axes and Region: one moment of the drive drawn in the place
%   %   of axes the caller gives, the views made once and kept, so a
%   %   demo's panels can play it one step per frame without reading GIF
%   %   frames into memory (W110, D190, Q226 A; L025)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotDriveOnMap
%   % * Solid lines only, told apart by color and width (L037, W147)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotDriveOnMap
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotDriveOnMap
%   % * The drawing moved to PlotRoad's fcn_plotRoad_plotDriveOnMap (W097,
%   %   D131): this function turns VDClass's structures and units into its
%   %   inputs. The planned route is dotted under the camera (D289)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - (none)

arguments
	drive
	referenceLLA
	options.View = "speed"
	options.ColorScheme = "redgreen"
	options.Basemap = ""
	options.RouteLatLon = []
	options.Places = []
	options.SpeedPlan = []
	options.SpeedLimits = []
	options.VehicleParameters = []
	options.WindowSize = 44
	options.FrameStep = []
	options.FrameDelay = 0.1
	options.TileWait = []
	options.ShowTime = []
	options.TitleString = ""
	options.GifFile = ""
	options.PngFile = ""
	options.Animate = false
	options.PlaySpeed = 1
	options.StationStep = []
	options.SteeringDrawGain = 1
	options.WindowName = ""
	options.Visible = []
	options.Axes = []
	options.Region = []
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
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

view = lower(string(options.View));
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
	if ~isstruct(drive) || ~all(isfield(drive, {'Time','X','Y','Phi','U'})) || numel(drive.Time) < 2
		error('fcn_VD_plotDriveOnMap:drive', 'drive must be a structure with Time, X, Y, Phi, U (N x 1 each, N >= 2).');
	end
	numberOfRows = numel(drive.Time);
	if any(cellfun(@(name) numel(drive.(name)) ~= numberOfRows, {'X','Y','Phi','U'}))
		error('fcn_VD_plotDriveOnMap:sizes', 'drive.X, Y, Phi and U must each have one value per time.');
	end
	if ~isnumeric(referenceLLA) || ~any(numel(referenceLLA) == [2 3])
		error('fcn_VD_plotDriveOnMap:reference', 'referenceLLA must be [latitude longitude altitude] or [latitude longitude].');
	end
	if ~any(view == ["speed" "follow" "all"])
		error('fcn_VD_plotDriveOnMap:view', 'View must be "speed", "follow" or "all".');
	end
	if ~all(ismember(lower(string(options.ColorScheme)), ["redgreen" "blue"]))
		error('fcn_VD_plotDriveOnMap:colorScheme', 'ColorScheme must be "redgreen" or "blue".');
	end
	if view ~= "speed" && (~isstruct(options.VehicleParameters) || ~isfield(options.VehicleParameters, 'DistancesWheelbase'))
		error('fcn_VD_plotDriveOnMap:vehicleParameters', 'The "follow" and "all" views need VehicleParameters (the standard structure).');
	end
	if ~isempty(options.SpeedPlan) && (~isstruct(options.SpeedPlan) || ~all(isfield(options.SpeedPlan, {'Path','Station','Speed'})))
		error('fcn_VD_plotDriveOnMap:speedPlan', 'SpeedPlan must be the structure from fcn_VD_planSpeedFrictionLimited (Path, Station, Speed), or [].');
	end
	if ~isempty(options.Axes) && (~isscalar(options.Axes) || ~isgraphics(options.Axes, 'axes'))
		error('fcn_VD_plotDriveOnMap:axes', 'Axes must be one axes handle, or [].');
	end
	if ~isempty(options.Axes) && (options.Animate || strlength(string(options.GifFile)) > 0 || strlength(string(options.PngFile)) > 0)
		error('fcn_VD_plotDriveOnMap:axesMoment', 'Axes draws one moment: give it without Animate, GifFile or PngFile.');
	end
	if ~isempty(options.Region) && (~isnumeric(options.Region) || numel(options.Region) ~= 4)
		error('fcn_VD_plotDriveOnMap:region', 'Region must be [left bottom width height] (normalized), or [].');
	end
end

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
metersPerSecondPerMph = 0.44704;
axesTag = 'fcn_VD_plotDriveOnMap_view';
colorRamps = replace(lower(string(options.ColorScheme)), "redgreen", "redYellowGreen");   % PlotRoad's names
timeHistory = drive.Time(:);
speedMph = drive.U(:)/metersPerSecondPerMph;

% One moment in axes the caller gives: if the views are already there, for
% this drive, only the vehicle moves (fast, no new map pictures)
flagAxesMode = ~isempty(options.Axes);
if flagAxesMode
	[sceneKey, region] = fcn_INTERNAL_sceneKey(drive, view, options);
	storedScene = getappdata(options.Axes, 'fcn_VD_plotDriveOnMap_scene');
	if ~isempty(storedScene) && isequal(storedScene.Key, sceneKey) && all(isgraphics(storedScene.Handles))
		plotInfo = fcn_INTERNAL_showMoment(options.Axes, storedScene, options.ShowTime, colorRamps(1));
		return;
	end
	if ~isempty(storedScene)
		delete(storedScene.Handles(isgraphics(storedScene.Handles)));
	end
end

% The drive, with PlotRoad's names and VDClass's units
mapDrive = struct('Time', timeHistory, 'X', drive.X(:), 'Y', drive.Y(:), 'Yaw', drive.Phi(:), 'Value', speedMph);
if isfield(drive, 'SteeringAngles') && ~isempty(drive.SteeringAngles)
	mapDrive.SteeringAngle = drive.SteeringAngles(:,1);
end

% Distance along the plan's path, and the curves behind the vehicle's
% speed: solid, told apart by color (L037)
driveStation = [];
referenceCurves = struct('Name', {}, 'X', {}, 'Y', {}, 'Style', {}, 'Color', {});
if ~isempty(options.SpeedPlan)
	plan = options.SpeedPlan;
	driveStation = fcn_INTERNAL_stationAlong(plan.Path, plan.Station, [drive.X(:) drive.Y(:)]);
	mapDrive.Station = driveStation;
	referenceCurves(end+1) = struct('Name', 'speed plan', 'X', plan.Station, 'Y', plan.Speed/metersPerSecondPerMph, 'Style', '-', 'Color', '#0073bd');
	if isfield(plan, 'CorneringSpeed')
		referenceCurves(end+1) = struct('Name', 'cornering limit', 'X', plan.Station, 'Y', plan.CorneringSpeed/metersPerSecondPerMph, 'Style', '-', 'Color', '#a6a6a6');
	end
end
if isscalar(options.SpeedLimits) || (~isempty(options.SpeedLimits) && ~isempty(options.SpeedPlan))
	limitX = [];   % one limit is drawn as a level line
	if ~isscalar(options.SpeedLimits), limitX = options.SpeedPlan.Station; end
	referenceCurves(end+1) = struct('Name', 'speed limit', 'X', limitX, 'Y', options.SpeedLimits(:)/metersPerSecondPerMph, 'Style', '-', 'Color', '#191919');
end

% The vehicle's sizes, for drawing it to scale
vehicleSize = [];
if view ~= "speed"
	vehicle = fcn_VD_brushModelParameters(options.VehicleParameters, Model="dt7dof", FigNum=-1);
	vehicleSize = struct('A', vehicle.a, 'B', vehicle.b, 'TrackWidth', vehicle.d, 'TireRadius', vehicle.Re(1));
end
titleString = string(options.TitleString);
if strlength(titleString) == 0 && view ~= "follow"
	titleString = sprintf('Vehicle speed along the route: %.1f s, top %.0f mph', timeHistory(end) - timeHistory(1), max(speedMph));
end

mapInputs = {'View', replace(view, "speed", "route"), 'ShowPanel', true, 'ColorRamp', colorRamps, 'ValueLabel', 'Vehicle speed [mph]', ...
	'Basemap', options.Basemap, 'RouteLatLon', options.RouteLatLon, 'Places', options.Places, 'VehicleSize', vehicleSize, ...
	'SteeringDrawGain', options.SteeringDrawGain, 'WindowSize', options.WindowSize, 'TitleString', titleString, ...
	'CreditText', 'Map data (c) OpenStreetMap contributors (ODbL). Vehicle: VDClass.', 'ReferenceCurves', referenceCurves};
if ~isempty(options.SpeedPlan)
	mapInputs = [mapInputs {'DistanceMarkStep', options.StationStep}];
end

if flagAxesMode
	% The views made here, in the place of the given axes, and kept
	parentFigure = ancestor(options.Axes, 'figure');
	oldViews = findall(parentFigure, 'Tag', axesTag);
	mapInfo = fcn_plotRoad_plotDriveOnMap(mapDrive, referenceLLA, mapInputs{:}, 'ShowTime', options.ShowTime, ...
		'Parent', parentFigure, 'Position', region, 'AxesTag', axesTag);
	% PlotRoad writes this label's unit in round brackets; here units are in
	% square ones
	for newAxes = setdiff(findall(parentFigure, 'Type', 'axes', 'Tag', axesTag), oldViews)'
		newAxes.XLabel.String = strrep(newAxes.XLabel.String, '(m)', '[m]');
	end
	storedScene = struct('Key', {sceneKey}, 'Handles', setdiff(findall(parentFigure, 'Tag', axesTag), oldViews), 'ColorRamp', "", ...
		'TimeHistory', timeHistory, 'DriveLatLon', mapInfo.DriveLatLon, 'DriveStation', driveStation, 'DrawAtTime', mapInfo.DrawAtTime);
	plotInfo = fcn_INTERNAL_showMoment(options.Axes, storedScene, options.ShowTime, colorRamps(1));
	return;
end

% The figure: Visible, and in front if it is to be watched
figNum = options.FigNum;
if flag_max_speed, figNum = []; end   % a hidden figure of its own, if files are asked for
openFigure = [];
if ~isempty(figNum), openFigure = findall(groot, 'Type', 'figure', 'Number', figNum); end
if ~isempty(options.Visible)
	oldDefault = get(groot, 'DefaultFigureVisible');
	putBack = onCleanup(@() set(groot, 'DefaultFigureVisible', oldDefault));
	set(groot, 'DefaultFigureVisible', matlab.lang.OnOffSwitchState(options.Visible));
	set(openFigure, 'Visible', matlab.lang.OnOffSwitchState(options.Visible));
end
if options.Animate && ~isempty(openFigure) && strcmp(get(openFigure, 'Visible'), 'on')
	figure(openFigure);   % its place does not change
end
mapInfo = fcn_plotRoad_plotDriveOnMap(mapDrive, referenceLLA, mapInputs{:}, 'ShowTime', options.ShowTime, ...
	'FrameStep', options.FrameStep, 'FrameDelay', options.FrameDelay, 'TileWait', options.TileWait, ...
	'GifFile', options.GifFile, 'PngFile', options.PngFile, 'Animate', options.Animate, 'PlaySpeed', options.PlaySpeed, 'FigNum', figNum);
if strlength(string(options.WindowName)) > 0 && ~isempty(figNum)
	set(findall(groot, 'Type', 'figure', 'Number', figNum), 'Name', char(options.WindowName), 'NumberTitle', 'off');
end
showTime = options.ShowTime;
if isempty(showTime)
	showTime = timeHistory(end);
	if view == "follow" && ~options.Animate && isfield(mapDrive, 'SteeringAngle')
		[~, mostSteering] = max(abs(mapDrive.SteeringAngle));
		showTime = timeHistory(mostSteering);
	end
end
[~, showRow] = min(abs(timeHistory - showTime));
plotInfo = struct('DriveLatLon', mapInfo.DriveLatLon, 'DriveStation', driveStation, 'FrameTimes', mapInfo.FrameTimes, ...
	'FrameCount', mapInfo.FrameCount, 'GifFile', mapInfo.GifFile, 'PngFile', mapInfo.PngFile, 'Axes', [], 'ShowRow', showRow);

%% Plot the results (for debugging)?
% (This function's purpose is the plot; there is nothing more to draw.)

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

%% fcn_INTERNAL_sceneKey
function [sceneKey, region] = fcn_INTERNAL_sceneKey(drive, view, options)
% What the kept views depend on (Axes mode): the drive (a fingerprint of
% its values), the view, the place, and the options that shape the
% drawing. The color scheme is not in it: a new one only recolors.
region = options.Region;
if isempty(region)
	set(options.Axes, 'Units', 'normalized');
	region = get(options.Axes, 'InnerPosition');
end
region = reshape(double(region), 1, 4);
driveFingerprint = round([numel(drive.Time) drive.Time(end) drive.X(end) drive.Y(end) sum(drive.U(:)) sum(drive.X(:))], 6);
sceneKey = {view, driveFingerprint, region, string(options.Basemap), options.WindowSize, ...
	options.SteeringDrawGain, options.StationStep, numel(options.SpeedPlan), numel(options.RouteLatLon), string(options.TitleString)};
end % Ends fcn_INTERNAL_sceneKey

%% fcn_INTERNAL_showMoment
function plotInfo = fcn_INTERNAL_showMoment(givenAxes, storedScene, showTime, colorRamp)
% Axes mode: hides the given axes, sets the colors if they changed, and
% moves the kept views to the moment showTime (the end if empty)
set(givenAxes, 'Visible', 'off');
isAxes = isgraphics(storedScene.Handles, 'axes') | isgraphics(storedScene.Handles, 'geoaxes');
viewAxes = storedScene.Handles(isAxes);
if storedScene.ColorRamp ~= colorRamp
	arrayfun(@(oneAxes) colormap(oneAxes, fcn_plotRoad_colorRamp(colorRamp, FigNum=-1)), viewAxes, 'UniformOutput', false);
	storedScene.ColorRamp = colorRamp;
	setappdata(givenAxes, 'fcn_VD_plotDriveOnMap_scene', storedScene);
end
timeHistory = storedScene.TimeHistory;
if isempty(showTime)
	showTime = timeHistory(end);
end
storedScene.DrawAtTime(showTime);
showRow = find(timeHistory <= min(max(showTime, timeHistory(1)), timeHistory(end)) + 1E-9, 1, 'last');
plotInfo = struct('DriveLatLon', storedScene.DriveLatLon, 'DriveStation', storedScene.DriveStation, 'FrameTimes', [], ...
	'FrameCount', 0, 'GifFile', "", 'PngFile', "", 'Axes', viewAxes, 'ShowRow', showRow);
end % Ends fcn_INTERNAL_showMoment

%% fcn_INTERNAL_stationAlong
function driveStation = fcn_INTERNAL_stationAlong(pathPoints, pathStation, positions)
% Distance along the path of each position: the nearest path point,
% searched forward from the last one found (80 m at a time)
driveStation = zeros(size(positions,1),1);
lastIndex = 1;
for ith_row = 1:size(positions,1)
	searchEnd = find(pathStation <= pathStation(lastIndex) + 80, 1, 'last');
	searchRows = lastIndex:max(searchEnd, lastIndex);
	[~, best] = min((pathPoints(searchRows,1) - positions(ith_row,1)).^2 + (pathPoints(searchRows,2) - positions(ith_row,2)).^2);
	lastIndex = searchRows(best);
	driveStation(ith_row) = pathStation(lastIndex);
end
end % Ends fcn_INTERNAL_stationAlong
