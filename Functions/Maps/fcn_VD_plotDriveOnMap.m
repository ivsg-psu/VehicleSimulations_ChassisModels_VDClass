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
%      Default 4. It is slower if the computer cannot keep up; a hidden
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

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - The body overhangs (front 0.9 m, rear 1.0 m past the axles) are
%   estimates; take them from the vehicle parameters when they are there.
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu
% - The general map drawing moves to the PlotRoad library (D131, W097).
%   Then this function only looks up the vehicle's numbers and calls it;
%   its name and inputs stay the same.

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
	options.PlaySpeed = 4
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

%% Main code starts here
metersPerSecondPerMph = 0.44704;
referenceLLA = [reshape(referenceLLA(1:2),1,2) 0];

% One moment in axes the caller gives: if the views are already there,
% for this drive, only the vehicle moves (fast, no new map pictures)
flagAxesMode = ~isempty(options.Axes);
if flagAxesMode
	sceneKey = fcn_INTERNAL_sceneKey(drive, view, options);
	storedScene = getappdata(options.Axes, 'fcn_VD_plotDriveOnMap_scene');
	if ~isempty(storedScene) && isequal(storedScene.Key, sceneKey) && all(isgraphics(storedScene.Handles))
		colorSchemes = lower(string(options.ColorScheme));
		plotInfo = fcn_INTERNAL_showMoment(options.Axes, storedScene, options.ShowTime, colorSchemes(1));
		if flag_do_debug
			fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
		end
		return;
	end
end
timeHistory = drive.Time(:);
numberOfRows = numel(timeHistory);
driveLLA = fcn_GPS_enu2lla([drive.X(:) drive.Y(:) zeros(numberOfRows,1)], referenceLLA);
driveLatLon = driveLLA(:,1:2);
speedMph = drive.U(:)/metersPerSecondPerMph;
if isfield(drive, 'SteeringAngles') && ~isempty(drive.SteeringAngles)
	steering = drive.SteeringAngles(:,1);
else
	steering = zeros(numberOfRows,1);
end

% Distance along the plan's path, found by searching forward each row
driveStation = [];
if ~isempty(options.SpeedPlan)
	driveStation = fcn_INTERNAL_stationAlong(options.SpeedPlan.Path, options.SpeedPlan.Station, [drive.X(:) drive.Y(:)]);
end

colorSchemes = lower(string(options.ColorScheme));
speedColormap = fcn_INTERNAL_speedColormap(colorSchemes(1));
speedRange = [0 max(10*ceil(max(speedMph)/10), 10)];
creditText = 'Map data (c) OpenStreetMap contributors (ODbL). Vehicle: VDClass.';

routeBasemap = string(options.Basemap);    % behind the whole route
followBasemap = routeBasemap;               % behind the camera that follows
if strlength(routeBasemap) == 0
	routeBasemap = "streets-dark";
	followBasemap = "satellite";
end
frameStep = options.FrameStep;
if isempty(frameStep)
	if view == "speed", frameStep = (timeHistory(end) - timeHistory(1))/49; else, frameStep = 0.5; end
end
tileWait = options.TileWait;
if isempty(tileWait)
	tileWait = double(view ~= "speed");
end
showTime = options.ShowTime;
if isempty(showTime)
	if view ~= "follow" || options.Animate
		showTime = timeHistory(end);
	else
		[~, mostSteering] = max(abs(steering));
		showTime = timeHistory(mostSteering);
	end
end
gifFile = string(options.GifFile);
pngFile = string(options.PngFile);

% One moment in axes the caller gives: the views made here and kept, then
% moved to the moment
if flagAxesMode
	storedScene = fcn_INTERNAL_buildMomentScene(options.Axes, sceneKey, view, drive, driveLatLon, speedMph, driveStation, steering, ...
		timeHistory, options, routeBasemap, followBasemap, speedColormap, speedRange, creditText, referenceLLA);
	setappdata(options.Axes, 'fcn_VD_plotDriveOnMap_scene', storedScene);
	plotInfo = fcn_INTERNAL_showMoment(options.Axes, storedScene, options.ShowTime, colorSchemes(1));
	if flag_do_debug
		fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
	end
	return;
end

% The figure, hidden unless asked for
flagOwnFigure = isempty(options.FigNum) || flag_max_speed;
flagVisible = options.Visible;
if isempty(flagVisible)
	% As any new figure would be: shown, unless figures are hidden by default
	flagVisible = ~flagOwnFigure && strcmp(get(groot, 'DefaultFigureVisible'), 'on');
end
windowSizes = struct('speed', [660 720], 'follow', [520 560], 'all', [1240 800]);   % pixels, for a new figure
figHandle = fcn_INTERNAL_figure(flagOwnFigure, options.FigNum, flagVisible, windowSizes.(view));
if strlength(string(options.WindowName)) > 0
	set(figHandle, 'Name', char(options.WindowName), 'NumberTitle', 'off');
end
if options.Animate && flagVisible
	figure(figHandle);   % in front, so it can be watched; its place does not change
end

% Draw the view once, then move it to each time
% (layout: where the axes go, as shares of the figure; with "all" the two
% maps share one colorbar, one time and one credit line)
layout = fcn_INTERNAL_layout(view, []);
if view ~= "follow"
	scene.Speed = fcn_INTERNAL_speedScene(figHandle, driveLatLon, speedMph, driveStation, options, routeBasemap, ...
		speedColormap, speedRange, creditText, timeHistory, layout, referenceLLA);
end
vehicle = [];
if view ~= "speed"
	scene.Follow = fcn_INTERNAL_followScene(figHandle, options, followBasemap, speedColormap, speedRange, creditText, speedMph, driveLatLon, layout);
	vehicle = fcn_VD_brushModelParameters(options.VehicleParameters, Model="dt7dof", FigNum=-1);
	vehicle.SteeringDrawGain = options.SteeringDrawGain;   % for drawing the front wheels only (MF13)
end
drawRow = @(row) fcn_INTERNAL_drawRow(scene, view, row, drive, driveLatLon, speedMph, driveStation, steering, ...
	timeHistory, vehicle, referenceLLA, options.WindowSize);

% Played live: each frame is the moment the clock has reached, so a slow
% computer drops frames instead of playing in slow motion
if options.Animate
	drawRow(1);
	if flagVisible
		drawnow; pause(2);   % the first map pictures arrive
	end
	for ith_scheme = 1:numel(colorSchemes)
		fcn_INTERNAL_recolor(figHandle, fcn_INTERNAL_speedColormap(colorSchemes(ith_scheme)));
		fcn_INTERNAL_play(figHandle, drawRow, timeHistory, options.PlaySpeed, flagVisible);
		if ~isgraphics(figHandle)
			break;   % the figure was closed
		end
		if flagVisible && ith_scheme < numel(colorSchemes)
			pause(1.5);   % time to see the finished drive before the next colors
		end
	end
end

% The GIF
frameTimes = [];
if strlength(gifFile) > 0 && isgraphics(figHandle)
	fcn_INTERNAL_recolor(figHandle, speedColormap);
	frameTimes = (timeHistory(1):frameStep:timeHistory(end))';
	if frameTimes(end) < timeHistory(end)
		frameTimes(end+1) = timeHistory(end);
	end
	frameRows = interp1(timeHistory, (1:numberOfRows)', frameTimes, 'nearest');
	colorMap = [];
	for ith_frame = 1:numel(frameRows)
		drawRow(frameRows(ith_frame));
		colorMap = fcn_INTERNAL_writeFrame(figHandle, gifFile, ith_frame, numel(frameRows), options.FrameDelay, 3, tileWait, colorMap);
	end
end

% The still picture
showRow = interp1(timeHistory, (1:numberOfRows)', min(max(showTime, timeHistory(1)), timeHistory(end)), 'nearest');
if isgraphics(figHandle)
	drawRow(showRow);
	drawnow;
end
if strlength(pngFile) > 0 && isgraphics(figHandle)
	fcn_INTERNAL_recolor(figHandle, speedColormap);
	pause(max(tileWait, 1)); drawnow;
	exportgraphics(figHandle, pngFile, 'Resolution', 96);
end
if flagOwnFigure
	close(figHandle);
end

plotInfo = struct('DriveLatLon', driveLatLon, 'DriveStation', driveStation, 'FrameTimes', frameTimes, ...
	'FrameCount', numel(frameTimes), 'GifFile', gifFile, 'PngFile', pngFile, 'Axes', [], 'ShowRow', showRow);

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

%% fcn_INTERNAL_figure
function figHandle = fcn_INTERNAL_figure(flagOwnFigure, figNum, flagVisible, windowSize)
% A hidden figure of its own, or the one asked for (figure(FigNum) would
% show a hidden figure, so it is found first). Only a new figure is given a
% size and place, in the middle of the screen: one that is open stays where
% the user put it, docked or not (Sean, 2026-12-12: the windows "move around
% all over the place" when the demo is run again).
onOff = {'off','on'};
screenSize = get(groot, 'ScreenSize');
if ~flagOwnFigure   % a hidden figure of its own may be any size
	windowSize = min(windowSize, max(screenSize(3:4) - [40 120], [400 300]));
end
newPosition = [max(screenSize(1:2) + (screenSize(3:4) - windowSize)/2, 1) windowSize];
if flagOwnFigure
	figHandle = figure('Visible', 'off', 'Name', 'fcn_VD_plotDriveOnMap', 'WindowStyle', 'normal', 'Position', newPosition);
else
	figHandle = findall(groot, 'Type', 'figure', 'Number', figNum);
	if isempty(figHandle)
		oldDefault = get(groot, 'DefaultFigureVisible');
		set(groot, 'DefaultFigureVisible', onOff{1+logical(flagVisible)});
		figHandle = figure(figNum);
		set(groot, 'DefaultFigureVisible', oldDefault);
		if ~strcmp(get(figHandle, 'WindowStyle'), 'docked')   % docked by default: left so
			set(figHandle, 'Position', newPosition);
		end
	else
		figHandle = figHandle(1);
		set(figHandle, 'Visible', onOff{1+logical(flagVisible)});
	end
	clf(figHandle);
end
set(figHandle, 'Color', [1 1 1]);
end % Ends fcn_INTERNAL_figure

%% fcn_INTERNAL_layout
function layout = fcn_INTERNAL_layout(view, region)
% Where the axes go, as shares of the figure; with "all" the two maps
% share one colorbar, one time and one credit line. With a region (Axes
% mode), the same places as shares of that region, in its parent's
% normalized units, a little tighter, since the caller's axes are often
% smaller than a figure of its own.
if isempty(region)
	layout = struct('Route', [0.09 0.36 0.78 0.58], 'Panel', [0.09 0.08 0.78 0.2], 'Follow', [0.2 0.1 0.62 0.8], 'Shared', false);
	if view == "all"
		layout = struct('Route', [0.075 0.43 0.39 0.5], 'Panel', [0.075 0.035 0.845 0.31], 'Follow', [0.55 0.43 0.37 0.5], 'Shared', true);
	end
	layout.AxesMode = false;
	layout.Tag = '';
	return;
end
layout = struct('Route', [0.08 0.42 0.80 0.52], 'Panel', [0.08 0.12 0.80 0.2], 'Follow', [0.1 0.08 0.75 0.84], 'Shared', false);
if view == "all"
	layout = struct('Route', [0.085 0.42 0.37 0.52], 'Panel', [0.06 0.13 0.88 0.18], 'Follow', [0.56 0.42 0.35 0.52], 'Shared', true);
end
inRegion = @(share) [region(1) + share(1)*region(3), region(2) + share(2)*region(4), share(3)*region(3), share(4)*region(4)];
layout.Route = inRegion(layout.Route);
layout.Panel = inRegion(layout.Panel);
layout.Follow = inRegion(layout.Follow);
layout.AxesMode = true;
layout.Tag = 'fcn_VD_plotDriveOnMap_view';
end % Ends fcn_INTERNAL_layout

%% fcn_INTERNAL_sceneKey
function sceneKey = fcn_INTERNAL_sceneKey(drive, view, options)
% What the kept views depend on (Axes mode): the drive (a fingerprint of
% its values), the view, the place, and the options that shape the
% drawing. The color scheme is not in it: a new one only recolors.
givenAxes = options.Axes;
region = options.Region;
if isempty(region)
	set(givenAxes, 'Units', 'normalized');
	region = get(givenAxes, 'InnerPosition');
end
driveFingerprint = round([numel(drive.Time) drive.Time(end) drive.X(end) drive.Y(end) sum(drive.U(:)) sum(drive.X(:))], 6);
sceneKey = {view, driveFingerprint, reshape(double(region),1,4), string(options.Basemap), options.WindowSize, ...
	options.SteeringDrawGain, options.StationStep, numel(options.SpeedPlan), numel(options.RouteLatLon), string(options.TitleString)};
end % Ends fcn_INTERNAL_sceneKey

%% fcn_INTERNAL_buildMomentScene
function storedScene = fcn_INTERNAL_buildMomentScene(givenAxes, sceneKey, view, drive, driveLatLon, speedMph, driveStation, steering, ...
	timeHistory, options, routeBasemap, followBasemap, speedColormap, speedRange, creditText, referenceLLA)
% The views for Axes mode, made once in the place of the given axes (any
% made for it earlier are deleted first), and what a later call needs to
% move them to another moment
oldScene = getappdata(givenAxes, 'fcn_VD_plotDriveOnMap_scene');
if ~isempty(oldScene)
	delete(oldScene.Handles(isgraphics(oldScene.Handles)));
end
parentHandle = get(givenAxes, 'Parent');
layout = fcn_INTERNAL_layout(view, sceneKey{3});
scene = struct();
handles = gobjects(0,1);
if view ~= "follow"
	scene.Speed = fcn_INTERNAL_speedScene(parentHandle, driveLatLon, speedMph, driveStation, options, routeBasemap, ...
		speedColormap, speedRange, creditText, timeHistory, layout, referenceLLA);
	handles = [handles; scene.Speed.GeoAxes; scene.Speed.Axes];
end
vehicle = [];
if view ~= "speed"
	scene.Follow = fcn_INTERNAL_followScene(parentHandle, options, followBasemap, speedColormap, speedRange, creditText, speedMph, driveLatLon, layout);
	handles = [handles; scene.Follow.GeoAxes];
	vehicle = fcn_VD_brushModelParameters(options.VehicleParameters, Model="dt7dof", FigNum=-1);
	vehicle.SteeringDrawGain = options.SteeringDrawGain;
end
storedScene.Key = sceneKey;
storedScene.Handles = handles;
storedScene.ColorScheme = "";   % none yet: the first moment sets the colors
storedScene.TimeHistory = timeHistory;
storedScene.DriveLatLon = driveLatLon;
storedScene.DriveStation = driveStation;
storedScene.DrawRow = @(row) fcn_INTERNAL_drawRow(scene, view, row, drive, driveLatLon, speedMph, driveStation, steering, ...
	timeHistory, vehicle, referenceLLA, options.WindowSize);
end % Ends fcn_INTERNAL_buildMomentScene

%% fcn_INTERNAL_showMoment
function plotInfo = fcn_INTERNAL_showMoment(givenAxes, storedScene, showTime, colorScheme)
% Axes mode: hides the given axes, sets the colors if they changed, and
% moves the kept views to the moment showTime (the end if empty)
set(givenAxes, 'Visible', 'off');
if storedScene.ColorScheme ~= colorScheme
	speedColormap = fcn_INTERNAL_speedColormap(colorScheme);
	for ith_axes = 1:numel(storedScene.Handles)
		colormap(storedScene.Handles(ith_axes), speedColormap);
	end
	storedScene.ColorScheme = colorScheme;
	setappdata(givenAxes, 'fcn_VD_plotDriveOnMap_scene', storedScene);
end
timeHistory = storedScene.TimeHistory;
if isempty(showTime)
	showTime = timeHistory(end);
end
showRow = find(timeHistory <= min(max(showTime, timeHistory(1)), timeHistory(end)) + 1E-9, 1, 'last');
storedScene.DrawRow(showRow);
plotInfo = struct('DriveLatLon', storedScene.DriveLatLon, 'DriveStation', storedScene.DriveStation, 'FrameTimes', [], ...
	'FrameCount', 0, 'GifFile', "", 'PngFile', "", 'Axes', storedScene.Handles, 'ShowRow', showRow);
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

%% fcn_INTERNAL_speedScene
function scene = fcn_INTERNAL_speedScene(figHandle, driveLatLon, speedMph, driveStation, options, basemapName, ...
	speedColormap, speedRange, creditText, timeHistory, layout, referenceLLA)
% The whole route on a map, and the speed panel
metersPerSecondPerMph = 0.44704;
geoAxes = geoaxes(figHandle, 'Position', layout.Route, 'Tag', layout.Tag);
geobasemap(geoAxes, basemapName);
hold(geoAxes, 'on');
allLatLon = [driveLatLon; options.RouteLatLon];
if ~isempty(options.Places)
	allLatLon = [allLatLon; vertcat(options.Places.LatLon)];
end
pad = 0.0006;
geolimits(geoAxes, [min(allLatLon(:,1))-2*pad max(allLatLon(:,1))+pad], [min(allLatLon(:,2))-pad max(allLatLon(:,2))+pad]);
if ~isempty(options.RouteLatLon)
	geoplot(geoAxes, options.RouteLatLon(:,1), options.RouteLatLon(:,2), '-', 'Color', '#9c9c9c', 'LineWidth', 1);
end
scene.Trace = geoscatter(geoAxes, driveLatLon(1,1), driveLatLon(1,2), 40, speedMph(1), 'filled');
colormap(geoAxes, speedColormap);
clim(geoAxes, speedRange);
if ~layout.Shared
	colorBar = colorbar(geoAxes);
	colorBar.Label.String = 'Vehicle speed (mph)';
end
scene.Car = geoplot(geoAxes, driveLatLon(1,1), driveLatLon(1,2), 'o', 'MarkerSize', 13, 'MarkerFaceColor', '#f2a600', 'MarkerEdgeColor', '#191919', 'LineWidth', 2);
labelColor = 'k';
if contains(basemapName, ["dark" "satellite"])
	labelColor = 'w';
end
% Light distance labels along the route, matched by the panel's marks
stationMarks = fcn_INTERNAL_stationMarks(options);
if ~isempty(stationMarks)
	markXY = interp1(options.SpeedPlan.Station, options.SpeedPlan.Path, stationMarks(:));
	markLLA = fcn_GPS_enu2lla([markXY zeros(size(markXY,1),1)], referenceLLA);
	markColor = [0.45 0.45 0.45];
	if labelColor == 'w', markColor = [0.78 0.78 0.78]; end
	geoplot(geoAxes, markLLA(:,1), markLLA(:,2), 'o', 'MarkerSize', 4, 'MarkerFaceColor', markColor, 'MarkerEdgeColor', 'none');
	labelled = stationMarks(:) > 0 | isempty(options.Places);   % at 0 m the start's name is the label
	text(geoAxes, markLLA(labelled,1), markLLA(labelled,2), compose("    %g m", stationMarks(labelled)'), ...
		'FontSize', 8, 'Color', markColor, 'VerticalAlignment', 'middle', 'Tag', 'stationLabel');
end
for ith_place = 1:numel(options.Places)
	text(geoAxes, options.Places(ith_place).LatLon(1), options.Places(ith_place).LatLon(2), "     " + options.Places(ith_place).Name, ...
		'FontWeight', 'bold', 'FontSize', 11, 'Color', labelColor);
end
geoAxes.LatitudeAxis.TickLabelFormat = 'dd';
geoAxes.LongitudeAxis.TickLabelFormat = 'dd';
titleString = string(options.TitleString);
if strlength(titleString) == 0
	titleString = sprintf('Vehicle speed along the route: %.1f s, top %.0f mph', timeHistory(end) - timeHistory(1), max(speedMph));
	if layout.AxesMode   % shorter, beside the camera's line
		titleString = sprintf('The whole route: %.1f s, top %.0f mph', timeHistory(end) - timeHistory(1), max(speedMph));
	end
end
title(geoAxes, titleString, 'FontSize', 10 - 2*layout.AxesMode);
if layout.AxesMode
	% No "Latitude" and "Longitude" names: the degrees say it, and the
	% names would reach into the map beside it
	geoAxes.LatitudeLabel.String = '';
	geoAxes.LongitudeLabel.String = '';
end

speedAxes = axes(figHandle, 'Position', layout.Panel, 'Tag', layout.Tag);
hold(speedAxes, 'on'); grid(speedAxes, 'on'); box(speedAxes, 'on');
legendNames = {};
if isempty(driveStation)
	panelX = timeHistory - timeHistory(1);
	xlabel(speedAxes, 'Time (s)');
else
	panelX = driveStation;
	plot(speedAxes, options.SpeedPlan.Station, options.SpeedPlan.Speed/metersPerSecondPerMph, '-', 'Color', '#0073bd', 'LineWidth', 2.5);
	legendNames{end+1} = 'speed plan';
	if isfield(options.SpeedPlan, 'CorneringSpeed')
		plot(speedAxes, options.SpeedPlan.Station, options.SpeedPlan.CorneringSpeed/metersPerSecondPerMph, '-', 'Color', '#a6a6a6', 'LineWidth', 1.5);
		legendNames{end+1} = 'cornering limit';
	end
	xlabel(speedAxes, 'Distance along the route (m)');
end
if ~isempty(options.SpeedLimits)
	if isscalar(options.SpeedLimits)
		plot(speedAxes, [min(panelX) max(panelX)], options.SpeedLimits*[1 1]/metersPerSecondPerMph, '-', 'Color', '#191919', 'LineWidth', 1);
	elseif ~isempty(options.SpeedPlan)
		plot(speedAxes, options.SpeedPlan.Station, options.SpeedLimits(:)/metersPerSecondPerMph, '-', 'Color', '#191919', 'LineWidth', 1);
	end
	legendNames{end+1} = 'speed limit';
end
scene.SpeedDots = scatter(speedAxes, panelX(1), speedMph(1), 12, speedMph(1), 'filled');
legendNames{end+1} = 'vehicle speed';
scene.PanelCar = plot(speedAxes, panelX(1), speedMph(1), 'o', 'MarkerSize', 10, 'MarkerFaceColor', '#f2a600', 'MarkerEdgeColor', '#191919', 'LineWidth', 1.5);
scene.PanelX = panelX;
colormap(speedAxes, speedColormap);
clim(speedAxes, speedRange);
xlim(speedAxes, [min(panelX) max(max(panelX), min(panelX)+1)]);
ylim(speedAxes, [0 1.3*speedRange(2)]);   % room above the curve for the time
ylabel(speedAxes, 'Speed (mph)');
if ~isempty(stationMarks)
	xticks(speedAxes, stationMarks);
end
if layout.AxesMode
	% In the caller's axes: the legend inside the panel's top (there is room
	% above the curve), and the map credit under the distance label, since
	% no text box is made outside the axes
	legend(speedAxes, legendNames, 'Location', 'north', 'Orientation', 'horizontal', 'AutoUpdate', 'off', 'FontSize', 7);
	xlabel(speedAxes, {get(get(speedAxes, 'XLabel'), 'String'), creditText});
else
	legend(speedAxes, legendNames, 'Location', 'southoutside', 'Orientation', 'horizontal', 'AutoUpdate', 'off');
end
scene.TimeText = text(speedAxes, 0.01, 0.9, '', 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold', 'Color', '#191919');
if layout.Shared
	set(scene.TimeText, 'Visible', 'off');   % the camera view's line shows the time
end
if ~layout.AxesMode
	annotation(figHandle, 'textbox', [0.01 0.0 0.98 0.025], 'String', creditText, 'EdgeColor', 'none', 'FontSize', 8, 'HorizontalAlignment', 'left');
end
% Every 5th row is close enough to read as a line
scene.TraceRows = (1:5:numel(speedMph))';
scene.GeoAxes = geoAxes;
scene.Axes = speedAxes;
end % Ends fcn_INTERNAL_speedScene

%% fcn_INTERNAL_followScene
function scene = fcn_INTERNAL_followScene(figHandle, options, basemapName, speedColormap, speedRange, creditText, speedMph, driveLatLon, layout)
% The follow view: the camera window, the vehicle, its trail
mapPosition = layout.Follow;
geoAxes = geoaxes(figHandle, 'Position', mapPosition, 'Tag', layout.Tag);
geobasemap(geoAxes, basemapName);
hold(geoAxes, 'on');
if ~isempty(options.RouteLatLon)
	geoplot(geoAxes, options.RouteLatLon(:,1), options.RouteLatLon(:,2), '-', 'Color', 'w', 'LineWidth', 1);
end
scene.Trail = geoscatter(geoAxes, driveLatLon(1,1), driveLatLon(1,2), 18, speedMph(1), 'filled');
colormap(geoAxes, speedColormap);
clim(geoAxes, speedRange);
colorBar = colorbar(geoAxes);
colorBar.Label.String = 'Vehicle speed (mph)';
% The colorbar's place is set here, not left to MATLAB. Left to itself,
% MATLAB fits the map and the colorbar together again each time the labels
% under the map change, which is almost every frame when the camera moves:
% the map changed width and the colorbar jumped (Sean, 2026-12-12).
colorBar.Position = [mapPosition(1)+mapPosition(3)+0.02 mapPosition(2) min(0.035, 0.05*mapPosition(3)) mapPosition(4)];
geoAxes.InnerPosition = mapPosition;
scene.Body =geoplot(geoAxes, NaN, NaN, '-', 'Color', '#191919', 'LineWidth', 5);
scene.BodyFill = geoplot(geoAxes, NaN, NaN, '-', 'Color', '#f2a600', 'LineWidth', 3);
scene.Wheels = geoplot(geoAxes, NaN, NaN, '-', 'Color', '#191919', 'LineWidth', 6);
if layout.AxesMode
	% In the caller's axes: the map's own title (a text box would stay
	% behind when the caller deletes the axes)
	scene.Info = title(geoAxes, string(options.TitleString), 'FontSize', 8, 'FontWeight', 'bold');
	geoAxes.LatitudeLabel.String = '';
	geoAxes.LongitudeLabel.String = '';
	if ~layout.Shared   % alone, the credit goes under the map
		geoAxes.LongitudeLabel.String = creditText;
	end
else
	% Lined up on the left, so the title does not slide as its numbers change
	scene.Info = annotation(figHandle, 'textbox', [mapPosition(1)-0.02 mapPosition(2)+mapPosition(4)+0.005 min(0.8, 1-mapPosition(1)) 0.05], 'String', string(options.TitleString), 'EdgeColor', 'none', ...
		'FontSize', 11, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
end
if ~layout.Shared && ~layout.AxesMode   % with "all", the route map has written the credit
	annotation(figHandle, 'textbox', [0.01 0.0 0.98 0.03], 'String', creditText, 'EdgeColor', 'none', 'FontSize', 8, 'HorizontalAlignment', 'left');
end
scene.TrailRows = (1:3:numel(speedMph))';
scene.GeoAxes = geoAxes;
scene.FlagOwnTitle = ~layout.Shared && strlength(string(options.TitleString)) > 0;   % with "all", it is the route map's title
end % Ends fcn_INTERNAL_followScene

%% fcn_INTERNAL_drawRow
function fcn_INTERNAL_drawRow(scene, view, row, drive, driveLatLon, speedMph, driveStation, steering, timeHistory, vehicle, referenceLLA, windowSize) %#ok<INUSD>
% Moves the drawing to one row of the drive
if view ~= "follow"
	fcn_INTERNAL_drawSpeedRow(scene.Speed, row, driveLatLon, speedMph, timeHistory);
end
if view ~= "speed"
	fcn_INTERNAL_drawFollowRow(scene.Follow, row, drive, driveLatLon, speedMph, steering, timeHistory, vehicle, referenceLLA, windowSize);
end
end % Ends fcn_INTERNAL_drawRow

%% fcn_INTERNAL_drawSpeedRow
function fcn_INTERNAL_drawSpeedRow(scene, row, driveLatLon, speedMph, timeHistory)
% The whole route and the speed panel, up to one row of the drive
shown = scene.TraceRows(scene.TraceRows <= row);
set(scene.Trace, 'LatitudeData', driveLatLon(shown,1), 'LongitudeData', driveLatLon(shown,2), 'CData', speedMph(shown));
set(scene.Car, 'LatitudeData', driveLatLon(row,1), 'LongitudeData', driveLatLon(row,2));
set(scene.SpeedDots, 'XData', scene.PanelX(shown), 'YData', speedMph(shown), 'CData', speedMph(shown));
set(scene.PanelCar, 'XData', scene.PanelX(row), 'YData', speedMph(row));
set(scene.TimeText, 'String', sprintf('t = %.1f s, %.0f mph', timeHistory(row) - timeHistory(1), speedMph(row)));
end % Ends fcn_INTERNAL_drawSpeedRow

%% fcn_INTERNAL_drawFollowRow
function fcn_INTERNAL_drawFollowRow(scene, row, drive, driveLatLon, speedMph, steering, timeHistory, vehicle, referenceLLA, windowSize)
% The follow view: body corners and wheel ends in the vehicle's frame,
% turned by the heading, moved to the vehicle, then to latitude and
% longitude
bodyFront = vehicle.a + 0.9;
bodyRear = vehicle.b + 1.0;
bodyHalfWidth = vehicle.d/2 + 0.12;
bodyCorners = [bodyFront bodyHalfWidth; -bodyRear bodyHalfWidth; -bodyRear -bodyHalfWidth; bodyFront -bodyHalfWidth; bodyFront bodyHalfWidth];
wheelCenters = [vehicle.a vehicle.d/2; vehicle.a -vehicle.d/2; -vehicle.b vehicle.d/2; -vehicle.b -vehicle.d/2];
heading = drive.Phi(row);
rotation = [cos(heading) -sin(heading); sin(heading) cos(heading)];
position = [drive.X(row) drive.Y(row)];
bodyXY = (rotation*bodyCorners')' + position;
wheelXY = zeros(8,2);
for ith_wheel = 1:4
	% The front wheels at SteeringDrawGain times their true angle
	wheelAngle = heading + (ith_wheel <= 2)*vehicle.SteeringDrawGain*steering(row);
	halfWheel = vehicle.Re(min(ith_wheel, numel(vehicle.Re)))*[cos(wheelAngle) sin(wheelAngle)];   % one radius each way
	centerXY = (rotation*wheelCenters(ith_wheel,:)')' + position;
	wheelXY(2*ith_wheel-1:2*ith_wheel,:) = [centerXY - halfWheel; centerXY + halfWheel];
end
bodyLLA = fcn_GPS_enu2lla([bodyXY zeros(5,1)], referenceLLA);
wheelEnds = fcn_GPS_enu2lla([wheelXY zeros(8,1)], referenceLLA);
% GPSClass takes no NaN rows, so the gaps between the wheels go in after
wheelLLA = NaN(12,3);
wheelLLA([1 2 4 5 7 8 10 11],:) = wheelEnds;
set([scene.Body scene.BodyFill], 'LatitudeData', bodyLLA(:,1), 'LongitudeData', bodyLLA(:,2));
set(scene.Wheels, 'LatitudeData', wheelLLA(:,1), 'LongitudeData', wheelLLA(:,2));
shown = scene.TrailRows(scene.TrailRows <= row);
set(scene.Trail, 'LatitudeData', driveLatLon(shown,1), 'LongitudeData', driveLatLon(shown,2), 'CData', speedMph(shown));
metersPerDegreeLatitude = 111320;
metersPerDegreeLongitude = 111320*cosd(referenceLLA(1));
halfWindow = windowSize/2;
geolimits(scene.GeoAxes, driveLatLon(row,1) + halfWindow/metersPerDegreeLatitude*[-1 1], ...
	driveLatLon(row,2) + halfWindow/metersPerDegreeLongitude*[-1 1]);
[latitudeLimits, longitudeLimits] = geolimits(scene.GeoAxes);
fcn_INTERNAL_steadyTicks(scene.GeoAxes.LatitudeAxis, latitudeLimits, 5, 'SN');
fcn_INTERNAL_steadyTicks(scene.GeoAxes.LongitudeAxis, longitudeLimits, 2.5, 'WE');
if ~scene.FlagOwnTitle
	% Short numbers are padded with a space as wide as a digit (character
	% 8199), and the sign is always shown, so the words stay in place
	padded = @(numberFormat, value) strrep(sprintf(numberFormat, value), ' ', char(8199));
	steeringDegrees = round(steering(row)*180/pi, 1) + 0;   % + 0 turns "-0.0" into "+0.0"
	steeringText = strrep(padded('%+5.1f', steeringDegrees), '-', char(8722));   % a minus as wide as a plus
	set(scene.Info, 'String', ['t = ' padded('%5.2f', timeHistory(row) - timeHistory(1)) ' s    ' ...
		padded('%3.0f', speedMph(row)) ' mph    steering ' steeringText ' deg' fcn_INTERNAL_gainNote(vehicle.SteeringDrawGain)]);
end
end % Ends fcn_INTERNAL_drawFollowRow

%% fcn_INTERNAL_gainNote
function noteText = fcn_INTERNAL_gainNote(steeringDrawGain)
% Says how much larger the wheels' angle is drawn, when it is
if steeringDrawGain == 1
	noteText = '';
else
	noteText = sprintf(' (wheels drawn %gx)', steeringDrawGain);
end
end % Ends fcn_INTERNAL_gainNote

%% fcn_INTERNAL_play
function fcn_INTERNAL_play(figHandle, drawRow, timeHistory, playSpeed, flagVisible)
% Plays the drive in the open figure. Shown: each frame is the moment the
% clock has reached, and the pause lets the map pictures arrive. Hidden (a
% test): 20 frames, no waiting.
if flagVisible
	startClock = tic;
	timeNow = timeHistory(1);
	while timeNow < timeHistory(end) && isgraphics(figHandle)
		timeNow = min(timeHistory(1) + playSpeed*toc(startClock), timeHistory(end));
		drawRow(find(timeHistory <= timeNow, 1, 'last'));
		drawnow; pause(0.03);
	end
	return;
end
for thisRow = round(linspace(1, numel(timeHistory), 20))
	drawRow(thisRow);
end
end % Ends fcn_INTERNAL_play

%% fcn_INTERNAL_speedColormap
function speedColormap = fcn_INTERNAL_speedColormap(colorScheme)
% EDIT HERE: the speed colors, slowest first (red-yellow-green after
% ColorBrewer RdYlGn; the blue steps from the dataviz reference palette)
if colorScheme == "blue"
	rampHex = {'#1757ac','#2370cd','#338ced','#6aabf1','#9dc8f7','#cce3fd'};
else
	rampHex = {'#d73027','#f46d43','#fdae61','#e6c229','#a6d96a','#66bd63','#1a9850'};
end
rampRGB = cell2mat(cellfun(@(hex) sscanf(hex(2:end), '%2x%2x%2x')'/255, rampHex, 'UniformOutput', false)');
speedColormap = interp1(linspace(0,1,size(rampRGB,1)), rampRGB, linspace(0,1,256));
end % Ends fcn_INTERNAL_speedColormap

%% fcn_INTERNAL_recolor
function fcn_INTERNAL_recolor(figHandle, speedColormap)
% The same speeds in other colors, in every map and panel of the figure
allAxes = [findall(figHandle, 'Type', 'geoaxes'); findall(figHandle, 'Type', 'axes')];
for ith_axes = 1:numel(allAxes)
	colormap(allAxes(ith_axes), speedColormap);
end
end % Ends fcn_INTERNAL_recolor

%% fcn_INTERNAL_stationMarks
function stationMarks = fcn_INTERNAL_stationMarks(options)
% The distances along the plan's path to label: every StationStep meters,
% or a round step that gives 5 to 10 labels
stationMarks = [];
if isempty(options.SpeedPlan) || isequal(options.StationStep, 0)
	return;
end
pathLength = options.SpeedPlan.Station(end);
stationStep = options.StationStep;
if isempty(stationStep)
	roundSteps = [1 2 5 10]*10^floor(log10(pathLength/10));
	stationStep = roundSteps(find(roundSteps >= pathLength/10, 1));
end
stationMarks = 0:stationStep:pathLength;
end % Ends fcn_INTERNAL_stationMarks

%% fcn_INTERNAL_steadyTicks
function fcn_INTERNAL_steadyTicks(mapRuler, limits, aboutHowMany, hemispheres)
% Tick marks at a round spacing that depends only on the size of the
% window, every label with the same number of decimals ("77.8680" and
% "77.8682", never "77.868"), so labels slide with the map and the axis
% names beside them stay in place
roughStep = diff(limits)/aboutHowMany;
decade = 10^floor(log10(roughStep));
roundSteps = [1 2 5 10]*decade;
[~, nearest] = min(abs(log(roundSteps/roughStep)));
tickStep = roundSteps(nearest);
decimals = max(0, -floor(log10(tickStep) + 1E-6));
tickValues = tickStep*(ceil(limits(1)/tickStep):floor(limits(2)/tickStep));
mapRuler.TickValues = tickValues;
tickLabels = cell(numel(tickValues),1);
for ith_tick = 1:numel(tickValues)
	tickLabels{ith_tick} = [num2str(abs(tickValues(ith_tick)), sprintf('%%.%df', decimals)) char(176) hemispheres(1 + (tickValues(ith_tick) >= 0))];
end
mapRuler.TickLabels = tickLabels;
end % Ends fcn_INTERNAL_steadyTicks

%% fcn_INTERNAL_writeFrame
function colorMap = fcn_INTERNAL_writeFrame(figHandle, gifFile, frameNumber, frameCount, delay, lastDelay, tileWait, colorMap)
% Draws, waits for the map tiles, and adds one frame to the GIF. The
% colors come from the first frame, so they do not flicker. print
% -RGBImage works in a hidden figure and in matlab -batch.
drawnow;
if frameNumber == 1
	pause(3); drawnow;
elseif tileWait > 0
	pause(tileWait); drawnow;
end
frameImage = print(figHandle, '-RGBImage', '-r0');
if frameNumber == 1
	[~, colorMap] = rgb2ind(frameImage, 192, 'nodither');
end
% Every frame, the first too, is matched to those colors the same way
% (using rgb2ind's own first image made the colors shift after frame 1)
indexed = rgb2ind(frameImage, colorMap, 'nodither');
if frameNumber == 1
	imwrite(indexed, colorMap, gifFile, 'gif', 'LoopCount', inf, 'DelayTime', 0.8);
else
	if frameNumber == frameCount
		delay = lastDelay;
	end
	imwrite(indexed, colorMap, gifFile, 'gif', 'WriteMode', 'append', 'DelayTime', delay);
end
end % Ends fcn_INTERNAL_writeFrame
