function plotInfo = fcn_VD_plotDriveOnMap(drive, referenceLLA, options)
%% fcn_VD_plotDriveOnMap
% Draws a simulated drive on a map (MATLAB geographic axes, a street or
% satellite map behind), in one of two views, as a still picture, an
% animated GIF, or both:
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
%          (PngFile=...), (Visible=...), (FigNum=...))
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
%      View: "speed" (default) or "follow" (see above).
%
%      ColorScheme: "redgreen" (default; red slow, green fast) or "blue"
%      (one hue, dark slow to light fast). Red against green is hard to
%      tell apart for red-green colorblind viewers: the colorbar and the
%      speed panel give the numbers too.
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
%      SpeedPlan: [] (default) or the structure from
%      fcn_VD_planSpeedFrictionLimited (Path, Station, Speed): the speed
%      panel's distance is then distance along that path, and the plan is
%      drawn grey under the vehicle's speed.
%
%      SpeedLimits: [] (default), one speed limit in m/s, or one per point
%      of SpeedPlan; drawn dashed on the speed panel.
%
%      VehicleParameters: the standard parameter structure, needed by the
%      follow view (a, b, track width and tire radius set the drawing).
%
%      WindowSize: the follow view's window, m from west to east. Default
%      44. The picture is taller than wide, so it shows more from south to
%      north (about 61 m for 44).
%
%      FrameStep: s between frames. Default: 50 frames over the drive for
%      the speed view, 0.5 s for the follow view.
%
%      FrameDelay: s each GIF frame is shown. Default 0.1 (the last frame
%      is held 3 s).
%
%      TileWait: s to wait after each frame for the map tiles to arrive.
%      Default 0 for the speed view (the map does not move), 1 for the
%      follow view. The first frame always waits 3 s.
%
%      ShowTime: the time of the still picture (PngFile, or the figure
%      left open). Default: the end for the speed view; the moment of the
%      largest steering angle for the follow view.
%
%      TitleString: the title. Default: made from the drive.
%
%      GifFile: "" (default: no GIF) or the GIF file to write.
%
%      PngFile: "" (default: no PNG) or a PNG file for the still picture.
%
%      Visible: true to show the figure while drawing. Default: true when
%      FigNum is given, unless figures are hidden by default
%      (DefaultFigureVisible 'off', as in hidden test runs).
%
%      FigNum: the figure to draw in; it is left open, showing the still
%      picture. If [] (default) or -1, a hidden figure of its own is used
%      and closed at the end (use with GifFile or PngFile). -1 also skips
%      input checks.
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
	options.Visible = []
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
	if ~any(view == ["speed" "follow"])
		error('fcn_VD_plotDriveOnMap:view', 'View must be "speed" or "follow".');
	end
	if ~any(lower(string(options.ColorScheme)) == ["redgreen" "blue"])
		error('fcn_VD_plotDriveOnMap:colorScheme', 'ColorScheme must be "redgreen" or "blue".');
	end
	if view == "follow" && (~isstruct(options.VehicleParameters) || ~isfield(options.VehicleParameters, 'DistancesWheelbase'))
		error('fcn_VD_plotDriveOnMap:vehicleParameters', 'The follow view needs VehicleParameters (the standard structure).');
	end
	if ~isempty(options.SpeedPlan) && (~isstruct(options.SpeedPlan) || ~all(isfield(options.SpeedPlan, {'Path','Station','Speed'})))
		error('fcn_VD_plotDriveOnMap:speedPlan', 'SpeedPlan must be the structure from fcn_VD_planSpeedFrictionLimited (Path, Station, Speed), or [].');
	end
end

%% Main code starts here
metersPerSecondPerMph = 0.44704;
referenceLLA = [reshape(referenceLLA(1:2),1,2) 0];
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

% EDIT HERE: the speed colors, slowest first (red-yellow-green after
% ColorBrewer RdYlGn; the blue steps from the dataviz reference palette)
if lower(string(options.ColorScheme)) == "blue"
	rampHex = {'#1757ac','#2370cd','#338ced','#6aabf1','#9dc8f7','#cce3fd'};
else
	rampHex = {'#d73027','#f46d43','#fdae61','#e6c229','#a6d96a','#66bd63','#1a9850'};
end
rampRGB = cell2mat(cellfun(@(hex) sscanf(hex(2:end), '%2x%2x%2x')'/255, rampHex, 'UniformOutput', false)');
speedColormap = interp1(linspace(0,1,size(rampRGB,1)), rampRGB, linspace(0,1,256));
speedRange = [0 max(10*ceil(max(speedMph)/10), 10)];
creditText = 'Map data (c) OpenStreetMap contributors (ODbL). Vehicle: VDClass.';

basemapName = string(options.Basemap);
if strlength(basemapName) == 0
	if view == "speed", basemapName = "streets-dark"; else, basemapName = "satellite"; end
end
frameStep = options.FrameStep;
if isempty(frameStep)
	if view == "speed", frameStep = (timeHistory(end) - timeHistory(1))/49; else, frameStep = 0.5; end
end
tileWait = options.TileWait;
if isempty(tileWait)
	tileWait = double(view == "follow");
end
showTime = options.ShowTime;
if isempty(showTime)
	if view == "speed"
		showTime = timeHistory(end);
	else
		[~, mostSteering] = max(abs(steering));
		showTime = timeHistory(mostSteering);
	end
end
gifFile = string(options.GifFile);
pngFile = string(options.PngFile);

% The figure, hidden unless asked for
flagOwnFigure = isempty(options.FigNum) || flag_max_speed;
flagVisible = options.Visible;
if isempty(flagVisible)
	% As any new figure would be: shown, unless figures are hidden by default
	flagVisible = ~flagOwnFigure && strcmp(get(groot, 'DefaultFigureVisible'), 'on');
end
figHandle = fcn_INTERNAL_figure(flagOwnFigure, options.FigNum, flagVisible);

% Draw the view once, then move it to each time
if view == "speed"
	scene = fcn_INTERNAL_speedScene(figHandle, driveLatLon, speedMph, driveStation, options, basemapName, ...
		speedColormap, speedRange, creditText, timeHistory);
else
	scene = fcn_INTERNAL_followScene(figHandle, options, basemapName, speedColormap, speedRange, creditText, speedMph, driveLatLon);
end
vehicle = [];
if view == "follow"
	vehicle = fcn_VD_brushModelParameters(options.VehicleParameters, Model="dt7dof", FigNum=-1);
end
drawRow = @(row) fcn_INTERNAL_drawRow(scene, view, row, drive, driveLatLon, speedMph, driveStation, steering, ...
	timeHistory, vehicle, referenceLLA, options.WindowSize);

% The GIF
frameTimes = [];
if strlength(gifFile) > 0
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
drawRow(showRow);
drawnow;
if strlength(pngFile) > 0
	pause(max(tileWait, 1)); drawnow;
	exportgraphics(figHandle, pngFile, 'Resolution', 96);
end
if flagOwnFigure
	close(figHandle);
end

plotInfo = struct('DriveLatLon', driveLatLon, 'DriveStation', driveStation, 'FrameTimes', frameTimes, ...
	'FrameCount', numel(frameTimes), 'GifFile', gifFile, 'PngFile', pngFile);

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
function figHandle = fcn_INTERNAL_figure(flagOwnFigure, figNum, flagVisible)
% A hidden figure of its own, or the one asked for (figure(FigNum) would
% show a hidden figure, so it is found first)
onOff = {'off','on'};
if flagOwnFigure
	figHandle = figure('Visible', 'off', 'Name', 'fcn_VD_plotDriveOnMap');
else
	figHandle = findall(groot, 'Type', 'figure', 'Number', figNum);
	if isempty(figHandle)
		oldDefault = get(groot, 'DefaultFigureVisible');
		set(groot, 'DefaultFigureVisible', onOff{1+logical(flagVisible)});
		figHandle = figure(figNum);
		set(groot, 'DefaultFigureVisible', oldDefault);
	else
		figHandle = figHandle(1);
		set(figHandle, 'Visible', onOff{1+logical(flagVisible)});
	end
	clf(figHandle);
end
set(figHandle, 'Color', [1 1 1]);
end % Ends fcn_INTERNAL_figure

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
	speedColormap, speedRange, creditText, timeHistory)
% The speed view: the map above, the speed panel below
metersPerSecondPerMph = 0.44704;
set(figHandle, 'Position', [0 0 660 720]);
geoAxes = geoaxes(figHandle, 'Position', [0.09 0.36 0.78 0.58]);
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
colorBar = colorbar(geoAxes);
colorBar.Label.String = 'Vehicle speed (mph)';
scene.Car = geoplot(geoAxes, driveLatLon(1,1), driveLatLon(1,2), 'o', 'MarkerSize', 13, 'MarkerFaceColor', '#f2a600', 'MarkerEdgeColor', '#191919', 'LineWidth', 2);
labelColor = 'k';
if contains(basemapName, ["dark" "satellite"])
	labelColor = 'w';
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
end
title(geoAxes, titleString, 'FontSize', 10);

speedAxes = axes(figHandle, 'Position', [0.09 0.08 0.78 0.2]);
hold(speedAxes, 'on'); grid(speedAxes, 'on'); box(speedAxes, 'on');
legendNames = {};
if isempty(driveStation)
	panelX = timeHistory - timeHistory(1);
	xlabel(speedAxes, 'Time (s)');
else
	panelX = driveStation;
	plot(speedAxes, options.SpeedPlan.Station, options.SpeedPlan.Speed/metersPerSecondPerMph, '-', 'Color', '#9c9c9c', 'LineWidth', 2);
	legendNames{end+1} = 'speed plan';
	xlabel(speedAxes, 'Distance along the route (m)');
end
if ~isempty(options.SpeedLimits)
	if isscalar(options.SpeedLimits)
		plot(speedAxes, [min(panelX) max(panelX)], options.SpeedLimits*[1 1]/metersPerSecondPerMph, '--', 'Color', '#191919', 'LineWidth', 1);
	elseif ~isempty(options.SpeedPlan)
		plot(speedAxes, options.SpeedPlan.Station, options.SpeedLimits(:)/metersPerSecondPerMph, '--', 'Color', '#191919', 'LineWidth', 1);
	end
	legendNames{end+1} = 'speed limit';
end
scene.SpeedDots = scatter(speedAxes, panelX(1), speedMph(1), 12, speedMph(1), 'filled');
legendNames{end+1} = 'vehicle speed';
scene.PanelX = panelX;
colormap(speedAxes, speedColormap);
clim(speedAxes, speedRange);
xlim(speedAxes, [min(panelX) max(max(panelX), min(panelX)+1)]);
ylim(speedAxes, [0 1.3*speedRange(2)]);   % room above the curve for the time
ylabel(speedAxes, 'Speed (mph)');
legend(speedAxes, legendNames, 'Location', 'southoutside', 'Orientation', 'horizontal', 'AutoUpdate', 'off');
scene.TimeText = text(speedAxes, 0.01, 0.9, '', 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold', 'Color', '#191919');
annotation(figHandle, 'textbox', [0.01 0.0 0.98 0.025], 'String', creditText, 'EdgeColor', 'none', 'FontSize', 8, 'HorizontalAlignment', 'left');
% Every 5th row is close enough to read as a line
scene.TraceRows = (1:5:numel(speedMph))';
scene.GeoAxes = geoAxes;
end % Ends fcn_INTERNAL_speedScene

%% fcn_INTERNAL_followScene
function scene = fcn_INTERNAL_followScene(figHandle, options, basemapName, speedColormap, speedRange, creditText, speedMph, driveLatLon)
% The follow view: the camera window, the vehicle, its trail
set(figHandle, 'Position', [0 0 520 560]);
mapPosition = [0.2 0.1 0.62 0.8];
geoAxes = geoaxes(figHandle, 'Position', mapPosition);
geobasemap(geoAxes, basemapName);
hold(geoAxes, 'on');
if ~isempty(options.RouteLatLon)
	geoplot(geoAxes, options.RouteLatLon(:,1), options.RouteLatLon(:,2), ':', 'Color', 'w', 'LineWidth', 1);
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
colorBar.Position = [mapPosition(1)+mapPosition(3)+0.02 mapPosition(2) 0.035 mapPosition(4)];
geoAxes.InnerPosition = mapPosition;
scene.Body =geoplot(geoAxes, NaN, NaN, '-', 'Color', '#191919', 'LineWidth', 5);
scene.BodyFill = geoplot(geoAxes, NaN, NaN, '-', 'Color', '#f2a600', 'LineWidth', 3);
scene.Wheels = geoplot(geoAxes, NaN, NaN, '-', 'Color', '#191919', 'LineWidth', 6);
% Lined up on the left, so the title does not slide as its numbers change
scene.Info = annotation(figHandle, 'textbox', [mapPosition(1)-0.02 0.93 0.8 0.05], 'String', string(options.TitleString), 'EdgeColor', 'none', ...
	'FontSize', 11, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');
annotation(figHandle, 'textbox', [0.01 0.0 0.98 0.03], 'String', creditText, 'EdgeColor', 'none', 'FontSize', 8, 'HorizontalAlignment', 'left');
scene.TrailRows = (1:3:numel(speedMph))';
scene.GeoAxes = geoAxes;
scene.FlagOwnTitle = strlength(string(options.TitleString)) > 0;
end % Ends fcn_INTERNAL_followScene

%% fcn_INTERNAL_drawRow
function fcn_INTERNAL_drawRow(scene, view, row, drive, driveLatLon, speedMph, driveStation, steering, timeHistory, vehicle, referenceLLA, windowSize) %#ok<INUSD>
% Moves the drawing to one row of the drive
if view == "speed"
	shown = scene.TraceRows(scene.TraceRows <= row);
	set(scene.Trace, 'LatitudeData', driveLatLon(shown,1), 'LongitudeData', driveLatLon(shown,2), 'CData', speedMph(shown));
	set(scene.Car, 'LatitudeData', driveLatLon(row,1), 'LongitudeData', driveLatLon(row,2));
	set(scene.SpeedDots, 'XData', scene.PanelX(shown), 'YData', speedMph(shown), 'CData', speedMph(shown));
	set(scene.TimeText, 'String', sprintf('t = %.1f s, %.0f mph', timeHistory(row) - timeHistory(1), speedMph(row)));
	return;
end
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
	wheelAngle = heading + (ith_wheel <= 2)*steering(row);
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
		padded('%3.0f', speedMph(row)) ' mph    steering ' steeringText ' deg']);
end
end % Ends fcn_INTERNAL_drawRow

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
