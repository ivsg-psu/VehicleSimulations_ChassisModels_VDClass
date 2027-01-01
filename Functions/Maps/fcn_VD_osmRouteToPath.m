function [referencePath, speedLimitAlongPath, referenceLLA, station] = fcn_VD_osmRouteToPath(route, options)
%% fcn_VD_osmRouteToPath
% Turns a route on the map (fcn_VD_osmRoute, latitude and longitude) into
% a reference path a vehicle model can follow: [X Y] in meters, X east and
% Y north (ENU, README C1), with a point every Spacing meters along the
% route, and the speed limit at each point. The origin (X = 0, Y = 0) is
% the route's first point unless another is given; the same origin turns
% the vehicle's X and Y back into latitude and longitude for a map
% (fcn_GPS_enu2lla).
%
% The path keeps the route's corners: each map point joins straight
% pieces. A car cannot follow a sharp corner exactly; the speed planner
% (fcn_VD_planSpeedFrictionLimited) rounds them first.
%
% FORMAT:
%
%      [referencePath, speedLimitAlongPath, referenceLLA, station] = ...
%          fcn_VD_osmRouteToPath(route, (Spacing=...), ...
%          (ReferenceLatLon=...), (FigNum=...))
%
% INPUTS:
%
%      route: the structure from fcn_VD_osmRoute (LatLon, SegmentLengths,
%      SegmentSpeedLimit are used).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Spacing: meters between path points (more than 0). Default 1.
%
%      ReferenceLatLon: 1 x 2 [latitude longitude] of the origin, degrees.
%      Default [] (the route's first point).
%
%      FigNum: a figure number to plot the path in meters, colored by speed
%      limit. If -1, skips input checks and plotting (fast mode). Default
%      [].
%
% OUTPUTS:
%
%      referencePath: N x 2 [X Y], m (a path, no time: README C8).
%
%      speedLimitAlongPath: N x 1 speed limit at each point, m/s (NaN where
%      the map gives none).
%
%      referenceLLA: 1 x 3 [latitude longitude altitude] of the origin
%      (altitude 0), for fcn_GPS_enu2lla.
%
%      station: N x 1 distance along the path of each point, m.
%
% DEPENDENCIES:
%
%      fcn_GPS_lla2enu (GPSClass)
%
% EXAMPLES:
%
%      % route from fcn_VD_osmRoute (see its EXAMPLES)
%      [referencePath, speedLimits, referenceLLA] = fcn_VD_osmRouteToPath(route);
%      plot(referencePath(:,1), referencePath(:,2)); axis equal
%
%     See the script: script_test_fcn_VD_osmRouteToPath
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmRouteToPath
%   % * First write (W096, D129): from the prototype claudeRun_osm_route.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmRouteToPath
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (none)

arguments
	route
	options.Spacing = 1
	options.ReferenceLatLon = []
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
	if ~isstruct(route) || ~all(isfield(route, {'LatLon','SegmentLengths','SegmentSpeedLimit'})) || size(route.LatLon,1) < 2
		error('fcn_VD_osmRouteToPath:route', 'route must be the structure from fcn_VD_osmRoute, with at least 2 points.');
	end
	if ~isnumeric(options.Spacing) || ~isscalar(options.Spacing) || ~(options.Spacing > 0)
		error('fcn_VD_osmRouteToPath:spacing', 'Spacing must be one number more than 0 (m).');
	end
	if ~isempty(options.ReferenceLatLon) && (~isnumeric(options.ReferenceLatLon) || numel(options.ReferenceLatLon) ~= 2)
		error('fcn_VD_osmRouteToPath:reference', 'ReferenceLatLon must be [latitude longitude] in degrees, or [].');
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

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
routeLatLon = route.LatLon;
if isempty(options.ReferenceLatLon)
	referenceLLA = [routeLatLon(1,:) 0];
else
	referenceLLA = [reshape(options.ReferenceLatLon,1,2) 0];
end
routeENU = fcn_GPS_lla2enu([routeLatLon zeros(size(routeLatLon,1),1)], referenceLLA);
routeStation = [0; cumsum(hypot(diff(routeENU(:,1)), diff(routeENU(:,2))))];
% A point repeated in the map data has zero length; drop it before
% interpolating
[routeStation, uniqueRows] = unique(routeStation);
station = (0:options.Spacing:routeStation(end))';
if station(end) < routeStation(end) - 1E-9
	station(end+1) = routeStation(end);   % always end at the route's end
end
referencePath = [interp1(routeStation, routeENU(uniqueRows,1), station) ...
	interp1(routeStation, routeENU(uniqueRows,2), station)];

% The speed limit of the piece each point lies on. The pieces' lengths
% (flat Earth) are scaled to the ENU length, so they line up exactly.
segmentStart = [0; cumsum(route.SegmentLengths(1:end-1))]*routeStation(end)/sum(route.SegmentLengths);
segmentOfPoint = discretize(station, [segmentStart; inf]);
speedLimitAlongPath = route.SegmentSpeedLimit(segmentOfPoint);
speedLimitAlongPath = speedLimitAlongPath(:);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	if all(isnan(speedLimitAlongPath))
		plot(axesHandle, referencePath(:,1), referencePath(:,2), 'b-', 'LineWidth', 2);
	else
		scatter(axesHandle, referencePath(:,1), referencePath(:,2), 12, speedLimitAlongPath/0.44704, 'filled');
		colorBar = colorbar(axesHandle);
		colorBar.Label.String = 'Speed limit (mph)';
	end
	plot(axesHandle, referencePath(1,1), referencePath(1,2), 'gs', 'MarkerFaceColor', 'g', 'MarkerSize', 10);
	plot(axesHandle, referencePath(end,1), referencePath(end,2), 'rp', 'MarkerFaceColor', 'r', 'MarkerSize', 14);
	axis(axesHandle, 'equal');
	xlabel(axesHandle, 'X, east (m)');
	ylabel(axesHandle, 'Y, north (m)');
	title(axesHandle, sprintf('fcn\\_VD\\_osmRouteToPath: %d points, %.0f m', size(referencePath,1), station(end)));
	subtitle(axesHandle, 'Map data (c) OpenStreetMap contributors (ODbL)');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
