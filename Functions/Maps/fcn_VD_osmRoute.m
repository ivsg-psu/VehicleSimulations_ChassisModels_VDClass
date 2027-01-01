function route = fcn_VD_osmRoute(osmData, roadNetwork, startLatLon, endLatLon, options)
%% fcn_VD_osmRoute
% Finds the shortest drivable route between two places on an OpenStreetMap
% road network (fcn_VD_osmRoadGraph), and says which roads it uses and
% the speed limit on each piece (the OSM maxspeed tag). Each end is moved
% to the nearest road point on the connected network first: a building's
% middle is not on a road, so the route starts at the road point closest
% to it, and the distance moved is given (StartGap, EndGap).
%
% The route is a list of map points, joined by straight pieces. To drive
% it, turn it into a reference path in meters with fcn_VD_osmRouteToPath.
%
% Speed limits: "25 mph" is read as mph; a number alone is km/h (the OSM
% rule); anything else ("none", "walk", no tag) gives NaN.
%
% FORMAT:
%
%      route = fcn_VD_osmRoute(osmData, roadNetwork, startLatLon, ...
%          endLatLon, (FigNum=...))
%
% INPUTS:
%
%      osmData: the structure from fcn_VD_osmRead (for road names and
%      speed limits).
%
%      roadNetwork: the structure from fcn_VD_osmRoadGraph.
%
%      startLatLon, endLatLon: 1 x 2 [latitude longitude], degrees, for
%      example from fcn_VD_osmFindPlace.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to draw the route on a street map (PlotRoad;
%      the map tiles need the internet), over every road colored by its
%      speed limit. If -1, skips input checks and plotting (fast mode).
%      Default [].
%
% OUTPUTS:
%
%      route: a structure with
%          LatLon               : M x 2 [latitude longitude] of the route's
%                                 map points, in driving order
%          NodeIndices          : M x 1, their rows in osmData.NodeLatLon
%          Length               : the route's length, m
%          SegmentLengths       : (M-1) x 1 length of each piece, m
%          SegmentWayIndex      : (M-1) x 1 row in osmData.Ways of each
%                                 piece
%          SegmentRoadNames     : (M-1) x 1 string, the road's name, or
%                                 "(unnamed <type>)"
%          SegmentSpeedLimitText: (M-1) x 1 string, the maxspeed tag as
%                                 written, "" if none
%          SegmentSpeedLimit    : (M-1) x 1 speed limit, m/s (NaN if none)
%          RoadSummary          : the roads in order, as text: "North
%                                 Burrowes Road -> Curtin Road"
%          StartLatLon, EndLatLon : the places given
%          StartGap, EndGap     : m from each place to its road point
%
% DEPENDENCIES:
%
%      fcn_plotRoad_plotLL (PlotRoad; only to plot)
%
% EXAMPLES:
%
%      osmData = fcn_VD_osmRead(fullfile('Data','OSM_PennStateUniversityPark', ...
%          'OSM_PennStateUniversityPark_2026_12_11.osm'));
%      roadNetwork = fcn_VD_osmRoadGraph(osmData);
%      route = fcn_VD_osmRoute(osmData, roadNetwork, ...
%          fcn_VD_osmFindPlace(osmData, "Reber Building"), ...
%          fcn_VD_osmFindPlace(osmData, "Berkey Creamery"));
%      fprintf('%.0f m: %s\n', route.Length, route.RoadSummary);
%
%     See the script: script_test_fcn_VD_osmRoute
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmRoute
%   % * First write (W096, D129): from the prototype claudeRun_osm_route
%   %   (route, road names, speed limits, the speed-limit map).
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmRoute
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - Fastest route (length / speed limit) as an option beside shortest.

arguments
	osmData
	roadNetwork
	startLatLon
	endLatLon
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
	if ~isstruct(osmData) || ~isfield(osmData, 'Ways')
		error('fcn_VD_osmRoute:osmData', 'osmData must be the structure from fcn_VD_osmRead.');
	end
	if ~isstruct(roadNetwork) || ~all(isfield(roadNetwork, {'Graph','RoadNodes','NodeLatLon'}))
		error('fcn_VD_osmRoute:roadNetwork', 'roadNetwork must be the structure from fcn_VD_osmRoadGraph.');
	end
	for placeLatLon = {startLatLon, endLatLon}
		if ~isnumeric(placeLatLon{1}) || numel(placeLatLon{1}) ~= 2 || any(~isfinite(placeLatLon{1})) || abs(placeLatLon{1}(1)) > 90
			error('fcn_VD_osmRoute:latLon', 'startLatLon and endLatLon must each be [latitude longitude] in degrees.');
		end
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
nodeLatLon = roadNetwork.NodeLatLon;
metersPerDegreeLatitude = 111320;
metersPerDegreeLongitude = 111320*cosd(mean(nodeLatLon(:,1), 'omitnan'));
startLatLon = reshape(startLatLon, 1, 2);
endLatLon = reshape(endLatLon, 1, 2);
[startNode, startGap] = fcn_INTERNAL_nearestNode(startLatLon, roadNetwork.RoadNodes, nodeLatLon, metersPerDegreeLatitude, metersPerDegreeLongitude);
[endNode, endGap] = fcn_INTERNAL_nearestNode(endLatLon, roadNetwork.RoadNodes, nodeLatLon, metersPerDegreeLatitude, metersPerDegreeLongitude);

[routeNodes, routeLength, routeEdges] = shortestpath(roadNetwork.Graph, startNode, endNode);
if isempty(routeNodes)
	error('fcn_VD_osmRoute:noRoute', 'No drivable route joins the two places (check one-way roads).');
end
routeNodes = routeNodes(:);
routeEdges = routeEdges(:);
segmentWay = roadNetwork.Graph.Edges.WayIndex(routeEdges);
numberOfSegments = numel(routeEdges);
roadNames = strings(numberOfSegments,1);
speedText = strings(numberOfSegments,1);
speedLimit = nan(numberOfSegments,1);
for ith_segment = 1:numberOfSegments
	tags = osmData.Ways(segmentWay(ith_segment)).Tags;
	if isfield(tags,'name')
		roadNames(ith_segment) = tags.name;
	else
		roadNames(ith_segment) = sprintf('(unnamed %s)', tags.highway);
	end
	if isfield(tags,'maxspeed')
		speedText(ith_segment) = tags.maxspeed;
		speedLimit(ith_segment) = fcn_INTERNAL_speedLimit(tags.maxspeed);
	end
end
newRoad = [true; roadNames(2:end) ~= roadNames(1:end-1)];

route = struct();
route.LatLon = nodeLatLon(routeNodes,:);
route.NodeIndices = routeNodes;
route.Length = routeLength;
route.SegmentLengths = roadNetwork.Graph.Edges.Weight(routeEdges);
route.SegmentWayIndex = segmentWay;
route.SegmentRoadNames = roadNames;
route.SegmentSpeedLimitText = speedText;
route.SegmentSpeedLimit = speedLimit;
route.RoadSummary = strjoin(roadNames(newRoad), ' -> ');
route.StartLatLon = startLatLon;
route.EndLatLon = endLatLon;
route.StartGap = startGap;
route.EndGap = endGap;

%% Plot the results (for debugging)?
if flag_do_plots
	fcn_INTERNAL_plotRoute(route, osmData, roadNetwork, options.FigNum);
end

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

%% fcn_INTERNAL_nearestNode
function [nearestNode, gap] = fcn_INTERNAL_nearestNode(placeLatLon, roadNodes, nodeLatLon, metersPerDegreeLatitude, metersPerDegreeLongitude)
% The road point closest to a place, and how far it is, m
distances = hypot((nodeLatLon(roadNodes,1) - placeLatLon(1))*metersPerDegreeLatitude, ...
	(nodeLatLon(roadNodes,2) - placeLatLon(2))*metersPerDegreeLongitude);
[gap, best] = min(distances);
nearestNode = roadNodes(best);
end % Ends fcn_INTERNAL_nearestNode

%% fcn_INTERNAL_speedLimit
function speedLimit = fcn_INTERNAL_speedLimit(maxspeedText)
% OSM maxspeed: "25 mph", or a number alone in km/h; anything else NaN.
% Result in m/s.
metersPerSecondPerMph = 0.44704;
number = str2double(regexp(maxspeedText, '^\s*([\d.]+)', 'tokens', 'once'));
if isempty(number) || isnan(number)
	speedLimit = NaN;
elseif contains(maxspeedText, 'mph')
	speedLimit = number*metersPerSecondPerMph;
else
	speedLimit = number/3.6;
end
end % Ends fcn_INTERNAL_speedLimit

%% fcn_INTERNAL_plotRoute
function fcn_INTERNAL_plotRoute(route, osmData, roadNetwork, figNum)
% The route on a street map (PlotRoad), over every drivable road that has
% a speed limit, colored by that limit (one hue, light = slower)
metersPerSecondPerMph = 0.44704;
blueSteps = {'#84b9f3','#519ced','#2370cd','#1757ac','#0f4a96'};
networkWays = []; networkLimits = [];
for ith_way = 1:numel(osmData.Ways)
	tags = osmData.Ways(ith_way).Tags;
	if isfield(tags,'highway') && ismember(tags.highway, roadNetwork.DrivableTypes) && isfield(tags,'maxspeed')
		networkWays(end+1,1) = ith_way; %#ok<AGROW>
		networkLimits(end+1,1) = round(fcn_INTERNAL_speedLimit(tags.maxspeed)/metersPerSecondPerMph); %#ok<AGROW>
	end
end
keep = ~isnan(networkLimits);
networkWays = networkWays(keep);
networkLimits = networkLimits(keep);
routeLimitsMph = round(route.SegmentSpeedLimit/metersPerSecondPerMph);
distinctLimits = unique([networkLimits; routeLimitsMph(~isnan(routeLimitsMph))]);
if numel(distinctLimits) <= 1
	limitColors = {'#2370cd'};
else
	limitColors = blueSteps(round(linspace(1, numel(blueSteps), numel(distinctLimits))));
end

fcn_plotRoad_plotLL(route.LatLon, struct('Color',[0.6 0.6 0.6],'LineWidth',1,'LineStyle','-'), figNum);
figHandle = findall(groot, 'Type', 'figure', 'Number', figNum);
geoAxes = findall(figHandle, 'Type', 'geoaxes');
geobasemap(geoAxes, 'streets');
hold(geoAxes, 'on');
allLatLon = [route.LatLon; route.StartLatLon; route.EndLatLon];
pad = 0.0008;
geolimits(geoAxes, [min(allLatLon(:,1))-pad max(allLatLon(:,1))+pad], [min(allLatLon(:,2))-pad max(allLatLon(:,2))+pad]);
legendHandles = gobjects(0);
legendNames = {};
for ith_limit = 1:numel(distinctLimits)
	theseWays = networkWays(networkLimits == distinctLimits(ith_limit));
	lineLatLon = [];
	for ith_way = theseWays'
		lineLatLon = [lineLatLon; osmData.NodeLatLon(osmData.Ways(ith_way).NodeIndices,:); NaN NaN]; %#ok<AGROW>
	end
	if isempty(lineLatLon)
		continue;
	end
	legendHandles(end+1) = geoplot(geoAxes, lineLatLon(:,1), lineLatLon(:,2), '-', 'Color', limitColors{ith_limit}, 'LineWidth', 2.5); %#ok<AGROW>
	legendNames{end+1} = sprintf('%g mph', distinctLimits(ith_limit)); %#ok<AGROW>
end
% The route: a dark outline, then each piece in its limit's color
legendHandles(end+1) = geoplot(geoAxes, route.LatLon(:,1), route.LatLon(:,2), '-', 'Color', '#191919', 'LineWidth', 10);
legendNames{end+1} = 'route (dark outline)';
for ith_segment = 1:numel(routeLimitsMph)
	segmentLatLon = route.LatLon(ith_segment:ith_segment+1,:);
	if isnan(routeLimitsMph(ith_segment))
		geoplot(geoAxes, segmentLatLon(:,1), segmentLatLon(:,2), '--', 'Color', '#666666', 'LineWidth', 4);
	else
		geoplot(geoAxes, segmentLatLon(:,1), segmentLatLon(:,2), '-', 'Color', limitColors{distinctLimits == routeLimitsMph(ith_segment)}, 'LineWidth', 6);
	end
end
geoplot(geoAxes, route.StartLatLon(1), route.StartLatLon(2), 's', 'MarkerSize', 12, 'MarkerFaceColor', [0 0.6 0], 'MarkerEdgeColor', 'k');
geoplot(geoAxes, route.EndLatLon(1), route.EndLatLon(2), 'p', 'MarkerSize', 18, 'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
legend(geoAxes, legendHandles, legendNames, 'Location', 'southwest', 'AutoUpdate', 'off');
title(geoAxes, sprintf('fcn\\_VD\\_osmRoute: %.0f m, %s', route.Length, route.RoadSummary), 'FontSize', 10);
subtitle(geoAxes, 'Roads colored by speed limit (OSM maxspeed). Map data (c) OpenStreetMap contributors (ODbL)', 'FontSize', 8);
end % Ends fcn_INTERNAL_plotRoute
