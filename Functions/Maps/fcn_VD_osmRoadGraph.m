function roadNetwork = fcn_VD_osmRoadGraph(osmData, options)
%% fcn_VD_osmRoadGraph
% Turns the roads in map data read by fcn_VD_osmRead into a directed graph
% that a car may drive on: each piece of road between two map points is an
% edge, weighted by its length in meters. Only ways whose highway tag is a
% road type are used (footpaths, cycleways and steps are not), and roads
% closed to cars (access, motor_vehicle or vehicle = no or private) are
% left out. A one-way road gets an edge in its direction only (oneway=yes,
% true, 1, or a roundabout); oneway=-1 means one way AGAINST the order of
% its points; every other road gets an edge each way.
%
% Lengths treat the Earth as flat over the map, which is good to a few
% centimeters per kilometer over a campus or a town.
%
% FORMAT:
%
%      roadNetwork = fcn_VD_osmRoadGraph(osmData, (FigNum=...))
%
% INPUTS:
%
%      osmData: the structure from fcn_VD_osmRead.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the drivable roads (blue: two-way,
%      red: one-way) and the roads closed to cars (grey, dashed). If -1,
%      skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      roadNetwork: a structure with
%          Graph         : a digraph whose nodes are the rows of
%                          osmData.NodeLatLon (its Nodes table has
%                          Latitude and Longitude); its Edges table has
%                          EndNodes, Weight (length, m) and WayIndex (the
%                          row in osmData.Ways the edge comes from)
%          NodeLatLon    : osmData.NodeLatLon, kept here so a route can be
%                          found from the network alone
%          RoadNodes     : the nodes on the largest connected part of the
%                          network (a route starts and ends on these, so a
%                          parking lot cut off in the data is never chosen)
%          CountSkipped  : the number of road ways closed to cars
%          DrivableTypes : the highway types used (cell array of text)
%
% DEPENDENCIES:
%
%      (none; osmData comes from fcn_VD_osmRead)
%
% EXAMPLES:
%
%      osmData = fcn_VD_osmRead(fullfile('Data','OSM_PennStateUniversityPark', ...
%          'OSM_PennStateUniversityPark_2026_12_11.osm'));
%      roadNetwork = fcn_VD_osmRoadGraph(osmData);
%      fprintf('%d road pieces\n', numedges(roadNetwork.Graph));
%
%     See the script: script_test_fcn_VD_osmRoadGraph
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmRoadGraph
%   % * First write (W096, D129): from the prototype claudeRun_osm_route;
%   %   each edge now carries the way it came from in the graph itself.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmRoadGraph
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - Turn restrictions (OSM relations) are not used.

arguments
	osmData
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
	if ~isstruct(osmData) || ~all(isfield(osmData, {'NodeLatLon','Ways'}))
		error('fcn_VD_osmRoadGraph:osmData', 'osmData must be the structure from fcn_VD_osmRead (with NodeLatLon and Ways).');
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

% EDIT HERE: the OSM highway types a car may use, and the access values
% that close a road to cars
drivableTypes = {'motorway','trunk','primary','secondary','tertiary','unclassified', ...
	'residential','service','living_street','road','motorway_link','trunk_link', ...
	'primary_link','secondary_link','tertiary_link'};
closedValues = {'no','private'};

nodeLatLon = osmData.NodeLatLon;
ways = osmData.Ways;
edgeFrom = []; edgeTo = []; edgeWay = [];
skippedWays = [];
for ith_way = 1:numel(ways)
	tags = ways(ith_way).Tags;
	if ~isfield(tags,'highway') || ~ismember(tags.highway, drivableTypes)
		continue;
	end
	if (isfield(tags,'access') && ismember(tags.access, closedValues)) || ...
			(isfield(tags,'motor_vehicle') && ismember(tags.motor_vehicle, closedValues)) || ...
			(isfield(tags,'vehicle') && ismember(tags.vehicle, closedValues))
		skippedWays(end+1,1) = ith_way; %#ok<AGROW>
		continue;
	end
	indices = ways(ith_way).NodeIndices(:);
	if numel(indices) < 2
		continue;
	end
	fromIndices = indices(1:end-1);
	toIndices = indices(2:end);
	onewayValue = '';
	if isfield(tags,'oneway')
		onewayValue = tags.oneway;
	end
	if isfield(tags,'junction') && strcmp(tags.junction,'roundabout') && isempty(onewayValue)
		onewayValue = 'yes';
	end
	switch onewayValue
		case {'yes','true','1'}
			newFrom = fromIndices; newTo = toIndices;
		case '-1'
			newFrom = toIndices; newTo = fromIndices;
		otherwise
			newFrom = [fromIndices; toIndices]; newTo = [toIndices; fromIndices];
	end
	edgeFrom = [edgeFrom; newFrom]; %#ok<AGROW>
	edgeTo   = [edgeTo; newTo]; %#ok<AGROW>
	edgeWay  = [edgeWay; repmat(ith_way, numel(newFrom), 1)]; %#ok<AGROW>
end
if isempty(edgeFrom)
	error('fcn_VD_osmRoadGraph:noRoads', 'The map data has no roads a car may use.');
end

% Lengths in meters, Earth taken as flat over the map
metersPerDegreeLatitude = 111320;
metersPerDegreeLongitude = 111320*cosd(mean(nodeLatLon(:,1), 'omitnan'));
edgeLength = hypot((nodeLatLon(edgeTo,1) - nodeLatLon(edgeFrom,1))*metersPerDegreeLatitude, ...
	(nodeLatLon(edgeTo,2) - nodeLatLon(edgeFrom,2))*metersPerDegreeLongitude);
edgeTable = table([edgeFrom edgeTo], edgeLength, edgeWay, 'VariableNames', {'EndNodes','Weight','WayIndex'});
nodeTable = table(nodeLatLon(:,1), nodeLatLon(:,2), 'VariableNames', {'Latitude','Longitude'});
roadGraph = digraph(edgeTable, nodeTable);

% The largest connected part of the network
roadNodes = unique([edgeFrom; edgeTo]);
partOfNode = conncomp(roadGraph, 'Type', 'weak');
[~, largestPart] = max(accumarray(partOfNode(roadNodes)', 1));
roadNodes = roadNodes(partOfNode(roadNodes) == largestPart);

roadNetwork = struct('Graph', roadGraph, 'NodeLatLon', nodeLatLon, 'RoadNodes', roadNodes, ...
	'CountSkipped', numel(skippedWays), 'DrivableTypes', {drivableTypes});

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	isOneWay = ~ismember([edgeTo edgeFrom], [edgeFrom edgeTo], 'rows');
	twoWayLines = fcn_INTERNAL_segments(nodeLatLon, edgeFrom(~isOneWay), edgeTo(~isOneWay));
	oneWayLines = fcn_INTERNAL_segments(nodeLatLon, edgeFrom(isOneWay), edgeTo(isOneWay));
	closedLines = [];
	for ith_way = skippedWays'
		closedLines = [closedLines; nodeLatLon(ways(ith_way).NodeIndices,:); NaN NaN]; %#ok<AGROW>
	end
	legendNames = {};
	if ~isempty(closedLines)
		plot(axesHandle, closedLines(:,2), closedLines(:,1), '--', 'Color', [0.6 0.6 0.6]);
		legendNames{end+1} = 'closed to cars';
	end
	plot(axesHandle, twoWayLines(:,2), twoWayLines(:,1), '-', 'Color', [0.14 0.44 0.80], 'LineWidth', 1.5);
	legendNames{end+1} = 'two-way';
	if ~isempty(oneWayLines)
		plot(axesHandle, oneWayLines(:,2), oneWayLines(:,1), '-', 'Color', [0.84 0.19 0.15], 'LineWidth', 1.5);
		legendNames{end+1} = 'one-way';
	end
	legend(axesHandle, legendNames, 'Location', 'best');
	daspect(axesHandle, [1 cosd(mean(nodeLatLon(:,1), 'omitnan')) 1]);
	xlabel(axesHandle, 'Longitude (deg)');
	ylabel(axesHandle, 'Latitude (deg)');
	title(axesHandle, sprintf('fcn\\_VD\\_osmRoadGraph: %d road pieces, %d ways closed to cars', numedges(roadGraph), numel(skippedWays)));
	subtitle(axesHandle, 'Map data (c) OpenStreetMap contributors (ODbL)');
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

%% fcn_INTERNAL_segments
function lines = fcn_INTERNAL_segments(nodeLatLon, fromIndices, toIndices)
% Each edge as two points and a NaN row, so one plot call draws them all
numberOfEdges = numel(fromIndices);
lines = nan(3*numberOfEdges, 2);
lines(1:3:end,:) = nodeLatLon(fromIndices,:);
lines(2:3:end,:) = nodeLatLon(toIndices,:);
end % Ends fcn_INTERNAL_segments
