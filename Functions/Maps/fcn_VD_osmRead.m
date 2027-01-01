function osmData = fcn_VD_osmRead(osmFile, options)
%% fcn_VD_osmRead
% Reads an OpenStreetMap (OSM) XML file, as saved from the Overpass API or
% from openstreetmap.org's "Export", into one MATLAB structure: every
% point (node) with its latitude and longitude, every line (way) with the
% points it joins and its tags (highway type, name, speed limit, one-way,
% access), and every named place (a building, a shop, a road), so a place
% can be found by name (fcn_VD_osmFindPlace) and the roads turned into a
% graph (fcn_VD_osmRoadGraph). Nothing in the file is changed.
%
% The file is read as text with regular expressions; no toolbox is needed.
% Relations (bus routes, multipolygons) are not read.
%
% Map data from OpenStreetMap is (c) OpenStreetMap contributors, under the
% Open Database License (ODbL): any figure or data made from it must say
% so (D130).
%
% FORMAT:
%
%      osmData = fcn_VD_osmRead(osmFile, (FigNum=...))
%
% INPUTS:
%
%      osmFile: the full name of an .osm file (text, XML), for example
%      fullfile('Data','OSM_PennStateUniversityPark', ...
%      'OSM_PennStateUniversityPark_2026_12_11.osm').
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot every road and path in the file
%      (longitude across, latitude up, no map behind). If -1, skips input
%      checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      osmData: a structure with
%          FileName      : the file read
%          DataTimestamp : the time of the OSM data, as the file states it
%                          (the Overpass "osm_base" stamp), or "" if none
%          NodeIDs       : N x 1 OSM ID of each point
%          NodeLatLon    : N x 2 [latitude longitude] of each point, degrees
%          Ways          : W x 1 structure array, one per way, with
%                          ID          : its OSM ID
%                          NodeIndices : the rows of NodeLatLon it joins,
%                                        in order (points missing from the
%                                        file are left out)
%                          Tags        : a structure, one field per tag
%                                        (key made a valid MATLAB name:
%                                        "name:en" becomes name_en), values
%                                        as text
%          Places        : P x 1 structure array of everything with a name
%                          tag, points first, then ways, in file order:
%                          Name   : the name
%                          LatLon : 1 x 2, the point, or the middle (mean
%                                   of the corners) of a way's outline
%                          Type   : "node" or "way"
%                          Index  : its row in NodeIDs, or in Ways
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      osmData = fcn_VD_osmRead(fullfile('Data','OSM_PennStateUniversityPark', ...
%          'OSM_PennStateUniversityPark_2026_12_11.osm'));
%      fprintf('%d points, %d ways, %d named places\n', numel(osmData.NodeIDs), ...
%          numel(osmData.Ways), numel(osmData.Places));
%
%     See the script: script_test_fcn_VD_osmRead
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmRead
%   % * First write (W096, D129): from the prototype
%   %   claudeRun_osm_route, made to read attributes in any order and to
%   %   collect named places.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmRead
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - Relations (turn restrictions) if routing ever needs them.

arguments
	osmFile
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
	if ~(ischar(osmFile) || isstring(osmFile)) || ~isfile(osmFile)
		error('fcn_VD_osmRead:file', 'osmFile must be the name of a file that exists.');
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
osmText = fileread(osmFile);
if ~contains(osmText, '<osm')
	error('fcn_VD_osmRead:notOSM', 'The file is not OpenStreetMap XML (no <osm> element): %s', osmFile);
end

% Every point: its attributes, in any order
nodeAttributes = regexp(osmText, '<node\s([^>]*)>', 'tokens');
nodeAttributes = [nodeAttributes{:}]';
nodeIDs = fcn_INTERNAL_attributeNumber(nodeAttributes, 'id');
nodeLatLon = [fcn_INTERNAL_attributeNumber(nodeAttributes, 'lat') fcn_INTERNAL_attributeNumber(nodeAttributes, 'lon')];

% Every way: its points and its tags
wayTokens = regexp(osmText, '<way\s([^>]*[^/])>(.*?)</way>', 'tokens');
numberOfWays = numel(wayTokens);
ways = struct('ID', cell(numberOfWays,1), 'NodeIndices', [], 'Tags', []);
for ith_way = 1:numberOfWays
	wayBody = wayTokens{ith_way}{2};
	refTokens = regexp(wayBody, '<nd\s+ref="(-?\d+)"', 'tokens');
	[~, nodeIndices] = ismember(str2double([refTokens{:}]), nodeIDs);
	ways(ith_way).ID = fcn_INTERNAL_attributeNumber(wayTokens{ith_way}(1), 'id');
	ways(ith_way).NodeIndices = nodeIndices(nodeIndices > 0)';
	ways(ith_way).Tags = fcn_INTERNAL_tags(wayBody);
end

% Named places: points with a name tag (in file order), then named ways
places = struct('Name', {}, 'LatLon', {}, 'Type', {}, 'Index', {});
taggedNodes = regexp(osmText, '<node\s([^>]*[^/])>(.*?)</node>', 'tokens');
for ith_node = 1:numel(taggedNodes)
	tags = fcn_INTERNAL_tags(taggedNodes{ith_node}{2});
	if isfield(tags, 'name')
		nodeRow = find(nodeIDs == fcn_INTERNAL_attributeNumber(taggedNodes{ith_node}(1), 'id'), 1);
		places(end+1,1) = struct('Name', string(tags.name), 'LatLon', nodeLatLon(nodeRow,:), 'Type', "node", 'Index', nodeRow); %#ok<AGROW>
	end
end
for ith_way = 1:numberOfWays
	if isfield(ways(ith_way).Tags, 'name') && ~isempty(ways(ith_way).NodeIndices)
		% The middle of the outline: mean of its corners, each counted once
		% (a closed outline repeats its first point at the end)
		corners = unique(ways(ith_way).NodeIndices);
		places(end+1,1) = struct('Name', string(ways(ith_way).Tags.name), ...
			'LatLon', mean(nodeLatLon(corners,:),1), 'Type', "way", 'Index', ith_way); %#ok<AGROW>
	end
end

timestamp = regexp(osmText, '<meta\s[^>]*osm_base="([^"]+)"', 'tokens', 'once');
if isempty(timestamp)
	timestamp = "";
else
	timestamp = string(timestamp{1});
end

osmData = struct('FileName', string(osmFile), 'DataTimestamp', timestamp, 'NodeIDs', nodeIDs, ...
	'NodeLatLon', nodeLatLon, 'Ways', ways, 'Places', places);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	isRoad = arrayfun(@(way) isfield(way.Tags, 'highway'), ways);
	lineLatLon = [];
	for ith_way = find(isRoad)'
		lineLatLon = [lineLatLon; nodeLatLon(ways(ith_way).NodeIndices,:); NaN NaN]; %#ok<AGROW>
	end
	if ~isempty(lineLatLon)
		plot(axesHandle, lineLatLon(:,2), lineLatLon(:,1), '-', 'Color', [0.5 0.5 0.5]);
	end
	% A degree of longitude is shorter than a degree of latitude away
	% from the equator: scale so the map is not stretched
	daspect(axesHandle, [1 cosd(mean(nodeLatLon(:,1), 'omitnan')) 1]);
	xlabel(axesHandle, 'Longitude (deg)');
	ylabel(axesHandle, 'Latitude (deg)');
	title(axesHandle, sprintf('fcn\\_VD\\_osmRead: %d roads and paths, %d named places', sum(isRoad), numel(places)));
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

%% fcn_INTERNAL_attributeNumber
function values = fcn_INTERNAL_attributeNumber(attributeTexts, attributeName)
% One number from each element's attribute text, e.g. id="123". The name
% must start the text or follow a space, so "id" does not match "uid".
tokens = regexp(attributeTexts, ['(?:^|\s)' attributeName '="([^"]*)"'], 'tokens', 'once');
values = nan(numel(tokens),1);
for ith_item = 1:numel(tokens)
	if ~isempty(tokens{ith_item})
		values(ith_item) = str2double(tokens{ith_item}{1});
	end
end
end % Ends fcn_INTERNAL_attributeNumber

%% fcn_INTERNAL_tags
function tags = fcn_INTERNAL_tags(elementBody)
% The <tag k="..." v="..."/> lines of one element, as a structure
tagTokens = regexp(elementBody, '<tag\s+k="([^"]*)"\s+v="([^"]*)"', 'tokens');
tags = struct();
for ith_tag = 1:numel(tagTokens)
	value = tagTokens{ith_tag}{2};
	% The five characters XML writes as entities
	value = strrep(strrep(strrep(strrep(strrep(value, '&quot;', '"'), '&apos;', ''''), '&lt;', '<'), '&gt;', '>'), '&amp;', '&');
	value = strrep(value, '&#39;', '''');
	tags.(matlab.lang.makeValidName(tagTokens{ith_tag}{1})) = value;
end
end % Ends fcn_INTERNAL_tags
