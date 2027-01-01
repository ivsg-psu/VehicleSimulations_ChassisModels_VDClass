% script_test_fcn_VD_osmRoadGraph.m
% tests fcn_VD_osmRoadGraph: the drivable road network of a map (W096).

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmRoadGraph
%   % * First write (W096). Each section makes its own inputs, so it
%   %   passes when run alone. Run from the repo root.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmRoadGraph
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: the Penn State campus roads
figNum = 10001;
titleString = sprintf('DEMO case: the Penn State campus roads a car may use');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

osmData = fcn_VD_osmRead(fullfile('Data','OSM_PennStateUniversityPark','OSM_PennStateUniversityPark_2026_12_11.osm'), FigNum=-1);
roadNetwork = fcn_VD_osmRoadGraph(osmData, FigNum=figNum);
fprintf(1,'   %d road pieces, %d ways closed to cars, %d road points on the connected network\n', ...
	numedges(roadNetwork.Graph), roadNetwork.CountSkipped, numel(roadNetwork.RoadNodes));
assert(numedges(roadNetwork.Graph) > 5000 && roadNetwork.CountSkipped == 68);   % 68: the W096 prototype's count
assert(all(roadNetwork.Graph.Edges.Weight >= 0));
assert(all(strcmp(arrayfun(@(way) osmData.Ways(way).Tags.highway, roadNetwork.Graph.Edges.WayIndex(1:200:end), 'UniformOutput', false), 'footway') == 0));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: one-way, two-way, reversed, roundabout, closed, footpath
figNum = 20001;
titleString = sprintf('TEST case: which edges each kind of road gives');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Points 1 to 7 along a line, 0.001 degrees of latitude (111.32 m) apart
nodeLatLon = [(0:6)'*0.001 zeros(7,1)];
makeWay = @(nodes, tags) struct('ID', 0, 'NodeIndices', nodes, 'Tags', tags);
ways = [makeWay([1 2], struct('highway','residential'));                                   % two-way
	makeWay([2 3], struct('highway','service','oneway','yes'));                            % one-way, 2 to 3
	makeWay([3 4], struct('highway','primary','oneway','-1'));                             % one-way, 4 to 3
	makeWay([4 5], struct('highway','tertiary','junction','roundabout'));                  % one-way, 4 to 5
	makeWay([5 6], struct('highway','residential','access','private'));                    % closed
	makeWay([5 6], struct('highway','residential','motor_vehicle','no'));                  % closed
	makeWay([1 7], struct('highway','footway'));                                           % not a road
	makeWay([6 7], struct('highway','unclassified'))];                                     % two-way, cut off
roadNetwork = fcn_VD_osmRoadGraph(struct('NodeLatLon', nodeLatLon, 'Ways', ways));
edges = sortrows([roadNetwork.Graph.Edges.EndNodes roadNetwork.Graph.Edges.WayIndex]);
assert(isequal(edges, sortrows([1 2 1; 2 1 1; 2 3 2; 4 3 3; 4 5 4; 6 7 8; 7 6 8])));
assert(all(abs(roadNetwork.Graph.Edges.Weight - 111.32) < 1E-6));
assert(roadNetwork.CountSkipped == 2);
assert(isequal(sort(roadNetwork.RoadNodes), (1:5)'));   % the piece 6-7 is cut off, so it is left out

%% TEST case: a map with no roads for cars is an error
figNum = 20002;
titleString = sprintf('TEST case: no roads');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
try
	fcn_VD_osmRoadGraph(struct('NodeLatLon', [0 0; 1 1], 'Ways', struct('ID',1,'NodeIndices',[1 2],'Tags',struct('highway','steps'))));
	error('script_test:noError', 'A map with no roads was accepted.');
catch thisError
	assert(strcmp(thisError.identifier, 'fcn_VD_osmRoadGraph:noRoads'));
end

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic fast mode - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum and FigNum=-1\n',figNum);
figure(figNum); close(figNum);

ways = struct('ID', 0, 'NodeIndices', [1 2], 'Tags', struct('highway','residential'));
osmData = struct('NodeLatLon', [0 0; 0.001 0], 'Ways', ways);
slowNetwork = fcn_VD_osmRoadGraph(osmData, FigNum=[]);
fastNetwork = fcn_VD_osmRoadGraph(osmData, FigNum=-1);
assert(isequal(slowNetwork.Graph.Edges, fastNetwork.Graph.Edges));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

%% Fail conditions
if 1==0
	%% Not the structure from fcn_VD_osmRead
	fcn_VD_osmRoadGraph(struct('Roads', []));
end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
