% script_test_fcn_VD_osmRoute.m
% tests fcn_VD_osmRoute: the shortest drivable route between two places,
% with road names and speed limits (W096).

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmRoute
%   % * First write (W096). Each section makes its own inputs, so it
%   %   passes when run alone. Run from the repo root.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmRoute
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

%% DEMO case: Reber Building to the Berkey Creamery
figNum = 10001;
titleString = sprintf('DEMO case: Reber Building to the Berkey Creamery');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

osmData = fcn_VD_osmRead(fullfile('Data','OSM_PennStateUniversityPark','OSM_PennStateUniversityPark_2026_12_11.osm'), FigNum=-1);
roadNetwork = fcn_VD_osmRoadGraph(osmData, FigNum=-1);
route = fcn_VD_osmRoute(osmData, roadNetwork, fcn_VD_osmFindPlace(osmData, "Reber Building"), ...
	fcn_VD_osmFindPlace(osmData, "Berkey Creamery"), FigNum=figNum);
fprintf(1,'   %.0f m, starts %.0f m from Reber and ends %.0f m from the Creamery: %s\n', route.Length, route.StartGap, route.EndGap, route.RoadSummary);
fprintf(1,'   speed limits along it (m/s): %s\n', mat2str(unique(route.SegmentSpeedLimit)', 4));
% As the W096 prototype found, checked against the map then
assert(abs(route.Length - 1476) < 2);
assert(route.RoadSummary == "North Burrowes Road -> Curtin Road");
assert(abs(route.StartGap - 30) < 2 && abs(route.EndGap - 31) < 2);
assert(all(abs(route.SegmentSpeedLimit - 15*0.44704) < 1E-9));   % 15 mph all the way
assert(size(route.LatLon,1) == numel(route.SegmentLengths) + 1);
assert(abs(sum(route.SegmentLengths) - route.Length) < 1E-6);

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

%% TEST case: the way back differs where a one-way road is in the way
figNum = 20001;
titleString = sprintf('TEST case: a one-way shortcut, used one way only; speed limits read in mph and km/h');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% At the equator, 0.001 degrees is 111.32 m. Points 1 and 3 are 222 m
% apart; the long way round is over point 2, and a one-way shortcut 1 -> 3
% runs over point 4, almost straight
nodeLatLon = [0 0; 0.001 0.001; 0 0.002; 0.0001 0.001];
makeWay = @(id, nodes, tags) struct('ID', id, 'NodeIndices', nodes, 'Tags', tags);
ways = [makeWay(1, [1 2], struct('highway','residential','name','Long Street','maxspeed','25 mph')); ...
	makeWay(2, [2 3], struct('highway','residential','name','Long Street')); ...
	makeWay(3, [1 4 3], struct('highway','service','oneway','yes','maxspeed','50')); ...
	makeWay(4, [1 3], struct('highway','residential','name','Wall Road','maxspeed','none'))];
osmData = struct('NodeLatLon', nodeLatLon, 'Ways', ways);
roadNetwork = fcn_VD_osmRoadGraph(osmData);
there = fcn_VD_osmRoute(osmData, roadNetwork, [0 0], [0 0.002]);
back = fcn_VD_osmRoute(osmData, roadNetwork, [0 0.002], [0 0]);
fprintf(1,'   there: %s; back: %s\n', there.RoadSummary, back.RoadSummary);
assert(isequal(there.NodeIndices', [1 3]));                  % Wall Road: straight, shorter than the bent shortcut
assert(isnan(there.SegmentSpeedLimit) && there.SegmentSpeedLimitText == "none");
% With Wall Road gone, the one-way shortcut is used one way only
osmData.Ways = ways(1:3);
roadNetwork = fcn_VD_osmRoadGraph(osmData);
there = fcn_VD_osmRoute(osmData, roadNetwork, [0 0.0001], [0 0.0019]);
back = fcn_VD_osmRoute(osmData, roadNetwork, [0 0.0019], [0 0.0001]);
fprintf(1,'   there: %s; back: %s\n', there.RoadSummary, back.RoadSummary);
assert(isequal(there.NodeIndices', [1 4 3]) && there.RoadSummary == "(unnamed service)");
assert(all(abs(there.SegmentSpeedLimit - 50/3.6) < 1E-9));          % a number alone is km/h
assert(isequal(back.NodeIndices', [3 2 1]) && back.RoadSummary == "Long Street");
assert(isnan(back.SegmentSpeedLimit(1)) && abs(back.SegmentSpeedLimit(2) - 25*0.44704) < 1E-9);
assert(abs(there.StartGap - 0.0001*111320) < 1E-3);   % the start moved to the nearest road point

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

osmData = struct('NodeLatLon', [0 0; 0 0.001], 'Ways', struct('ID', 1, 'NodeIndices', [1 2], 'Tags', struct('highway','residential')));
roadNetwork = fcn_VD_osmRoadGraph(osmData);
slowRoute = fcn_VD_osmRoute(osmData, roadNetwork, [0 0], [0 0.001], FigNum=[]);
fastRoute = fcn_VD_osmRoute(osmData, roadNetwork, [0 0], [0 0.001], FigNum=-1);
assert(isequaln(slowRoute, fastRoute));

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
	osmData = struct('NodeLatLon', [0 0; 0 0.001], 'Ways', struct('ID', 1, 'NodeIndices', [1 2], 'Tags', struct('highway','residential','oneway','yes')));
	roadNetwork = fcn_VD_osmRoadGraph(osmData);

	%% The wrong way down a one-way road: no route
	fcn_VD_osmRoute(osmData, roadNetwork, [0 0.001], [0 0]);

	%% A place that is not [latitude longitude]
	fcn_VD_osmRoute(osmData, roadNetwork, [100 0], [0 0]);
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
