% script_test_fcn_VD_osmRouteToPath.m
% tests fcn_VD_osmRouteToPath: a map route as a reference path in meters
% (W096).

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmRouteToPath
%   % * First write (W096). Each section makes its own inputs, so it
%   %   passes when run alone. Run from the repo root.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmRouteToPath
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

%% DEMO case: the campus route in meters
figNum = 10001;
titleString = sprintf('DEMO case: Reber Building to the Berkey Creamery, in meters');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

osmData = fcn_VD_osmRead(fullfile('Data','OSM_PennStateUniversityPark','OSM_PennStateUniversityPark_2026_12_11.osm'), FigNum=-1);
roadNetwork = fcn_VD_osmRoadGraph(osmData, FigNum=-1);
route = fcn_VD_osmRoute(osmData, roadNetwork, fcn_VD_osmFindPlace(osmData, "Reber Building"), ...
	fcn_VD_osmFindPlace(osmData, "Berkey Creamery"), FigNum=-1);
[referencePath, speedLimits, referenceLLA, station] = fcn_VD_osmRouteToPath(route, FigNum=figNum);
fprintf(1,'   %d points, %.1f m, ends at X = %.1f, Y = %.1f m\n', size(referencePath,1), station(end), referencePath(end,:));
assert(isequal(referenceLLA, [route.LatLon(1,:) 0]) && max(abs(referencePath(1,:))) < 1E-9);
assert(max(abs(referencePath(end,:) - [224.3 1158.9])) < 1);   % as the W096 prototype found
assert(abs(station(end) - route.Length)/route.Length < 0.005);  % flat Earth against ENU
assert(all(abs(speedLimits - 15*0.44704) < 1E-9) && numel(speedLimits) == size(referencePath,1));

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

%% TEST case: north, then east; speed limits change at the corner
figNum = 20001;
titleString = sprintf('TEST case: an L-shaped route, evenly spaced, limits in the right places');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

route = struct('LatLon', [40 -77; 40.001 -77; 40.001 -76.999], 'SegmentLengths', [111; 85], 'SegmentSpeedLimit', [10; NaN]);
[referencePath, speedLimits, referenceLLA, station] = fcn_VD_osmRouteToPath(route, Spacing=2);
assert(all(abs(diff(station(1:end-1)) - 2) < 1E-9) && station(end) - station(end-1) <= 2);   % every 2 m, then the end
assert(abs(referencePath(1,1)) < 1E-9 && abs(referencePath(1,2)) < 1E-9);
assert(referencePath(end,1) > 80 && referencePath(end,1) < 90);       % east by about 85 m
assert(abs(referencePath(end,2) - 111) < 1);                         % north by about 111 m
assert(all(abs(hypot(diff(referencePath(1:end-1,1)), diff(referencePath(1:end-1,2))) - 2) < 0.6));
corner = find(isnan(speedLimits), 1);
assert(all(speedLimits(1:corner-1) == 10) && all(isnan(speedLimits(corner:end))));
assert(abs(station(corner) - 111) < 3);                              % the limit changes at the corner
% Another origin moves the path without changing its shape
otherPath = fcn_VD_osmRouteToPath(route, Spacing=2, ReferenceLatLon=[39.99 -77.01]);
assert(max(abs(diff(otherPath) - diff(referencePath)), [], 'all') < 0.01);
assert(otherPath(1,1) > 800 && otherPath(1,2) > 1000);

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

route = struct('LatLon', [40 -77; 40.001 -77], 'SegmentLengths', 111, 'SegmentSpeedLimit', 10);
slowPath = fcn_VD_osmRouteToPath(route, FigNum=[]);
fastPath = fcn_VD_osmRouteToPath(route, FigNum=-1);
assert(isequal(slowPath, fastPath));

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
	%% A route of one point
	fcn_VD_osmRouteToPath(struct('LatLon', [40 -77], 'SegmentLengths', [], 'SegmentSpeedLimit', []));

	%% A spacing of zero
	fcn_VD_osmRouteToPath(struct('LatLon', [40 -77; 40.001 -77], 'SegmentLengths', 111, 'SegmentSpeedLimit', 10), Spacing=0);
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
