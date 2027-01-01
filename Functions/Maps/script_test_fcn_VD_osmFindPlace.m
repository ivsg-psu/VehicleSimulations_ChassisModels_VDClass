% script_test_fcn_VD_osmFindPlace.m
% tests fcn_VD_osmFindPlace: finding a place by name on a map (W096).

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmFindPlace
%   % * First write (W096). Each section makes its own inputs, so it
%   %   passes when run alone. Run from the repo root.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmFindPlace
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

%% DEMO case: two campus buildings
figNum = 10001;
titleString = sprintf('DEMO case: the Reber Building and the Berkey Creamery');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

osmData = fcn_VD_osmRead(fullfile('Data','OSM_PennStateUniversityPark','OSM_PennStateUniversityPark_2026_12_11.osm'), FigNum=-1);
[reberLatLon, reberName] = fcn_VD_osmFindPlace(osmData, "Reber Building", FigNum=figNum);
[creameryLatLon, creameryName] = fcn_VD_osmFindPlace(osmData, "berkey creamery");
fprintf(1,'   %s: %.6f, %.6f;  %s: %.6f, %.6f\n', reberName, reberLatLon, creameryName, creameryLatLon);
assert(max(abs(reberLatLon - [40.793427 -77.864420])) < 1E-5);      % as the W096 prototype found them
assert(max(abs(creameryLatLon - [40.803711 -77.862409])) < 1E-5);
assert(creameryName == "Berkey Creamery");                          % any case; the map's own spelling back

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

%% TEST case: exact first, then a unique part; several matches is an error
figNum = 20001;
titleString = sprintf('TEST case: exact, part of a name, ambiguous, missing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

osmData = struct('Places', [ ...
	struct('Name', "Old Main", 'LatLon', [1 1], 'Type', "way", 'Index', 1); ...
	struct('Name', "Main", 'LatLon', [2 2], 'Type', "node", 'Index', 2); ...
	struct('Name', "Hub Building", 'LatLon', [3 3], 'Type', "way", 'Index', 3); ...
	struct('Name', "Hub Garage", 'LatLon', [4 4], 'Type', "way", 'Index', 4); ...
	struct('Name', "Hub Garage", 'LatLon', [5 5], 'Type', "node", 'Index', 5)]);
[latLon, ~, index] = fcn_VD_osmFindPlace(osmData, "main");
assert(isequal(latLon, [2 2]) && index == 2);             % the exact name wins over "Old Main"
[latLon, name] = fcn_VD_osmFindPlace(osmData, "old");
assert(isequal(latLon, [1 1]) && name == "Old Main");     % a unique part of a name
latLon = fcn_VD_osmFindPlace(osmData, "garage");
assert(isequal(latLon, [4 4]));                           % the same name twice: the first
try
	fcn_VD_osmFindPlace(osmData, "hub");
	error('script_test:noError', 'An ambiguous name was accepted.');
catch thisError
	assert(strcmp(thisError.identifier, 'fcn_VD_osmFindPlace:ambiguous') && contains(thisError.message, 'Hub Building; Hub Garage'));
end
try
	fcn_VD_osmFindPlace(osmData, "Library");
	error('script_test:noError', 'A missing name was accepted.');
catch thisError
	assert(strcmp(thisError.identifier, 'fcn_VD_osmFindPlace:notFound'));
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
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

osmData = struct('Places', struct('Name', "Old Main", 'LatLon', [1 1], 'Type', "way", 'Index', 1));
assert(isequal(fcn_VD_osmFindPlace(osmData, "Old Main", FigNum=-1), [1 1]));
assert(isequal(fcn_VD_osmFindPlace(osmData, 'Old Main', FigNum=[]), [1 1]));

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
	%% Two names at once
	fcn_VD_osmFindPlace(struct('Places', []), ["A" "B"]);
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
