% script_test_fcn_VD_osmRead.m
% tests fcn_VD_osmRead: reading OpenStreetMap XML (W096).

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmRead
%   % * First write (W096). Each section makes its own inputs, so it
%   %   passes when run alone. Run from the repo root.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_osmRead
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

%% DEMO case: the Penn State campus
figNum = 10001;
titleString = sprintf('DEMO case: the Penn State campus map');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

osmData = fcn_VD_osmRead(fullfile('Data','OSM_PennStateUniversityPark','OSM_PennStateUniversityPark_2026_12_11.osm'), FigNum=figNum);
fprintf(1,'   %d points, %d ways, %d named places; data of %s\n', numel(osmData.NodeIDs), numel(osmData.Ways), ...
	numel(osmData.Places), osmData.DataTimestamp);
assert(numel(osmData.NodeIDs) == 31337 && numel(osmData.Ways) == 7581);
assert(all(isfinite(osmData.NodeLatLon), 'all'));
assert(startsWith(osmData.DataTimestamp, "2026-12-11"));
assert(any([osmData.Places.Name] == "Reber Building"));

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

%% TEST case: a tiny map with every kind of element
figNum = 20001;
titleString = sprintf('TEST case: a hand-made map, read exactly');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

osmFile = fullfile(tempdir, 'script_test_fcn_VD_osmRead_tiny.osm');
fileID = fopen(osmFile, 'w');
fprintf(fileID, '%s\n', '<?xml version="1.0"?>', '<osm version="0.6">', '<meta osm_base="2020-01-02T03:04:05Z"/>', ...
	'<node id="1" lat="40.1" lon="-77.1"/>', ...
	'<node uid="99" lon="-77.2" lat="40.2" id="2">', '<tag k="name" v="Bob&apos;s &amp; Co"/>', '</node>', ...
	'<node id="3" lat="40.3" lon="-77.3"/>', ...
	'<way id="10" uid="7">', '<nd ref="1"/>', '<nd ref="2"/>', '<nd ref="3"/>', '<nd ref="1"/>', '<nd ref="555"/>', ...
	'<tag k="highway" v="residential"/>', '<tag k="name:en" v="Main Street"/>', '<tag k="name" v="Main St"/>', '</way>', '</osm>');
fclose(fileID);
osmData = fcn_VD_osmRead(osmFile);   % (the file stays in the temp folder, written over each run)
assert(isequal(osmData.NodeIDs, [1;2;3]));
assert(isequal(osmData.NodeLatLon, [40.1 -77.1; 40.2 -77.2; 40.3 -77.3]));   % attributes in any order; uid is not id
assert(osmData.DataTimestamp == "2020-01-02T03:04:05Z");
assert(osmData.Ways(1).ID == 10 && isequal(osmData.Ways(1).NodeIndices(:)', [1 2 3 1]));   % the missing point 555 is left out
assert(strcmp(osmData.Ways(1).Tags.highway, 'residential') && strcmp(osmData.Ways(1).Tags.name_en, 'Main Street'));
assert(numel(osmData.Places) == 2);
assert(osmData.Places(1).Name == "Bob's & Co" && osmData.Places(1).Type == "node");   % XML characters decoded
assert(osmData.Places(2).Name == "Main St" && max(abs(osmData.Places(2).LatLon - [40.2 -77.2])) < 1E-12);   % middle of three corners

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

osmFile = fullfile('Data','OSM_PennStateUniversityPark','OSM_PennStateUniversityPark_2026_12_11.osm');
tic; slowData = fcn_VD_osmRead(osmFile, FigNum=[]); slowTime = toc;
tic; fastData = fcn_VD_osmRead(osmFile, FigNum=-1); fastTime = toc;
fprintf(1,'   read in %.1f s (checks on) and %.1f s (fast mode)\n', slowTime, fastTime);
assert(isequaln(slowData, fastData));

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
	%% A file that does not exist
	fcn_VD_osmRead("noSuchFile.osm");

	%% A file that is not OSM
	fcn_VD_osmRead(which('fcn_VD_osmRead'));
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
