% script_test_fcn_VD_roadSurfaceRandomHeight.m
% tests fcn_VD_roadSurfaceRandomHeight.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadSurfaceRandomHeight
%   % * First write (W180)

% TO-DO:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: 100 m of random road
figNum = 10001;
titleString = sprintf('DEMO case: 100 m of random road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The call, exactly as you would type it:
%   stations  - the places along the road, in m
%   RMSHeight - the road's roughness, in m
%   Seed      - which random road; the same number gives the same road
%   FigNum    - the figure to draw in
stations = (0:0.05:100)';
[roadHeights, roadSlopes] = fcn_VD_roadSurfaceRandomHeight(stations, RMSHeight=0.03, Seed=4, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(size(roadHeights), size(stations)) && isequal(size(roadSlopes), size(stations)));
assert(numel(findobj(figHandle,'Type','axes')) == 2);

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
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: the slope is the height's slope
figNum = 20001;
titleString = sprintf('TEST case: the slope is the height''s slope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

stations = (0:0.5:200)';
[~, roadSlopes] = fcn_VD_roadSurfaceRandomHeight(stations, Seed=2);
heightsAhead = fcn_VD_roadSurfaceRandomHeight(stations + 1E-4, Seed=2);
heightsBehind = fcn_VD_roadSurfaceRandomHeight(stations - 1E-4, Seed=2);
assert(max(abs((heightsAhead - heightsBehind)/2E-4 - roadSlopes)) < 1E-7);

%% TEST case: over a long road the roughness is the one asked for
figNum = 20002;
titleString = sprintf('TEST case: over a long road the roughness is the one asked for');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

longRoad = (0:0.2:20000)';
for seed = [0 1 7]
	roadHeights = fcn_VD_roadSurfaceRandomHeight(longRoad, RMSHeight=0.03, Seed=seed);
	assert(abs(sqrt(mean(roadHeights.^2))/0.03 - 1) < 0.02);
	assert(abs(mean(roadHeights)) < 0.001);
end

%% TEST case: a seed always gives the same road, another seed another road, and rand is left alone
figNum = 20003;
titleString = sprintf('TEST case: a seed always gives the same road, another seed another road, and rand is left alone');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

stateBefore = rng;
firstRoad = fcn_VD_roadSurfaceRandomHeight(stations, Seed=3);
sameRoad = fcn_VD_roadSurfaceRandomHeight(stations, Seed=3);
otherRoad = fcn_VD_roadSurfaceRandomHeight(stations, Seed=4);
assert(isequal(rng, stateBefore));
assert(isequal(firstRoad, sameRoad) && max(abs(firstRoad - otherRoad)) > 0.01);
% One place at a time gives the same heights as all at once
onePlace = fcn_VD_roadSurfaceRandomHeight(stations(17), Seed=3);
assert(abs(onePlace - firstRoad(17)) < 1E-14);

%% TEST case: a roughness of 0 is a flat road
figNum = 20004;
titleString = sprintf('TEST case: a roughness of 0 is a flat road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[roadHeights, roadSlopes] = fcn_VD_roadSurfaceRandomHeight(stations, RMSHeight=0);
assert(all(roadHeights == 0) && all(roadSlopes == 0));

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20005;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{[0 1 2]}, 'stations'; ...
	{[0; NaN]}, 'stations'; ...
	{0, 'RMSHeight', -1}, 'rmsHeight'; ...
	{0, 'WaveLengths', [20 3]}, 'waveLengths'; ...
	{0, 'NumWaves', 1}, 'numWaves'; ...
	{0, 'Seed', 1.5}, 'seed'; ...
	{0, 'FigNum', 0.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_roadSurfaceRandomHeight(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_roadSurfaceRandomHeight:' badCalls{ith_call,2}]), ...
		'Bad call %d gave "%s", expected "%s"', ith_call, foundIdentifier, badCalls{ith_call,2});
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
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

assert(isequal(fcn_VD_roadSurfaceRandomHeight(stations, FigNum=-1), fcn_VD_roadSurfaceRandomHeight(stations)));

% Make sure plot did NOT open up
assert(isempty(findall(groot, 'Type', 'figure')));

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
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

%% BUG
% (none yet)

%% Fail conditions
if 1==0

	%% Fails because the longest wave comes first
	fcn_VD_roadSurfaceRandomHeight((0:10)', WaveLengths=[20 3]);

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
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
