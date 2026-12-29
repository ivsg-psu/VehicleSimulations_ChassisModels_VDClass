% script_test_fcn_VD_suspensionRoadMotion.m
% tests fcn_VD_suspensionRoadMotion.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionRoadMotion
%   % * First write (W190)

% TO-DO:
%
% (none)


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

%% DEMO case: four wheels on a road where only the right side meets a pothole
figNum = 10001;
titleString = sprintf('DEMO case: four wheels on a road where only the right side meets a pothole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% 1. The road, a structure with a grid of heights
roadSurface = fcn_VD_fillStandardRoadSurface('pothole');

% 2. Where the wheels touch it, [station transverse] in m, in the order
%    FL RL RR FR, and how fast they move: 15 m/s along the road. The car is
%    in the right lane, so all its transverse positions are negative
[~, deepest] = min(min(roadSurface.Heights, [], 1));
frontStation = roadSurface.Stations(deepest) + 0.1;
[~, holeLine] = min(min(roadSurface.Heights, [], 2));
right = roadSurface.Transverse(holeLine) + 0.3;
tirePositions = [frontStation right+1.6; frontStation-2.7 right+1.6; frontStation-2.7 right; frontStation right];
tireVelocities = [15 0];

% The call, exactly as you would type it:
[roadHeights, roadHeightRates] = fcn_VD_suspensionRoadMotion(roadSurface, tirePositions, tireVelocities);

fprintf(1,'Road under FL RL RR FR: %s cm\n', mat2str(round(100*roadHeights',1)));

% For automatic testing only: check the results
assert(isequal(size(roadHeights), [4 1]) && isequal(size(roadHeightRates), [4 1]));
assert(all(abs(roadHeights(1:3)) < 1E-12) && roadHeights(4) < -0.04);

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

%% TEST case: on a grade and a bank the rate is the slope times the speed, along and across
figNum = 20001;
titleString = sprintf('TEST case: on a grade and a bank the rate is the slope times the speed, along and across');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

stations = [0 100]; transverse = [-4 4];
slopedRoad = struct('Type','stGrid', 'ReferencePath', [0 0; 60 80], 'Stations', stations, 'Transverse', transverse, ...
	'Heights', 0.02*stations + 0.03*transverse');
[heights, rates, slopes] = fcn_VD_suspensionRoadMotion(slopedRoad, [50 1; 20 -2], [10 0.5; 10 -1]);
assert(max(abs(heights - [1.03; 0.34])) < 1E-12);
assert(max(abs(rates - [0.215; 0.17])) < 1E-12);
assert(max(abs(slopes - [0.02 0.03; 0.02 0.03]), [], 'all') < 1E-12);
% The same moment on the map: this road runs along [0.6 0.8]
along = [0.6 0.8]; left = [-0.8 0.6];
[mapHeights, mapRates] = fcn_VD_suspensionRoadMotion(slopedRoad, [50; 20]*along + [1; -2]*left, [10; 10]*along + [0.5; -1]*left, InputCoordinates="XY");
assert(max(abs(mapHeights - heights)) < 1E-9 && max(abs(mapRates - rates)) < 1E-9);

%% TEST case: the rates are those of the heights along a drive
figNum = 20002;
titleString = sprintf('TEST case: the rates are those of the heights along a drive');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

washboard = fcn_VD_fillStandardRoadSurface('washboard');
times = (0.5:0.00001:0.6)';
[heights, rates] = fcn_VD_suspensionRoadMotion(washboard, [20*times, 0.3*ones(size(times))], [20 0], FigNum=-1);
measuredRates = (heights(3:end) - heights(1:end-2))/(times(3) - times(1));
% Except in the few steps that cross a grid line, where the slope changes
assert(mean(abs(measuredRates - rates(2:end-1)) < 1E-6) > 0.9);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20003;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{slopedRoad, 5, [10 0]}, 'tirePositions'; ...
	{slopedRoad, [5 0], 10}, 'tireVelocities'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionRoadMotion(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionRoadMotion:' badCalls{ith_call,2}]), ...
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

fastHeights = fcn_VD_suspensionRoadMotion(slopedRoad, [50 1; 20 -2], [10 0], FigNum=-1);
assert(isequal(fastHeights, fcn_VD_suspensionRoadMotion(slopedRoad, [50 1; 20 -2], [10 0])));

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

	%% Fails because a position needs its transverse part too
	fcn_VD_suspensionRoadMotion(slopedRoad, 5, [10 0]);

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
