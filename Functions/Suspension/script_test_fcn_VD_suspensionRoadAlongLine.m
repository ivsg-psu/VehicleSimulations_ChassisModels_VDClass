% script_test_fcn_VD_suspensionRoadAlongLine.m
% tests fcn_VD_suspensionRoadAlongLine.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionRoadAlongLine
%   % * First write (W190)
%   % * Several lines at once (W191)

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

%% DEMO case: the line of the right wheels, as it is and smoothed for a tire
figNum = 10001;
titleString = sprintf('DEMO case: the line of the right wheels, as it is and smoothed for a tire');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The road: a pothole 90 m along, under the right wheels
road = fcn_VD_fillStandardRoadSurface('pothole');

% 2. Where the tires drive, m to the left of the centerline (so: to the right)
transversePosition = -6.3;

% The call, exactly as you would type it (0.3 is the tire's radius, in m):
[lineRoad, roadPath] = fcn_VD_suspensionRoadAlongLine(road, transversePosition, TireRadius=0.3);

axesHandle = axes(figHandle);
hold(axesHandle, 'on'); grid(axesHandle, 'on'); box(axesHandle, 'on');
plot(axesHandle, roadPath(:,1), 100*roadPath(:,2), '-', 'LineWidth', 4, 'Color', [0.7 0.7 0.7], 'DisplayName', 'road');
plot(axesHandle, lineRoad.Stations, 100*lineRoad.Heights(1,:), '-', 'LineWidth', 2, 'Color', [0.49 0.18 0.56], 'DisplayName', 'smoothed');
set(axesHandle, 'XLim', [89 91.5]);
legend(axesHandle, 'Location', 'best');
xlabel(axesHandle, 'Station [m]');
ylabel(axesHandle, 'Height [cm]');
title(axesHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(abs(min(roadPath(:,2)) + 0.05) < 1E-12);               % the 5 cm deep hole is on this line
assert(isequal(lineRoad.Heights(1,:), lineRoad.Heights(2,:)));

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

%% TEST case: the line has the heights of the road it is taken from
figNum = 20001;
titleString = sprintf('TEST case: the line has the heights of the road it is taken from');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

roughRoad = fcn_VD_fillStandardRoadSurface('offRoad');
lineRoad = fcn_VD_suspensionRoadAlongLine(roughRoad, -2.34);
stations = linspace(roughRoad.Stations(1) - 5, roughRoad.Stations(end) + 5, 3000)';
fromRoad = fcn_VD_roadSurface(roughRoad, [stations, -2.34*ones(3000,1)], InputCoordinates="ST", FigNum=-1);
fromLine = fcn_VD_roadSurface(lineRoad, [stations, -2.34*ones(3000,1)], InputCoordinates="ST", FigNum=-1);
assert(max(abs(fromRoad - fromLine)) < 1E-12);

%% TEST case: a list of corners goes on level at both ends, and flat ground stays flat
figNum = 20002;
titleString = sprintf('TEST case: a list of corners goes on level at both ends, and flat ground stays flat');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[lineRoad, roadPath] = fcn_VD_suspensionRoadAlongLine([0 0.02; 3 0.05; 5 0.01], 0);
assert(isequal(roadPath, [-1000 0.02; 0 0.02; 3 0.05; 5 0.01; 1005 0.01]));
assert(isequal(lineRoad.Transverse, [-1 1]) && isequal(lineRoad.Stations, roadPath(:,1)'));
flatRoad = fcn_VD_suspensionRoadAlongLine(struct('Type','flat','Height',0.4), 2);
assert(all(flatRoad.Heights == 0.4, 'all'));

%% TEST case: several lines at once are the same as one at a time, also smoothed
figNum = 20003;
titleString = sprintf('TEST case: several lines at once are the same as one at a time, also smoothed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

wheelLines = [-1.58 -3.10];                                   % left and right wheel
stations = linspace(0, 40, 2000)';
% Smoothing leaves out grid lines where that changes a height by less than 0.1 mm
% (fcn_VD_roadSurfaceTireEnvelope), so there the two may differ by twice that
allowedGaps = [1E-12 2E-4];                                   % m, as it is and smoothed
tireRadii = {[], 0.3};
for ith_radius = 1:2
	tireRadius = tireRadii(ith_radius);
	[bothLines, bothPaths] = fcn_VD_suspensionRoadAlongLine(roughRoad, wheelLines, TireRadius=tireRadius{1});
	for ith_line = 1:2
		[oneLine, onePath] = fcn_VD_suspensionRoadAlongLine(roughRoad, wheelLines(ith_line), TireRadius=tireRadius{1});
		positions = [stations, wheelLines(ith_line)*ones(2000,1)];
		assert(max(abs(fcn_VD_suspensionRoadMotion(bothLines, positions, [10 0]) - fcn_VD_suspensionRoadMotion(oneLine, positions, [10 0]))) < allowedGaps(ith_radius));
		assert(isequal(bothPaths(:,[1 1 + ith_line]), onePath));
	end
end
% A list with a height for each line, or the same height on both
[bothLines, bothPaths] = fcn_VD_suspensionRoadAlongLine([0 0 0; 3 0.01 0.05; 5 0 0], [0.76 -0.76]);
assert(isequal(bothLines.Transverse, [-0.76 0.76]) && isequal(bothLines.Heights(:,3), [0.05; 0.01]));
assert(isequal(bothPaths(3,:), [3 0.01 0.05]));
bothLines = fcn_VD_suspensionRoadAlongLine([0 0; 3 0.05; 5 0], [0.76 -0.76]);
assert(isequal(bothLines.Heights(1,:), bothLines.Heights(2,:)));

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20004;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{[0 0; 0 1], 0}, 'road'; ...
	{[0 0 0; 1 0 0], 0}, 'road'; ...
	{[0 0; 1 0], [1 1]}, 'transversePosition'; ...
	{[0 0; 1 0], 0, 'TireRadius', -1}, 'tireRadius'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionRoadAlongLine(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionRoadAlongLine:' badCalls{ith_call,2}]), ...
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

fastRoad = fcn_VD_suspensionRoadAlongLine(roughRoad, 1, FigNum=-1);
assert(isequal(fastRoad, fcn_VD_suspensionRoadAlongLine(roughRoad, 1)));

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

	%% Fails because a wall straight up has two heights at one station
	fcn_VD_suspensionRoadAlongLine([0 0; 1 0; 1 0.05], 0);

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
