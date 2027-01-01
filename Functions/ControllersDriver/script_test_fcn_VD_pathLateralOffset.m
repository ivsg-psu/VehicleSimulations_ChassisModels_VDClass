% script_test_fcn_VD_pathLateralOffset.m
% tests fcn_VD_pathLateralOffset.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_pathLateralOffset
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_pathLateralOffset
%   % * First write, as a placeholder (W038)
%   % * Real cases (W028), with the README C2 sign convention (W059): the
%   %   offset is the point's, positive when left of the path
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_pathLateralOffset
%   % * Moved from Functions/Controllers to Functions/ControllersDriver, name unchanged (W064, D087, D102)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_pathLateralOffset
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a point to the left of an L-shaped path
figNum = 10001;
titleString = sprintf('DEMO case: a point to the left of an L-shaped path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

queryPoint = [5 2];
referencePath = [0 0; 10 0; 10 10];

[lateralOffset, closestPoint, pathHeading, segmentIndex] = fcn_VD_pathLateralOffset(queryPoint, referencePath, FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(lateralOffset));
assert(isnumeric(closestPoint));
assert(isnumeric(pathHeading));
assert(isnumeric(segmentIndex));

% Check variable sizes
assert(isequal(size(lateralOffset),[1 1]));
assert(isequal(size(closestPoint),[1 2]));
assert(isequal(size(pathHeading),[1 1]));
assert(isequal(size(segmentIndex),[1 1]));

% Check variable values
assert(abs(lateralOffset - 2) < 1E-12);
assert(max(abs(closestPoint - [5 0])) < 1E-12);
assert(abs(pathHeading) < 1E-12);
assert(segmentIndex==1);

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
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: sign convention (README C2), left is positive, right is negative
figNum = 20001;
titleString = sprintf('TEST case: sign convention, left positive');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 10 0];
assert(abs(fcn_VD_pathLateralOffset([5  3], referencePath) - 3) < 1E-12);
assert(abs(fcn_VD_pathLateralOffset([5 -3], referencePath) + 3) < 1E-12);
assert(abs(fcn_VD_pathLateralOffset([5  0], referencePath)) < 1E-12);

% Driving the path the other way swaps left and right
referencePath = [10 0; 0 0];
assert(abs(fcn_VD_pathLateralOffset([5  3], referencePath) + 3) < 1E-12);

%% TEST case: second segment of an L-shaped path, heading 90 deg
figNum = 20002;
titleString = sprintf('TEST case: second segment, heading 90 deg');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 10 0; 10 10];
[lateralOffset, closestPoint, pathHeading, segmentIndex] = fcn_VD_pathLateralOffset([12 6], referencePath);
assert(abs(lateralOffset + 2) < 1E-12);   % right of a path going north
assert(max(abs(closestPoint - [10 6])) < 1E-12);
assert(abs(pathHeading - pi/2) < 1E-12);
assert(segmentIndex==2);

%% TEST case: beyond the end, the end point is the closest point
figNum = 20003;
titleString = sprintf('TEST case: beyond the end of the path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 10 0];
[lateralOffset, closestPoint] = fcn_VD_pathLateralOffset([15 1], referencePath);
assert(max(abs(closestPoint - [10 0])) < 1E-12);
assert(abs(lateralOffset - 1) < 1E-12);

%% TEST case: repeated points (zero-length segments) are skipped
figNum = 20004;
titleString = sprintf('TEST case: repeated points are skipped');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 0 0; 10 0; 10 0];
[lateralOffset, ~, pathHeading, segmentIndex] = fcn_VD_pathLateralOffset([4 -1], referencePath);
assert(abs(lateralOffset + 1) < 1E-12);
assert(abs(pathHeading) < 1E-12);
assert(segmentIndex==2);

%% TEST case: same distance as the Path library (README guideline 2b)
figNum = 20005;
titleString = sprintf('TEST case: same distance as fcn_Path_snapPointToPathViaVectors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A curving path, and points on both sides of it, away from the ends
angles = linspace(0, pi/2, 30)';
referencePath = [50*sin(angles) 50-50*cos(angles)];
queryPoints = [20 1; 30 12; 40 20; 35 5];
for ith_point = 1:size(queryPoints,1)
	[lateralOffset, closestPoint] = fcn_VD_pathLateralOffset(queryPoints(ith_point,:), referencePath);
	closestPointPath = fcn_Path_snapPointToPathViaVectors(queryPoints(ith_point,:), referencePath, [], -1);
	assert(max(abs(closestPoint - closestPointPath)) < 1E-9);
	assert(abs(abs(lateralOffset) - norm(queryPoints(ith_point,:) - closestPointPath)) < 1E-9);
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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

lateralOffset = fcn_VD_pathLateralOffset([5 2], [0 0; 10 0], FigNum=[]);
assert(abs(lateralOffset - 2) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

lateralOffset = fcn_VD_pathLateralOffset([5 2], [0 0; 10 0], FigNum=-1);
assert(abs(lateralOffset - 2) < 1E-12);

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
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG

%% Fail conditions
if 1==0
	% A path with one point
	fcn_VD_pathLateralOffset([0 0], [1 1]);

	% A path with no length
	fcn_VD_pathLateralOffset([0 0], [1 1; 1 1]);

	% A point that is not finite
	fcn_VD_pathLateralOffset([NaN 0], [0 0; 1 0]);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
