% script_test_fcn_VD_pathTrackingError.m
% tests fcn_VD_pathTrackingError.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_pathTrackingError
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_pathTrackingError
%   % * First write (W019, D008). Each section makes its own inputs, so it
%   %   passes when run alone.
%   % * trajectoryXY renamed drivenPathXY (README C8, D018, W027).
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_pathTrackingError
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_pathTrackingError
%   % * Signs follow README C2: the error r - y is positive when the vehicle
%   %   is RIGHT of the path (W130)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: a driven path 0.3 m left of a straight path
figNum = 10001;
titleString = sprintf('DEMO case: a driven path 0.3 m left of a straight path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

referencePath = [0 0; 100 0];
drivenPathXY = [(0:10:90)', 0.3*ones(10,1)];
[lateralErrors, stations, errorSummary] = fcn_VD_pathTrackingError(drivenPathXY, referencePath, FigNum=figNum);

% Check variable types
assert(isnumeric(lateralErrors));
assert(isnumeric(stations));
assert(isstruct(errorSummary));

% Check variable sizes
assert(isequal(size(lateralErrors), [10 1]));
assert(isequal(size(stations), [10 1]));

% Check variable values
assert(max(abs(lateralErrors + 0.3)) < 1E-12);   % left of the path: the error r - y is negative (README C2)
assert(max(abs(stations - (0:10:90)')) < 1E-12);
assert(abs(errorSummary.RMS - 0.3) < 1E-12);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: a driven path 0.2 m outside the standard corner (left of a right turn)
figNum = 10002;
titleString = sprintf('DEMO case: 0.2 m outside the standard corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=-1);
cornerRadius = pathInfo.CornerRadius;
% Approach 0.2 m left (+Y), arc 0.2 m farther from the center, exit 0.2 m left (+X)
arcAngles = linspace(pi/2, 0, 50)';
drivenPathXY = [ ...
	(0:1:49)', 0.2*ones(50,1); ...
	[50 -cornerRadius] + (cornerRadius + 0.2)*[cos(arcAngles), sin(arcAngles)]; ...
	(50 + cornerRadius + 0.2)*ones(49,1), -cornerRadius - (1:49)'];
[lateralErrors, ~, errorSummary] = fcn_VD_pathTrackingError(drivenPathXY, referencePath, FigNum=figNum);

% Check variable values: 0.2 m left everywhere, to within the sagitta of
% the path's chords on the arc (0.25^2/(8*7) = 1.1 mm: the polyline cuts
% slightly inside the true circle)
assert(max(abs(lateralErrors + 0.2)) < 2E-3);   % left: negative error
assert(abs(errorSummary.RMS - 0.2) < 2E-3);
assert(errorSummary.MaxRight==0);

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

%% TEST case: sign (README C2: e = r - y, right of the path positive) and the summary numbers
figNum = 20001;
titleString = sprintf('TEST case: sign and summary');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
drivenPathXY = [10 1; 20 -2; 30 0; 40 3];
[lateralErrors, stations, errorSummary] = fcn_VD_pathTrackingError(drivenPathXY, referencePath);
assert(isequal(lateralErrors, [-1; 2; 0; -3]));
assert(isequal(stations, [10; 20; 30; 40]));
assert(abs(errorSummary.RMS - sqrt((1+4+0+9)/4)) < 1E-12);
assert(errorSummary.MaxAbs==3);
assert(errorSummary.MaxLeft==3);
assert(errorSummary.MaxRight==2);
assert(errorSummary.NumPoints==4);
assert(errorSummary.PathLength==100);

%% TEST case: points past the path's end are not counted
figNum = 20002;
titleString = sprintf('TEST case: points past the end are not counted');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
drivenPathXY = [50 0.5; 105 0; 120 5];
[~, stations, errorSummary] = fcn_VD_pathTrackingError(drivenPathXY, referencePath);
assert(isequal(stations, [50; 100; 100]));
assert(errorSummary.NumPoints==1);
assert(abs(errorSummary.RMS - 0.5) < 1E-12);

%% TEST case: stations along a bent path add up segment by segment
figNum = 20003;
titleString = sprintf('TEST case: stations along a bent path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 10 0; 10 -10];
drivenPathXY = [5 0.1; 10.1 -5];
[lateralErrors, stations] = fcn_VD_pathTrackingError(drivenPathXY, referencePath);
assert(max(abs(stations - [5; 15])) < 1E-12);
% Second point is 0.1 m to the LEFT of the downward (-Y) segment
assert(max(abs(lateralErrors + [0.1; 0.1])) < 1E-12);

%% TEST case: same distances as the Path library's snapping
figNum = 20004;
titleString = sprintf('TEST case: same distance as fcn_Path_snapPointToPathViaVectors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
drivenPathXY = [20 0.4; 75 1.2; 80 2.5; 130 3.0];
lateralErrors = fcn_VD_pathTrackingError(drivenPathXY, referencePath);
for ith_point = 1:size(drivenPathXY,1)
	closestPointPath = fcn_Path_snapPointToPathViaVectors(drivenPathXY(ith_point,:), referencePath, [], -1);
	assert(abs(abs(lateralErrors(ith_point)) - norm(drivenPathXY(ith_point,:) - closestPointPath)) < 1E-9);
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

lateralErrors = fcn_VD_pathTrackingError([5 1], [0 0; 10 0], FigNum=[]);
assert(lateralErrors==-1);   % 1 m left: error -1 m

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

lateralErrors = fcn_VD_pathTrackingError([5 1], [0 0; 10 0], FigNum=-1);
assert(lateralErrors==-1);   % 1 m left: error -1 m

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
drivenPathXY = referencePath(1:4:end,:) + [0 0.1];
Niterations = 5;

tic;
for ith_test = 1:Niterations
	lateralErrors = fcn_VD_pathTrackingError(drivenPathXY, referencePath, FigNum=[]);
end
slowMethod = toc;

tic;
for ith_test = 1:Niterations
	lateralErrors = fcn_VD_pathTrackingError(drivenPathXY, referencePath, FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d calls, %d points): normal %.4f s, fast %.4f s\n', Niterations, size(drivenPathXY,1), slowMethod, fastMethod);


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
	% A path with one point errors
	fcn_VD_pathTrackingError([0 0], [0 0]);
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
