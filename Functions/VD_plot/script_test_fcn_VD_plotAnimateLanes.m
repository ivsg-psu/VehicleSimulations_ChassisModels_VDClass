% script_test_fcn_VD_plotAnimateLanes.m
% tests fcn_VD_plotAnimateLanes

% REVISION HISTORY:
%
% As: script_test_fcn_VD_plotAnimateLanes
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotAnimateLanes
%   % * First write (W073). Every figure here is hidden ('Visible' off),
%   %   and GIFs go to the temporary folder, so nothing appears on the
%   %   screen and nothing is written into the repo.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotAnimateLanes
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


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

%% DEMO case: two dummy runs, animated hidden, written to a GIF
figNum = 10001;
titleString = sprintf('DEMO case: two dummy runs to a GIF');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightRun, weaveRun] = fcn_INTERNAL_dummyRuns();
gifFile = [tempname '.gif'];   % a new file in the temporary folder
animationInfo = fcn_VD_plotAnimateLanes([straightRun weaveRun], GifFile=gifFile, Visible=false, FigNum=figNum);

% The GIF has one image per frame
assert(isfile(gifFile));
gifInfo = imfinfo(gifFile);
fprintf(1,'   %d frames, GIF %.0f kB\n', animationInfo.FrameCount, gifInfo(1).FileSize/1024);
assert(numel(gifInfo) == animationInfo.FrameCount);
assert(animationInfo.FrameCount == numel(0:0.1:5));

% The figure is there and stayed hidden
figHandle = findall(groot, 'Type', 'figure', 'Number', figNum);
assert(~isempty(figHandle) && strcmp(get(figHandle, 'Visible'), 'off'));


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

%% TEST case: two lanes in a two-lane window: no slide, no fade; a uniform pan
figNum = 20001;
titleString = sprintf('TEST case: no slide, no fade, uniform pan');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightRun, weaveRun] = fcn_INTERNAL_dummyRuns();
animationInfo = fcn_VD_plotAnimateLanes([straightRun weaveRun], PanSpeed=10, ViewWidth=30, Visible=false, FigNum=figNum);
assert(all(animationInfo.ViewBottoms == animationInfo.ViewBottoms(1)));
assert(all(animationInfo.LaneAlphas == 1, 'all'));
% At the last frame (t = 5 s) the window's center is the start + 10 m/s x
% 5 s - a sixth of the width: the vehicles are two thirds of the way across
figHandle = findall(groot, 'Type', 'figure', 'Number', figNum);
axesHandle = findall(figHandle, 'Type', 'axes');
assert(abs(mean(get(axesHandle, 'XLim')) - (0 + 10*5 - 30/6)) < 1E-9);
% Each lane's trace ends at its vehicle
traceLines = findall(axesHandle, 'Type', 'line', 'LineStyle', '-', 'LineWidth', 1.5);
assert(numel(traceLines) == 2);

%% TEST case: three lanes in a two-lane window: one slide; lanes fade out and in
figNum = 20002;
titleString = sprintf('TEST case: one slide up, with fades');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightRun, weaveRun] = fcn_INTERNAL_dummyRuns();
animationInfo = fcn_VD_plotAnimateLanes([straightRun weaveRun straightRun], LaneSpacing=6, Visible=false, FigNum=figNum);
% The view starts with lanes 1-2 and ends with lanes 2-3: up one lane
assert(abs(animationInfo.ViewBottoms(1) - (-3)) < 1E-12);
assert(abs(animationInfo.ViewBottoms(end) - 3) < 1E-12);
assert(all(diff(animationInfo.ViewBottoms) >= 0));   % never back down
% Lane 1 fades out, lane 3 fades in, lane 2 stays
assert(animationInfo.LaneAlphas(1,1) == 1 && animationInfo.LaneAlphas(end,1) == 0);
assert(animationInfo.LaneAlphas(1,3) == 0 && animationInfo.LaneAlphas(end,3) == 1);
assert(all(animationInfo.LaneAlphas(:,2) == 1));
% Part-way through the slide, lane 1 is partly faded
assert(any(animationInfo.LaneAlphas(:,1) > 0 & animationInfo.LaneAlphas(:,1) < 1));

%% TEST case: a drawing function per lane; the engine fades what it returns
figNum = 20003;
titleString = sprintf('TEST case: caller drawings are moved and faded');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightRun, weaveRun] = fcn_INTERNAL_dummyRuns();
drawFunctions = {@fcn_INTERNAL_drawBox, @fcn_INTERNAL_drawBox, @fcn_INTERNAL_drawBox};
animationInfo = fcn_VD_plotAnimateLanes([straightRun weaveRun straightRun], DrawFunctions=drawFunctions, ...
	LaneSpacing=6, LaneColors=[1 0 0; 0 0.6 0; 0 0 1], Visible=false, FigNum=figNum);
figHandle = findall(groot, 'Type', 'figure', 'Number', figNum);
boxes = findall(figHandle, 'Type', 'patch');
assert(numel(boxes) == 3);
% At the end lane 1 (red) has faded to white and lane 3 (blue) is full color
faceColors = cell2mat(get(boxes, 'FaceColor'));
assert(any(all(abs(faceColors - [1 1 1]) < 1E-12, 2)));
assert(any(all(abs(faceColors - [0 0 1]) < 1E-12, 2)));
% The boxes moved with their runs: lane 3's box is at the run's end
blueBox = boxes(all(abs(faceColors - [0 0 1]) < 1E-12, 2));
assert(abs(mean(get(blueBox, 'XData')) - straightRun.X(end)) < 1E-9);
assert(animationInfo.FrameCount > 1);

%% TEST case: a run that ends early holds its last pose
figNum = 20004;
titleString = sprintf('TEST case: a short run holds its last pose');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightRun, weaveRun] = fcn_INTERNAL_dummyRuns();
shortRows = straightRun.Time <= 2;
shortRun = struct('Time', straightRun.Time(shortRows), 'X', straightRun.X(shortRows), ...
	'Y', straightRun.Y(shortRows), 'Phi', straightRun.Phi(shortRows));
animationInfo = fcn_VD_plotAnimateLanes({shortRun, weaveRun}, LaneNames=["stops at 2 s" "weaves"], Visible=false, FigNum=figNum);
assert(abs(animationInfo.FrameTimes(end) - 5) < 1E-12);   % frames run to the longer run's end
figHandle = findall(groot, 'Type', 'figure', 'Number', figNum);
nameTexts = findall(figHandle, 'Type', 'text');
assert(any(strcmp(get(nameTexts, 'String'), 'stops at 2 s')));

%% TEST case: the five rungs from fcn_VD_simulateModel, three at a time
figNum = 20005;
titleString = sprintf('TEST case: the model ladder, five lanes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('singleSine', FigNum=-1);
modelNames = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
for ith_model = 1:numel(modelNames)
	ladderRuns(ith_model) = fcn_VD_simulateModel(modelNames(ith_model), testCase.SteeringInputsVsTime, ...
		testCase.VehicleParameters, 20, DeltaT=testCase.DeltaT, TimeInterval=testCase.TimeInterval, FigNum=-1); %#ok<SAGROW>
end
gifFile = [tempname '.gif'];   % a new file in the temporary folder
animationInfo = fcn_VD_plotAnimateLanes(ladderRuns, LanesShown=3, FrameStep=0.25, GifFile=gifFile, Visible=false, FigNum=figNum);
assert(numel(imfinfo(gifFile)) == animationInfo.FrameCount);
% Two slides: the view ends two lanes up; the lane names are the models'
assert(abs((animationInfo.ViewBottoms(end) - animationInfo.ViewBottoms(1)) - 2*animationInfo.LaneSpacing) < 1E-9);
figHandle = findall(groot, 'Type', 'figure', 'Number', figNum);
nameTexts = findall(figHandle, 'Type', 'text');
assert(all(ismember(cellstr(modelNames), get(nameTexts, 'String'))));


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

[straightRun, weaveRun] = fcn_INTERNAL_dummyRuns();
figuresBefore = numel(findall(groot, 'Type', 'figure'));
slowInfo = fcn_VD_plotAnimateLanes([straightRun weaveRun], FigNum=[]);
assert(numel(findall(groot, 'Type', 'figure')) == figuresBefore);   % its own figure, closed again

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

fastInfo = fcn_VD_plotAnimateLanes([straightRun weaveRun], FigNum=-1);
assert(isequal(fastInfo.LaneAlphas, slowInfo.LaneAlphas) && isequal(fastInfo.FrameTimes, slowInfo.FrameTimes));
assert(numel(findall(groot, 'Type', 'figure')) == figuresBefore);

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
	[straightRun, weaveRun] = fcn_INTERNAL_dummyRuns();

	%% A run without Phi
	fcn_VD_plotAnimateLanes(rmfield(straightRun, 'Phi'));

	%% One drawing function for two lanes
	fcn_VD_plotAnimateLanes([straightRun weaveRun], DrawFunctions={@fcn_INTERNAL_drawBox});

	%% No lanes shown
	fcn_VD_plotAnimateLanes([straightRun weaveRun], LanesShown=0);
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

%% fcn_INTERNAL_dummyRuns
function [straightRun, weaveRun] = fcn_INTERNAL_dummyRuns()
% Two made-up runs at 10 m/s for 5 s: one straight, one weaving +-1 m
timeVector = (0:0.05:5)';
straightRun = struct('Time', timeVector, 'X', 10*timeVector, 'Y', zeros(size(timeVector)), 'Phi', zeros(size(timeVector)));
weaveY = sin(2*pi*timeVector/2.5);
weavePhi = atan2(gradient(weaveY, timeVector), 10);
weaveRun = struct('Time', timeVector, 'X', 10*timeVector, 'Y', weaveY, 'Phi', weavePhi);
end % Ends fcn_INTERNAL_dummyRuns

%% fcn_INTERNAL_drawBox
function handles = fcn_INTERNAL_drawBox(axesHandle, pose, handles, laneColor)
% A 4 m x 2 m box at the pose, turned to the heading
corners = [-2 -1; 2 -1; 2 1; -2 1];
rotation = [cos(pose(3)) -sin(pose(3)); sin(pose(3)) cos(pose(3))];
placed = corners*rotation' + pose(1:2);
if isempty(handles)
	handles = patch(axesHandle, placed(:,1), placed(:,2), laneColor, 'EdgeColor', 'none');
else
	set(handles, 'XData', placed(:,1), 'YData', placed(:,2));
end
end % Ends fcn_INTERNAL_drawBox
