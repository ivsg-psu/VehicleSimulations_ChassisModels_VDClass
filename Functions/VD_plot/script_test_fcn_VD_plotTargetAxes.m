% script_test_fcn_VD_plotTargetAxes.m
% tests fcn_VD_plotTargetAxes.m

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTargetAxes
%   % * First write (VDClass W051). Each section makes its own inputs, so
%   %   it passes when run alone.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTargetAxes
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTargetAxes
%   % * The axes count allows the degree axes beside radian plots
%   %   (fcn_VD_plotAddDegreeAxis, W126), which broke this test

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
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
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: two plot functions draw into two tiles of one figure
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: two tiles\n',figNum);
figHandle = figure(figNum); clf(figHandle);
set(figHandle, 'Name', 'my story figure');
tiles = tiledlayout(figHandle, 1, 2);
leftAxes = nexttile(tiles);
rightAxes = nexttile(tiles);
time = (0:0.1:2)';
hLeft = fcn_VD_plotTimeYawRate(time, sin(time), leftAxes);
hRight = fcn_VD_plotTimeLateralAcceleration(time, cos(time), rightAxes);

assert(isequal(hLeft.Parent, leftAxes));
assert(isequal(hRight.Parent, rightAxes));
assert(strcmp(get(figHandle, 'Name'), 'my story figure'));   % the figure is not renamed
% nor cleared: its two axes, plus the degree axes beside the radian plots
% (fcn_VD_plotAddDegreeAxis, W126), which take no clicks
assert(numel(findall(figHandle, 'Type', 'axes')) == 2 + numel(findall(figHandle, 'Type', 'axes', 'HitTest', 'off')));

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

%% TEST case: an axes handle is used as given, held, figure untouched
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: axes handle\n',figNum);
figHandle = figure(figNum); clf(figHandle);
set(figHandle, 'Name', 'keep me');
givenAxes = axes(figHandle);
otherAxes = axes(figHandle, 'Position', [0.6 0.6 0.3 0.3]);
axesHandle = fcn_VD_plotTargetAxes(givenAxes, 'not used', true);
assert(isequal(axesHandle, givenAxes));
assert(ishold(axesHandle));
assert(isgraphics(otherAxes));                       % not cleared, even with flagClearFigure true
assert(strcmp(get(figHandle, 'Name'), 'keep me'));
assert(isequal(get(figHandle, 'CurrentAxes'), givenAxes));   % made current, so older plot code lands in it
assert(isequal(get(groot, 'CurrentFigure'), figHandle));

%% TEST case: a hidden figure stays hidden
figNum = 20006;
fprintf(1,'Figure %.0f: TEST case: hidden figure stays hidden\n',figNum);
figHandle = figure(figNum); clf(figHandle);
set(figHandle, 'Visible', 'off');
givenAxes = axes(figHandle);
fcn_VD_plotTargetAxes(givenAxes, 'not used', false);
assert(strcmp(get(figHandle, 'Visible'), 'off'));
close(figHandle);

%% TEST case: a figure number, cleared
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: figure number, cleared\n',figNum);
figHandle = figure(figNum); clf(figHandle);
oldAxes = axes(figHandle);
axesHandle = fcn_VD_plotTargetAxes(figNum, 'cleared', true);
assert(~isgraphics(oldAxes));
assert(isequal(ancestor(axesHandle, 'figure'), figHandle));
assert(strcmp(get(figHandle, 'Name'), 'cleared'));
assert(ishold(axesHandle));

%% TEST case: a figure number, added to its current axes
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: figure number, current axes\n',figNum);
figHandle = figure(figNum); clf(figHandle);
oldAxes = axes(figHandle);
axesHandle = fcn_VD_plotTargetAxes(figNum, 'added', false);
assert(isequal(axesHandle, oldAxes));

%% TEST case: a figure number with no axes yet
figNum = 20004;
fprintf(1,'Figure %.0f: TEST case: figure number, no axes yet\n',figNum);
figHandle = figure(figNum); clf(figHandle);
axesHandle = fcn_VD_plotTargetAxes(figNum, 'empty', false);
assert(isgraphics(axesHandle, 'axes'));
assert(isequal(ancestor(axesHandle, 'figure'), figHandle));

%% TEST case: empty makes a new figure
figNum = 20005;
fprintf(1,'Figure %.0f: TEST case: empty figNum\n',figNum);
numFiguresBefore = numel(findall(groot,'Type','figure'));
axesHandle = fcn_VD_plotTargetAxes([], 'new one', false);
assert(numel(findall(groot,'Type','figure')) == numFiguresBefore + 1);
assert(strcmp(get(ancestor(axesHandle, 'figure'), 'Name'), 'new one'));
close(ancestor(axesHandle, 'figure'));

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
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% (none: this helper is only called when a plot is wanted; the plot
%% functions skip it in fast mode)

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

%% Fail conditions
if 1==0
	% Not an axes, not a number
	fcn_VD_plotTargetAxes('figure one', 'name', true);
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
