% script_test_fcn_VD_plotAddDegreeAxis.m
% tests fcn_VD_plotAddDegreeAxis.m

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotAddDegreeAxis
%   % * First write (card #44, W126, D187)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotAddDegreeAxis
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a steering angle in radians, with degrees on the right
figNum = 10001;
titleString = sprintf('DEMO case: steering in radians, degrees on the right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

timeHistory = (0:0.01:4)';
steeringRadians = 0.05*sin(2*pi*0.5*timeHistory);   % rad, a gentle sine
axesHandle = axes(figure(figNum));
plot(axesHandle, timeHistory, steeringRadians, 'LineWidth', 1.5);
xlabel(axesHandle, 'Time [s]');
ylabel(axesHandle, 'Steering [rad]');
ylim(axesHandle, [-0.06 0.06]);

% The call: axesHandle is the plot drawn in radians
degreeAxes = fcn_VD_plotAddDegreeAxis(axesHandle);

% Check variable types
assert(isgraphics(degreeAxes, 'axes'));

% Check variable values: the right axis shows the same span in degrees
assert(max(abs(get(degreeAxes, 'YLim') - [-0.06 0.06]*180/pi)) < 1E-12);
assert(strcmp(get(degreeAxes, 'YAxisLocation'), 'right'));
assert(strcmp(get(get(degreeAxes, 'YLabel'), 'String'), 'Steering [deg]'));
assert(max(abs(get(degreeAxes, 'InnerPosition') - get(axesHandle, 'InnerPosition'))) < 1E-12);

% Make sure plot opened up, and the plot's own axes stays current
assert(isequal(get(gcf,'Number'),figNum));
assert(get(figure(figNum), 'CurrentAxes') == axesHandle);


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

%% TEST case: an x axis (slip angle) gets degrees on top, with its own label
figNum = 20001;
titleString = sprintf('TEST case: slip angle on x, degrees on top');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

axesHandle = axes(figure(figNum));
slipAngles = linspace(-0.2, 0.2, 41)';
plot(axesHandle, slipAngles, -50000*slipAngles);
xlabel(axesHandle, 'Slip angle \alpha [rad]');
xlim(axesHandle, [-0.2 0.2]);
title(axesHandle, 'Lateral force');
degreeAxes = fcn_VD_plotAddDegreeAxis(axesHandle, Axis='x', Label='Slip angle [deg]');
assert(strcmp(get(degreeAxes, 'XAxisLocation'), 'top'));
assert(strcmp(get(get(degreeAxes, 'Title'), 'String'), 'Lateral force'));   % the title moved above the degree axis
assert(isempty(get(get(axesHandle, 'Title'), 'String')));
assert(max(abs(get(degreeAxes, 'XLim') - [-0.2 0.2]*180/pi)) < 1E-12);
assert(strcmp(get(get(degreeAxes, 'XLabel'), 'String'), 'Slip angle [deg]'));

%% TEST case: the degree axis follows new limits, a log scale and a move
figNum = 20002;
titleString = sprintf('TEST case: follows limits, scale and place');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

axesHandle = axes(figure(figNum));
plot(axesHandle, [1 2 3], [0.01 0.1 1]);
ylabel(axesHandle, 'Peak |steering rate| [rad/s]');
degreeAxes = fcn_VD_plotAddDegreeAxis(axesHandle);
ylim(axesHandle, [0.01 2]);
assert(max(abs(get(degreeAxes, 'YLim') - [0.01 2]*180/pi)) < 1E-12);
set(axesHandle, 'YScale', 'log');
assert(strcmp(get(degreeAxes, 'YScale'), 'log'));
set(axesHandle, 'InnerPosition', [0.2 0.2 0.5 0.5]);
assert(max(abs(get(degreeAxes, 'InnerPosition') - [0.2 0.2 0.5 0.5])) < 1E-12);
assert(strcmp(get(get(degreeAxes, 'YLabel'), 'String'), 'Peak |steering rate| [deg/s]'));

%% TEST case: deleting the degree axis leaves the plot working
figNum = 20003;
titleString = sprintf('TEST case: deleting the degree axis');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

axesHandle = axes(figure(figNum));
plot(axesHandle, [0 1], [0 1]);
degreeAxes = fcn_VD_plotAddDegreeAxis(axesHandle);
assert(strcmp(get(get(degreeAxes, 'YLabel'), 'String'), 'deg'));   % no label on the plot: just "deg"
delete(degreeAxes);
ylim(axesHandle, [0 2]);   % its listeners went with it: no error
assert(isequal(ylim(axesHandle), [0 2]));

%% TEST case: the demo navigator's tiles are deleted by Tag; so is this
figNum = 20004;
titleString = sprintf('TEST case: tagged as a navigator tile');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

axesHandle = axes(figure(figNum));
plot(axesHandle, [0 1], [0 1]);
degreeAxes = fcn_VD_plotAddDegreeAxis(axesHandle);
assert(strcmp(get(degreeAxes, 'Tag'), 'demoPanels_tile'));
assert(strcmp(get(degreeAxes, 'HitTest'), 'off'));

%% TEST case: called again on the same plot, it keeps one degree axis
figNum = 20005;
titleString = sprintf('TEST case: called twice, one degree axis');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

axesHandle = axes(figure(figNum));
plot(axesHandle, [0 1], [0 0.1]);
ylabel(axesHandle, 'Yaw $[rad]$', 'Interpreter', 'latex');
firstAxes = fcn_VD_plotAddDegreeAxis(axesHandle);
hold(axesHandle, 'on');
plot(axesHandle, [0 1], [0 0.2]);
ylim(axesHandle, [0 0.2]);
secondAxes = fcn_VD_plotAddDegreeAxis(axesHandle);
assert(firstAxes == secondAxes);
assert(numel(findall(figure(figNum), 'Type', 'axes')) == 2);
assert(strcmp(get(get(secondAxes, 'YLabel'), 'String'), 'Yaw $[deg]$'));
assert(strcmp(get(get(secondAxes, 'YLabel'), 'Interpreter'), 'latex'));
assert(max(abs(get(secondAxes, 'YLim') - [0 0.2]*180/pi)) < 1E-12);

%% TEST case: bad inputs stop with an error
figNum = 20006;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

axesHandle = axes(figure(figNum));
badCalls = { ...
	@() fcn_VD_plotAddDegreeAxis(42); ...
	@() fcn_VD_plotAddDegreeAxis(axesHandle, Axis='z')};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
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

%% Basic fast mode - FAST MODE: the same axis, no input checks
figNum = 80001;
titleString = sprintf('FAST case: FigNum = -1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

axesHandle = axes(figure(figNum));
plot(axesHandle, [0 1], [-0.1 0.1]);
ylim(axesHandle, [-0.1 0.1]);
degreeAxes = fcn_VD_plotAddDegreeAxis(axesHandle, FigNum=-1);
assert(max(abs(get(degreeAxes, 'YLim') - [-0.1 0.1]*180/pi)) < 1E-12);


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
	% Not an axes handle
	fcn_VD_plotAddDegreeAxis(42);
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
