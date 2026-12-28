% script_test_fcn_VD_plotSpringPoints.m
% tests fcn_VD_plotSpringPoints.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotSpringPoints
%   % * First write (W178)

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

%% DEMO case: one spring at its nominal height
figNum = 10001;
titleString = sprintf('DEMO case: one spring at its nominal height');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The call, exactly as you would type it:
%   0      - the elongation: 0 is the nominal height
%   FigNum - the figure to draw in
springPoints = fcn_VD_plotSpringPoints(0, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isnumeric(springPoints));
assert(isequal(size(springPoints), [10 2]));   % 3 coils: 2*3 + 4 points
assert(max(abs(springPoints(end,:) - [0 0.3])) < 1E-12);
assert(isscalar(findobj(figHandle,'Type','line')));

%% DEMO case: compressed, nominal and stretched, side by side
figNum = 10002;
titleString = sprintf('DEMO case: compressed, nominal and stretched, side by side');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);
hold(axesHandle, 'on'); grid(axesHandle, 'on'); box(axesHandle, 'on');

elongations = [-0.15 -0.10 -0.05 0 0.05 0.10 0.15];   % m, negative is compressed
for ith_spring = 1:numel(elongations)
	% The points only; the color, the line width and the place are chosen here
	springPoints = fcn_VD_plotSpringPoints(elongations(ith_spring));
	plot(axesHandle, springPoints(:,1) + 0.18*ith_spring, springPoints(:,2), '-', 'LineWidth', 2, 'Color', [0 0.4470 0.7410]);   % 0.18 m apart
end

set(axesHandle, 'DataAspectRatio', [1 1 1], 'XLim', [0.05 1.40], 'YLim', [0 0.5], ...
	'XTick', 0.18*(1:numel(elongations)), 'XTickLabel', compose('%+.0f', 100*elongations));
xlabel(axesHandle, 'Elongation [cm]');
ylabel(axesHandle, 'Up [m]');
sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(numel(findobj(figHandle,'Type','line')) == numel(elongations));

%% DEMO case: other coil widths and numbers of coils
figNum = 10003;
titleString = sprintf('DEMO case: other coil widths and numbers of coils');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);
hold(axesHandle, 'on'); grid(axesHandle, 'on'); box(axesHandle, 'on');

coilNumbers = [3 5 8];
coilWidths = [0.05 0.10 0.15];   % m
tickLabels = strings(1,9);
for ith_width = 1:3
	for ith_number = 1:3
		% NominalHeight - end to end at zero elongation, in m
		% CoilWidth     - side to side, in m
		% NumCoils      - how many coils are drawn
		springPoints = fcn_VD_plotSpringPoints(0, NominalHeight=0.3, CoilWidth=coilWidths(ith_width), NumCoils=coilNumbers(ith_number));
		ith_spring = 3*(ith_width-1) + ith_number;
		plot(axesHandle, springPoints(:,1) + 0.2*ith_spring, springPoints(:,2), '-', 'LineWidth', 2, 'Color', [0 0.4470 0.7410]);
		tickLabels(ith_spring) = sprintf('%.0f cm, %d', 100*coilWidths(ith_width), coilNumbers(ith_number));
	end
end

set(axesHandle, 'DataAspectRatio', [1 1 1], 'XLim', [0.05 1.95], 'YLim', [0 0.35], ...
	'XTick', 0.2*(1:9), 'XTickLabel', tickLabels);
xlabel(axesHandle, 'Coil width, number of coils');
ylabel(axesHandle, 'Up [m]');
sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(numel(findobj(figHandle,'Type','line')) == 9);

%% DEMO case: as small as it will be in a demo's subplot
% The demo window is 760 x 720 pixels. One panel of four, and a view 1.4 m
% tall, is about the smallest a side view gets. The gray circle has a
% tire's radius (0.3 m) and is there for scale only.
figNum = 10004;
titleString = sprintf('DEMO case: as small as it will be in a demo''s subplot');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
set(figHandle, 'Units', 'pixels', 'Position', [100 100 760 720]);

smallElongations = [-0.05 0 0.05 0.10];   % m
circleAngles = linspace(0, 2*pi, 100);
for ith_panel = 1:4
	axesHandle = subplot(2,2,ith_panel,'Parent',figHandle);
	hold(axesHandle, 'on'); box(axesHandle, 'on');
	plot(axesHandle, 0.3*cos(circleAngles), 0.3 + 0.3*sin(circleAngles), '-', 'LineWidth', 4, 'Color', [0.7 0.7 0.7]);
	springPoints = fcn_VD_plotSpringPoints(smallElongations(ith_panel));
	plot(axesHandle, springPoints(:,1), 0.3 + springPoints(:,2), '-', 'LineWidth', 2, 'Color', [0 0.4470 0.7410]);
	set(axesHandle, 'DataAspectRatio', [1 1 1], 'XLim', [-0.8 0.8], 'YLim', [-0.2 1.2]);
	title(axesHandle, sprintf('elongation %+.0f cm', 100*smallElongations(ith_panel)));
end
sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(numel(findobj(figHandle,'Type','axes')) == 4);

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
tolerance = 1E-12;

%% TEST case: every point of a two-coil spring, by hand
figNum = 20001;
titleString = sprintf('TEST case: every point of a two-coil spring, by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% 1 m tall: leads 0.1 m each, so the coils fill 0.8 m with 4 corners, each
% 0.2 m apart, the first 0.1 m above the bottom lead
springPoints = fcn_VD_plotSpringPoints(0, NominalHeight=1, CoilWidth=0.4, NumCoils=2);
expectedPoints = [0 0; 0 0.1; 0.2 0.2; -0.2 0.4; 0.2 0.6; -0.2 0.8; 0 0.9; 0 1];
assert(isequal(size(springPoints), size(expectedPoints)));
assert(max(abs(springPoints - expectedPoints), [], 'all') < tolerance);

%% TEST case: the ends are where they belong, and the width holds, at any elongation
figNum = 20002;
titleString = sprintf('TEST case: the ends are where they belong, and the width holds, at any elongation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for springElongation = [-0.23 -0.1 0 0.1 0.5]
	springPoints = fcn_VD_plotSpringPoints(springElongation, NominalHeight=0.3, CoilWidth=0.12, NumCoils=6);
	assert(isequal(size(springPoints), [16 2]));   % the same number of points every time
	assert(isequal(springPoints(1,:), [0 0]));
	assert(max(abs(springPoints(end,:) - [0 0.3+springElongation])) < tolerance);
	assert(abs(max(springPoints(:,1)) - 0.06) < tolerance && abs(min(springPoints(:,1)) + 0.06) < tolerance);
	assert(all(diff(springPoints(:,2)) > 0));      % always upward: the wire never folds back
	% The leads keep their length, 10% of nominal
	assert(abs(springPoints(2,2) - 0.03) < tolerance);
	assert(abs(springPoints(end,2) - springPoints(end-1,2) - 0.03) < tolerance);
end

%% TEST case: the coils share the elongation equally
figNum = 20003;
titleString = sprintf('TEST case: the coils share the elongation equally');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

numCoils = 4;
nominalPoints = fcn_VD_plotSpringPoints(0, NumCoils=numCoils);
stretchedPoints = fcn_VD_plotSpringPoints(0.08, NumCoils=numCoils);
cornerGrowth = diff(stretchedPoints(3:end-2,2)) - diff(nominalPoints(3:end-2,2));
assert(max(abs(cornerGrowth - 0.08/(2*numCoils))) < tolerance);
assert(isequal(stretchedPoints(:,1), nominalPoints(:,1)));   % nothing moves sideways

%% TEST case: the default coil width is half of the nominal height
figNum = 20004;
titleString = sprintf('TEST case: the default coil width is half of the nominal height');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

springPoints = fcn_VD_plotSpringPoints(0, NominalHeight=0.6);
assert(abs(max(springPoints(:,1)) - min(springPoints(:,1)) - 0.3) < tolerance);

%% TEST case: without FigNum no figure opens
figNum = 20005;
titleString = sprintf('TEST case: without FigNum no figure opens');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

numberOfFigures = numel(findall(groot, 'Type', 'figure'));
fcn_VD_plotSpringPoints(0.02);
assert(numel(findall(groot, 'Type', 'figure')) == numberOfFigures);

%% TEST case: inputs that cannot be drawn are refused, with a message saying why
figNum = 20006;
titleString = sprintf('TEST case: inputs that cannot be drawn are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{[0 0.1]}, 'springElongation'; ...           % a whole run, not one moment
	{NaN}, 'springElongation'; ...
	{-0.24}, 'tooShort'; ...                     % coils flat: 80% of 0.3 m
	{-0.5}, 'tooShort'; ...
	{0, 'NominalHeight', 0}, 'nominalHeight'; ...
	{0, 'CoilWidth', -0.1}, 'coilWidth'; ...
	{0, 'NumCoils', 2.5}, 'numCoils'; ...
	{0, 'NumCoils', 0}, 'numCoils'; ...
	{0, 'FigNum', 1.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_plotSpringPoints(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_plotSpringPoints:' badCalls{ith_call,2}]), ...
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

fastPoints = fcn_VD_plotSpringPoints(0.03, FigNum=-1);
assert(isequal(fastPoints, fcn_VD_plotSpringPoints(0.03)));

% Make sure plot did NOT open up
assert(isempty(findall(groot, 'Type', 'figure')));

%% Compare speeds of normal mode and fast mode
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 1000;
tic;
for ith_test = 1:Niterations
	fcn_VD_plotSpringPoints(0.03);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_plotSpringPoints(0.03, FigNum=-1);
end
fast_method = toc;
fprintf(1,'   Average time per call (ms): with input checks %.4f, fast mode %.4f\n', ...
	slow_method*1000/Niterations, fast_method*1000/Niterations);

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

	%% Fails because the spring is compressed past flat coils
	fcn_VD_plotSpringPoints(-0.3);

	%% Fails because a spring cannot have half a coil
	fcn_VD_plotSpringPoints(0, NumCoils=2.5);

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
