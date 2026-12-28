% script_test_fcn_VD_plotDamperPoints.m
% tests fcn_VD_plotDamperPoints.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotDamperPoints
%   % * First write (W181)

% TO-DO:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: one damper at its nominal height, as patches
figNum = 10001;
titleString = sprintf('DEMO case: one damper at its nominal height, as patches');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The call, exactly as you would type it:
%   0      - the elongation: 0 is the nominal height
%   FigNum - the figure to draw in
damperShapes = fcn_VD_plotDamperPoints(0, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isstruct(damperShapes));
assert(isequal(size(damperShapes.UpperPoints), [4 2]) && isequal(size(damperShapes.LowerPoints), [4 2]));
assert(damperShapes.IsWithinStroke);
assert(numel(findobj(figHandle,'Type','patch')) == 2);

%% DEMO case: one damper compressed by 5 cm, as lines
figNum = 10002;
titleString = sprintf('DEMO case: one damper compressed by 5 cm, as lines');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% -0.05     - the elongation in m: negative is compressed
% DrawStyle - "patch" for filled rectangles, "line" for a piston in an open box
damperShapes = fcn_VD_plotDamperPoints(-0.05, DrawStyle="line", FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(max(abs(max(damperShapes.UpperPoints(:,2)) - 0.25)) < 1E-12);
assert(numel(findobj(figHandle,'Type','line')) == 2);

%% DEMO case: both styles in all three positions, with the spring
figNum = 10003;
titleString = sprintf('DEMO case: both styles in all three positions, with the spring');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);
hold(axesHandle, 'on'); grid(axesHandle, 'on'); box(axesHandle, 'on');

drawStyles = ["patch" "line"];
positions = ["inside" "right" "split"];
tickLabels = strings(1,6);
for ith_style = 1:2
	for ith_position = 1:3
		% Position - where the damper stands next to the spring
		damperShapes = fcn_VD_plotDamperPoints(0, DrawStyle=drawStyles(ith_style), Position=positions(ith_position));
		springPoints = fcn_VD_plotSpringPoints(0);
		ith_unit = 3*(ith_style-1) + ith_position;
		unitCenter = 0.4*ith_unit;                                   % m, 0.4 m apart
		if ith_style == 1
			patch(axesHandle, unitCenter + damperShapes.LowerPoints(:,1), damperShapes.LowerPoints(:,2), [0.27 0.42 0.08]);
			patch(axesHandle, unitCenter + damperShapes.UpperPoints(:,1), damperShapes.UpperPoints(:,2), [0.47 0.67 0.19]);
		else
			plot(axesHandle, unitCenter + damperShapes.LowerPoints(:,1), damperShapes.LowerPoints(:,2), '-', 'LineWidth', 2, 'Color', [0.27 0.42 0.08]);
			plot(axesHandle, unitCenter + damperShapes.UpperPoints(:,1), damperShapes.UpperPoints(:,2), '-', 'LineWidth', 2, 'Color', [0.47 0.67 0.19]);
		end
		plot(axesHandle, unitCenter + damperShapes.SpringOffset + springPoints(:,1), springPoints(:,2), '-', 'LineWidth', 2, 'Color', [0 0.4470 0.7410]);
		tickLabels(ith_unit) = drawStyles(ith_style) + ", " + positions(ith_position);
	end
end
set(axesHandle, 'DataAspectRatio', [1 1 1], 'XLim', [0.15 2.65], 'YLim', [-0.05 0.35], 'XTick', 0.4*(1:6), 'XTickLabel', tickLabels);
ylabel(axesHandle, 'Up [m]');
sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(numel(findobj(figHandle,'Type','patch')) == 6);
assert(numel(findobj(figHandle,'Type','line')) == 12);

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

%% TEST case: the rod stays on the tire, the tube on the body, and neither changes its length
figNum = 20001;
titleString = sprintf('TEST case: the rod stays on the tire, the tube on the body, and neither changes its length');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for drawStyle = ["patch" "line"]
	restShapes = fcn_VD_plotDamperPoints(0, DrawStyle=drawStyle);
	for damperElongation = [-0.09 -0.03 0 0.05 0.1]
		damperShapes = fcn_VD_plotDamperPoints(damperElongation, DrawStyle=drawStyle);
		assert(isequal(damperShapes.LowerPoints, restShapes.LowerPoints));                                       % the rod never moves
		assert(max(abs(damperShapes.UpperPoints - restShapes.UpperPoints - [0 damperElongation]), [], 'all') < tolerance);   % the tube moves with the body
		assert(min(damperShapes.LowerPoints(:,2)) == 0);
		assert(abs(max(damperShapes.UpperPoints(:,2)) - (0.3 + damperElongation)) < tolerance);
		assert(damperShapes.IsWithinStroke);
	end
end

%% TEST case: the box is open at the bottom, and the piston is a T
figNum = 20002;
titleString = sprintf('TEST case: the box is open at the bottom, and the piston is a T');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

damperShapes = fcn_VD_plotDamperPoints(0, DrawStyle="line", NominalHeight=1, DamperWidth=0.2);
assert(max(abs(damperShapes.UpperPoints - [-0.1 0.32; -0.1 1; 0.1 1; 0.1 0.32]), [], 'all') < tolerance);
assert(max(abs(damperShapes.LowerPoints - [0 0; 0 0.68; -0.07 0.68; 0.07 0.68]), [], 'all') < tolerance);

%% TEST case: the three positions
figNum = 20003;
titleString = sprintf('TEST case: the three positions');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

coilWidth = 0.2;
damperWidth = 0.08;
insideShapes = fcn_VD_plotDamperPoints(0, CoilWidth=coilWidth, DamperWidth=damperWidth);
assert(insideShapes.SpringOffset == 0 && insideShapes.DamperOffset == 0);
rightShapes = fcn_VD_plotDamperPoints(0, Position="right", CoilWidth=coilWidth, DamperWidth=damperWidth);
assert(rightShapes.SpringOffset == 0);
assert(min(rightShapes.UpperPoints(:,1)) > coilWidth/2);                                    % clear of the spring
splitShapes = fcn_VD_plotDamperPoints(0, Position="split", CoilWidth=coilWidth, DamperWidth=damperWidth);
leftEdge = splitShapes.SpringOffset - coilWidth/2;
rightEdge = splitShapes.DamperOffset + damperWidth/2;
assert(splitShapes.SpringOffset < 0 && splitShapes.DamperOffset > 0);
assert(abs(leftEdge + rightEdge) < tolerance);                                              % the pair is centered
% As far apart as in "right", and the points move with the offset
assert(abs((splitShapes.DamperOffset - splitShapes.SpringOffset) - rightShapes.DamperOffset) < tolerance);
assert(max(abs(rightShapes.LowerPoints - insideShapes.LowerPoints - [rightShapes.DamperOffset 0]), [], 'all') < tolerance);

%% TEST case: IsWithinStroke turns false where the drawing stops being right
figNum = 20004;
titleString = sprintf('TEST case: IsWithinStroke turns false where the drawing stops being right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for elongationAndAnswer = [-0.33 -0.31 0.35 0.37; 0 1 1 0]
	damperShapes = fcn_VD_plotDamperPoints(elongationAndAnswer(1), NominalHeight=1);
	assert(damperShapes.IsWithinStroke == elongationAndAnswer(2));
	% The same said with the points: the rod's top is inside the tube
	rodTop = max(damperShapes.LowerPoints(:,2));
	assert((rodTop <= max(damperShapes.UpperPoints(:,2)) && rodTop >= min(damperShapes.UpperPoints(:,2))) == elongationAndAnswer(2));
end

%% TEST case: without FigNum no figure opens
figNum = 20005;
titleString = sprintf('TEST case: without FigNum no figure opens');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

numberOfFigures = numel(findall(groot, 'Type', 'figure'));
fcn_VD_plotDamperPoints(0.02);
assert(numel(findall(groot, 'Type', 'figure')) == numberOfFigures);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20006;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{[0 0.1]}, 'damperElongation'; ...           % a whole run, not one moment
	{NaN}, 'damperElongation'; ...
	{-0.3}, 'damperElongation'; ...              % no height left
	{0, 'NominalHeight', 0}, 'nominalHeight'; ...
	{0, 'CoilWidth', -0.1}, 'coilWidth'; ...
	{0, 'DamperWidth', 0}, 'damperWidth'; ...
	{0, 'DrawStyle', "solid"}, 'drawStyle'; ...
	{0, 'Position', "left"}, 'position'; ...
	{0, 'Position', 2}, 'position'; ...
	{0, 'FigNum', 1.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_plotDamperPoints(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_plotDamperPoints:' badCalls{ith_call,2}]), ...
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

fastShapes = fcn_VD_plotDamperPoints(0.03, Position="split", FigNum=-1);
assert(isequal(fastShapes, fcn_VD_plotDamperPoints(0.03, Position="split")));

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

	%% Fails because there is no such position
	fcn_VD_plotDamperPoints(0, Position="left");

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
