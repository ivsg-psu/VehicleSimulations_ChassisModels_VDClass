% script_test_fcn_VD_plotTireSlipSketches.m
% tests fcn_VD_plotTireSlipSketches.m

% REVISION HISTORY:
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTireSlipSketches
%   % * First write (card #1, the Tires demo's goal panel)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTireSlipSketches
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: the three sketches, braking and turned left of the velocity
figNum = 10001;
titleString = sprintf('DEMO case: the three tire sketches (default slips)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Three axes side by side: lateral, longitudinal, moment
fh = figure(figNum);
sketchAxes = [subplot(1,3,1,'Parent',fh) subplot(1,3,2,'Parent',fh) subplot(1,3,3,'Parent',fh)];

% The call: the default slip angle is -10 deg, the default slip ratio -0.05
sketchAxes = fcn_VD_plotTireSlipSketches(sketchAxes);

% Check variable types
assert(all(isgraphics(sketchAxes, 'axes')));
assert(numel(sketchAxes) == 3);

% Check variable values: each sketch has its title, and its sign notes
assert(contains(strjoin(cellstr(get(get(sketchAxes(1), 'Title'), 'String')), ' '), 'Lateral force'));
assert(contains(strjoin(cellstr(get(get(sketchAxes(2), 'Title'), 'String')), ' '), 'braking'));
assert(contains(strjoin(cellstr(get(get(sketchAxes(3), 'Title'), 'String')), ' '), 'Aligning moment'));
assert(fcn_INTERNAL_hasText(sketchAxes(1), '(positive as shown)'));        % Fy
assert(fcn_INTERNAL_hasText(sketchAxes(1), '(negative value shown)'));     % alpha
assert(fcn_INTERNAL_hasText(sketchAxes(2), 'as shown)'));                  % Fx, two lines
assert(fcn_INTERNAL_hasText(sketchAxes(3), '(negative as shown)'));        % Mz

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

%% TEST case: the force arrows point as the repo's signs say (README C2, D105)
figNum = 20001;
titleString = sprintf('TEST case: arrow directions at the default slips');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

fh = figure(figNum);
sketchAxes = [subplot(1,3,1,'Parent',fh) subplot(1,3,2,'Parent',fh) subplot(1,3,3,'Parent',fh)];
fcn_VD_plotTireSlipSketches(sketchAxes, SlipAngle=-10*pi/180, SlipRatio=-0.05);
% Sketch 1: the red Fy arrow's head is left of the tire's center (alpha < 0
% gives Fy > 0, to the tire's left: heading 100 deg, force at 190 deg)
redTips = fcn_INTERNAL_arrowTips(sketchAxes(1), [0.85 0.10 0.10]);
assert(~isempty(redTips) && redTips(1,1) < -0.5);
% Sketch 2: the red Fx arrow's head is left of the hub (braking: backward)
redTips = fcn_INTERNAL_arrowTips(sketchAxes(2), [0.85 0.10 0.10]);
assert(~isempty(redTips) && redTips(1,1) < -0.5);

%% TEST case: a positive slip angle and traction flip every sign note
figNum = 20002;
titleString = sprintf('TEST case: positive slip angle, traction');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

fh = figure(figNum);
sketchAxes = [subplot(1,3,1,'Parent',fh) subplot(1,3,2,'Parent',fh) subplot(1,3,3,'Parent',fh)];
fcn_VD_plotTireSlipSketches(sketchAxes, SlipAngle=8*pi/180, SlipRatio=0.05);
assert(fcn_INTERNAL_hasText(sketchAxes(1), '(negative as shown)'));        % Fy
assert(fcn_INTERNAL_hasText(sketchAxes(1), '(positive value shown)'));     % alpha
assert(fcn_INTERNAL_hasText(sketchAxes(3), '(positive as shown)'));        % Mz
assert(contains(strjoin(cellstr(get(get(sketchAxes(2), 'Title'), 'String')), ' '), 'traction'));
redTips = fcn_INTERNAL_arrowTips(sketchAxes(2), [0.85 0.10 0.10]);
assert(~isempty(redTips) && redTips(1,1) > 0.5);                         % Fx forward
redTips = fcn_INTERNAL_arrowTips(sketchAxes(1), [0.85 0.10 0.10]);
assert(~isempty(redTips) && redTips(1,1) > 0.5);                         % Fy to the right

%% TEST case: drawing twice into the same axes leaves one drawing
figNum = 20003;
titleString = sprintf('TEST case: called twice, one drawing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

fh = figure(figNum);
sketchAxes = [subplot(1,3,1,'Parent',fh) subplot(1,3,2,'Parent',fh) subplot(1,3,3,'Parent',fh)];
fcn_VD_plotTireSlipSketches(sketchAxes);
numberFirst = numel(get(sketchAxes(1), 'Children'));
fcn_VD_plotTireSlipSketches(sketchAxes);
assert(numel(get(sketchAxes(1), 'Children')) == numberFirst);

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

fh = figure(figNum);
sketchAxes = [subplot(1,3,1,'Parent',fh) subplot(1,3,2,'Parent',fh) subplot(1,3,3,'Parent',fh)];
badCalls = { ...
	@() fcn_VD_plotTireSlipSketches(sketchAxes(1:2)); ...
	@() fcn_VD_plotTireSlipSketches(sketchAxes, SlipAngle=0); ...
	@() fcn_VD_plotTireSlipSketches(sketchAxes, SlipAngle=1); ...
	@() fcn_VD_plotTireSlipSketches(sketchAxes, SlipRatio=0); ...
	@() fcn_VD_plotTireSlipSketches(sketchAxes, SlipRatio=1.5)};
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

%% Basic fast mode - FAST MODE: the same drawing, no input checks
figNum = 80001;
titleString = sprintf('FAST case: FigNum = -1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

fh = figure(figNum);
sketchAxes = [subplot(1,3,1,'Parent',fh) subplot(1,3,2,'Parent',fh) subplot(1,3,3,'Parent',fh)];
sketchAxes = fcn_VD_plotTireSlipSketches(sketchAxes, FigNum=-1);
assert(fcn_INTERNAL_hasText(sketchAxes(3), '(negative as shown)'));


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
	% Only two axes
	fcn_VD_plotTireSlipSketches(gca);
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

%% fcn_INTERNAL_hasText
function flagFound = fcn_INTERNAL_hasText(axesHandle, wantedText)
% True if any text object in the axes contains wantedText
textObjects = findall(axesHandle, 'Type', 'text');
allStrings = {};
for ith_text = 1:numel(textObjects)
	thisString = get(textObjects(ith_text), 'String');
	allStrings = [allStrings; cellstr(thisString)]; %#ok<AGROW>
end
flagFound = any(contains(allStrings, wantedText));
end % Ends fcn_INTERNAL_hasText

%% fcn_INTERNAL_arrowTips
function tips = fcn_INTERNAL_arrowTips(axesHandle, wantedColor)
% The tips (first vertex) of the filled arrowheads of one color, one row each
headPatches = findall(axesHandle, 'Type', 'patch');
tips = zeros(0, 2);
for ith_patch = 1:numel(headPatches)
	faceColor = get(headPatches(ith_patch), 'FaceColor');
	xs = get(headPatches(ith_patch), 'XData');
	if isnumeric(faceColor) && numel(xs) == 3 && max(abs(faceColor - wantedColor)) < 1E-6
		ys = get(headPatches(ith_patch), 'YData');
		tips(end+1, :) = [xs(1) ys(1)]; %#ok<AGROW>
	end
end
end % Ends fcn_INTERNAL_arrowTips
