% script_test_fcn_VD_plotTimeLongitudinalTireForce.m
% tests fcn_VD_plotTimeLongitudinalTireForce.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_plotTimeLongitudinalTireForce
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeLongitudinalTireForce
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeLongitudinalTireForce
%   % * Real cases (VDClass W001): four tires and two tires (one line
%   %   each, labeled), constant forces, bad inputs. BUG case 90001: B002,
%   %   FAST mode (FigNum -1) still plots.
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeLongitudinalTireForce
%   % * B002 fixed: BUG case 90001 became FAST case 80001 (no figure)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeLongitudinalTireForce
%   % * DEMO 10001: data in README C5's order FL RL RR FR, and each
%   %   label checked against its own column's data (W018, D223)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeLongitudinalTireForce
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - The function styles its axes with set(gca, ...); the style rules ask
%   for the axes handle instead. Header says the forces are [unitless];
%   they are in N.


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

%% DEMO case: four tires, braking then driving
figNum = 10001;
titleString = sprintf('DEMO case: four tires');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

time = (0.01:0.01:5)';
longTireForces = [-1500*sin(time), 800*cos(time), 900*cos(time), -1400*sin(time)];   % README C5's order FL RL RR FR, N
fcn_VD_plotTimeLongitudinalTireForce(time, longTireForces, figNum);
sgtitle(titleString, 'Interpreter','none');

% Check that the figure exists, with one labeled line per tire
figHandle = findobj(groot, 'Type', 'figure', 'Number', figNum);
assert(~isempty(figHandle));
lineHandles = findobj(figHandle, 'Type', 'line');
assert(numel(lineHandles)==4);
assert(isempty(setxor({lineHandles.DisplayName}, {'FL','FR','RL','RR'})));
% Each label sits on its own column's data (W018): column k is wheel k of
% FL RL RR FR
wheelNames = {'FL','RL','RR','FR'};
for ith_wheel = 1:4
	thisLine = findobj(lineHandles, 'DisplayName', wheelNames{ith_wheel});
	assert(isequal(thisLine.YData(:), longTireForces(:,ith_wheel)), 'the %s line does not show column %d', wheelNames{ith_wheel}, ith_wheel);
end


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

%% TEST case: two tires (front, rear)
figNum = 20001;
titleString = sprintf('TEST case: two tires');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

time = (0.01:0.01:5)';
fcn_VD_plotTimeLongitudinalTireForce(time, [-2000*sin(time), 1500*cos(time)], figNum);
lineHandles = findobj(findobj(groot, 'Type', 'figure', 'Number', figNum), 'Type', 'line');
assert(numel(lineHandles)==2);
assert(isempty(setxor({lineHandles.DisplayName}, {'F','R'})));

%% TEST case: constant forces still plot (the y-limits do not collapse)
figNum = 20002;
titleString = sprintf('TEST case: constant forces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

time = (0.01:0.01:2)';
fcn_VD_plotTimeLongitudinalTireForce(time, 100*ones(numel(time),4), figNum);
axesHandle = findobj(findobj(groot, 'Type', 'figure', 'Number', figNum), 'Type', 'axes');
yLimits = ylim(axesHandle);
assert(yLimits(1) < 100 && yLimits(2) > 100);

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

time = (0.01:0.01:2)';
badCalls = { ...
	@() fcn_VD_plotTimeLongitudinalTireForce(time, ones(numel(time)-1, 4), figNum); ...   % rows do not match
	@() fcn_VD_plotTimeLongitudinalTireForce(time, ones(numel(time), 3), figNum); ...     % three tires
	@() fcn_VD_plotTimeLongitudinalTireForce(-time, ones(numel(time), 4), figNum); ...    % negative time
	@() fcn_VD_plotTimeLongitudinalTireForce(time)};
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

%% FAST case: FigNum -1 makes no figure (B002, fixed 2026_12_11)
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1 makes no figure\n',figNum);

time = (0.01:0.01:2)';
figuresBefore = numel(findall(groot, 'Type', 'figure'));
fcn_VD_plotTimeLongitudinalTireForce(time, ones(numel(time), 4), -1);
figuresAfter = numel(findall(groot, 'Type', 'figure'));
assert(figuresAfter==figuresBefore);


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

% (none: B002, FAST mode still plotting, is fixed; its check is FAST case 80001)

%% Fail conditions
if 1==0
	% Three tires are not set up and error
	time = (0.01:0.01:2)';
	fcn_VD_plotTimeLongitudinalTireForce(time, ones(numel(time), 3), 1);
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
