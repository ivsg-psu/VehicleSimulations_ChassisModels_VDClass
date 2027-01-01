% script_test_fcn_VD_plotTimeFriction.m
% tests fcn_VD_plotTimeFriction.m

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeFriction
%   % * First write (W035)
%   % * Each section makes its own inputs, so it passes when run alone
%   %   (fcn_DebugTools_testRepoForRelease runs sections one at a
%   %   time). VDCore W065.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeFriction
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
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: four tires, the right side drives onto ice at 1 s
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: split friction\n',figNum);
figure(figNum); clf;

time = (0:0.01:2)';
onIce = time > 1;
frictionCoefficients = [0.9*ones(size(time)), 0.9 - 0.8*onIce, 0.9*ones(size(time)), 0.9 - 0.8*onIce];
fcn_VD_plotTimeFriction(time, frictionCoefficients, figNum);

axesHandle = get(figure(figNum),'CurrentAxes');
assert(numel(findobj(axesHandle,'Type','line'))==4);
assert(isequal(ylim(axesHandle), [-0.1 1.5]));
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

%% TEST case: two tires (single track)
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: two tires\n',figNum);
figure(figNum); clf;

time = (0:0.01:2)';
fcn_VD_plotTimeFriction(time, 0.8*ones(numel(time),2), figNum);
axesHandle = get(figure(figNum),'CurrentAxes');
assert(numel(findobj(axesHandle,'Type','line'))==2);

%% TEST case: NaN (unknown friction, e.g. no slip yet) is allowed
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: NaN estimates\n',figNum);
figure(figNum); clf;

time = (0:0.01:2)';
onIce = time > 1;
frictionCoefficients = [0.9*ones(size(time)), 0.9 - 0.8*onIce, 0.9*ones(size(time)), 0.9 - 0.8*onIce];
frictionWithGaps = frictionCoefficients;
frictionWithGaps(1:20,:) = NaN;
fcn_VD_plotTimeFriction(time, frictionWithGaps, figNum);
axesHandle = get(figure(figNum),'CurrentAxes');
assert(numel(findobj(axesHandle,'Type','line'))==4);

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

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
time = (0:0.01:2)';
onIce = time > 1;
frictionCoefficients = [0.9*ones(size(time)), 0.9 - 0.8*onIce, 0.9*ones(size(time)), 0.9 - 0.8*onIce];
numFiguresBefore = numel(findall(groot,'Type','figure'));
fcn_VD_plotTimeFriction(time, frictionCoefficients, -1);
assert(numel(findall(groot,'Type','figure'))==numFiguresBefore);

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
	% Three tires is not a vehicle this function knows
	fcn_VD_plotTimeFriction((0:0.1:1)', zeros(11,3));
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
