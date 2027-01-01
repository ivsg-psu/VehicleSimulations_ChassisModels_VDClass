% script_test_fcn_VD_plotTimeLongitudinalAcceleration.m
% tests fcn_VD_plotTimeLongitudinalAcceleration.m

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeLongitudinalAcceleration
%   % * First write (W035)
%   % * Each section makes its own inputs, so it passes when run alone
%   %   (fcn_DebugTools_testRepoForRelease runs sections one at a
%   %   time). VDCore W065.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeLongitudinalAcceleration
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

%% DEMO case: a braking pulse
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: braking pulse\n',figNum);
figure(figNum); clf;

time = (0:0.01:2)';
signal = -3*(time>0.5 & time<1.5);
hPlots = fcn_VD_plotTimeLongitudinalAcceleration(time, signal, figNum);

assert(isgraphics(hPlots,'line'));
assert(isequal(hPlots.YData(:), signal));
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

%% TEST case: a constant signal still gets a nonzero y range
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: constant signal\n',figNum);
figure(figNum); clf;

time = (0:0.01:2)';
hPlots = fcn_VD_plotTimeLongitudinalAcceleration(time, zeros(size(time)), figNum);
assert(isequal(ylim(hPlots.Parent), [-0.5 0.5]));

%% TEST case: empty figNum makes a new figure
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: empty figNum\n',figNum);
time = (0:0.01:2)';
signal = -3*(time>0.5 & time<1.5);
numFiguresBefore = numel(findall(groot,'Type','figure'));
hPlots = fcn_VD_plotTimeLongitudinalAcceleration(time, signal, []);
assert(numel(findall(groot,'Type','figure'))==numFiguresBefore+1);
close(ancestor(hPlots,'figure'));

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
signal = -3*(time>0.5 & time<1.5);
numFiguresBefore = numel(findall(groot,'Type','figure'));
hPlots = fcn_VD_plotTimeLongitudinalAcceleration(time, signal, -1);
assert(isempty(hPlots));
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
	% Signal length differs from time length
	fcn_VD_plotTimeLongitudinalAcceleration((0:0.1:1)', zeros(5,1));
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
