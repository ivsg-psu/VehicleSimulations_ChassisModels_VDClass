% script_test_fcn_VD_plotTimeAligningMoment.m
% tests fcn_VD_plotTimeAligningMoment.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_plotTimeAligningMoment
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeAligningMoment
%   % * First write (W035)
%   % * Each section makes its own inputs, so it passes when run alone
%   %   (fcn_DebugTools_testRepoForRelease runs sections one at a
%   %   time). VDCore W065.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeAligningMoment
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
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: two tires (single track)
figNum = 10001;
titleString = sprintf('DEMO case: two tires (single track)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

time = (0:0.01:2)';
aligningMoments = [50*sin(2*pi*time) 30*sin(2*pi*time - 0.5)];
fcn_VD_plotTimeAligningMoment(time, aligningMoments, figNum);

% Two lines were drawn
axesHandle = get(figure(figNum),'CurrentAxes');
assert(numel(findobj(axesHandle,'Type','line'))==2);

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

%% TEST case: four tires (double track)
figNum = 20001;
titleString = sprintf('TEST case: four tires');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

time = (0:0.01:2)';
fcn_VD_plotTimeAligningMoment(time, [time 2*time 3*time 4*time], figNum);
axesHandle = get(figure(figNum),'CurrentAxes');
assert(numel(findobj(axesHandle,'Type','line'))==4);

%% TEST case: all-zero moments still plot (no zero-height axis limits)
figNum = 20002;
titleString = sprintf('TEST case: all-zero moments');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

time = (0:0.01:2)';
fcn_VD_plotTimeAligningMoment(time, zeros(numel(time),2), figNum);
axesHandle = get(figure(figNum),'CurrentAxes');
assert(isequal(ylim(axesHandle), [-0.5 0.5]));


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
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

time = (0:0.01:2)';
numFiguresBefore = numel(findall(groot,'Type','figure'));
fcn_VD_plotTimeAligningMoment(time, zeros(numel(time),2), -1);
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

% close all;

%% BUG

%% Fail conditions
if 1==0
	% Three tires is not a vehicle this function knows
	fcn_VD_plotTimeAligningMoment((0:0.1:1)', zeros(11,3));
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
