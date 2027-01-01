% script_test_fcn_VD_assessSignal.m
% tests fcn_VD_assessSignal.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_assessSignal
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_assessSignal
%   % * First write (VDClass W026). Each section makes its own inputs, so
%   %   it passes when run alone.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_assessSignal
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: a decaying signal has settled within 5 cm by 3 s
figNum = 10001;
titleString = sprintf('DEMO case: a decaying signal settles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

signalTime = (0:0.1:9)';
signalValues = 0.3*exp(-signalTime);
[flagPass, timeOfFirstFail, maxAbsValue] = fcn_VD_assessSignal(signalTime, signalValues, 3, 9, 0.05, ...
	SignalName='Lateral error', SignalUnits='m', FigNum=figNum);

% Check variable types and sizes
assert(islogical(flagPass) && isscalar(flagPass));
assert(isnumeric(timeOfFirstFail) && isscalar(timeOfFirstFail));
assert(isnumeric(maxAbsValue) && isscalar(maxAbsValue));

% Check variable values: 0.3*exp(-3) = 0.0149 < 0.05
assert(flagPass);
assert(isnan(timeOfFirstFail));
assert(abs(maxAbsValue - 0.3*exp(-3)) < 1E-12);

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

%% TEST case: a growing signal fails at the first sample over the threshold
figNum = 20001;
titleString = sprintf('TEST case: first failure time');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

signalTime = (0:0.1:10)';
[flagPass, timeOfFirstFail, maxAbsValue] = fcn_VD_assessSignal(signalTime, signalTime/10, -inf, inf, 0.55);
assert(~flagPass);
assert(abs(timeOfFirstFail - 5.6) < 1E-9);   % 0.56 is the first value over 0.55
assert(abs(maxAbsValue - 1) < 1E-12);

%% TEST case: a failure outside the window does not count
figNum = 20002;
titleString = sprintf('TEST case: window excludes the failure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

signalTime = (0:0.1:10)';
[flagPass, timeOfFirstFail, maxAbsValue] = fcn_VD_assessSignal(signalTime, signalTime/10, 0, 5, 0.55);
assert(flagPass);
assert(isnan(timeOfFirstFail));
assert(abs(maxAbsValue - 0.5) < 1E-12);

%% TEST case: negative values count by their size
figNum = 20003;
titleString = sprintf('TEST case: negative values');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

signalTime = (0:0.1:2)';
signalValues = zeros(size(signalTime));
signalValues(11) = -0.3;   % t = 1.0
[flagPass, timeOfFirstFail] = fcn_VD_assessSignal(signalTime, signalValues, -inf, inf, 0.2);
assert(~flagPass);
assert(abs(timeOfFirstFail - 1) < 1E-9);

%% TEST case: NaN samples are not judged
figNum = 20004;
titleString = sprintf('TEST case: NaN samples skipped');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

signalTime = (0:0.1:2)';
signalValues = zeros(size(signalTime));
signalValues(11) = NaN;
signalValues(12) = 0.1;
[flagPass, ~, maxAbsValue] = fcn_VD_assessSignal(signalTime, signalValues, -inf, inf, 0.2);
assert(flagPass);
assert(abs(maxAbsValue - 0.1) < 1E-12);

%% TEST case: an empty window fails, with a warning
figNum = 20005;
titleString = sprintf('TEST case: empty window');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

signalTime = (0:0.1:2)';
lastwarn('');
warningState = warning('off', 'fcn_VD_assessSignal:emptyWindow');
[flagPass, timeOfFirstFail, maxAbsValue] = fcn_VD_assessSignal(signalTime, zeros(size(signalTime)), 5, 9, 0.2);
warning(warningState);
[~, warningID] = lastwarn;
assert(~flagPass);
assert(isnan(timeOfFirstFail));
assert(isnan(maxAbsValue));
assert(strcmp(warningID, 'fcn_VD_assessSignal:emptyWindow'));

%% TEST case: drawing into given axes makes no new figure
figNum = 20006;
titleString = sprintf('TEST case: AxesHandle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);
numFiguresBefore = numel(findall(groot, 'Type', 'figure'));
signalTime = (0:0.1:2)';
fcn_VD_assessSignal(signalTime, sin(signalTime), -inf, inf, 0.5, AxesHandle=axesHandle);
assert(numel(findall(groot, 'Type', 'figure')) == numFiguresBefore);
assert(~isempty(get(axesHandle, 'Children')));

%% TEST case: bad inputs stop with an error
figNum = 20007;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

signalTime = (0:0.1:2)';
badCalls = { ...
	@() fcn_VD_assessSignal(signalTime, zeros(5,1), -inf, inf, 0.2); ...         % lengths differ
	@() fcn_VD_assessSignal(flipud(signalTime), 0*signalTime, -inf, inf, 0.2); ...  % time decreasing
	@() fcn_VD_assessSignal(signalTime, 0*signalTime, 5, 1, 0.2); ...              % end before start
	@() fcn_VD_assessSignal(signalTime, 0*signalTime, -inf, inf, -1)};             % negative threshold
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

%% Basic example - NO FIGURE, FAST MODE: same answer, no plot
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);

signalTime = (0:0.1:10)';
numFiguresBefore = numel(findall(groot, 'Type', 'figure'));
[flagPass, timeOfFirstFail] = fcn_VD_assessSignal(signalTime, signalTime/10, -inf, inf, 0.55, FigNum=-1);
assert(~flagPass);
assert(abs(timeOfFirstFail - 5.6) < 1E-9);
assert(numel(findall(groot, 'Type', 'figure')) == numFiguresBefore);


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
	% The window ends before it starts
	fcn_VD_assessSignal((0:0.1:2)', zeros(21,1), 5, 1, 0.2);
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
