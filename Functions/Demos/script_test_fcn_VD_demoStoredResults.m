% script_test_fcn_VD_demoStoredResults.m
% tests fcn_VD_demoStoredResults.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_demoStoredResults
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoStoredResults
%   % * First write (D275)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST 20003: the message says how long computing takes (ComputeTime)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoStoredResults
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)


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
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: computed the first time, loaded the second
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: computed once, then loaded (no plot)\n',figNum);
runsFile = [tempname '.mat'];   % for automatic testing only: a demo uses fullfile('Data', 'demoData_<topic>.mat')

% Inputs: the file; the settings the results depend on; the function that
% makes the results from the settings
settings = struct('Speed', 20, 'Gains', [1 2 3]);
slowCalculation = @(settings) struct('Distances', settings.Speed*settings.Gains);
[firstResults, flagFirstLoaded] = fcn_VD_demoStoredResults(runsFile, settings, slowCalculation);
[secondResults, flagSecondLoaded] = fcn_VD_demoStoredResults(runsFile, settings, slowCalculation);

assert(~flagFirstLoaded && flagSecondLoaded);
assert(isequal(firstResults, secondResults) && isequal(firstResults.Distances, [20 40 60]));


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

fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');


%% TEST case: another setting computes again
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: a changed setting is noticed\n',figNum);
runsFile = [tempname '.mat'];
makeResults = @(settings) struct('Value', 2*settings.Speed);
fcn_VD_demoStoredResults(runsFile, struct('Speed', 20), makeResults, FigNum=-1);
[results, flagLoaded] = fcn_VD_demoStoredResults(runsFile, struct('Speed', 25), makeResults, FigNum=-1);
assert(~flagLoaded && results.Value == 50);

%% TEST case: Recompute leaves matching results alone, and replaces others with a warning
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: Recompute\n',figNum);
runsFile = [tempname '.mat'];
settings = struct('Speed', 20);
original = @(settings) struct('Curve', {{[1 NaN 3], "name"}}, 'Runs', struct('X', {1, 2}));
fcn_VD_demoStoredResults(runsFile, settings, original, FigNum=-1);
fileBefore = dir(runsFile);
lastwarn('', '');
[~, flagLoaded] = fcn_VD_demoStoredResults(runsFile, settings, original, Recompute=true, FigNum=-1);
[~, warningName] = lastwarn;
fileAfter = dir(runsFile);
assert(flagLoaded && isempty(warningName) && isequal(fileBefore.datenum, fileAfter.datenum));
% The "library" changed: one number deep inside is different
changed = @(settings) struct('Curve', {{[1 NaN 3.001], "name"}}, 'Runs', struct('X', {1, 2}));
warningState = warning('off', 'fcn_VD_demoStoredResults:changed');
[results, flagLoaded] = fcn_VD_demoStoredResults(runsFile, settings, changed, Recompute=true, FigNum=-1);
warning(warningState);
[~, warningName] = lastwarn;
assert(~flagLoaded && strcmp(warningName, 'fcn_VD_demoStoredResults:changed') && results.Curve{1}(3) == 3.001);
[results, flagLoaded] = fcn_VD_demoStoredResults(runsFile, settings, changed, FigNum=-1);
assert(flagLoaded && results.Curve{1}(3) == 3.001);


%% TEST case: the message says how long computing takes (ComputeTime)
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: ComputeTime\n',figNum);
runsFile = [tempname '.mat'];
printedText = evalc('fcn_VD_demoStoredResults(runsFile, struct(''Speed'', 1), @(settings) settings, ComputeTime="about 10 s");');
assert(contains(printedText, '(once; about 10 s)'));
printedText = evalc('fcn_VD_demoStoredResults(runsFile, struct(''Speed'', 1), @(settings) settings, ComputeTime="about 10 s");');
assert(isempty(printedText));   % loaded: nothing to wait for

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
% Figures start with 8 (8XXXXXX: FAST cases)

%% Basic fast mode: no messages
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
printedText = evalc('fcn_VD_demoStoredResults([tempname ''.mat''], struct(''Speed'', 1), @(settings) settings, FigNum=-1);');
assert(isempty(printedText));

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
	% computeFunction must be a function handle
	fcn_VD_demoStoredResults('x.mat', struct(), 'notAHandle');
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

% (none)
