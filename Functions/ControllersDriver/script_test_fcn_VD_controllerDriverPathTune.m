% script_test_fcn_VD_controllerDriverPathTune.m
% tests fcn_VD_controllerDriverPathTune.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tuneSteeringController
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tuneSteeringController
%   % * First write (VDClass W029). Each section makes its own inputs, so
%   %   it passes when run alone.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathTune
%   % * Renamed from script_test_fcn_VD_tuneSteeringController and moved from Functions/Controllers to Functions/ControllersDriver (W064, D087, D102)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathTune
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathTune
%   % * Expected values moved with the cornering coefficients of D209
%   %   (8 front, 11 rear; Q252 A: the whole vehicle)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathTune
%   % * New case 20005: tuning with a steering actuator in the loop (SUB-Q001)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathTune
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only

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

%% DEMO case: tune the gain of a look-ahead P controller on a lane change
figNum = 10001;
titleString = sprintf('DEMO case: tune Kp on a lane change at 20 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
baseParameters = struct('LookAheadDistance', 2, 'ProportionalGain', NaN, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
[bestParameters, bestWorstError, structSearch] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, ...
	{'ProportionalGain'}, {logspace(-2, 2, 9)}, vehicleParameters, structScenarios, FigNum=figNum);

% Check variable types and sizes
assert(isstruct(bestParameters));
assert(isnumeric(bestWorstError) && isscalar(bestWorstError));
assert(isequal(size(structSearch.GainGrid), [9 1]));
assert(isequal(size(structSearch.FlagPass), [9 1]));
assert(isequal(size(structSearch.WorstError), [9 1]));

% Check variable values: the best is the smallest error among the passing
assert(any(structSearch.FlagPass));
assert(bestWorstError == min(structSearch.WorstError(structSearch.FlagPass)));
assert(bestParameters.ProportionalGain == structSearch.GainGrid(structSearch.BestIndex));
assert(bestParameters.LookAheadDistance == 2);   % fields not searched are kept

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

%% TEST case: finds the W019 sweep v3 answer (2 m look-ahead: Kp 1, 0.328 m since D209)
figNum = 20001;
titleString = sprintf('TEST case: sweep v3 regression');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
baseParameters = struct('LookAheadDistance', 2, 'ProportionalGain', NaN, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', {'laneChange', 'intersectionCorner', 'laneChange'}, 'Speed', {20, 6, 40});
% 40 m/s needs 1.04 g (D023: keep under 0.7 g); kept only to reproduce the
% sweep, so its warning is switched off
warningState = warning('off', 'fcn_VD_controllerDriverPathEvaluate:unrealisticScenario');
[bestParameters, bestWorstError] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, ...
	{'ProportionalGain'}, {logspace(-2, 2, 17)}, vehicleParameters, structScenarios);
warning(warningState);
assert(abs(bestParameters.ProportionalGain - 1) < 1E-12);
assert(abs(bestWorstError - 0.328) < 0.005);   % 0.244 m before D209's softer tires

%% TEST case: two searched fields give every combination
figNum = 20002;
titleString = sprintf('TEST case: two-gain grid');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
baseParameters = struct('LookAheadDistance', 5, 'ProportionalGain', NaN, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
[bestParameters, ~, structSearch] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, ...
	{'LookAheadTime', 'ProportionalGain'}, {[0.1 0.25], [0.3 1 3]}, vehicleParameters, structScenarios);
assert(isequal(size(structSearch.GainGrid), [6 2]));
assert(isequal(sortrows(structSearch.GainGrid), sortrows([kron([0.1; 0.25], [1; 1; 1]), repmat([0.3; 1; 3], 2, 1)])));
assert(isfield(bestParameters, 'LookAheadTime'));
assert(~isfield(bestParameters, 'LookAheadDistance'));   % a searched time replaces the fixed distance

%% TEST case: nothing passes: empty answer, with a warning
figNum = 20003;
titleString = sprintf('TEST case: none pass');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
baseParameters = struct('LookAheadDistance', 2, 'ProportionalGain', NaN, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
lastwarn('');
warningState = warning('off', 'fcn_VD_controllerDriverPathTune:nonePassed');
[bestParameters, bestWorstError, structSearch] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, ...
	{'ProportionalGain'}, {0.001}, vehicleParameters, structScenarios, MaxLateralError=0.5);
warning(warningState);
[~, warningID] = lastwarn;
assert(isempty(bestParameters));
assert(isnan(bestWorstError));
assert(isnan(structSearch.BestIndex));
assert(strcmp(warningID, 'fcn_VD_controllerDriverPathTune:nonePassed'));

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
baseParameters = struct('LookAheadDistance', 2, 'ProportionalGain', NaN, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
badCalls = { ...
	@() fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, {'ProportionalGain'}, {}, vehicleParameters, structScenarios); ...       % lengths differ
	@() fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, {'ProportionalGain'}, {[]}, vehicleParameters, structScenarios); ...     % no values
	@() fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, {'ProportionalGain'}, {[1 NaN]}, vehicleParameters, structScenarios)};  % not finite
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


%% TEST case: tuned with a steering actuator in the loop (SUB-Q001)
figNum = 20005;
titleString = sprintf('TEST case: SteeringSubsystem changes the best gain');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The actuator limits how strongly the driver can steer: a gain that is best
% with no actuator must not simply be carried over. The reported worst
% error is the evaluator's, with the same actuator.
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
baseParameters = struct('LookAheadDistance', 10, 'ProportionalGain', NaN, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
actuatorDefaults = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
steeringSubsystem = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, 'Parameters', actuatorDefaults);
steeringSubsystem.Parameters.TimeConstant = 0.2;   % s, a slow actuator
gainsToTry = {logspace(-2, 0, 9)};
[bestWithout, worstWithout] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, {'ProportionalGain'}, gainsToTry, ...
	vehicleParameters, structScenarios);
[bestWith, worstWith, structSearch] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, {'ProportionalGain'}, gainsToTry, ...
	vehicleParameters, structScenarios, SteeringSubsystem=steeringSubsystem);
fprintf(1,'   best gain %.3g (%.3f m) without the actuator, %.3g (%.3f m) with it; %d of %d gains pass with it\n', ...
	bestWithout.ProportionalGain, worstWithout, bestWith.ProportionalGain, worstWith, sum(structSearch.FlagPass), numel(structSearch.FlagPass));
[~, worstChecked] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', bestWith, vehicleParameters, structScenarios, ...
	SteeringSubsystem=steeringSubsystem);
assert(abs(worstChecked - worstWith) < 1E-12);
assert(bestWith.ProportionalGain < bestWithout.ProportionalGain);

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

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
baseParameters = struct('LookAheadDistance', 2, 'ProportionalGain', NaN, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
[~, worstNormal] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, {'ProportionalGain'}, {[0.3 1 3]}, ...
	vehicleParameters, structScenarios);
numFiguresBefore = numel(findall(groot, 'Type', 'figure'));
[~, worstFast] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, {'ProportionalGain'}, {[0.3 1 3]}, ...
	vehicleParameters, structScenarios, FigNum=-1);
assert(worstFast == worstNormal);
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
	% gainNames and gainValues of different lengths
	testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
	fcn_VD_controllerDriverPathTune('lookAheadP', struct('LookAheadDistance', 2), {'ProportionalGain'}, {}, ...
		testCase.VehicleParameters, struct('PathName', 'laneChange', 'Speed', 20));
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
