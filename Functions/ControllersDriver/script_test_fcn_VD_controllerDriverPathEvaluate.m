% script_test_fcn_VD_controllerDriverPathEvaluate.m
% tests fcn_VD_controllerDriverPathEvaluate.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_evaluateSteeringController
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_evaluateSteeringController
%   % * First write (VDClass W029). Each section makes its own inputs, so
%   %   it passes when run alone.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathEvaluate
%   % * Renamed from script_test_fcn_VD_evaluateSteeringController and moved from Functions/Controllers to Functions/ControllersDriver (W064, D087, D102)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathEvaluate
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathEvaluate
%   % * Expected values moved with the cornering coefficients of D209
%   %   (8 front, 11 rear; Q252 A: the whole vehicle)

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

%% DEMO case: a look-ahead P controller on a lane change at 20 m/s
figNum = 10001;
titleString = sprintf('DEMO case: look-ahead P on a lane change');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
controllerParameters = struct('LookAheadDistance', 2, 'ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
[flagPass, worstError, structScenarioResults] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, ...
	vehicleParameters, structScenarios, FigNum=figNum);

% Check variable types and sizes
assert(islogical(flagPass) && isscalar(flagPass));
assert(isnumeric(worstError) && isscalar(worstError));
assert(isstruct(structScenarioResults) && isequal(size(structScenarioResults), [1 1]));
assert(all(isfield(structScenarioResults, {'FlagPass', 'FlagFinished', 'MaxAbsLateralError', 'TestResults', 'Time', 'LateralErrors'})));

% Check variable values (W019 sweep v3: this setting passes, about 3 cm here)
assert(flagPass);
assert(structScenarioResults.FlagFinished);
assert(worstError > 0 && worstError < 0.1);
assert(numel(structScenarioResults.TestResults) == 2);   % the two default tests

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

%% TEST case: matches the W019 sweep v3 result on its three scenarios
figNum = 20001;
titleString = sprintf('TEST case: sweep v3 regression');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
controllerParameters = struct('LookAheadDistance', 2, 'ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', {'laneChange', 'intersectionCorner', 'laneChange'}, 'Speed', {20, 6, 40});
% The sweep used 40 m/s, which needs 1.04 g (D023 says keep under 0.7 g):
% kept here only to reproduce the sweep, so its warning is switched off
warningState = warning('off', 'fcn_VD_controllerDriverPathEvaluate:unrealisticScenario');
[flagPass, worstError, structScenarioResults] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, ...
	vehicleParameters, structScenarios);
warning(warningState);
assert(flagPass);
assert(abs(worstError - 0.328) < 0.005);   % sweep v3: 0.328 m (0.244 m, on the corner, before D209's softer tires)
assert(isequal(size(structScenarioResults), [3 1]));
assert(worstError == max([structScenarioResults.MaxAbsLateralError]));   % the worst of the three scenarios

%% TEST case: a setting that keeps oscillating fails the settling test
figNum = 20002;
titleString = sprintf('TEST case: oscillating setting fails');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
% Look-ahead at the CG with high gain rings with growing amplitude at 40 m/s (W019 sweep 2)
controllerParameters = struct('LookAheadDistance', 0, 'ProportionalGain', 10, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 40);
warningState = warning('off', 'fcn_VD_controllerDriverPathEvaluate:unrealisticScenario');   % 1.04 g, as in the sweep
flagPass = fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, vehicleParameters, structScenarios);
warning(warningState);
assert(~flagPass);

%% TEST case: a scenario over 0.7 g warns; a realistic one does not
figNum = 20008;
titleString = sprintf('TEST case: unrealistic-scenario warning');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
controllerParameters = struct('LookAheadDistance', 2, 'ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180);
warningState = warning('off', 'fcn_VD_controllerDriverPathEvaluate:unrealisticScenario');
lastwarn('');
fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, vehicleParameters, ...
	struct('PathName', 'intersectionCorner', 'Speed', 6));            % 0.52 g
[~, warningAt6] = lastwarn;
lastwarn('');
fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, vehicleParameters, ...
	struct('PathName', 'intersectionCorner', 'Speed', 10));           % 1.46 g
[~, warningAt10] = lastwarn;
warning(warningState);
assert(~strcmp(warningAt6, 'fcn_VD_controllerDriverPathEvaluate:unrealisticScenario'));
assert(strcmp(warningAt10, 'fcn_VD_controllerDriverPathEvaluate:unrealisticScenario'));

%% TEST case: LookAheadTime gives the same run as LookAheadDistance = Speed * time
figNum = 20003;
titleString = sprintf('TEST case: look-ahead time');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
[~, worstByDistance] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', ...
	struct('LookAheadDistance', 2, 'ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180), vehicleParameters, structScenarios);
[~, worstByTime] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', ...
	struct('LookAheadTime', 0.1, 'ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180), vehicleParameters, structScenarios);
assert(abs(worstByDistance - worstByTime) < 1E-12);

%% TEST case: user tests replace the default tests
figNum = 20004;
titleString = sprintf('TEST case: AssessmentTests');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
controllerParameters = struct('LookAheadDistance', 2, 'ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
tightTests = struct('AssessmentStartTime', {-inf, -inf}, 'AssessmentEndTime', {inf, inf}, ...
	'AssessmentThreshold', {0.001, 30*pi/180}, 'AssessmentSignal', {'lateralError', 'steeringAngle'});
[flagPass, ~, structScenarioResults] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, ...
	vehicleParameters, structScenarios, AssessmentTests=tightTests);
assert(~flagPass);                                     % 1 mm is too tight
assert(~structScenarioResults.TestResults(1).FlagPass);
assert(structScenarioResults.TestResults(2).FlagPass);  % steering stays within 30 deg

%% TEST case: AdditionalTests are judged as well as the default tests
figNum = 20007;
titleString = sprintf('TEST case: AdditionalTests');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
controllerParameters = struct('LookAheadDistance', 2, 'ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
rateTest = struct('AssessmentStartTime', -inf, 'AssessmentEndTime', inf, 'AssessmentThreshold', 0.001, ...
	'AssessmentSignal', 'steeringRate');   % 0.001 rad/s: far too tight for a lane change
[flagPass, ~, structScenarioResults] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, ...
	vehicleParameters, structScenarios, AdditionalTests=rateTest);
assert(~flagPass);
assert(numel(structScenarioResults.TestResults) == 3);
assert(structScenarioResults.TestResults(1).FlagPass && structScenarioResults.TestResults(2).FlagPass);
assert(~structScenarioResults.TestResults(3).FlagPass);
assert(strcmp(structScenarioResults.TestResults(3).Signal, 'steeringRate'));

%% TEST case: a very weak controller drifts past 1 m and the run stops early
figNum = 20005;
titleString = sprintf('TEST case: stops early past MaxLateralError');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
controllerParameters = struct('LookAheadDistance', 2, 'ProportionalGain', 0.001, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
[flagPass, ~, structScenarioResults] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, ...
	vehicleParameters, structScenarios, MaxLateralError=0.5);
assert(~flagPass);
assert(~structScenarioResults.FlagFinished);
assert(isempty(structScenarioResults.TestResults));

%% TEST case: bad inputs stop with an error
figNum = 20006;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
goodParameters = struct('LookAheadDistance', 2, 'ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180);
noLookAhead = struct('ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180);
goodScenario = struct('PathName', 'laneChange', 'Speed', 20);
badCalls = { ...
	@() fcn_VD_controllerDriverPathEvaluate('lookAheadP', noLookAhead, vehicleParameters, goodScenario); ...       % no look-ahead
	@() fcn_VD_controllerDriverPathEvaluate('lookAheadP', goodParameters, vehicleParameters, struct('PathName', 'laneChange')); ...  % no speed
	@() fcn_VD_controllerDriverPathEvaluate('lookAheadP', goodParameters, vehicleParameters, struct('PathName', 'laneChange', 'Speed', -5)); ...
	@() fcn_VD_controllerDriverPathEvaluate('lookAheadP', goodParameters, vehicleParameters, goodScenario, DeltaT=0)};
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

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
controllerParameters = struct('LookAheadDistance', 2, 'ProportionalGain', 1, 'MaxSteeringAngle', 30*pi/180);
structScenarios = struct('PathName', 'laneChange', 'Speed', 20);
[~, worstNormal] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, vehicleParameters, structScenarios);
numFiguresBefore = numel(findall(groot, 'Type', 'figure'));
[flagPass, worstFast] = fcn_VD_controllerDriverPathEvaluate('lookAheadP', controllerParameters, vehicleParameters, structScenarios, FigNum=-1);
assert(flagPass);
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
	% No look-ahead given
	testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
	fcn_VD_controllerDriverPathEvaluate('lookAheadP', struct('ProportionalGain', 1), testCase.VehicleParameters, ...
		struct('PathName', 'laneChange', 'Speed', 20));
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
