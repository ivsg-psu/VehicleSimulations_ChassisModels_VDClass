% script_test_fcn_VD_driverAssessment.m
% tests fcn_VD_driverAssessment.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_driverAssessment
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_driverAssessment
%   % * First write (VDClass W026). Each section makes its own inputs, so
%   %   it passes when run alone.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_driverAssessment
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

%% DEMO case: two tests, settled by 7.2 s and within 20 cm throughout
figNum = 10001;
titleString = sprintf('DEMO case: a settling test and a whole-run test');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

referencePath = [0 0; 100 0];
measuredTime = (0:0.1:9)';
measuredTrajectory = [measuredTime, 10*measuredTime, 0.3*exp(-measuredTime)];

% Test 1: settled to within 5 cm between 7.2 and 9 s
structFlagsDriverAssessment(1).AssessmentStartTime = 7.2;   % s
structFlagsDriverAssessment(1).AssessmentEndTime = 9;       % s
structFlagsDriverAssessment(1).AssessmentThreshold = 0.05;  % m
structFlagsDriverAssessment(1).AssessmentSignal = 'lateralError';
% Test 2: within 20 cm for the whole run
structFlagsDriverAssessment(2).AssessmentStartTime = -inf;  % s
structFlagsDriverAssessment(2).AssessmentEndTime = inf;     % s
structFlagsDriverAssessment(2).AssessmentThreshold = 0.20;  % m
structFlagsDriverAssessment(2).AssessmentSignal = 'lateralError';

structOutputsEachTest = fcn_VD_driverAssessment(referencePath, measuredTrajectory, structFlagsDriverAssessment, FigNum=figNum);

% Check variable types and sizes
assert(isstruct(structOutputsEachTest));
assert(isequal(size(structOutputsEachTest), [2 1]));
assert(all(isfield(structOutputsEachTest, {'FlagPass', 'TimeOfFirstFail', 'MaxAbsValue', 'Signal'})));

% Check variable values: test 1 passes; test 2 fails at once (0.3 m at t = 0)
assert(structOutputsEachTest(1).FlagPass);
assert(isnan(structOutputsEachTest(1).TimeOfFirstFail));
assert(~structOutputsEachTest(2).FlagPass);
assert(structOutputsEachTest(2).TimeOfFirstFail == 0);
assert(~all([structOutputsEachTest.FlagPass]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the closing gate, with position, timing and steering tests
figNum = 10002;
titleString = sprintf('DEMO case: the closing gate');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% The reference reaches the gate at X = 50 m at t = 5 s; the hesitant car
% drives 8 m/s, on the line, steering straight
referenceTime = (0:0.1:10)';
referenceTrajectory = [referenceTime, 10*referenceTime, 0*referenceTime];
measuredTime = (0:0.1:10)';
measuredTrajectory = [measuredTime, 8*measuredTime, 0*measuredTime];
steeringHistory = [measuredTime, 0*measuredTime];

clear structFlagsDriverAssessment
structFlagsDriverAssessment(1) = struct('AssessmentStartTime', -inf, 'AssessmentEndTime', inf, ...
	'AssessmentThreshold', 0.05, 'AssessmentSignal', 'lateralError');      % on the path within 5 cm
structFlagsDriverAssessment(2) = struct('AssessmentStartTime', -inf, 'AssessmentEndTime', inf, ...
	'AssessmentThreshold', 0.55, 'AssessmentSignal', 'arrivalTimeError');  % within 0.55 s of schedule
structFlagsDriverAssessment(3) = struct('AssessmentStartTime', -inf, 'AssessmentEndTime', inf, ...
	'AssessmentThreshold', deg2rad(30), 'AssessmentSignal', 'steeringRate');  % 30 deg/s

structOutputsEachTest = fcn_VD_driverAssessment(referenceTrajectory, measuredTrajectory, structFlagsDriverAssessment, ...
	FlagReferenceIsTrajectory=true, SteeringHistory=steeringHistory, FigNum=figNum);

% Position and steering pass; timing fails once 0.2t > 0.55 s, at t = 2.8 s
assert(structOutputsEachTest(1).FlagPass);
assert(~structOutputsEachTest(2).FlagPass);
assert(abs(structOutputsEachTest(2).TimeOfFirstFail - 2.8) < 1E-9);
assert(structOutputsEachTest(3).FlagPass);
assert(strcmp(structOutputsEachTest(2).Signal, 'arrivalTimeError'));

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

%% TEST case: with no AssessmentSignal field, the test is on lateral error
figNum = 20001;
titleString = sprintf('TEST case: default signal');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
measuredTime = (0:0.1:9)';
measuredTrajectory = [measuredTime, 10*measuredTime, 0.3*exp(-measuredTime)];
testList = struct('AssessmentStartTime', 3, 'AssessmentEndTime', 9, 'AssessmentThreshold', 0.05);
structOutputsEachTest = fcn_VD_driverAssessment(referencePath, measuredTrajectory, testList);
[flagPass, timeOfFirstFail, maxAbsError] = fcn_VD_errorAssessment(referencePath, measuredTrajectory, 3, 9, 0.05);
assert(strcmp(structOutputsEachTest.Signal, 'lateralError'));
assert(structOutputsEachTest.FlagPass == flagPass);
assert(isequaln(structOutputsEachTest.TimeOfFirstFail, timeOfFirstFail));
assert(structOutputsEachTest.MaxAbsValue == maxAbsError);

%% TEST case: steering tests match fcn_VD_inputAssessment
figNum = 20002;
titleString = sprintf('TEST case: steering tests');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
measuredTime = (0:0.01:3)';
measuredTrajectory = [measuredTime, 10*measuredTime, 0*measuredTime];
steeringHistory = [measuredTime, 0.05*(measuredTime >= 1)];
testList = struct('AssessmentStartTime', {-inf, -inf}, 'AssessmentEndTime', {inf, inf}, ...
	'AssessmentThreshold', {deg2rad(30), deg2rad(30)}, 'AssessmentSignal', {'steeringAngle', 'steeringRate'});
structOutputsEachTest = fcn_VD_driverAssessment(referencePath, measuredTrajectory, testList, SteeringHistory=steeringHistory);
assert(structOutputsEachTest(1).FlagPass);
assert(~structOutputsEachTest(2).FlagPass);
assert(abs(structOutputsEachTest(2).TimeOfFirstFail - 1) < 1E-9);

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
measuredTime = (0:0.1:9)';
measuredTrajectory = [measuredTime, 10*measuredTime, 0*measuredTime];
goodTest = struct('AssessmentStartTime', -inf, 'AssessmentEndTime', inf, 'AssessmentThreshold', 0.1);
noThreshold = struct('AssessmentStartTime', -inf, 'AssessmentEndTime', inf);
steeringTest = goodTest;
steeringTest.AssessmentSignal = 'steeringRate';
unknownTest = goodTest;
unknownTest.AssessmentSignal = 'headingError';
badCalls = { ...
	@() fcn_VD_driverAssessment(referencePath, measuredTrajectory, noThreshold); ...    % missing field
	@() fcn_VD_driverAssessment(referencePath, measuredTrajectory, steeringTest); ...   % steering test, no SteeringHistory
	@() fcn_VD_driverAssessment(referencePath, measuredTrajectory, unknownTest)};       % unknown signal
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

referencePath = [0 0; 100 0];
measuredTime = (0:0.1:9)';
measuredTrajectory = [measuredTime, 10*measuredTime, 0.3*exp(-measuredTime)];
testList = struct('AssessmentStartTime', {7.2, -inf}, 'AssessmentEndTime', {9, inf}, 'AssessmentThreshold', {0.05, 0.2});
numFiguresBefore = numel(findall(groot, 'Type', 'figure'));
structOutputsEachTest = fcn_VD_driverAssessment(referencePath, measuredTrajectory, testList, FigNum=-1);
assert(isequal([structOutputsEachTest.FlagPass], [true false]));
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
	% A steering test without SteeringHistory errors
	fcn_VD_driverAssessment([0 0; 100 0], [(0:5)', 10*(0:5)', zeros(6,1)], ...
		struct('AssessmentStartTime', -inf, 'AssessmentEndTime', inf, 'AssessmentThreshold', 0.5, 'AssessmentSignal', 'steeringRate'));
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
