% script_test_fcn_VD_fillStandardTestCase.m
% tests fcn_VD_fillStandardTestCase.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_fillStandardTestCase
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardTestCase
%   % * First write (W055)
%   % * Each section makes its own inputs, so it passes when run alone
%   %   (fcn_DebugTools_testRepoForRelease runs sections one at a
%   %   time). VDCore W065.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardTestCase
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

%% DEMO case: every standard case at the default amplitude
figNum = 10001;
titleString = sprintf('DEMO case: every standard case at the default amplitude');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

[~, allCaseNames] = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
for ith_case = 1:numel(allCaseNames)
	testCase = fcn_VD_fillStandardTestCase(allCaseNames{ith_case}, FigNum=figNum);

	% Check variable types
	assert(isstruct(testCase));
	assert(isnumeric(testCase.SteeringInputsVsTime));
	assert(isstruct(testCase.VehicleParameters));

	% Check variable sizes
	assert(size(testCase.SteeringInputsVsTime,2)==2);
	assert(size(testCase.SteeringInputsVsTime,1)==451);

	% Check variable values
	assert(testCase.U==20);
	assert(testCase.DeltaT==0.01);
	assert(isequal(testCase.TimeInterval,[0 4.5]));
	assert(max(abs(testCase.SteeringInputsVsTime(:,2))) <= 3*pi/180 + 1E-12);
end

sgtitle(titleString, 'Interpreter','none');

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

%% TEST case: the lists of names and amplitudes
figNum = 20001;
titleString = sprintf('TEST case: the lists of names and amplitudes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, allCaseNames, allAmplitudesDegrees] = fcn_VD_fillStandardTestCase('zero');
assert(isequal(allCaseNames, {'zero','constant','singleSine','repeatedSine','PRBS'}));
assert(isequal(allAmplitudesDegrees, [3 20 25]));

%% TEST case: zero steering is all zeros, whatever the amplitude
figNum = 20002;
titleString = sprintf('TEST case: zero steering is all zeros');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', AmplitudeDegrees=20);
assert(all(testCase.SteeringInputsVsTime(:,2)==0));
assert(testCase.AmplitudeDegrees==0);

%% TEST case: constant steering equals the amplitude, for each standard amplitude
figNum = 20003;
titleString = sprintf('TEST case: constant steering equals the amplitude');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, ~, allAmplitudesDegrees] = fcn_VD_fillStandardTestCase('zero');
for amplitude = allAmplitudesDegrees
	testCase = fcn_VD_fillStandardTestCase('constant', AmplitudeDegrees=amplitude);
	assert(max(abs(testCase.SteeringInputsVsTime(:,2) - amplitude*pi/180)) < 1E-12);
end

%% TEST case: single sine is zero before 1 s and after 4 s, and reaches the amplitude
figNum = 20004;
titleString = sprintf('TEST case: single sine timing and peak');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('singleSine', AmplitudeDegrees=20);
times = testCase.SteeringInputsVsTime(:,1);
steering = testCase.SteeringInputsVsTime(:,2);
assert(all(steering(times<=1)==0));
assert(all(steering(times>=4)==0));
assert(abs(max(steering) - 20*pi/180) < 1E-3);

%% TEST case: PRBS is repeatable and leaves the caller's random numbers alone
figNum = 20005;
titleString = sprintf('TEST case: PRBS is repeatable');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

rng(12345);
randomBefore = rand(1);
rng(12345);
testCase1 = fcn_VD_fillStandardTestCase('PRBS', AmplitudeDegrees=25);
randomAfter = rand(1);
testCase2 = fcn_VD_fillStandardTestCase('PRBS', AmplitudeDegrees=25);
assert(isequal(testCase1.SteeringInputsVsTime, testCase2.SteeringInputsVsTime));
assert(randomBefore==randomAfter);
assert(max(abs(testCase1.SteeringInputsVsTime(:,2))) <= 25*pi/180 + 1E-12);

%% TEST case: the vehicle is the Prius file's vehicle
figNum = 20006;
titleString = sprintf('TEST case: the vehicle is the Prius');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('constant');
assert(isfield(testCase.VehicleParameters,'Mass'));
assert(isfield(testCase.VehicleParameters,'DistancesWheelbase'));
assert(testCase.VehicleParameters.Mass > 0);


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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

testCase = fcn_VD_fillStandardTestCase('singleSine', FigNum=[]);
assert(isstruct(testCase));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

testCase = fcn_VD_fillStandardTestCase('singleSine', FigNum=-1);
assert(isstruct(testCase));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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
	% An unknown case name errors
	fcn_VD_fillStandardTestCase('notACase');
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
