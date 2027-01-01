% script_test_fcn_VD_inputAssessment.m
% tests fcn_VD_inputAssessment.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_inputAssessment
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_inputAssessment
%   % * First write (VDClass W026). Each section makes its own inputs, so
%   %   it passes when run alone.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_inputAssessment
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

%% DEMO case: a gentle sine steer passes the 30 deg and 30 deg/s limits
figNum = 10001;
titleString = sprintf('DEMO case: gentle sine steer within the limits');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% 0.1 rad amplitude, 2 s period: largest rate 0.1*2*pi/2 = 0.314 rad/s
steeringTime = (0:0.01:4)';
steeringHistory = [steeringTime, 0.1*sin(pi*steeringTime)];
[flagPassAngle, timeOfFirstFail, maxAngle, signalTime, signalValues] = ...
	fcn_VD_inputAssessment(steeringHistory, -inf, inf, deg2rad(30));
[flagPassRate, ~, maxRate] = fcn_VD_inputAssessment(steeringHistory, -inf, inf, deg2rad(30), ...
	Signal='steeringRate', FigNum=figNum);

% Check variable types and sizes
assert(islogical(flagPassAngle) && isscalar(flagPassAngle));
assert(isscalar(timeOfFirstFail) && isscalar(maxAngle));
assert(isequal(size(signalTime), [401 1]));
assert(isequal(size(signalValues), [401 1]));

% Check variable values
assert(flagPassAngle && flagPassRate);
assert(isnan(timeOfFirstFail));
assert(abs(maxAngle - 0.1) < 1E-6);
assert(abs(maxRate - 0.1*pi) < 1E-3);   % backward difference, 0.01 s step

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

%% TEST case: a step in steering is a huge rate (an error-type controller at a reference jump)
figNum = 20001;
titleString = sprintf('TEST case: step steer fails the rate test');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

steeringTime = (0:0.01:3)';
steeringHistory = [steeringTime, 0.05*(steeringTime >= 1)];   % 0.05 rad in one 0.01 s step = 5 rad/s
flagPassAngle = fcn_VD_inputAssessment(steeringHistory, -inf, inf, deg2rad(30));
[flagPassRate, timeOfFirstFail, maxRate] = fcn_VD_inputAssessment(steeringHistory, -inf, inf, deg2rad(30), Signal='steeringRate');
assert(flagPassAngle);
assert(~flagPassRate);
assert(abs(timeOfFirstFail - 1) < 1E-9);
assert(abs(maxRate - 5) < 1E-9);

%% TEST case: the first sample's rate is 0, whatever the starting angle
figNum = 20002;
titleString = sprintf('TEST case: first sample rate is 0');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

steeringTime = (0:0.01:1)';
steeringHistory = [steeringTime, 0.3*ones(size(steeringTime))];
[flagPassRate, ~, maxRate, ~, signalValues] = fcn_VD_inputAssessment(steeringHistory, -inf, inf, 0, Signal='steeringRate');
assert(flagPassRate);
assert(maxRate == 0);
assert(signalValues(1) == 0);

%% TEST case: steering right counts by its size
figNum = 20003;
titleString = sprintf('TEST case: negative steering angle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

steeringTime = (0:0.1:2)';
steeringHistory = [steeringTime, -0.6*(steeringTime >= 1)];
[flagPassAngle, timeOfFirstFail] = fcn_VD_inputAssessment(steeringHistory, -inf, inf, deg2rad(30));
assert(~flagPassAngle);
assert(abs(timeOfFirstFail - 1) < 1E-9);

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

steeringTime = (0:0.1:2)';
steeringHistory = [steeringTime, 0*steeringTime];
badCalls = { ...
	@() fcn_VD_inputAssessment(steeringHistory, -inf, inf, 0.5, Signal='steeringTorque'); ...   % unknown signal
	@() fcn_VD_inputAssessment(flipud(steeringHistory), -inf, inf, 0.5); ...                    % time decreasing
	@() fcn_VD_inputAssessment(steeringHistory(:,2), -inf, inf, 0.5)};                          % no time column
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

steeringTime = (0:0.01:3)';
steeringHistory = [steeringTime, 0.05*(steeringTime >= 1)];
numFiguresBefore = numel(findall(groot, 'Type', 'figure'));
[flagPassRate, timeOfFirstFail] = fcn_VD_inputAssessment(steeringHistory, -inf, inf, deg2rad(30), ...
	Signal='steeringRate', FigNum=-1);
assert(~flagPassRate);
assert(abs(timeOfFirstFail - 1) < 1E-9);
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
	% Steering torque is not a signal yet (Someday W028)
	fcn_VD_inputAssessment([(0:0.1:1)', zeros(11,1)], -inf, inf, 1, Signal='steeringTorque');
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
