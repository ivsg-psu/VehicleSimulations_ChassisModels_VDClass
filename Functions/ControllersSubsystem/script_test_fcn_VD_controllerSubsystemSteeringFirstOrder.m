% script_test_fcn_VD_controllerSubsystemSteeringFirstOrder.m
% tests fcn_VD_controllerSubsystemSteeringFirstOrder

% REVISION HISTORY:
%
% As: script_test_fcn_VD_controllerSubsystemSteeringFirstOrder
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerSubsystemSteeringFirstOrder
%   % * First write (W010)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerSubsystemSteeringFirstOrder
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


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

%% DEMO case: a 5-degree step, with the default actuator
figNum = 10001;
titleString = sprintf('DEMO case: a 5-degree step, with the default actuator');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
[steeringAngle, controllerStates, controllerOutputs] = fcn_VD_controllerSubsystemSteeringFirstOrder( ...
	5*pi/180, [], parameters, 0.01, FigNum=figNum);

% Types and sizes
assert(isnumeric(steeringAngle) && isscalar(steeringAngle));
assert(isstruct(controllerStates) && isfield(controllerStates, 'SteeringAngle'));
assert(all(isfield(controllerOutputs, {'AngleAtStart','AngleAtEnd','FlagRateLimited','FlagAngleLimited'})));
% From straight wheels, the first step moves a little toward 5 degrees:
% the mean over the step is less than the angle at its end
assert(steeringAngle > 0 && steeringAngle < controllerStates.SteeringAngle && controllerStates.SteeringAngle < 5*pi/180);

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

%% TEST case: the defaults
figNum = 20001;
titleString = sprintf('TEST case: the defaults');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
assert(parameters.TimeConstant == 0.1);
assert(isinf(parameters.MaxSteeringRate) && isinf(parameters.MaxSteeringAngle));
assert(parameters.InitialSteeringAngle == 0);

%% TEST case: the step response is the exact exponential
figNum = 20002;
titleString = sprintf('TEST case: the step response is the exact exponential');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% angle(t) = command*(1 - exp(-t/TimeConstant)), from straight wheels; and
% each step's mean angle times deltaT adds up to the integral of angle(t)
parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
command = 5*pi/180;
deltaT = 0.01;
numberOfSteps = 50;
[anglesAtEnd, meanAngles] = fcn_INTERNAL_runSteps(command*ones(numberOfSteps,1), parameters, deltaT);
stepEndTimes = (1:numberOfSteps)'*deltaT;
tau = parameters.TimeConstant;
assert(max(abs(anglesAtEnd - command*(1 - exp(-stepEndTimes/tau)))) < 1E-14);
integralExact = command*(stepEndTimes(end) - tau*(1 - exp(-stepEndTimes(end)/tau)));
assert(abs(sum(meanAngles)*deltaT - integralExact) < 1E-14);

%% TEST case: the answer does not depend on the time step
figNum = 20003;
titleString = sprintf('TEST case: the answer does not depend on the time step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
anglesCoarse = fcn_INTERNAL_runSteps(command*ones(5,1), parameters, 0.1);    % 0.5 s in 5 steps
anglesFine = fcn_INTERNAL_runSteps(command*ones(500,1), parameters, 0.001); % 0.5 s in 500 steps
assert(abs(anglesCoarse(end) - anglesFine(end)) < 1E-14);

%% TEST case: the rate limit
figNum = 20004;
titleString = sprintf('TEST case: the rate limit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% At 0.1 rad/s, a 0.2 rad step takes at least 2 s, as a straight ramp
parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
parameters.MaxSteeringRate = 0.1;
deltaT = 0.01;
[anglesAtEnd, meanAngles, flagsRate] = fcn_INTERNAL_runSteps(0.2*ones(300,1), parameters, deltaT);
assert(max(abs(diff([0; anglesAtEnd]))) <= 0.1*deltaT + 1E-15);
assert(abs(anglesAtEnd(100) - 0.1) < 1E-12);            % 1 s: halfway, on the ramp
assert(all(flagsRate(1:150)));                          % limited early on
assert(abs(anglesAtEnd(end) - 0.2) < 1E-3);             % and gets there in the end
assert(abs(meanAngles(1) - 0.1*deltaT/2) < 1E-15);      % the first step's mean: half its ramp

%% TEST case: the angle limit
figNum = 20005;
titleString = sprintf('TEST case: the angle limit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
parameters.MaxSteeringAngle = 0.1;
[anglesAtEnd, meanAngles, ~, flagsAngle] = fcn_INTERNAL_runSteps(-0.5*ones(100,1), parameters, 0.01);
assert(min(anglesAtEnd) >= -0.1 && min(meanAngles) >= -0.1);
assert(anglesAtEnd(end) == -0.1);
assert(flagsAngle(end));

%% TEST case: the state carries from call to call; a start angle
figNum = 20006;
titleString = sprintf('TEST case: the state carries from call to call; a start angle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Holding the command at the start angle keeps the wheels still
parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
parameters.InitialSteeringAngle = 0.05;
[anglesAtEnd, meanAngles] = fcn_INTERNAL_runSteps(0.05*ones(10,1), parameters, 0.01);
assert(max(abs([anglesAtEnd; meanAngles] - 0.05)) < 1E-15);
% A negative command turns the wheels right, the mirror image of a left step
anglesLeft = fcn_INTERNAL_runSteps(0.1*ones(20,1), fcn_VD_controllerSubsystemSteeringFirstOrder("defaults"), 0.01);
anglesRight = fcn_INTERNAL_runSteps(-0.1*ones(20,1), fcn_VD_controllerSubsystemSteeringFirstOrder("defaults"), 0.01);
assert(isequal(anglesLeft, -anglesRight));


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

parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
steeringAngle = fcn_VD_controllerSubsystemSteeringFirstOrder(0.1, [], parameters, 0.01, FigNum=[]);
assert(steeringAngle > 0);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

steeringAngleFast = fcn_VD_controllerSubsystemSteeringFirstOrder(0.1, [], parameters, 0.01, FigNum=-1);
assert(steeringAngleFast == steeringAngle);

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
	parameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");

	%% A command that is not one number
	fcn_VD_controllerSubsystemSteeringFirstOrder([0.1 0.2], [], parameters, 0.01);

	%% A time constant of zero
	badParameters = parameters; badParameters.TimeConstant = 0;
	fcn_VD_controllerSubsystemSteeringFirstOrder(0.1, [], badParameters, 0.01);

	%% A missing field
	fcn_VD_controllerSubsystemSteeringFirstOrder(0.1, [], rmfield(parameters, 'MaxSteeringRate'), 0.01);

	%% A time step of zero
	fcn_VD_controllerSubsystemSteeringFirstOrder(0.1, [], parameters, 0);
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

%% fcn_INTERNAL_runSteps
function [anglesAtEnd, meanAngles, flagsRate, flagsAngle] = fcn_INTERNAL_runSteps(commands, parameters, deltaT)
% Calls the actuator once per command, carrying its state, as a chassis
% model would; returns the angle at each step's end, each step's mean
% angle, and whether each limit acted
numberOfSteps = numel(commands);
anglesAtEnd = zeros(numberOfSteps,1);
meanAngles = zeros(numberOfSteps,1);
flagsRate = false(numberOfSteps,1);
flagsAngle = false(numberOfSteps,1);
controllerStates = [];
for ith_step = 1:numberOfSteps
	[meanAngles(ith_step), controllerStates, stepOutputs] = fcn_VD_controllerSubsystemSteeringFirstOrder( ...
		commands(ith_step), controllerStates, parameters, deltaT, FigNum=-1);
	anglesAtEnd(ith_step) = controllerStates.SteeringAngle;
	flagsRate(ith_step) = stepOutputs.FlagRateLimited;
	flagsAngle(ith_step) = stepOutputs.FlagAngleLimited;
end
end % Ends fcn_INTERNAL_runSteps
