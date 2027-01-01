% script_test_fcn_VD_controllerSubsystemSteeringSecondOrder.m
% tests fcn_VD_controllerSubsystemSteeringSecondOrder

% REVISION HISTORY:
%
% As: script_test_fcn_VD_controllerSubsystemSteeringSecondOrder
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerSubsystemSteeringSecondOrder
%   % * First write (W010)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerSubsystemSteeringSecondOrder
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerSubsystemSteeringSecondOrder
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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a 5-degree step, with the default actuator
figNum = 10001;
titleString = sprintf('DEMO case: a 5-degree step, with the default actuator');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

parameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
[steeringAngle, controllerStates, controllerOutputs] = fcn_VD_controllerSubsystemSteeringSecondOrder( ...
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

%% TEST case: the step response is the textbook one, for three dampings
figNum = 20001;
titleString = sprintf('TEST case: the step response is the exact solution; steady gain of 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

defaults = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
assert(defaults.NaturalFrequency == 3.5 && defaults.DampingRatio == 1 && isinf(defaults.MaxSteeringRate));
command = 5*pi/180;
deltaT = 0.01;
times = (1:100)'*deltaT;
wn = 2*pi*3.5;
for dampingRatio = [0.5 1 2]
	parameters = defaults;
	parameters.DampingRatio = dampingRatio;
	[anglesAtEnd, meanAngles] = fcn_INTERNAL_runSteps(command*ones(100,1), parameters, deltaT);
	if dampingRatio == 1
		exact = 1 - (1 + wn*times).*exp(-wn*times);
	else
		root = sqrt(complex(dampingRatio^2 - 1));
		exact = real(1 - exp(-dampingRatio*wn*times).*(cosh(root*wn*times) + dampingRatio/root*sinh(root*wn*times)));
	end
	assert(max(abs(anglesAtEnd - command*exact)) < 1E-12);
	% The mean angles add up to the integral: once settled, the wheels trail
	% a held command by 2 zeta/wn seconds
	if dampingRatio == 1
		assert(abs(command*times(end) - sum(meanAngles)*deltaT - command*2/wn) < 1E-6);
		assert(max(anglesAtEnd) <= command);          % critically damped: no overshoot
		assert(abs(anglesAtEnd(end)/command - 1) < 1E-6);   % steady gain of 1
	elseif dampingRatio < 1
		assert(max(anglesAtEnd) > 1.1*command);       % underdamped: overshoots
	end
end

%% TEST case: a higher natural frequency is faster; the time step does not matter
figNum = 20002;
titleString = sprintf('TEST case: 7 Hz against 3.5 Hz; 0.05 s against 0.001 s steps');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fast = defaults;
fast.NaturalFrequency = 7;
slowAngles = fcn_INTERNAL_runSteps(command*ones(100,1), defaults, 0.01);
fastAngles = fcn_INTERNAL_runSteps(command*ones(50,1), fast, 0.01);
assert(max(abs(fastAngles - slowAngles(2:2:100))) < 1E-12);   % twice the frequency: the same curve in half the time
coarse = fcn_INTERNAL_runSteps(command*ones(10,1), defaults, 0.05);
fine = fcn_INTERNAL_runSteps(command*ones(500,1), defaults, 0.001);
assert(max(abs(coarse - fine(50:50:500))) < 1E-12);

%% TEST case: the slew rate
figNum = 20003;
titleString = sprintf('TEST case: the slew rate');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

limited = defaults;
limited.MaxSteeringRate = 0.2;   % rad/s; without it this step would reach about 0.7
[anglesAtEnd, meanAngles, flagsRate] = fcn_INTERNAL_runSteps(command*ones(150,1), limited, 0.01);
assert(max(abs(diff([0; anglesAtEnd])))/0.01 <= 0.2*(1 + 1E-9));
assert(any(flagsRate) && ~flagsRate(end));
assert(abs((anglesAtEnd(30) - anglesAtEnd(20))/0.1 - 0.2) < 1E-9);   % a ramp at the slew rate
assert(abs(anglesAtEnd(end)/command - 1) < 1E-3);                    % and it gets there
assert(all(meanAngles >= [0; anglesAtEnd(1:end-1)] - 1E-12) && all(meanAngles <= anglesAtEnd + 1E-12));
% A slew rate never reached changes nothing
limited.MaxSteeringRate = 5;
assert(max(abs(fcn_INTERNAL_runSteps(command*ones(100,1), limited, 0.01) - slowAngles)) < 1E-9);

%% TEST case: the angle limit; left and right are mirror images
figNum = 20004;
titleString = sprintf('TEST case: the angle limit, and symmetry');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stopped = defaults;
stopped.MaxSteeringAngle = 0.05;
[anglesAtEnd, meanAngles, ~, flagsAngle] = fcn_INTERNAL_runSteps(-command*ones(100,1), stopped, 0.01);
assert(min(anglesAtEnd) == -0.05 && min(meanAngles) >= -0.05 && flagsAngle(end));
assert(max(abs(fcn_INTERNAL_runSteps(-command*ones(100,1), defaults, 0.01) + slowAngles)) < 1E-15);

%% TEST case: it fills the solvers' option SteeringSubsystem=
figNum = 20005;
titleString = sprintf('TEST case: st2dof driven through it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', defaults);
holdSteering = @(vehicleState, referencePath, controllerParameters) 0.02;
[states, ~, steeringUsed, ~, steeringCommanded] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [0 2], ...
	holdSteering, [0 0; 100 0], struct(), vehicleParameters, 20, SteeringSubsystem=steeringActuator, FigNum=-1);
[statesIdeal, ~, steeringIdeal] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [0 2], ...
	holdSteering, [0 0; 100 0], struct(), vehicleParameters, 20, FigNum=-1);
assert(all(steeringCommanded == 0.02) && all(steeringIdeal == 0.02));
assert(steeringUsed(1) < 0.001 && abs(steeringUsed(end) - 0.02) < 1E-6);
assert(states(20,2) < statesIdeal(20,2) && abs(states(end,2)/statesIdeal(end,2) - 1) < 0.01);   % late, then the same yaw rate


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

parameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
steeringAngle = fcn_VD_controllerSubsystemSteeringSecondOrder(0.1, [], parameters, 0.01, FigNum=[]);
assert(steeringAngle > 0);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

steeringAngleFast = fcn_VD_controllerSubsystemSteeringSecondOrder(0.1, [], parameters, 0.01, FigNum=-1);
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
	parameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");

	%% A command that is not one number
	fcn_VD_controllerSubsystemSteeringSecondOrder([0.1 0.2], [], parameters, 0.01);

	%% A natural frequency of zero
	badParameters = parameters; badParameters.NaturalFrequency = 0;
	fcn_VD_controllerSubsystemSteeringSecondOrder(0.1, [], badParameters, 0.01);

	%% A missing field
	fcn_VD_controllerSubsystemSteeringSecondOrder(0.1, [], rmfield(parameters, 'MaxSteeringRate'), 0.01);

	%% A time step of zero
	fcn_VD_controllerSubsystemSteeringSecondOrder(0.1, [], parameters, 0);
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
	[meanAngles(ith_step), controllerStates, stepOutputs] = fcn_VD_controllerSubsystemSteeringSecondOrder( ...
		commands(ith_step), controllerStates, parameters, deltaT, FigNum=-1);
	anglesAtEnd(ith_step) = controllerStates.SteeringAngle;
	flagsRate(ith_step) = stepOutputs.FlagRateLimited;
	flagsAngle(ith_step) = stepOutputs.FlagAngleLimited;
end
end % Ends fcn_INTERNAL_runSteps
