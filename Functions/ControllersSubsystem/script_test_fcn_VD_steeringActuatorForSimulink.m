% script_test_fcn_VD_steeringActuatorForSimulink.m
% tests fcn_VD_steeringActuatorForSimulink.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_steeringActuatorForSimulink
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_steeringActuatorForSimulink
%   % * First write (SUB-Q003)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_steeringActuatorForSimulink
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

%% DEMO case: the first-order steering actuator, made ready for a Simulink model
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: an actuator for Simulink (no plot)\n',figNum);

% Inputs: the solvers' SteeringSubsystem structure (the actuator's function
% and its parameters), and the time step [s]
actuatorParameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
steeringSubsystem = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, 'Parameters', actuatorParameters);
steeringActuator = fcn_VD_steeringActuatorForSimulink(steeringSubsystem, 0.01);

assert(steeringActuator.FlagOn == 1);
assert(strcmp(steeringActuator.FunctionName, 'fcn_VD_controllerSubsystemSteeringFirstOrder'));
assert(isequal(steeringActuator.Parameters, actuatorParameters));
assert(isequal(steeringActuator.StateNames, {'SteeringAngle'}));
assert(steeringActuator.FlagInitialStates == 0);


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

%% TEST case: no actuator
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: [] switches the actuator off\n',figNum);
steeringActuator = fcn_VD_steeringActuatorForSimulink([], 0.01);
assert(steeringActuator.FlagOn == 0);

%% TEST case: starting states, given as a structure, in the order of the names
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: starting states of the second-order actuator\n',figNum);
steeringSubsystem = struct('Function', "fcn_VD_controllerSubsystemSteeringSecondOrder", ...
	'Parameters', fcn_VD_controllerSubsystemSteeringSecondOrder("defaults"), ...
	'InitialStates', struct('SteeringRate', 0.2, 'SteeringAngle', 0.01));   % fields in another order on purpose
steeringActuator = fcn_VD_steeringActuatorForSimulink(steeringSubsystem, 0.01);
assert(steeringActuator.FlagInitialStates == 1);
assert(steeringActuator.InitialStateValues(strcmp(steeringActuator.StateNames,'SteeringAngle')) == 0.01);
assert(steeringActuator.InitialStateValues(strcmp(steeringActuator.StateNames,'SteeringRate')) == 0.2);

%% TEST case: what Simulink cannot take stops with a clear error
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: error messages\n',figNum);
badCalls = { ...
	'fcn_VD_steeringActuatorForSimulink:steeringSubsystem', struct('Function', @sin); ...
	'fcn_VD_steeringActuatorForSimulink:anonymousFunction', struct('Function', @(a,b,c,d,varargin) a, 'Parameters', [])};
for ith_call = 1:size(badCalls,1)
	errorID = '';
	try
		fcn_VD_steeringActuatorForSimulink(badCalls{ith_call,2}, 0.01);
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, badCalls{ith_call,1}));
end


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

%% Basic fast mode: the same answer
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
steeringSubsystem = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, ...
	'Parameters', fcn_VD_controllerSubsystemSteeringFirstOrder("defaults"));
assert(isequal(fcn_VD_steeringActuatorForSimulink(steeringSubsystem, 0.01, FigNum=-1), ...
	fcn_VD_steeringActuatorForSimulink(steeringSubsystem, 0.01)));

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
	% No Parameters field
	fcn_VD_steeringActuatorForSimulink(struct('Function', @sin), 0.01);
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
