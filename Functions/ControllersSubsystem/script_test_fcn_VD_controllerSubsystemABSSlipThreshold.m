% script_test_fcn_VD_controllerSubsystemABSSlipThreshold.m
% tests fcn_VD_controllerSubsystemABSSlipThreshold.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_controllerSubsystemABSSlipThreshold
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerSubsystemABSSlipThreshold
%   % * First write (W138, D265)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerSubsystemABSSlipThreshold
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

%% DEMO case: one sample, four wheels, each in its own state
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: one sample of the ABS\n',figNum);

% Inputs: the torque asked for at each wheel [N-m] (negative brakes); each
% wheel's slip ratio (-1 is locked); the car's speed [m/s]; no states yet;
% the parameters; the time since the last sample [s]; the figure
parameters = fcn_VD_controllerSubsystemABSSlipThreshold("defaults");
[wheelTorques, controllerStates, controllerOutputs] = fcn_VD_controllerSubsystemABSSlipThreshold( ...
	[-1000; -1000; -1000; 200], [-0.05; -0.10; -0.30; 0], 20, [], parameters, 0.001, FigNum=figNum);

% Only the wheel past CutSlip is touched: its torque starts to fall
assert(isequal(controllerOutputs.Modes, [0; 0; 3; 0]));
assert(isequal(wheelTorques([1 2 4]), [-1000; -1000; 200]));
assert(abs(wheelTorques(3) + 1000*(1 - 0.001/parameters.CutTime)) < 1E-9);
assert(isequal(controllerStates.FlagActive, [false; false; true; false]));

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));
close all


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

%% TEST case: cut, hold, restore, let go
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: the rule, one wheel through a whole cycle\n',figNum);
parameters = fcn_VD_controllerSubsystemABSSlipThreshold("defaults");
command = -1000;
states = [];
slipsInTurn = [-0.05*ones(1,5), -0.30*ones(1,20), -0.12*ones(1,10), -0.03*ones(1,200)];
torques = zeros(1, numel(slipsInTurn));
modes = zeros(1, numel(slipsInTurn));
for ith_sample = 1:numel(slipsInTurn)
	[torques(ith_sample), states, outputs] = fcn_VD_controllerSubsystemABSSlipThreshold(command, slipsInTurn(ith_sample), 20, states, parameters, 0.001);
	modes(ith_sample) = outputs.Modes;
end
assert(all(torques(1:5) == command) && all(modes(1:5) == 0));             % idle: the command goes through
assert(all(modes(6:25) == 3) && abs(torques(25) + 1000*(1 - 20*0.001/parameters.CutTime)) < 1E-9);   % 20 ms of cutting
assert(all(modes(26:35) == 2) && all(torques(26:35) == torques(25)));     % hold
assert(all(diff(torques(36:end)) <= 0) && torques(end) == command);       % restored, never past the command
restoring = find(modes == 1);
assert(abs(torques(restoring(2)) - torques(restoring(1)) + 1000*0.001/parameters.RestoreTime) < 1E-9);
assert(modes(end) == 0 && ~states.FlagActive);                            % and the ABS lets go

%% TEST case: never below zero, never past the command, drive torque and slow cars untouched
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: limits\n',figNum);
states = [];
for ith_sample = 1:200
	[torque, states] = fcn_VD_controllerSubsystemABSSlipThreshold(-1000, -0.9, 20, states, parameters, 0.001);
	assert(torque <= 0 && torque >= -1000);
end
assert(torque == 0);                                                       % a wheel that stays locked gets no brake
[torque, states] = fcn_VD_controllerSubsystemABSSlipThreshold(-300, -0.10, 20, struct('BrakeTorque', 800, 'FlagActive', true), parameters, 0.001);
assert(torque == -300 && states.BrakeTorque == 300);                       % the driver eases off: at most what is asked for
assert(fcn_VD_controllerSubsystemABSSlipThreshold(500, -0.9, 20, [], parameters, 0.001) == 500);   % driving
assert(fcn_VD_controllerSubsystemABSSlipThreshold(-1000, -0.9, 1, [], parameters, 0.001) == -1000);   % 1 m/s: off, so the car can stop

%% TEST case: bad inputs stop with an error
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: bad inputs\n',figNum);
swapped = parameters; swapped.CutSlip = 0.05;
badCalls = {@() fcn_VD_controllerSubsystemABSSlipThreshold("default"), 'commands'; ...
	@() fcn_VD_controllerSubsystemABSSlipThreshold([-1; -1], 0, 20, [], parameters, 0.001), 'slips'; ...
	@() fcn_VD_controllerSubsystemABSSlipThreshold(-1, 0, 20, [], struct(), 0.001), 'parameters'; ...
	@() fcn_VD_controllerSubsystemABSSlipThreshold(-1, 0, 20, [], swapped, 0.001), 'thresholds'; ...
	@() fcn_VD_controllerSubsystemABSSlipThreshold(-1, 0, 20, [], parameters, 0), 'deltaT'};
for ith_bad = 1:size(badCalls, 1)
	stoppedWith = '';
	try
		badCalls{ith_bad,1}();
	catch badCall
		stoppedWith = badCall.identifier;
	end
	assert(strcmp(stoppedWith, ['fcn_VD_controllerSubsystemABSSlipThreshold:' badCalls{ith_bad,2}]));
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

%% Fast mode gives the same answer
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
assert(isequal(fcn_VD_controllerSubsystemABSSlipThreshold(-1000, -0.3, 20, [], parameters, 0.001, FigNum=-1), ...
	fcn_VD_controllerSubsystemABSSlipThreshold(-1000, -0.3, 20, [], parameters, 0.001)));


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
	%% The restore threshold above the cut threshold
	fcn_VD_controllerSubsystemABSSlipThreshold(-1, 0, 20, [], swapped, 0.001);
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
