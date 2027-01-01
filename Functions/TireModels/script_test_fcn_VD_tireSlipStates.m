% script_test_fcn_VD_tireSlipStates.m
% tests fcn_VD_tireSlipStates.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireSlipStates
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireSlipStates
%   % * First write (W202, D383)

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

%% DEMO case: the natural frequencies of a car on its tires, and its time step
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: natural frequencies and the time step\n',figNum);

% Inputs: the settings (here the defaults); the car [FL RL RR FR]; the load on each wheel [N]
load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
wheelLoads = [4086; 2683; 2683; 4086];
slipStates = fcn_VD_tireSlipStates("defaults", vehicle, wheelLoads);

fprintf(1,'  front wheel: sideways %.1f Hz, lengthways %.1f Hz, the wheel alone %.1f Hz; longest step %.2f ms\n', ...
	slipStates.FrequencyLateral(1), slipStates.FrequencyLongitudinal(1), slipStates.FrequencyWheel(1), 1000*slipStates.LongestStep);

% Check variable sizes and values
assert(isequal(size(slipStates.LateralLength), [4 1]) && all(slipStates.LateralLength == 0.91));
assert(all(slipStates.LongitudinalLength == 0.091));
% (the wheel alone is the fastest by far: a step from the other two would be too long)
assert(all(slipStates.FrequencyWheel > 4*slipStates.FrequencyLongitudinal));
assert(abs(slipStates.LongestStep*10*max(slipStates.FrequencyWheel) - 1) < 1E-12);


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

%% TEST case: the frequencies against hand calculations
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: frequencies by hand\n',figNum);
vehicle = struct('Ca', 30000, 'Cx', 80000, 'Re', 0.3, 'Iw', 0.9);
slipStates = fcn_VD_tireSlipStates(struct('LateralLength', 0.5, 'LongitudinalLength', 0.1), vehicle, 9.81*300);
% 300 kg on a spring of 30000/0.5 N/m, and on one of 80000/0.1 N/m; the wheel's 0.9/0.3^2 = 10 kg on the second
assert(abs(slipStates.FrequencyLateral*2*pi - sqrt(60000/300)) < 1E-9);
assert(abs(slipStates.FrequencyLongitudinal*2*pi - sqrt(800000/300)) < 1E-9);
assert(abs(slipStates.FrequencyWheel*2*pi - sqrt(800000/10)) < 1E-9);

%% TEST case: the settings alone, and settings that keep the other defaults
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: settings\n',figNum);
settings = fcn_VD_tireSlipStates("defaults");
assert(isequal(fieldnames(settings), {'LateralLength';'LongitudinalLength';'DampingRatio';'WheelDampingRatio';'StepsPerPeriod'}));
changed = fcn_VD_tireSlipStates(struct('StepsPerPeriod', 20), vehicle, 9.81*300);
usual = fcn_VD_tireSlipStates("defaults", vehicle, 9.81*300);
assert(abs(2*changed.LongestStep - usual.LongestStep) < 1E-15 && changed.LateralLength == settings.LateralLength);

%% TEST case: bad settings stop with an error
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: bad settings\n',figNum);
badSettings = {"default", true, struct('Length', 1), struct('LateralLength', 0), struct('DampingRatio', NaN), struct('LateralLength', [1 2 3]), struct('DampingRatio', [1 1])};
badNames = {'badSettings', 'badSettings', 'badSettings', 'badValue', 'badValue', 'badValue', 'badValue'};
for ith_bad = 1:numel(badSettings)
	errorID = '';
	try
		fcn_VD_tireSlipStates(badSettings{ith_bad}, vehicle, [3000; 3000]);
	catch badCall
		errorID = badCall.identifier;
	end
	assert(strcmp(errorID, ['fcn_VD_tireSlipStates:' badNames{ith_bad}]), 'Bad settings %d did not stop', ith_bad);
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
vehicle = struct('Ca', 30000, 'Cx', 80000, 'Re', 0.3, 'Iw', 0.9);
assert(isequal(fcn_VD_tireSlipStates("defaults", vehicle, 3000, FigNum=-1), fcn_VD_tireSlipStates("defaults", vehicle, 3000)));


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
	%% A length of zero
	fcn_VD_tireSlipStates(struct('LateralLength', 0), struct(), 3000);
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
