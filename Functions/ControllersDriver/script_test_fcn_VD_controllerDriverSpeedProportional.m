% script_test_fcn_VD_controllerDriverSpeedProportional.m
% tests fcn_VD_controllerDriverSpeedProportional: a P speed controller
% with limits from the vehicle's parameters (W058, D082, D083).

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedProportional
%   % * First write (W058). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedProportional
%   % * States read by name (speedRun.U), not by column number (W006)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedProportional
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1 (1XXXXXX: DEMO cases)
%% DEMO case: the Prius's speed controller, torque against speed
figNum = 10001;
titleString = sprintf('DEMO case: torque against speed for the Prius, target 25 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
parameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
parameters.TargetSpeed = 25;
[totalTorque, controllerStates, controllerOutputs] = fcn_VD_controllerDriverSpeedProportional(struct('U', 22), [], ...
	parameters, 0.01, FigNum=figNum);
fprintf(1,'   gain %.0f N-m per m/s, drive power %.0f kW, brake limit %.0f N-m; at 22 m/s it asks %.0f N-m\n', ...
	parameters.ProportionalGain, parameters.MaxDrivePower/1000, parameters.MaxBrakeTorque, totalTorque);
assert(totalTorque > 0 && isempty(controllerStates) && controllerOutputs.SpeedError == 3);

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
% Figures start with 2 (2XXXXXX: TEST cases)
%% TEST case: the "defaults" call takes every limit from the vehicle
figNum = 20001;
titleString = sprintf('TEST case: defaults from the vehicle parameters');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
rollingRadius = mean(vehicle.Re);
parameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
assert(isnan(parameters.TargetSpeed));
assert(abs(parameters.ProportionalGain - vehicle.m*rollingRadius/2) < 1E-9);
assert(abs(parameters.MaxDrivePower - vehicleParameters.EnginePeakHorsepower*745.7) < 1E-9);
assert(abs(parameters.MaxBrakeTorque - vehicle.m*9.81*rollingRadius) < 1E-9);
assert(parameters.RollingRadius == rollingRadius && isinf(parameters.MaxDriveTorque));
% Other choices
parameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters, TimeConstant=4, MaxBrakeDeceleration=0.5);
assert(abs(parameters.ProportionalGain - vehicle.m*rollingRadius/4) < 1E-9);
assert(abs(parameters.MaxBrakeTorque - 0.5*vehicle.m*9.81*rollingRadius) < 1E-9);

%% TEST case: the P law inside the limits
figNum = 20002;
titleString = sprintf('TEST case: torque = gain x speed error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

parameters = struct('TargetSpeed', 25, 'ProportionalGain', 200, 'MaxDrivePower', 1E5, 'RollingRadius', 0.3, ...
	'MaxDriveTorque', Inf, 'MaxBrakeTorque', 5000);
[slowTorque, ~, slowOutputs] = fcn_VD_controllerDriverSpeedProportional(struct('U', 24), [], parameters, 0.01);
[fastTorque, ~, fastOutputs] = fcn_VD_controllerDriverSpeedProportional(struct('U', 26.5), [], parameters, 0.01);
[onTargetTorque] = fcn_VD_controllerDriverSpeedProportional(struct('U', 25, 'V', 1, 'r', 0.1), [], parameters, 0.01);
assert(slowTorque == 200 && ~slowOutputs.FlagLimited);
assert(fastTorque == -300 && ~fastOutputs.FlagLimited && fastOutputs.SpeedError == -1.5);
assert(onTargetTorque == 0);

%% TEST case: the limits: drive by power at this speed, brake by MaxBrakeTorque
figNum = 20003;
titleString = sprintf('TEST case: drive and brake limits');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

parameters = struct('TargetSpeed', 25, 'ProportionalGain', 1000, 'MaxDrivePower', 50000, 'RollingRadius', 0.3, ...
	'MaxDriveTorque', Inf, 'MaxBrakeTorque', 2000);
% 10 m/s short at 15 m/s: asks 10000, the power allows 50000*0.3/15 = 1000
[driveTorque, ~, driveOutputs] = fcn_VD_controllerDriverSpeedProportional(struct('U', 15), [], parameters, 0.01);
assert(abs(driveTorque - 1000) < 1E-9 && driveOutputs.FlagLimited && driveOutputs.UnlimitedTorque == 10000);
% 5 m/s too fast: asks -5000, the brakes give -2000
brakeTorque = fcn_VD_controllerDriverSpeedProportional(struct('U', 30), [], parameters, 0.01);
assert(brakeTorque == -2000);
% A cap on drive torque wins where it is lower than the power limit
parameters.MaxDriveTorque = 600;
cappedTorque = fcn_VD_controllerDriverSpeedProportional(struct('U', 15), [], parameters, 0.01);
assert(cappedTorque == 600);
% At a crawl the power limit uses 1 m/s, so it stays finite
parameters.MaxDriveTorque = Inf;
crawlTorque = fcn_VD_controllerDriverSpeedProportional(struct('U', 0.2), [], parameters, 0.01);
assert(abs(crawlTorque - 50000*0.3/1) < 1E-9);

%% TEST case: closed loop in dt7dof: from 20 m/s up to 25 m/s, then held
figNum = 20004;
titleString = sprintf('TEST case: dt7dof speeds up to the target and holds it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
parameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
parameters.TargetSpeed = 25;
speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', parameters);
[states, t, inputsUsed] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 15], [0 0 0; 15 0 0], vehicleParameters, ...
	TorqueController=speedController, FigNum=-1);
totalTorque = sum(inputsUsed(:,2:5), 2);
speedRun = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);   % the states by name
fprintf(1,'   speed %.2f m/s at 5 s, %.3f m/s at 15 s (overshoot %.3f m/s); torque %.0f N-m at the start, %.0f N-m at the end\n', ...
	interp1(t, speedRun.U, 5), speedRun.U(end), max(speedRun.U) - 25, totalTorque(1), totalTorque(end));
assert(abs(totalTorque(1) - parameters.ProportionalGain*5) < 1E-6);   % first step: gain x 5 m/s
% A P controller settles BELOW the target: it needs a speed error to make
% the steady torque that holds off drag and rolling resistance, and that
% error is the torque divided by the gain. Measured 2026-12-08: settles at
% 24.48 m/s, 113 N-m, gain 218 N-m per m/s: 0.52 m/s short. (A PI
% controller would remove it; TO-DO in the function.)
lastTwoSeconds = t >= t(end) - 2;
steadyError = 25 - speedRun.U(end);
assert(max(speedRun.U(lastTwoSeconds)) - min(speedRun.U(lastTwoSeconds)) < 0.01);   % settled
assert(abs(steadyError - totalTorque(end)/parameters.ProportionalGain) < 1E-9);  % error = steady torque / gain
assert(steadyError > 0 && steadyError < 1);                                       % short of the target, by under 1 m/s
assert(max(speedRun.U) < 25);                                                     % no overshoot
assert(all(diff(speedRun.U) > -1E-3));                                 % never slows on the way up

%% TEST case: the target must be set; bad parameters stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad calls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
noTarget = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
badCalls = { ...
	@() fcn_VD_controllerDriverSpeedProportional(struct('U', 20), [], noTarget, 0.01); ...             % target not set
	@() fcn_VD_controllerDriverSpeedProportional(struct('U', 20), [], noTarget, 0.01, FigNum=-1); ...  % ... also in fast mode
	@() fcn_VD_controllerDriverSpeedProportional(struct('V', 20), [], struct('TargetSpeed', 25), 0.01); ...  % no U
	@() fcn_VD_controllerDriverSpeedProportional(struct('U', 20), [], struct('TargetSpeed', 25), 0.01); ...  % fields missing
	@() fcn_VD_controllerDriverSpeedProportional("defaults", struct('Mass', 1400))};                         % no engine power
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
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8 (8XXXXXX: FAST cases)
%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);
parameters = struct('TargetSpeed', 25, 'ProportionalGain', 200, 'MaxDrivePower', 1E5, 'RollingRadius', 0.3, ...
	'MaxDriveTorque', Inf, 'MaxBrakeTorque', 5000);
normalTorque = fcn_VD_controllerDriverSpeedProportional(struct('U', 23), [], parameters, 0.01, FigNum=[]);
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);
fastTorque = fcn_VD_controllerDriverSpeedProportional(struct('U', 23), [], parameters, 0.01, FigNum=-1);
assert(fastTorque == normalTorque);
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
Niterations = 1000;
tic;
for ith_test = 1:Niterations
	normalTorque = fcn_VD_controllerDriverSpeedProportional(struct('U', 23), [], parameters, 0.01);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	fastTorque = fcn_VD_controllerDriverSpeedProportional(struct('U', 23), [], parameters, 0.01, FigNum=-1);
end
fastMethod = toc;
fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (none)

%% Fail conditions
if 1==0
	%% The target is never set
	load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
	parameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
	fcn_VD_controllerDriverSpeedProportional(struct('U', 20), [], parameters, 0.01);
end

%% Functions follow
