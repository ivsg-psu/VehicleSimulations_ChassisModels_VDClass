% script_test_fcn_VD_controllerDriverSpeedProportionalIntegral.m
% tests fcn_VD_controllerDriverSpeedProportionalIntegral: a PI speed
% controller with the P controller's limits and anti-windup (W063, D082,
% D083).
%
% Run it from the repo's root folder: it loads the vehicle from Data.

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedProportionalIntegral
%   % * First write (W063). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedProportionalIntegral
%   % * States read by name (speedRun.U), not by column number (W006)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedProportionalIntegral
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
%% DEMO case: P and PI on the same speed-up in dt7dof
figNum = 10001;
titleString = sprintf('DEMO case: P and PI speed control, dt7dof from 20 to 25 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
endTime = 30;
parametersP = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
parametersP.TargetSpeed = 25;
parametersPI = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", vehicleParameters);
parametersPI.TargetSpeed = 25;
controllerP = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', parametersP);
controllerPI = struct('Function', @fcn_VD_controllerDriverSpeedProportionalIntegral, 'Parameters', parametersPI);
[statesP, tP] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 endTime], [0 0 0; endTime 0 0], vehicleParameters, ...
	TorqueController=controllerP, FigNum=-1);
[statesPI, tPI, inputsPI] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 endTime], [0 0 0; endTime 0 0], vehicleParameters, ...
	TorqueController=controllerPI, FigNum=-1);
runP = fcn_VD_statesToStruct(statesP, 'dt7dof', FigNum=-1);    % the states by name
runPI = fcn_VD_statesToStruct(statesPI, 'dt7dof', FigNum=-1);

figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle); hold(axesHandle, 'on'); grid(axesHandle, 'on');
plot(axesHandle, tP, runP.U, 'b-', 'LineWidth', 1.5, 'DisplayName', 'P: settles short');
plot(axesHandle, tPI, runPI.U, 'r-', 'LineWidth', 1.5, 'DisplayName', 'PI: reaches the target');
yline(axesHandle, 25, 'k--', 'DisplayName', 'target');
xlabel(axesHandle, 'Time (s)'); ylabel(axesHandle, 'Forward speed U (m/s)');
title(axesHandle, 'Speed control in dt7dof: P and PI, the same gain and limits');
legend(axesHandle, 'Location', 'southeast');
fprintf(1,'   at %g s: P %.3f m/s, PI %.4f m/s; PI overshoot %.3f m/s; PI torque at the end %.0f N-m\n', ...
	endTime, runP.U(end), runPI.U(end), max(runPI.U) - 25, sum(inputsPI(end,2:5)));
assert(abs(25 - runPI.U(end)) < 0.1*abs(25 - runP.U(end)));   % at least 10 times closer than P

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
%% TEST case: the "defaults" call: the P defaults plus IntegralGain
figNum = 20001;
titleString = sprintf('TEST case: defaults from the vehicle parameters');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
parametersP = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
parameters = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", vehicleParameters);
% Every P field the same, and the integral time 4 x the time constant (2 s)
fieldNames = fieldnames(parametersP);
for ith_field = 1:numel(fieldNames)
	assert(isequaln(parameters.(fieldNames{ith_field}), parametersP.(fieldNames{ith_field})));
end
assert(abs(parameters.IntegralGain - parametersP.ProportionalGain/8) < 1E-9);
% Other choices pass through
parameters = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", vehicleParameters, TimeConstant=4, IntegralTime=5);
assert(abs(parameters.IntegralGain - parameters.ProportionalGain/5) < 1E-9);
parametersP4 = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters, TimeConstant=4);
assert(abs(parameters.ProportionalGain - parametersP4.ProportionalGain) < 1E-9);

%% TEST case: the PI law and the integral, by hand
figNum = 20002;
titleString = sprintf('TEST case: torque = Kp x error + Ki x integral; the integral grows by error x deltaT');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

parameters = struct('TargetSpeed', 25, 'ProportionalGain', 200, 'IntegralGain', 50, 'MaxDrivePower', 1E5, ...
	'RollingRadius', 0.3, 'MaxDriveTorque', Inf, 'MaxBrakeTorque', 5000);
[torque, newIntegral, outputs] = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 24), 2, parameters, 0.01);
assert(abs(torque - (200*1 + 50*2)) < 1E-9);
assert(abs(newIntegral - (2 + 1*0.01)) < 1E-12);
assert(outputs.SpeedError == 1 && abs(outputs.IntegralTorque - 100) < 1E-12 && ~outputs.FlagLimited && ~outputs.FlagIntegralHeld);
% At the start ([] means no error summed yet): only the P term
[torque, newIntegral] = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 23), [], parameters, 0.1);
assert(abs(torque - 400) < 1E-9 && abs(newIntegral - 0.2) < 1E-12);
% IntegralGain 0 gives exactly the P controller
parameters.IntegralGain = 0;
torquePI = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 26.5), 3, parameters, 0.01);
torqueP = fcn_VD_controllerDriverSpeedProportional(struct('U', 26.5), [], rmfield(parameters, 'IntegralGain'), 0.01);
assert(torquePI == torqueP);

%% TEST case: anti-windup: the integral holds while a limit cuts the torque
figNum = 20003;
titleString = sprintf('TEST case: anti-windup at the drive and brake limits');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

parameters = struct('TargetSpeed', 25, 'ProportionalGain', 1000, 'IntegralGain', 100, 'MaxDrivePower', 50000, ...
	'RollingRadius', 0.3, 'MaxDriveTorque', Inf, 'MaxBrakeTorque', 2000);
% 10 m/s short at 15 m/s: full power (1000 N-m); more integral would only ask for more
[torque, newIntegral, outputs] = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 15), 4, parameters, 0.01);
assert(abs(torque - 1000) < 1E-9 && outputs.FlagLimited && outputs.FlagIntegralHeld && newIntegral == 4);
% 5 m/s too fast: full brakes; the integral holds too
[torque, newIntegral, outputs] = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 30), -1, parameters, 0.01);
assert(torque == -2000 && outputs.FlagIntegralHeld && newIntegral == -1);
% Braking at the limit because of a large NEGATIVE integral, while the car
% is slow: this error pulls the torque back off the limit, so it is added
[torque, newIntegral, outputs] = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 24), -100, parameters, 0.01);
assert(torque == -2000 && outputs.FlagLimited && ~outputs.FlagIntegralHeld && abs(newIntegral - (-100 + 0.01)) < 1E-12);

%% TEST case: closed loop in dt7dof: PI removes the P controller's steady error
figNum = 20004;
titleString = sprintf('TEST case: dt7dof reaches the target with PI; P settles short');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
endTime = 30;
parameters = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", vehicleParameters);
parameters.TargetSpeed = 25;
speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportionalIntegral, 'Parameters', parameters);
[states, t, inputsUsed, runResults] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 endTime], [0 0 0; endTime 0 0], ...
	vehicleParameters, TorqueController=speedController, FigNum=-1);
totalTorque = sum(inputsUsed(:,2:5), 2);
speedRun = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
fprintf(1,'   speed %.3f m/s at 10 s, %.4f m/s at %g s; overshoot %.3f m/s; steady torque %.0f N-m\n', ...
	interp1(t, speedRun.U, 10), speedRun.U(end), endTime, max(speedRun.U) - 25, totalTorque(end));
assert(runResults.EndReason == "end of time");
assert(abs(totalTorque(1) - parameters.ProportionalGain*5) < 1E-6);   % first step: P term only
% The steady torque that holds off drag is still there, but now it comes
% from the integral, with (almost) no speed error left
assert(abs(25 - speedRun.U(end)) < 0.02);
assert(totalTorque(end) > 50);
% Two equal poles by default (damping ratio 1), but the PI law's zero
% makes a target step overshoot: the textbook loop, y = 1 + exp(-w t)(w t - 1),
% peaks at w t = 2, exp(-2) = 13.5% of the step. Drag helps here: measured
% 2026-12-08, 0.40 m/s of the 5 m/s step (8%).
targetStep = 25 - 20;
assert(max(speedRun.U) - 25 > 0);                    % it does overshoot (the integral is paid back)...
assert(max(speedRun.U) - 25 < exp(-2)*targetStep);   % ...by no more than the textbook bound

%% TEST case: bad calls stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad calls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
noTarget = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", vehicleParameters);
goodParameters = noTarget; goodParameters.TargetSpeed = 25;
negativeGain = goodParameters; negativeGain.IntegralGain = -1;
badCalls = { ...
	@() fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 20), [], noTarget, 0.01); ...              % target not set
	@() fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 20), [], noTarget, 0.01, FigNum=-1); ...   % ... also in fast mode
	@() fcn_VD_controllerDriverSpeedProportionalIntegral(struct('V', 20), [], goodParameters, 0.01); ...        % no U
	@() fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 20), [], rmfield(goodParameters, 'IntegralGain'), 0.01); ... % no IntegralGain
	@() fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 20), [], negativeGain, 0.01); ...          % negative gain
	@() fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 20), [1 2], goodParameters, 0.01); ...     % two states
	@() fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 20), [], goodParameters, 0)};              % no time step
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
parameters = struct('TargetSpeed', 25, 'ProportionalGain', 200, 'IntegralGain', 50, 'MaxDrivePower', 1E5, ...
	'RollingRadius', 0.3, 'MaxDriveTorque', Inf, 'MaxBrakeTorque', 5000);
[normalTorque, normalIntegral] = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 23), 1, parameters, 0.01, FigNum=[]);
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);
[fastTorque, fastIntegral] = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 23), 1, parameters, 0.01, FigNum=-1);
assert(fastTorque == normalTorque && fastIntegral == normalIntegral);
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
Niterations = 1000;
tic;
for ith_test = 1:Niterations
	normalTorque = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 23), 1, parameters, 0.01);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	fastTorque = fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 23), 1, parameters, 0.01, FigNum=-1);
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
	parameters = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", vehicleParameters);
	fcn_VD_controllerDriverSpeedProportionalIntegral(struct('U', 20), [], parameters, 0.01);
end

%% Functions follow
