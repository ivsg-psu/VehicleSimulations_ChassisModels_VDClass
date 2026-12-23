%% script_compare_brushModelSolvers_MATvsSIM
% This script compares the PUBLIC solvers of the brush-tire models,
% fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4, with their Simulink twins
% (mdl_VD_st5dofModel, mdl_VD_dt7dofModel, run by fcn_VD_st5dofSimulink
% and fcn_VD_dt7dofSimulink), open loop (W066 part b, D175 / Q197 A).
%
% The public solvers add drag, rolling resistance and a braking split that
% the Simulink models lack. Here they are matched: the vehicle structure
% has no AeroDragFactor or RollingResistanceCoefficient fields (both off),
% the torque is given per axle (st5dof) or per wheel (dt7dof), as the
% Simulink models take it, and there is one Runge-Kutta step per time step
% (Substeps 1, as Simulink's ode4). The settings are those of
% script_compare_st5dofOpenLoop_MATvsSIM and
% script_compare_dt7dofOpenLoop_MATvsSIM.
%
% What it shows (found 2026-12-17):
%   1. With no steering, the public solvers match Simulink within
%      fcn_VD_getTestTolerances('MATLABvsSimulink') (about 1E-13).
%   2. With the sine steer, they differ by about 0.03 m: the public
%      solvers HOLD each input for the whole step (interpolated at the
%      step's start), while Simulink's sine block gives the steering at
%      each Runge-Kutta stage's time.
%   3. Stepping the public solvers' own equations (fcn_VD_st5dofDerivatives,
%      fcn_VD_dt7dofDerivatives) with the steering taken at each stage's
%      time matches Simulink within the tolerance (about 1E-13): the
%      equations are the same; only the input sampling differs.
%   4. Since W129 (2026-12-19) the public solvers take InputSampling=
%      "stage": then they equal the written-out loop of 3 fed with the
%      same input table (within the tolerance), and Simulink within
%      stageTableLimit, kept loose for tables whose points miss the stage
%      times (linear interpolation against Simulink's exact sine block).
%      Here the table's points are deltaT/10 apart, so every stage time
%      (t, t + deltaT/2, t + deltaT) is a table point, and the measured
%      difference is 1E-13 to 3E-13 (2026-12-19).
% The script stops with an error if 1, 3 or 4 fails, or if 2 grows past
% 0.1 m (a change in the solvers that should be looked at).

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_brushModelSolvers_MATvsSIM
%   % * First write (W066 part b, D175), from Claude's probe
%   %   claudeRun_W066_publicProbe
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_brushModelSolvers_MATvsSIM
%   % * Case 4: the public solvers with InputSampling="stage" (W129, D190),
%   %   asserted against the written-out stage loop and against Simulink
% - In script_compare_brushModelSolvers_MATvsSIM
%   % * dt7dof's per-wheel stiffness and torque in README C5's order FL
%   %   RL RR FR (W018, D223): fronts in slots 1 and 4, rears in 2 and 3
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_brushModelSolvers_MATvsSIM
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_brushModelSolvers_MATvsSIM
%   % * Solid lines only (L037)

% TO-DO:
%
% (none)

%% Prepare the workspace
close all; % close all the plots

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

tolerance = fcn_VD_getTestTolerances('MATLABvsSimulink');
heldInputLimit = 0.1;   % m and m/s: the held-input difference must stay below this (case 2)
stageTableLimit = 1E-6; % SI: case 4 against Simulink, limited by the input table's interpolation

%% DEMO case: st5dof and dt7dof public solvers against Simulink
figNum = 10001;
titleString = sprintf('DEMO case: st5dof and dt7dof public solvers, MATLAB vs Simulink');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf;
tiledlayout(figHandle, 2, 1);

% {model, load transfer for the public solver, the Simulink vdParam}
modelCases = { ...
	'st5dof', 'none',         struct('longitudinalTransfer', 0); ...
	'st5dof', 'longitudinal', struct('longitudinalTransfer', 1); ...
	'dt7dof', 'none',         struct('longitudinalTransfer', 0, 'lateralTransfer', 0); ...
	'dt7dof', 'longitudinal', struct('longitudinalTransfer', 1, 'lateralTransfer', 0); ...
	'dt7dof', 'both',         struct('longitudinalTransfer', 1, 'lateralTransfer', 1)};
for ith_case = 1:size(modelCases,1)
	modelName = modelCases{ith_case,1};
	loadTransfer = modelCases{ith_case,2};
	caseName = sprintf('%s, load transfer %s', modelName, loadTransfer);
	% 1. No steering
	[heldDifference, ~] = fcn_INTERNAL_runCase(modelName, loadTransfer, modelCases{ith_case,3}, 0);
	fprintf(1,'   %-34s no steering:   public solver - Simulink %.3e\n', caseName, heldDifference);
	assert(heldDifference < tolerance, '%s, no steering: the public solver and Simulink differ by %.3e', caseName, heldDifference);
	% 2 and 3. The sine steer: held inputs, then the inputs at each stage
	[heldDifference, stageDifference, timeHistory, heldVsTime, stageVsTime, publicStageDifference, publicVsLoop] = ...
		fcn_INTERNAL_runCase(modelName, loadTransfer, modelCases{ith_case,3}, 2*pi/180);
	fprintf(1,'   %-34s sine steer:    public solver (inputs held) - Simulink %.3e; same equations, inputs at each stage %.3e\n', ...
		caseName, heldDifference, stageDifference);
	fprintf(1,'   %-34s sine steer:    public solver, InputSampling="stage" - Simulink %.3e; - the written-out loop on the same table %.3e\n', ...
		caseName, publicStageDifference, publicVsLoop);
	assert(stageDifference < tolerance, '%s: the equations stepped with stage inputs differ from Simulink by %.3e', caseName, stageDifference);
	assert(heldDifference < heldInputLimit, '%s: the held-input difference grew to %.3e', caseName, heldDifference);
	assert(publicVsLoop < tolerance, '%s: the public solver with stage inputs differs from the written-out loop by %.3e', caseName, publicVsLoop);
	assert(publicStageDifference < stageTableLimit, '%s: the public solver with stage inputs differs from Simulink by %.3e', caseName, publicStageDifference);
	% Plot the last case of each model
	if ith_case == 2 || ith_case == 5
		differenceAxes = nexttile;
		semilogy(differenceAxes, timeHistory, max(heldVsTime, eps), 'k-', 'LineWidth', 1.5, 'DisplayName', 'public solver, inputs held each step');
		hold(differenceAxes, 'on'); grid(differenceAxes, 'on');
		semilogy(differenceAxes, timeHistory, max(stageVsTime, eps), '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.5, 'DisplayName', 'same equations, inputs at each stage');
		yline(differenceAxes, tolerance, 'r-', 'Tolerance', 'HandleVisibility', 'off');
		title(differenceAxes, caseName, 'Interpreter', 'none');
		xlabel(differenceAxes, 'Time [s]'); ylabel(differenceAxes, 'Largest state difference [SI]');
		legend(differenceAxes, 'Location', 'east');
	end
end
sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

fprintf(1,'The public solvers'' equations agree with Simulink within %.1e; the held inputs alone make the rest.\n', tolerance);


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

%% fcn_INTERNAL_runCase
function [heldDifference, stageDifference, timeHistory, heldVsTime, stageVsTime, publicStageDifference, publicVsLoop] = fcn_INTERNAL_runCase(modelName, loadTransfer, vdParam, amplitude)
% One case: Simulink, the public solver (inputs held), the public
% solver's equations stepped with the inputs at each stage's time, and
% the public solver with InputSampling="stage" (W129), compared with
% Simulink and with the written-out loop fed the same input table. The
% differences are over every speed and wheel-speed state and the pose.
vehicle = fcn_VD_fillTestCar2021(modelName);   % no drag or rolling-resistance fields: both off
period = 3; deltaT = 0.01; totalTime = 1.5*period; speed = 25;
inputTimes = (0:deltaT/10:totalTime)';
steering = (inputTimes <= period).*amplitude.*sin(2*pi/period*inputTimes);
zeroColumn = zeros(size(inputTimes));
switch modelName
	case 'st5dof'
		numWheels = 2; wheelTorque = [0 5]; mu = 0.9*ones(2,1);
		derivativeFunction = @fcn_VD_st5dofDerivatives;
	case 'dt7dof'
		% Per-wheel values in README C5's order [FL RL RR FR] (W018)
		numWheels = 4; wheelTorque = [0 3 3 0]; mu = 0.9*ones(4,1);   % torque on the rear wheels RL, RR
		derivativeFunction = @fcn_VD_dt7dofDerivatives;
end
initialStates = [speed 0 0 speed/vehicle.Re*ones(1,numWheels) 0 0 0];
initial = struct('longitudinalSpeed', speed, 'wheelSpeeds', speed*ones(1,numWheels)/vehicle.Re, 'east', 0, 'north', 0, 'heading', 0);
modelVariables = struct('vehicle', vehicle, 'initial', initial, 'road_properties', struct('grade', 0, 'bank_angle', 0), ...
	'friction_coefficient', mu', 'vdParam', vdParam, 'steering_amplitude', amplitude, 'Period', period, ...
	'wheel_torque', wheelTorque, 'deltaT', deltaT);
inputs = [inputTimes steering repmat(wheelTorque, numel(inputTimes), 1) + zeroColumn];
switch modelName
	case 'st5dof'
		simulinkResults = fcn_VD_st5dofSimulink(modelVariables, totalTime, FigNum=-1);
		[heldStates, timeHistory] = fcn_VD_st5dofRK4(initialStates, deltaT, [0 totalTime], inputs, vehicle, ...
			FrictionCoefficient=mu, LoadTransfer=loadTransfer, Substeps=1, StopSpeed=0.1, FigNum=-1);
	case 'dt7dof'
		simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, totalTime, FigNum=-1);
		[heldStates, timeHistory] = fcn_VD_dt7dofRK4(initialStates, deltaT, [0 totalTime], inputs, vehicle, ...
			FrictionCoefficient=mu, LoadTransfer=loadTransfer, Substeps=1, StopSpeed=0.1, FigNum=-1);
end
simulinkStates = [simulinkResults.States(:, 1:3+numWheels) simulinkResults.Pose];
assert(isequal(size(heldStates), size(simulinkStates)), '%s: the public solver and Simulink give different numbers of rows', modelName);
heldVsTime = max(abs(heldStates - simulinkStates), [], 2);
heldDifference = max(heldVsTime);
% The same equations, the inputs at each stage's time
inputsAt = @(time) [(time <= period)*amplitude*sin(2*pi/period*time) wheelTorque];
stageStates = fcn_INTERNAL_rk4Stages(derivativeFunction, initialStates', inputsAt, vehicle, mu, loadTransfer, deltaT, totalTime, 4:3+numWheels);
stageVsTime = max(abs(stageStates - simulinkStates), [], 2);
stageDifference = max(stageVsTime);
% The public solver with the inputs at each stage's time (W129)
switch modelName
	case 'st5dof'
		publicStageStates = fcn_VD_st5dofRK4(initialStates, deltaT, [0 totalTime], inputs, vehicle, ...
			FrictionCoefficient=mu, LoadTransfer=loadTransfer, Substeps=1, StopSpeed=0.1, InputSampling="stage", FigNum=-1);
	case 'dt7dof'
		publicStageStates = fcn_VD_dt7dofRK4(initialStates, deltaT, [0 totalTime], inputs, vehicle, ...
			FrictionCoefficient=mu, LoadTransfer=loadTransfer, Substeps=1, StopSpeed=0.1, InputSampling="stage", FigNum=-1);
end
publicStageDifference = max(abs(publicStageStates - simulinkStates), [], 'all');
% The written-out loop fed the same table, interpolated as the solvers do
tableInputsAt = @(time) [interp1(inputs(:,1), inputs(:,2), time, 'linear', 0) interp1(inputs(:,1), inputs(:,3:end), time, 'linear', 0)];
tableStates = fcn_INTERNAL_rk4Stages(derivativeFunction, initialStates', tableInputsAt, vehicle, mu, loadTransfer, deltaT, totalTime, 4:3+numWheels);
publicVsLoop = max(abs(publicStageStates - tableStates), [], 'all');
end % Ends fcn_INTERNAL_runCase

%% fcn_INTERNAL_rk4Stages
function stateHistory = fcn_INTERNAL_rk4Stages(derivativeFunction, states, inputsAt, vehicle, mu, loadTransfer, deltaT, totalTime, omegaRows)
% Classic Runge-Kutta, written out: the loop of fcn_VD_st5dofRK4 and
% fcn_VD_dt7dofRK4 with one substep (load transfer from the previous
% step's acceleration; a braked wheel never spins backward), except that
% the inputs are taken at each stage's time: t, t + dt/2, t + dt
roadProperties = struct('grade', 0, 'bank_angle', 0);
times = (0:deltaT:totalTime)';
stateHistory = nan(numel(times), numel(states));
delayedAcceleration = [0; 0];
for ith_time = 1:numel(times)
	t0 = times(ith_time);
	stateHistory(ith_time,:) = states';
	[k1, accelerationNow] = derivativeFunction(states, inputsAt(t0), vehicle, delayedAcceleration, mu, roadProperties, char(loadTransfer), -1);
	k2 = derivativeFunction(states + deltaT/2*k1, inputsAt(t0 + deltaT/2), vehicle, delayedAcceleration, mu, roadProperties, char(loadTransfer), -1);
	k3 = derivativeFunction(states + deltaT/2*k2, inputsAt(t0 + deltaT/2), vehicle, delayedAcceleration, mu, roadProperties, char(loadTransfer), -1);
	k4 = derivativeFunction(states + deltaT*k3,   inputsAt(t0 + deltaT),   vehicle, delayedAcceleration, mu, roadProperties, char(loadTransfer), -1);
	states = states + deltaT/6*(k1 + 2*k2 + 2*k3 + k4);
	states(omegaRows) = max(states(omegaRows), 0);
	delayedAcceleration = accelerationNow(1:2);
end
end % Ends fcn_INTERNAL_rk4Stages
