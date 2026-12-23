%% script_compare_dt7dofPathFollowing_MATvsSIM
% This script compares the 7-DOF double-track (four-wheel) model with
% brush tires CLOSED LOOP, in MATLAB and in Simulink. A look-ahead
% steering controller follows a saved reference path (reference_traversal)
% at 25 m/s, with lateral and longitudinal load transfer.
%   MATLAB:   a for loop over time; at each step the controller
%             (fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal, then
%             fcn_VD_dt7dofLookAheadLatController) sets the steering, and
%             fcn_VD_simulateRungeKutta takes one step of
%             fcn_VD_dt7dofModelForController
%   Simulink: mdl_VD_dt7dofModelPathFollowing, staged with
%             Simulink.SimulationInput so nothing is read from the base
%             workspace
% The run is made twice: with the steering angle going straight to the
% wheels, and through the shared steering actuator (first order, 0.1 s),
% the same structure SteeringSubsystem in both.
% Both use classic Runge-Kutta (RK4 / ode4) at the same fixed step, so the
% pose, every state, slip and force must agree within
% fcn_VD_getTestTolerances('MATLABvsSimulink') at every time step. The
% script stops with an error if they do not.

% REVISION HISTORY:
%
% As: script_compare_dt7dofPathFollowing_MATvsSIM
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofPathFollowing_MATvsSIM
%   % * First write (W066 step 3), from the MATLAB loop of
%   %   script_test_dt7dofModelWithSteeringControl and the settings of
%   %   script_test_dt7dofModelPathFollowing (Satya Prasad, 2021), without
%   %   the friction estimation (it adds random noise).
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofPathFollowing_MATvsSIM
%   % * Wheels in README C5's order FL RL RR FR (W018 stage 3); a
%   %   TEMPORARY reorder around the Simulink run until the model is
%   %   rewired (stage 5, D225)
%   % * The MATLAB twin clears the look-ahead controller's remembered
%   %   steering angle before it starts (a run after
%   %   script_test_fcn_VD_dt7dofLookAheadLatController started at 30 deg)
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofPathFollowing_MATvsSIM
%   % * The TEMPORARY reorder is gone: the model lists its wheels FL RL RR
%   %   FR itself, through the shared dt7dof Subsystem References (D231)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofPathFollowing_MATvsSIM
%   % * The model and the controller have no steering filter of their own
%   %   any more (W146): compared with the shared steering actuator off and
%   %   on, the steering angles included. Also checks that halving the
%   %   time step does not change the actuator's effect (MATLAB only: the
%   %   model's path query is fixed at 0.01 s)
%   % * The two runs moved to fcn_VD_dt7dofPathFollowing, which the demo
%   %   script_demo_VD_rk4VsSimulink also uses
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofPathFollowing_MATvsSIM
%   % * Solid lines only (L037)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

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

% Signals compared, as named in the results of both versions
comparedSignals = {'Delta','Pose','States','Alpha','Kappa','Fz','Fx','Fy'};

%% DEMO case: path following at 25 m/s, MATLAB vs Simulink
figNum = 10001;
titleString = sprintf('DEMO case: dt7dof closed loop (path following), MATLAB vs Simulink');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

totalTime = 6; % s
firstOrderActuator = struct('Function', 'fcn_VD_controllerSubsystemSteeringFirstOrder', ...
	'Parameters', fcn_VD_controllerSubsystemSteeringFirstOrder("defaults"));
actuatorCases = {'actuator on', firstOrderActuator; 'actuator off', []};   % off last: its run is plotted
for ith_case = 1:size(actuatorCases,1)
	steeringSubsystem = actuatorCases{ith_case,2};
	fprintf(1,'  %s:\n', actuatorCases{ith_case,1});
	resultsSIM = fcn_VD_dt7dofPathFollowing("Simulink", totalTime, SteeringSubsystem=steeringSubsystem, FigNum=-1);
	resultsMAT = fcn_VD_dt7dofPathFollowing("MATLAB", totalTime, SteeringSubsystem=steeringSubsystem, FigNum=-1);

	% Same number of samples
	assert(isequal(size(resultsMAT.Pose), size(resultsSIM.Pose)));

	% Every signal agrees, at every time step
	largestDifferenceVsTime = zeros(size(resultsMAT.Time));
	for ith_signal = 1:numel(comparedSignals)
		signalName = comparedSignals{ith_signal};
		assert(isequal(size(resultsMAT.(signalName)), size(resultsSIM.(signalName))), ...
			'%s has a different size in MATLAB and Simulink', signalName);
		signalDifference = abs(resultsMAT.(signalName) - resultsSIM.(signalName));
		maxDifference = max(signalDifference, [], 'all');
		fprintf(1,'   %-6s: max difference MATLAB vs Simulink %.3e (largest value %.3g)\n', ...
			signalName, maxDifference, max(abs(resultsMAT.(signalName)), [], 'all'));
		assert(maxDifference < tolerance, '%s: MATLAB and Simulink differ by %.3e (tolerance %.1e)', ...
			signalName, maxDifference, tolerance);
		largestDifferenceVsTime = max(largestDifferenceVsTime, max(signalDifference, [], 2));
	end

	% The vehicle must actually turn (comparing two straight lines proves little)
	assert(max(abs(resultsMAT.Pose(:,2))) > 1);

	% Off, the wheels get the command itself; on, they do not
	if isempty(steeringSubsystem)
		assert(isequal(resultsSIM.Delta(:,1), resultsSIM.SteeringCommanded));
	else
		assert(max(abs(resultsSIM.Delta(:,1) - resultsSIM.SteeringCommanded)) > 1E-3);
	end
end

% Plot: the reference and the two paths, and the largest difference of any signal
figHandle = figure(figNum); clf;
tiledlayout(figHandle, 1, 2);
pathAxes = nexttile;
hold(pathAxes,'on'); grid(pathAxes,'on');
plot(pathAxes, resultsMAT.ReferencePath(:,1), resultsMAT.ReferencePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 8, 'DisplayName', 'reference path');
plot(pathAxes, resultsMAT.Pose(:,1), resultsMAT.Pose(:,2), 'k-', 'LineWidth', 5, 'DisplayName', 'MATLAB (RK4)');
plot(pathAxes, resultsSIM.Pose(:,1), resultsSIM.Pose(:,2), '-', 'Color', [0.85 0.10 0.10], 'LineWidth', 1.5, 'DisplayName', 'Simulink (ode4)');
xlim(pathAxes, [0 max(resultsMAT.Pose(:,1))]);
xlabel(pathAxes, 'East [m]'); ylabel(pathAxes, 'North [m]');
legend(pathAxes, 'Location','best');
title(pathAxes, 'Path following at 25 m/s, actuator off');

differenceAxes = nexttile;
semilogy(differenceAxes, resultsMAT.Time, max(largestDifferenceVsTime, eps), '-');
hold(differenceAxes,'on'); grid(differenceAxes,'on');
yline(differenceAxes, tolerance, 'r-', 'Tolerance', 'HandleVisibility', 'off');
title(differenceAxes, 'Largest difference of any signal, MATLAB - Simulink', 'Interpreter','none');
xlabel(differenceAxes, 'Time [s]'); ylabel(differenceAxes, 'Difference [SI units]');
sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% TEST case: halving the time step does not change the actuator's effect
% The effect is the difference between the paths driven with the actuator
% and without it (MATLAB loop)
effectFullStep = fcn_VD_dt7dofPathFollowing("MATLAB", totalTime, SteeringSubsystem=firstOrderActuator, FigNum=-1).Pose - resultsMAT.Pose;
effectHalfStep = fcn_VD_dt7dofPathFollowing("MATLAB", totalTime, SteeringSubsystem=firstOrderActuator, DeltaT=0.005, FigNum=-1).Pose ...
	- fcn_VD_dt7dofPathFollowing("MATLAB", totalTime, DeltaT=0.005, FigNum=-1).Pose;
largestEffect = max(abs(effectFullStep), [], 'all');
largestChange = max(abs(effectFullStep - effectHalfStep(1:2:end,:)), [], 'all');
fprintf(1,'   the actuator moves the path by %.3f m; halving the time step changes that by %.1e m\n', largestEffect, largestChange);
assert(largestChange < 0.05*largestEffect);

fprintf(1,'The dt7dof closed loop agrees within %.1e.\n', tolerance);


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

% (none: the runs are in fcn_VD_dt7dofPathFollowing)
