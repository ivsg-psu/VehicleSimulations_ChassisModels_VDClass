% script_demo_VD_steeringControllers.m
% Shows how to drive the st2dof vehicle around a reference path with the
% steering controllers in fcn_VD_steeringController, and how to swap one
% controller for another by changing its NAME.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.
%
% The gains in step 3 are EXAMPLES that run, not tuned answers. Steps 6
% and 7 show how to grade a setting (pass/fail, worst-case error) and how
% to search for gains automatically.

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringControllers
%   % * First write (W019, D014): P, PD, PID and state feedback on the
%   %   standard lane change, one closed-loop call each.
%   % * Steps 6 and 7 (W029): grade a setting on several maneuvers with
%   %   fcn_VD_evaluateSteeringController, and search gains with
%   %   fcn_VD_tuneSteeringController. Maneuvers kept under 0.7 g (D023).
%   % * stateTrajectory renamed stateHistory (README C8, D018, W027).

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% 1. What controllers are there, and what does each need?
allControllers = fcn_VD_steeringController('list');
for ith_controller = 1:numel(allControllers)
	controllerInfo = fcn_VD_steeringController(allControllers{ith_controller});
	fprintf(1, '%-14s %d state(s); parameters: %s\n', controllerInfo.Type, controllerInfo.NumStates, ...
		strjoin(controllerInfo.ParameterNames, ', '));
end

%% 2. The vehicle, the path and the speed
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);     % vehicle parameters (Prius)
vehicleParameters = testCase.VehicleParameters;
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);   % or 'intersectionCorner'
U = pathInfo.U;                       % m/s, the path's standard speed
deltaT = 0.01;                        % s, simulation step = controller sample time
endTime = floor((pathInfo.PathLength - 2)/U/deltaT)*deltaT;   % stop just before the path ends
initialStates = [0 0 0 0 0];          % [V r X Y Phi]: on the path, heading along it

%% 3. Example settings for each controller (EDIT HERE: try your own)
maxSteering = 30*pi/180;
lookAhead = 10;                       % m
controllerSettings = { ...
	'lookAheadP',    struct('LookAheadDistance', lookAhead, 'ProportionalGain', 0.05, 'MaxSteeringAngle', maxSteering); ...
	'lookAheadPD',   struct('LookAheadDistance', lookAhead, 'ProportionalGain', 0.05, 'DerivativeGain', 0.01, 'MaxSteeringAngle', maxSteering); ...
	'lookAheadPID',  struct('LookAheadDistance', lookAhead, 'ProportionalGain', 0.05, 'IntegralGain', 0.01, 'DerivativeGain', 0.01, 'MaxSteeringAngle', maxSteering); ...
	'stateFeedback', struct('LookAheadDistance', lookAhead, 'ProportionalGain', 0.05, 'HeadingGain', 0.2, 'MaxSteeringAngle', maxSteering)};

%% 4. One closed-loop run per controller: only the name and the settings change
figHandle = figure(1); clf(figHandle);
tiles = tiledlayout(figHandle, 2, 1);
pathAxes = nexttile(tiles); hold(pathAxes, 'on'); grid(pathAxes, 'on');
errorAxes = nexttile(tiles); hold(errorAxes, 'on'); grid(errorAxes, 'on');
plot(pathAxes, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1, 'DisplayName', 'Reference path');
colors = lines(size(controllerSettings,1));   % one color per controller, the same in both plots
for ith_controller = 1:size(controllerSettings,1)
	controllerType = controllerSettings{ith_controller,1};
	controllerParameters = controllerSettings{ith_controller,2};

	[stateHistory, controllerStates, t, steeringUsed] = fcn_VD_st2dofClosedLoopControllerRK4( ...
		initialStates, deltaT, [0 endTime], controllerType, referencePath, controllerParameters, ...
		vehicleParameters, U, MaxLateralError=1);   % stops if the vehicle gets 1 m off the path

	% How well did it track? Score by the WORST error (D012)
	[lateralErrors, stations, errorSummary] = fcn_VD_pathTrackingError(stateHistory(:,3:4), referencePath);
	fprintf(1, '%-14s worst-case error %.3f m, RMS %.3f m, peak steering %.2f deg\n', controllerType, ...
		errorSummary.MaxAbs, errorSummary.RMS, max(abs(steeringUsed))*180/pi);

	plot(pathAxes, stateHistory(:,3), stateHistory(:,4), 'Color', colors(ith_controller,:), 'LineWidth', 1.5, 'DisplayName', controllerType);
	plot(errorAxes, stations, lateralErrors, 'Color', colors(ith_controller,:), 'LineWidth', 1.5, 'DisplayName', ...
		sprintf('%s (worst %.3f m)', controllerType, errorSummary.MaxAbs));
end
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]');
title(pathAxes, sprintf('st2dof closed loop, %s at %g m/s, look-ahead %g m', pathInfo.Name, U, lookAhead), 'Interpreter', 'none');
legend(pathAxes, 'Location', 'best', 'Interpreter', 'none');
xlabel(errorAxes, 'Station along the path [m]'); ylabel(errorAxes, 'Lateral error [m] (+ = left)');
yline(errorAxes, [-0.3 0.3], ':', 'HandleVisibility', 'off');
legend(errorAxes, 'Location', 'best', 'Interpreter', 'none');

%% 5. To add your own controller
% Open fcn_VD_steeringController, add one row to its EDIT HERE list (name,
% state names, initial states, parameter names) and one "case" with its
% steering law. Then use its name in step 3 above: nothing else changes.

%% 6. Grade one setting on several maneuvers
% Each maneuver is a standard path and a speed, kept under 0.7 g of
% lateral acceleration so a real car could drive it (D023). A setting
% passes if every run stays within 1 m of the path and has settled to
% within 1 cm by its end (each path gets 5 s of straight road after it).
% The score is the worst-case lateral error over all the maneuvers.
structScenarios = struct('PathName', {'laneChange', 'laneChange', 'intersectionCorner'}, 'Speed', {20, 30, 6});
oneSetting = struct('LookAheadTime', 0.25, 'ProportionalGain', 0.5, 'MaxSteeringAngle', maxSteering);   % look-ahead as a time: distance = speed x time
[flagPass, worstError] = fcn_VD_evaluateSteeringController('lookAheadP', oneSetting, vehicleParameters, structScenarios, FigNum=2);
fprintf(1, '\nlookAheadP, look-ahead 0.25 s, Kp 0.5: %s, worst-case error %.3f m\n', string(flagPass), worstError);

%% 7. Let a grid search find the gain
% Tries every listed value (any controller parameter may be searched, the
% look-ahead included) and keeps the passing setting with the smallest
% worst-case error. Without steering limits in the model, the largest gain
% tried often "wins"; add steering tests (AdditionalTests) to keep the
% answer realistic.
[bestSetting, bestWorstError] = fcn_VD_tuneSteeringController('lookAheadP', oneSetting, ...
	{'ProportionalGain'}, {logspace(-2, 1, 13)}, vehicleParameters, structScenarios, FigNum=3);
fprintf(1, 'Best Kp at look-ahead 0.25 s: %.3g, worst-case error %.3f m\n', bestSetting.ProportionalGain, bestWorstError);
