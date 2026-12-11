% script_demo_VD_rk4VsSimulink.m
% The same st2dof model, run two ways: by the plainly exposed Runge-Kutta
% (RK4) solver in MATLAB (fcn_VD_st2dofRK4) and by Simulink
% (fcn_VD_st2dofSimulink, the model mdl_VD_st2dof_R<release>_SLX). The
% story is told on ONE figure that fills in as the demo goes:
%
%   1. The maneuver: one standard steering input, at one speed
%   2. RK4 in MATLAB
%   3. Simulink, drawn on top
%   4. The difference, on a log scale, beside the difference made by a
%      coarser time step: which matters more, the tool or the step?
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path. Needs
% Simulink.

% REVISION HISTORY:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_rk4VsSimulink
%   % * First write (W033): menu item "RK4 and Simulink", one narrative
%   %   figure (L010)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_rk4VsSimulink
%   % * States read by name (rk4.Y), not by column number (W006)

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% Settings (EDIT HERE)
steeringCaseName = 'singleSine';     % names: fcn_VD_fillStandardTestCase
steeringAmplitudeDegrees = 3;        % road-wheel angle
coarseDeltaT = 0.1;                  % s, the coarser step, for comparison
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The one figure: the paths on top, the differences below
figSolvers = figure(1); clf(figSolvers);
set(figSolvers, 'Name', 'RK4 and Simulink', 'NumberTitle', 'off');
tilesSolvers = tiledlayout(figSolvers, 5, 1, 'TileSpacing', 'compact');
storyAxes = nexttile(tilesSolvers);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'none');
pathAxes = nexttile(tilesSolvers, [2 1]);
hold(pathAxes, 'on'); grid(pathAxes, 'on');
differenceAxes = nexttile(tilesSolvers, [2 1]);
hold(differenceAxes, 'on'); grid(differenceAxes, 'on');
set(differenceAxes, 'YScale', 'log');
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]  (stretched)');
xlabel(differenceAxes, 'Time [s]'); ylabel(differenceAxes, '|difference in Y| [m]');

%% 1. The maneuver
testCase = fcn_VD_fillStandardTestCase(steeringCaseName, AmplitudeDegrees=steeringAmplitudeDegrees, FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
speed = testCase.U;
deltaT = testCase.DeltaT;
timeInterval = testCase.TimeInterval;
steeringInputsVsTime = testCase.SteeringInputsVsTime;
storyLines = {sprintf('1. The maneuver: %s at %g m/s; the same st2dof model and Prius for every run.', ...
	testCase.Name, speed)};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. RK4 in MATLAB
rk4Timer = tic;
[statesRK4, timeRK4] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, vehicleParameters, speed, -1);
secondsRK4 = toc(rk4Timer);
rk4 = fcn_VD_statesToStruct(statesRK4, 'st2dof', FigNum=-1);   % the states by name: rk4.X, rk4.Y, ...
plot(pathAxes, rk4.X, rk4.Y, '-', 'Color', [0 0.45 0.74], 'LineWidth', 5, ...
	'DisplayName', sprintf('RK4 in MATLAB, step %g s', deltaT));
legend(pathAxes, 'Location', 'southeast');
storyLines{end+1} = sprintf('2. RK4 in MATLAB (thick blue), step %g s: %.2f s of computer time.', deltaT, secondsRK4);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 3. Simulink, the same model and step
simulinkTimer = tic;
[statesSimulink, timeSimulink] = fcn_VD_st2dofSimulink([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, ...
	vehicleParameters, speed, -1);
secondsSimulink = toc(simulinkTimer);
simulink = fcn_VD_statesToStruct(statesSimulink, 'st2dof', FigNum=-1);
plot(pathAxes, simulink.X, simulink.Y, '--', 'Color', [0.85 0.33 0.10], 'LineWidth', 2, ...
	'DisplayName', sprintf('Simulink, step %g s', deltaT));
storyLines{end+1} = sprintf(['3. Simulink (dashed): lies on top of RK4. %.2f s of computer time, counting ' ...
	'the time to load the model.'], secondsSimulink);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 4. The differences: the tool, and the time step
% Compared at RK4's times. A tiny floor keeps exact zeros on the log scale.
differenceSimulink = abs(interp1(timeSimulink, simulink.Y, timeRK4) - rk4.Y);
[statesCoarse, timeCoarse] = fcn_VD_st2dofRK4([0 0 0 0 0], coarseDeltaT, timeInterval, steeringInputsVsTime, ...
	vehicleParameters, speed, -1);
coarse = fcn_VD_statesToStruct(statesCoarse, 'st2dof', FigNum=-1);
differenceCoarse = abs(coarse.Y - interp1(timeRK4, rk4.Y, timeCoarse));
plot(pathAxes, coarse.X, coarse.Y, 'k:', 'LineWidth', 1.5, ...
	'DisplayName', sprintf('RK4, coarse step %g s', coarseDeltaT));
plot(differenceAxes, timeRK4, max(differenceSimulink, 1E-16), '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 2, ...
	'DisplayName', 'Simulink minus RK4 (same step)');
plot(differenceAxes, timeCoarse, max(differenceCoarse, 1E-16), 'k-', 'LineWidth', 1.5, ...
	'DisplayName', sprintf('RK4 step %g s minus RK4 step %g s', coarseDeltaT, deltaT));
legend(differenceAxes, 'Location', 'southeast');
maxDifferenceSimulink = max(differenceSimulink(~isnan(differenceSimulink)));
maxDifferenceCoarse = max(differenceCoarse(~isnan(differenceCoarse)));
storyLines{end+1} = sprintf(['4. Below: Simulink and RK4 differ by at most %.1g m; a %g s step instead of %g s ' ...
	'changes the answer by %.1g m.'], maxDifferenceSimulink, coarseDeltaT, deltaT, maxDifferenceCoarse);
fcn_INTERNAL_tellStory(storyText, storyLines, 0);
storyLines{end+1} = ['The tool does not matter here; the time step does. RK4 in MATLAB is plain code that can be ' ...
	'read, changed and run for many vehicles at once (fcn_VD_simulateRungeKutta).'];
fcn_INTERNAL_tellStory(storyText, storyLines, 0);
title(pathAxes, 'The same st2dof in RK4 and in Simulink: they agree; the time step matters more');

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

%% fcn_INTERNAL_tellStory
function fcn_INTERNAL_tellStory(storyText, storyLines, pauseSeconds)
% Shows the story so far on the figure and prints its newest line, then
% waits so it can be read
set(storyText, 'String', storyLines);
fprintf(1, '%s\n', storyLines{end});
drawnow;
if pauseSeconds > 0
	pause(pauseSeconds);
end
end % Ends fcn_INTERNAL_tellStory
