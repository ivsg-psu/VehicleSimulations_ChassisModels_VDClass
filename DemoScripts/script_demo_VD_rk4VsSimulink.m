%% script_demo_VD_rk4VsSimulink
% Demo: the same st2dof model, run two ways: by the plainly exposed
% Runge-Kutta (RK4) solver in MATLAB (fcn_VD_st2dofRK4) and by Simulink
% (fcn_VD_st2dofSimulink, the model mdl_VD_st2dof_R<release>_SLX):
%
%   1. The maneuver: one standard steering input, at one speed
%   2. RK4 in MATLAB
%   3. Simulink, drawn on top
%   4. The difference, on a log scale, beside the difference made by a
%      coarser time step: which matters more, the tool or the step?
%
% Needs Simulink.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_rk4VsSimulink
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_VD_rk4VsSimulink
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
%
% This script was written on 2026_12_06 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.0 (2026-12-16)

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
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first (Simulink's run, a few seconds, says so first), then
%   % played as panels by fcn_VD_demoPanels (goal, maneuver, RK4,
%   % Simulink, the differences, summary); each panel redraws the scene
%   % from scratch, so the reader can step back and forward;
%   % demoStartPanel opens it at a chosen panel. The story strip and
%   % demoPauseSeconds are gone; the narration wraps (D158); the
%   % differences' legend sits above the lines (W093).

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
steeringCaseName = 'singleSine';     % names: fcn_VD_fillStandardTestCase
steeringAmplitudeDegrees = 3;        % road-wheel angle
coarseDeltaT = 0.1;                  % s, the coarser step, for comparison
secondsPerStep = 3;                  % how long each panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_st2dofSimulink','file') || ~exist('fcn_VD_demoPanels','file')
	error('Run script_demo_VD first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', num2str(demoMenuChoice));
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: the same st2dof run by RK4 in MATLAB and by Simulink', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% 1. The maneuver
testCase = fcn_VD_fillStandardTestCase(steeringCaseName, AmplitudeDegrees=steeringAmplitudeDegrees, FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
speed = testCase.U;
deltaT = testCase.DeltaT;
timeInterval = testCase.TimeInterval;
steeringInputsVsTime = testCase.SteeringInputsVsTime;

% 2. RK4 in MATLAB
rk4Timer = tic;
[statesRK4, timeRK4] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, vehicleParameters, speed, -1);
secondsRK4 = toc(rk4Timer);
rk4 = fcn_VD_statesToStruct(statesRK4, 'st2dof', FigNum=-1);   % the states by name: rk4.X, rk4.Y, ...

% 3. Simulink, the same model and step (most of its time is loading the model)
fprintf(1, 'Running the st2dof model in Simulink (about 10 to 20 s, most of it loading the model)...\n');
simulinkTimer = tic;
[statesSimulink, timeSimulink] = fcn_VD_st2dofSimulink([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, ...
	vehicleParameters, speed, -1);
secondsSimulink = toc(simulinkTimer);
simulink = fcn_VD_statesToStruct(statesSimulink, 'st2dof', FigNum=-1);

% 4. The differences: the tool, and the time step. Compared at RK4's
% times; a tiny floor keeps exact zeros on the log scale.
differenceSimulink = abs(interp1(timeSimulink, simulink.Y, timeRK4) - rk4.Y);
[statesCoarse, timeCoarse] = fcn_VD_st2dofRK4([0 0 0 0 0], coarseDeltaT, timeInterval, steeringInputsVsTime, ...
	vehicleParameters, speed, -1);
coarse = fcn_VD_statesToStruct(statesCoarse, 'st2dof', FigNum=-1);
differenceCoarse = abs(coarse.Y - interp1(timeRK4, rk4.Y, timeCoarse));
maxDifferenceSimulink = max(differenceSimulink(~isnan(differenceSimulink)));
maxDifferenceCoarse = max(differenceCoarse(~isnan(differenceCoarse)));

% What the drawing function needs, in one structure
sceneData.Rk4 = rk4;
sceneData.Simulink = simulink;
sceneData.Coarse = coarse;
sceneData.TimeRK4 = timeRK4;
sceneData.TimeCoarse = timeCoarse;
sceneData.DifferenceSimulink = differenceSimulink;
sceneData.DifferenceCoarse = differenceCoarse;
sceneData.DeltaT = deltaT;
sceneData.CoarseDeltaT = coarseDeltaT;
sceneData.TimeInterval = timeInterval;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Goal: does it matter whether a model runs in MATLAB (RK4, plain code) or in Simulink? The same model, the same step, two tools; then a coarser step, for scale.'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('1. The maneuver: %s at %g m/s; the same st2dof model and Prius for every run.', ...
	testCase.Name, speed)}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('2. RK4 in MATLAB (thick blue), step %g s: %.2f s of computer time.', deltaT, secondsRK4)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['3. Simulink (dashed): lies on top of RK4. %.2f s of computer time, counting ' ...
	'the time to load the model.'], secondsSimulink)}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf(['4. Below, on a log scale: Simulink and RK4 differ by at most %.1g m; a %g s step instead of %g s ' ...
	'(dotted, above) changes the answer by %.1g m.'], maxDifferenceSimulink, coarseDeltaT, deltaT, maxDifferenceCoarse)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({['Summary: the tool does not matter here; the time step does. RK4 in MATLAB is plain code that can be ' ...
	'read, changed and run for many vehicles at once (fcn_VD_simulateRungeKutta).']; ...
	sprintf('Notice: %.1g m is round-off: the two tools do the same calculation.', maxDifferenceSimulink); ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(4))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_rk4VsSimulink', StartPanel=startPanel);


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

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, ~)
% Draws the scene up to a stage (1 the empty axes; 2 RK4; 3 Simulink on
% top; 4 the coarse step, and the differences on a log scale) into two
% tiles that take the place of demoAxes: the paths on top, the
% differences below.
stepLines = {};
rk4 = sceneData.Rk4;
[pathAxes, differenceAxes] = fcn_INTERNAL_makeTiles(demoAxes, 0.5);
set(differenceAxes, 'YScale', 'log');
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]  (stretched)');
xlabel(differenceAxes, 'Time [s]'); ylabel(differenceAxes, '|difference in Y| [m]');
xlim(pathAxes, [0 max(rk4.X)]);
ylim(pathAxes, [-1 1.15*max(abs(rk4.Y))+0.5]);
xlim(differenceAxes, sceneData.TimeInterval);
% Room above the lines for the legend, so it never covers them
ylim(differenceAxes, [1E-17 1E4]);
set(differenceAxes, 'YTick', 10.^(-15:5:0));

if stage >= 2
	plot(pathAxes, rk4.X, rk4.Y, '-', 'Color', [0 0.45 0.74], 'LineWidth', 5, ...
		'DisplayName', sprintf('RK4 in MATLAB, step %g s', sceneData.DeltaT));
end
if stage >= 3
	plot(pathAxes, sceneData.Simulink.X, sceneData.Simulink.Y, '--', 'Color', [0.85 0.33 0.10], 'LineWidth', 2, ...
		'DisplayName', sprintf('Simulink, step %g s', sceneData.DeltaT));
end
if stage >= 4
	plot(pathAxes, sceneData.Coarse.X, sceneData.Coarse.Y, 'k:', 'LineWidth', 1.5, ...
		'DisplayName', sprintf('RK4, coarse step %g s', sceneData.CoarseDeltaT));
	plot(differenceAxes, sceneData.TimeRK4, max(sceneData.DifferenceSimulink, 1E-16), '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 2, ...
		'DisplayName', 'Simulink minus RK4 (same step)');
	plot(differenceAxes, sceneData.TimeCoarse, max(sceneData.DifferenceCoarse, 1E-16), 'k-', 'LineWidth', 1.5, ...
		'DisplayName', sprintf('RK4 step %g s minus RK4 step %g s', sceneData.CoarseDeltaT, sceneData.DeltaT));
	legend(differenceAxes, 'Location', 'north', 'FontSize', 8, 'NumColumns', 2);
end
if stage >= 2
	% (lower right: below the path's end, where there is no line)
	legend(pathAxes, 'Location', 'southeast', 'FontSize', 8);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makeTiles
function [topAxes, bottomAxes] = fcn_INTERNAL_makeTiles(demoAxes, topShare)
% Two tiles in the place of the navigator's axes, one above the other; the
% top one takes topShare of the height. The navigator deletes every axes
% tagged 'demoPanels_tile' before the next step, and shows its own axes
% again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
gapHeight = 0.07;
topHeight = (plotBox(4) - gapHeight)*topShare;
bottomHeight = (plotBox(4) - gapHeight)*(1 - topShare);
topAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2)+bottomHeight+gapHeight plotBox(3) topHeight]);
bottomAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2) plotBox(3) bottomHeight]);
hold(topAxes, 'on'); grid(topAxes, 'on');
hold(bottomAxes, 'on'); grid(bottomAxes, 'on');
end % Ends fcn_INTERNAL_makeTiles
