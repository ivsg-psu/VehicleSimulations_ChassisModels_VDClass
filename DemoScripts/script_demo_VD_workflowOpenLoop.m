% script_demo_VD_workflowOpenLoop.m
% The open-loop workflow, told on ONE figure that fills in as the demo
% goes (the README's "How a simulation works", the arrow from Maneuvers
% straight to the chassis, D033):
%
%   1. Maneuver    a lane change, and the steering PLANNED IN ADVANCE to
%                  make it (the standard lane change is exactly what the
%                  kinematic bicycle does under one sine period of steering)
%   2. Chassis     the st2dof vehicle gets that same steering, open loop:
%                  nothing watches where it goes
%   3. Assessment  where does it end up, compared with the new lane?
%
% The point: a plan made on one model, played into another (or into a real
% car), lands somewhere else, and nothing corrects it. Workflow 2
% (script_demo_VD_workflowClosedLoop) adds a driver that watches the path.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

% REVISION HISTORY:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workflowOpenLoop
%   % * First write (W033): menu item "Workflow 1 of 3", one narrative
%   %   figure (L010)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workflowOpenLoop
%   % * States read by name (st2dof.Y), not by column number (W006)

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% Settings (EDIT HERE)
deltaT = 0.01;                % s, the solver's time step
extraTime = 3;                % s of straight road after the lane change, to see the drift
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The one figure: the road on top, the steering below
figOpenLoop = figure(1); clf(figOpenLoop);
set(figOpenLoop, 'Name', 'Open-loop workflow', 'NumberTitle', 'off');
tilesOpenLoop = tiledlayout(figOpenLoop, 5, 1, 'TileSpacing', 'compact');
storyAxes = nexttile(tilesOpenLoop);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'none');
pathAxes = nexttile(tilesOpenLoop, [3 1]);
hold(pathAxes, 'on'); grid(pathAxes, 'on');
steeringAxes = nexttile(tilesOpenLoop);
hold(steeringAxes, 'on'); grid(steeringAxes, 'on');
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]  (stretched)');
xlabel(steeringAxes, 'Time [s]'); ylabel(steeringAxes, 'Steering [deg]');

%% 1. Maneuver: the lane change, and the steering planned to make it
% The standard lane change (fcn_VD_fillStandardReferencePath) is the path
% of the kinematic bicycle when it is steered with one sine period: 50 m
% of straight road at 20 m/s (2.5 s), then the sine over the lane change's
% length, then straight again. pathInfo says the sine's amplitude.
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
speed = pathInfo.U;
laneWidth = pathInfo.LaneWidth;
sineStartTime = 50/speed;
sinePeriod = pathInfo.LaneChangeLength/speed;
endTime = pathInfo.PathLength/speed + extraTime;
simulationTimes = (0:deltaT:endTime)';
plannedSteering = fcn_VD_steeringFillTestCase(1, {pathInfo.SteeringAmplitudeDegrees, sinePeriod, sineStartTime}, ...
	simulationTimes, -1);                                 % [t, steering in rad]

% The road: the lane lines, and the path the plan should give
roadX = [0 pathInfo.PathLength + extraTime*speed];
for laneLineY = [-0.5 0.5 1.5]*laneWidth
	plot(pathAxes, roadX, [laneLineY laneLineY], '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1, 'HandleVisibility', 'off');
end
plot(pathAxes, roadX, [laneWidth laneWidth], ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1, 'DisplayName', 'center of the new lane');
plot(pathAxes, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1.5, 'DisplayName', 'the plan (kinematic bicycle)');
ylim(pathAxes, [-laneWidth, 2*laneWidth]);
legend(pathAxes, 'Location', 'southeast');
plot(steeringAxes, plannedSteering(:,1), plannedSteering(:,2)*180/pi, 'k-', 'LineWidth', 1.5);
storyLines = {sprintf(['1. Maneuver: a one-lane change (%.2f m) at %g m/s. The steering is planned in advance ' ...
	'(below): one sine, %.2f deg; on the kinematic bicycle it gives the dashed path.'], laneWidth, speed, ...
	pathInfo.SteeringAmplitudeDegrees)};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. Chassis: st2dof gets the same steering, open loop
% States [V r X Y Phi]: lateral velocity, yaw rate, position, yaw angle.
% fcn_VD_statesToStruct names them, so the code below reads st2dof.Y
% instead of column 4.
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);   % (for the standard vehicle)
vehicleParameters = testCase.VehicleParameters;
[st2dofStates, timeSt2dof] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, [0 endTime], plannedSteering, ...
	vehicleParameters, speed, -1);
st2dof = fcn_VD_statesToStruct(st2dofStates, 'st2dof', FigNum=-1);
plot(pathAxes, st2dof.X, st2dof.Y, 'b-', 'LineWidth', 2, 'DisplayName', 'st2dof, open loop');
storyLines{end+1} = '2. Chassis: st2dof gets exactly that steering. Nothing watches where it goes (open loop). Blue: where it went.';
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 3. Assessment: where did it end up?
% At the end of the lane change, and after the extra straight road
endOfChangeIndex = find(timeSt2dof >= (50 + pathInfo.LaneChangeLength)/speed, 1, 'first');
offsetAtEndOfChange = st2dof.Y(endOfChangeIndex) - laneWidth;
offsetAtEnd = st2dof.Y(end) - laneWidth;
headingAtEndDegrees = st2dof.Phi(end)*180/pi;
plot(pathAxes, st2dof.X(endOfChangeIndex), st2dof.Y(endOfChangeIndex), 'ro', 'MarkerSize', 8, ...
	'LineWidth', 2, 'DisplayName', 'where the plan ends');
plot(pathAxes, st2dof.X(end), st2dof.Y(end), 'rs', 'MarkerSize', 8, 'LineWidth', 2, ...
	'DisplayName', sprintf('%g s later', extraTime));
if offsetAtEndOfChange < 0
	sideText = 'short of';
else
	sideText = 'past';
end
if abs(offsetAtEnd - offsetAtEndOfChange) < 0.05
	afterText = sprintf('%g s later it is still there (heading %.1f deg): it drives on, off center, never corrected', ...
		extraTime, headingAtEndDegrees);
else
	afterText = sprintf('%g s later it is %.2f m off, heading %.1f deg: still drifting', extraTime, ...
		abs(offsetAtEnd), headingAtEndDegrees);
end
storyLines{end+1} = sprintf('3. Assessment: where the plan ends, st2dof is %.2f m %s the new lane''s center; %s.', ...
	abs(offsetAtEndOfChange), sideText, afterText);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);
storyLines{end+1} = ['Why: the plan was made on a model whose tires never slip; st2dof''s tires must slip to turn. ' ...
	'Open loop, nothing corrects it. Next: Workflow 2 adds a driver that watches the path.'];
fcn_INTERNAL_tellStory(storyText, storyLines, 0);
title(pathAxes, 'Open loop: steering planned in advance lands somewhere else, and nothing corrects it');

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
