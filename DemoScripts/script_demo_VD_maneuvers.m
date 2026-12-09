% script_demo_VD_maneuvers.m
% The standard maneuvers, and the one call that makes each. A maneuver
% comes in two kinds (the README's "How a simulation works", D033):
%
%   - a REFERENCE PATH for a driver to follow (closed loop):
%       [referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(name)
%   - a STEERING INPUT given in advance (open loop):
%       testCase = fcn_VD_fillStandardTestCase(name)
%
% Both are drawn on ONE figure that fills in as the demo goes. Each
% function also returns the list of its names, so code can loop over all
% of them.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

% REVISION HISTORY:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_maneuvers
%   % * First write (W033): menu item "Maneuvers", one narrative figure
%   %   (L010)

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% Settings (EDIT HERE)
steeringAmplitudeDegrees = 3;     % for the steering test cases (standard: 3, 20, 25)
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The one figure: the paths on top, the steering inputs below
figManeuvers = figure(1); clf(figManeuvers);
set(figManeuvers, 'Name', 'Maneuvers', 'NumberTitle', 'off');
tilesManeuvers = tiledlayout(figManeuvers, 5, 1, 'TileSpacing', 'compact');
storyAxes = nexttile(tilesManeuvers);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'none');
pathAxes = nexttile(tilesManeuvers, [2 1]);
hold(pathAxes, 'on'); grid(pathAxes, 'on');
steeringAxes = nexttile(tilesManeuvers, [2 1]);
hold(steeringAxes, 'on'); grid(steeringAxes, 'on');
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]');
xlabel(steeringAxes, 'Time [s]'); ylabel(steeringAxes, 'Road-wheel steering [deg]');
title(pathAxes, 'Reference paths, for a driver to follow (closed loop)', 'Interpreter', 'none');
title(steeringAxes, 'Steering inputs, given in advance (open loop)', 'Interpreter', 'none');

storyLines = {'A maneuver is either a PATH for a driver to follow (top) or STEERING given in advance (bottom). Each is one call.'};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 1. The reference paths, one call each
[~, ~, allPathNames] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
for ith_path = 1:numel(allPathNames)
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(allPathNames{ith_path}, FigNum=-1);
	plot(pathAxes, referencePath(:,1), referencePath(:,2), 'LineWidth', 2, 'DisplayName', ...
		sprintf('fcn_VD_fillStandardReferencePath(''%s''): %.0f m, at %g m/s', allPathNames{ith_path}, ...
		pathInfo.PathLength, pathInfo.U));
	legend(pathAxes, 'Location', 'southwest', 'Interpreter', 'none');
	drawnow;
end
storyLines{end+1} = sprintf(['1. Paths (%d): [referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(name). ' ...
	'pathInfo gives the speed to drive it, the lane width, the length.'], numel(allPathNames));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. The steering test cases, one call each
[~, allCaseNames] = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
for ith_case = 1:numel(allCaseNames)
	testCase = fcn_VD_fillStandardTestCase(allCaseNames{ith_case}, AmplitudeDegrees=steeringAmplitudeDegrees, FigNum=-1);
	plot(steeringAxes, testCase.SteeringInputsVsTime(:,1), testCase.SteeringInputsVsTime(:,2)*180/pi, ...
		'LineWidth', 1.5, 'DisplayName', sprintf('fcn_VD_fillStandardTestCase(''%s'')', allCaseNames{ith_case}));
	legend(steeringAxes, 'Location', 'eastoutside', 'Interpreter', 'none');
	drawnow;
end
ylim(steeringAxes, 1.3*steeringAmplitudeDegrees*[-1 1]);
storyLines{end+1} = sprintf(['2. Steering (%d): testCase = fcn_VD_fillStandardTestCase(name, AmplitudeDegrees=%g). ' ...
	'testCase also holds the speed (%g m/s), time step and the Prius.'], numel(allCaseNames), ...
	steeringAmplitudeDegrees, testCase.U);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 3. Where they go
storyLines{end+1} = ['3. Paths go to a driver: fcn_VD_st2dofClosedLoopControllerRK4 (menu: Workflow 2). Steering goes ' ...
	'straight to a model: fcn_VD_st2dofRK4 (menu: Workflow 1). The lists of names: their last outputs.'];
fcn_INTERNAL_tellStory(storyText, storyLines, 0);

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
