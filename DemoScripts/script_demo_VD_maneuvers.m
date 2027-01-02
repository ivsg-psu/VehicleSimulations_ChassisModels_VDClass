%% script_demo_VD_maneuvers
% Demo: the standard maneuvers, and the one call that makes each. A
% maneuver comes in two kinds (the README's "How a simulation works",
% D033):
%
%   - a REFERENCE PATH for a driver to follow (closed loop):
%       [referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(name)
%   - a STEERING INPUT given in advance (open loop):
%       testCase = fcn_VD_fillStandardTestCase(name)
%
% Each function also returns the list of its names, so code can loop over
% all of them.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_maneuvers
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_VD_maneuvers
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: distances in m, speeds in m/s, times in s, steering in rad with
% deg on the right axis.
%
% This script was written on 2026_12_06 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_maneuvers
%   % * First write (W033): menu item "Maneuvers", one narrative figure
%   %   (L010)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first, then played as panels by fcn_VD_demoPanels (goal,
%   % the paths one per step, the steering cases one per step, where each
%   % goes, summary); each panel redraws the scene from scratch, so the
%   % reader can step back and forward; demoStartPanel opens it at a
%   % chosen panel. Each path is labeled at its end, so no legend covers
%   % the paths; the steering legend sits outside its plot (W093).

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, and the summary names the panels that show its points

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
steeringAmplitudeDegrees = 3;     % for the steering test cases (standard: 3, 20, 25)
secondsPerStep = 2;               % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_fillStandardReferencePath','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: maneuvers, the standard paths and steering cases, one call each', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% 1. The reference paths, one call each
[~, ~, allPathNames] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
numPaths = numel(allPathNames);
referencePaths = cell(numPaths, 1);
pathInfos = cell(numPaths, 1);
for ith_path = 1:numPaths
	[referencePaths{ith_path}, pathInfos{ith_path}] = fcn_VD_fillStandardReferencePath(allPathNames{ith_path}, FigNum=-1);
end

% 2. The steering test cases, one call each
[~, allCaseNames] = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
numCases = numel(allCaseNames);
testCases = cell(numCases, 1);
for ith_case = 1:numCases
	testCases{ith_case} = fcn_VD_fillStandardTestCase(allCaseNames{ith_case}, AmplitudeDegrees=steeringAmplitudeDegrees, FigNum=-1);
end

% What the drawing function needs, in one structure
sceneData.PathNames = allPathNames;
sceneData.ReferencePaths = referencePaths;
sceneData.PathInfos = pathInfos;
sceneData.CaseNames = allCaseNames;
sceneData.TestCases = testCases;
sceneData.SteeringAmplitudeDegrees = steeringAmplitudeDegrees;
sceneData.PathColors = lines(numPaths);
sceneData.CaseColors = lines(numCases);

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1 (goal): where do the inputs to a simulation come from? A maneuver is either a PATH for a ' ...
	'driver to follow (top) or STEERING given in advance (bottom). Each is one call.']}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: Paths (%d): [referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(name). ' ...
	'pathInfo gives the speed to drive it, the lane width, the length.'], numPaths)}, ...
	numPaths, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: Steering (%d): testCase = fcn_VD_fillStandardTestCase(name, AmplitudeDegrees=%g). ' ...
	'testCase also holds the speed (%g m/s), time step and the Prius.'], numCases, steeringAmplitudeDegrees, testCases{end}.U)}, ...
	numCases, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({['Panel 4: paths go to a driver: fcn_VD_st2dofClosedLoopControllerRK4 (menu: steering controller example 2). Steering goes ' ...
	'straight to a model: fcn_VD_st2dofRK4 (menu: steering controller example 1). The lists of names: each function''s last output.']}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5 (summary): %d paths (panel 2) and %d steering cases (panel 3), %d calls in all. ' ...
	'To try another case, change the name.'], numPaths, numCases, numPaths+numCases); ...
	'Notice: a path tests the vehicle AND a driver; steering given in advance tests the vehicle alone (panel 4).'}, ...
	1, secondsPerStep, drawStage(4))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_maneuvers', StartPanel=startPanel);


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
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene up to a stage (1 the goal: empty tiles; 2 the paths, up
% to stepIndex of them; 3 the steering cases, up to stepIndex of them; 4
% everything) into two tiles that take the place of demoAxes: the paths on
% top, the steering below.
stepLines = {};
numPaths = numel(sceneData.PathNames);
numCases = numel(sceneData.CaseNames);
[pathAxes, steeringAxes] = fcn_INTERNAL_makeTiles(demoAxes);
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]');
xlabel(steeringAxes, 'Time [s]'); ylabel(steeringAxes, 'Road-wheel steering [rad]');   % degrees on the right (card #44, D187)
title(pathAxes, 'Reference paths, for a driver to follow (closed loop)', 'FontSize', 9);
title(steeringAxes, 'Steering inputs, given in advance (open loop)', 'FontSize', 9);

% The limits fit every path and case, so they never jump between steps
allPathXY = cell2mat(cellfun(@(p) p(:,1:2), sceneData.ReferencePaths, 'UniformOutput', false));
spanX = max(allPathXY(:,1)) - min(allPathXY(:,1));
spanY = max(allPathXY(:,2)) - min(allPathXY(:,2));
% (room on the right for the name at each path's end)
xlim(pathAxes, [min(allPathXY(:,1)) max(allPathXY(:,1))] + spanX*[-0.02 0.15]);
ylim(pathAxes, [min(allPathXY(:,2)) max(allPathXY(:,2))] + 0.15*spanY*[-1 1]);
endTimes = cellfun(@(c) c.SteeringInputsVsTime(end,1), sceneData.TestCases);
xlim(steeringAxes, [0 max(endTimes)]);
ylim(steeringAxes, 1.3*sceneData.SteeringAmplitudeDegrees*pi/180*[-1 1]);

% Stage 2: the paths, each labeled at its end with its name
if stage >= 2
	if 2 == stage
		numPathsShown = stepIndex;
	else
		numPathsShown = numPaths;
	end
	for ith_path = 1:numPathsShown
		referencePath = sceneData.ReferencePaths{ith_path};
		pathInfo = sceneData.PathInfos{ith_path};
		pathColor = sceneData.PathColors(ith_path,:);
		plot(pathAxes, referencePath(:,1), referencePath(:,2), '-', 'Color', pathColor, 'LineWidth', 2);
		% Names alternate above and below their path's end, so two paths
		% ending at the same place (the two intersection corners) do not
		% print their names on top of each other
		if mod(ith_path, 2)
			verticalAlignment = 'bottom';
		else
			verticalAlignment = 'top';
		end
		text(pathAxes, referencePath(end,1), referencePath(end,2), sprintf('  %s', sceneData.PathNames{ith_path}), ...
			'Color', pathColor, 'FontSize', 8, 'Interpreter', 'none', 'HorizontalAlignment', 'left', ...
			'VerticalAlignment', verticalAlignment);
	end
	if 2 == stage
		stepLines = {sprintf('fcn_VD_fillStandardReferencePath(''%s''): %.0f m long, to drive at %.1f m/s', ...
			sceneData.PathNames{stepIndex}, pathInfo.PathLength, pathInfo.U)};
	end
end

% Stage 3: the steering test cases
if stage >= 3
	if 3 == stage
		numCasesShown = stepIndex;
	else
		numCasesShown = numCases;
	end
	for ith_case = 1:numCasesShown
		steeringVsTime = sceneData.TestCases{ith_case}.SteeringInputsVsTime;
		plot(steeringAxes, steeringVsTime(:,1), steeringVsTime(:,2), '-', 'Color', sceneData.CaseColors(ith_case,:), ...
			'LineWidth', 1.5, 'DisplayName', sceneData.CaseNames{ith_case});
	end
	% The legend at the figure's right edge, clear of the degrees beside the
	% plot; the plot keeps its size
	legendHandle = legend(steeringAxes, 'Location', 'none', 'Interpreter', 'none', 'FontSize', 8);
	set(legendHandle, 'Units', 'normalized');
	legendBox = get(legendHandle, 'Position');
	tileBox = get(steeringAxes, 'InnerPosition');
	set(legendHandle, 'Position', [0.99-legendBox(3), tileBox(2)+(tileBox(4)-legendBox(4))/2, legendBox(3:4)]);
	if 3 == stage
		stepLines = {sprintf('fcn_VD_fillStandardTestCase(''%s'', AmplitudeDegrees=%g)', ...
			sceneData.CaseNames{numCasesShown}, sceneData.SteeringAmplitudeDegrees)};
	end
end
% The steering in degrees on the right, last, after the legend has set the
% tile's size (card #44, D187)
fcn_VD_plotAddDegreeAxis(steeringAxes, FigNum=-1);
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makeTiles
function [topAxes, bottomAxes] = fcn_INTERNAL_makeTiles(demoAxes)
% Two tiles in the place of the navigator's axes, one above the other,
% narrowed on the right to leave room for a legend outside the bottom
% tile. The navigator deletes every axes tagged 'demoPanels_tile' before
% the next step, and shows its own axes again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
gapHeight = 0.08;
tileHeight = (plotBox(4) - gapHeight)/2;
tileWidth = 0.80*plotBox(3);
topAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'PositionConstraint', 'innerposition', ...
	'InnerPosition', [plotBox(1) plotBox(2)+tileHeight+gapHeight tileWidth tileHeight]);
bottomAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'PositionConstraint', 'innerposition', ...
	'InnerPosition', [plotBox(1) plotBox(2) tileWidth tileHeight]);
hold(topAxes, 'on'); grid(topAxes, 'on');
hold(bottomAxes, 'on'); grid(bottomAxes, 'on');
end % Ends fcn_INTERNAL_makeTiles
