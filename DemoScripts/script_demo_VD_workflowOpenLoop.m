%% script_demo_VD_workflowOpenLoop
% Demo: the open-loop workflow (the README's "How a simulation works", the
% arrow from Maneuvers straight to the chassis, D033):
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
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_workflowOpenLoop
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_VD_workflowOpenLoop
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: distances in m, speeds in m/s, times in s, angles in rad with deg
% beside them.
%
% This script was written on 2026_12_06 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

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
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first, then played as panels by fcn_VD_demoPanels (goal,
%   % maneuver, chassis, assessment, summary); each panel redraws the scene
%   % from scratch, so the reader can step back and forward;
%   % demoStartPanel opens it at a chosen panel. The story strip and
%   % demoPauseSeconds are gone; the narration wraps to the figure's
%   % width (D158); the legend sits above the road, off the data (W093).

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, and the summary names the panel that shows its point

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
deltaT = 0.01;                % s, the solver's time step
extraTime = 3;                % s of straight road after the lane change, to see the drift
secondsPerStep = 3;           % how long each panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_st2dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Steering controller example 1, steering planned in advance, open loop', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% 1. Maneuver: the lane change, and the steering planned to make it. The
% standard lane change (fcn_VD_fillStandardReferencePath) is the path of
% the kinematic bicycle when it is steered with one sine period: 50 m of
% straight road at 20 m/s (2.5 s), then the sine over the lane change's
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

% 2. Chassis: st2dof gets the same steering, open loop. States [V r X Y
% Phi]: lateral velocity, yaw rate, position, yaw angle. fcn_VD_statesToStruct
% names them, so the code below reads st2dof.Y instead of column 4.
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);   % (for the standard vehicle)
vehicleParameters = testCase.VehicleParameters;
[st2dofStates, timeSt2dof] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, [0 endTime], plannedSteering, ...
	vehicleParameters, speed, -1);
st2dof = fcn_VD_statesToStruct(st2dofStates, 'st2dof', FigNum=-1);

% 3. Assessment: where did it end up? At the end of the lane change, and
% after the extra straight road
endOfChangeIndex = find(timeSt2dof >= (50 + pathInfo.LaneChangeLength)/speed, 1, 'first');
offsetAtEndOfChange = st2dof.Y(endOfChangeIndex) - laneWidth;
offsetAtEnd = st2dof.Y(end) - laneWidth;
headingAtEndDegrees = st2dof.Phi(end)*180/pi;
if offsetAtEndOfChange < 0
	sideText = 'short of';
else
	sideText = 'past';
end
if abs(offsetAtEnd - offsetAtEndOfChange) < 0.05
	afterText = sprintf('%g s later it is still there (heading %.3f rad, %.1f deg): it drives on, off center, never corrected', ...
		extraTime, headingAtEndDegrees*pi/180, headingAtEndDegrees);
else
	afterText = sprintf('%g s later it is %.2f m off, heading %.3f rad (%.1f deg): still drifting', extraTime, ...
		abs(offsetAtEnd), headingAtEndDegrees*pi/180, headingAtEndDegrees);
end

% What the drawing function needs, in one structure
sceneData.ReferencePath = referencePath;
sceneData.LaneWidth = laneWidth;
sceneData.RoadX = [0 pathInfo.PathLength + extraTime*speed];
sceneData.PlannedSteering = plannedSteering;
sceneData.St2dof = st2dof;
sceneData.EndOfChangeIndex = endOfChangeIndex;
sceneData.ExtraTime = extraTime;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): what happens when a car is given steering planned in advance, with nothing watching where it goes? Steering controller example 1: maneuver straight to chassis, no driver.'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: Maneuver: a one-lane change (%.2f m) at %g m/s. The steering is planned in advance ' ...
	'(below): one sine, %.4f rad (%.2f deg); on the kinematic bicycle it gives the black path.'], laneWidth, speed, ...
	pathInfo.SteeringAmplitudeDegrees*pi/180, pathInfo.SteeringAmplitudeDegrees)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: Chassis: st2dof gets exactly that steering. Nothing watches where it goes (open loop). Blue: where it went.'}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: Assessment: where the plan ends (circle), st2dof is %.2f m %s the new lane''s center; %s (square).', ...
	abs(offsetAtEndOfChange), sideText, afterText)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5 (summary): steering planned on the kinematic bicycle leaves st2dof %.2f m %s the new lane''s center, and nothing corrects it (panel 4).', ...
	abs(offsetAtEndOfChange), sideText); ...
	['Why: the plan was made on a model whose tires never slip; st2dof''s tires must slip to turn. ' ...
	'Open loop, nothing corrects it. Next: steering controller example 2 adds a driver that watches the path.']}, ...
	1, secondsPerStep, drawStage(4))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_workflowOpenLoop', StartPanel=startPanel);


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
% Draws the scene up to a stage (1 the road; 2 the plan and its steering;
% 3 st2dof, open loop; 4 where it ended) into two tiles that take the
% place of demoAxes: the road on top, the steering below.
stepLines = {};
laneWidth = sceneData.LaneWidth;
[pathAxes, steeringAxes] = fcn_INTERNAL_makeTiles(demoAxes, 0.7);
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]  (stretched)');
xlabel(steeringAxes, 'Time [s]'); ylabel(steeringAxes, 'Steering [rad]');   % degrees on the right (card #44, D187)
xlim(pathAxes, sceneData.RoadX);
% Room above the top lane line for the legend, so it never covers the road
ylim(pathAxes, [-laneWidth, 3.6*laneWidth]);
xlim(steeringAxes, sceneData.PlannedSteering([1 end],1)');
peakSteering = max(abs(sceneData.PlannedSteering(:,2)));   % rad
ylim(steeringAxes, 1.3*peakSteering*[-1 1]);

% Stage 1: the road, its lane lines and the new lane's center
for laneLineY = [-0.5 0.5 1.5]*laneWidth
	plot(pathAxes, sceneData.RoadX, [laneLineY laneLineY], '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1, 'HandleVisibility', 'off');
end
plot(pathAxes, sceneData.RoadX, [laneWidth laneWidth], '-', 'Color', [0.55 0.80 0.55], 'LineWidth', 1.5, 'DisplayName', 'center of the new lane');

% Stage 2: the plan, and the steering planned to make it
if stage >= 2
	plot(pathAxes, sceneData.ReferencePath(:,1), sceneData.ReferencePath(:,2), 'k-', 'LineWidth', 1.5, ...
		'DisplayName', 'the plan (kinematic bicycle)');
	plot(steeringAxes, sceneData.PlannedSteering(:,1), sceneData.PlannedSteering(:,2), 'k-', 'LineWidth', 1.5);
end

% Stage 3: where st2dof went with that steering
if stage >= 3
	plot(pathAxes, sceneData.St2dof.X, sceneData.St2dof.Y, 'b-', 'LineWidth', 2, 'DisplayName', 'st2dof, open loop');
end

% Stage 4: where it was at the end of the plan, and later
if stage >= 4
	endIndex = sceneData.EndOfChangeIndex;
	plot(pathAxes, sceneData.St2dof.X(endIndex), sceneData.St2dof.Y(endIndex), 'ro', 'MarkerSize', 8, ...
		'LineWidth', 2, 'DisplayName', 'where the plan ends');
	plot(pathAxes, sceneData.St2dof.X(end), sceneData.St2dof.Y(end), 'rs', 'MarkerSize', 8, 'LineWidth', 2, ...
		'DisplayName', sprintf('%g s later', sceneData.ExtraTime));
end
legend(pathAxes, 'Location', 'northwest', 'FontSize', 8, 'NumColumns', 2);
fcn_VD_plotAddDegreeAxis(steeringAxes, FigNum=-1);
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
