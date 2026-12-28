%% script_demo_VD_wheelOnSpring
% Demo: one wheel on a spring and damper, moved up and down by the road.
% Panel 1: the parts, at rest. Panel 2: the wheel drives along a smooth but
% random road, seen from the side; its spring shortens and lengthens, and
% the plot below draws the heights and the spring's change of length.
%
% It is the first of the suspension animations (D318, W180): the spring's
% points come from fcn_VD_plotSpringPoints, the motion from
% fcn_VD_suspensionOneWheel, the road from fcn_VD_roadSurfaceRandomHeight.
% Explained panel by panel in
% Documents/Documentation_VDClass_DemoExplanation_WheelOnSpring.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_wheelOnSpring
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 2; script_demo_VD_wheelOnSpring
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
%
% This script was written on 2026_12_27 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.0 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_wheelOnSpring
%   % * First write (W180, D318, Q410)

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
mass = 20;                           % kg: tire, wheel and hub together
naturalFrequency = 1.5;              % Hz: a soft spring, so its motion can be seen
dampingRatio = 0.45;                 % 1 is critical damping
speed = 10;                          % m/s: with these waves, the road shakes the wheel at 0.5 to 2.5 Hz
roadRMSHeight = 0.03;                % m, the road's roughness
roadWaveLengths = [4 20];            % m, its shortest and longest waves
roadSeed = 1;                        % which random road; on this one the wheel never has to pull on the road
tireRadius = 0.3;                    % m, also the spring's length at rest
deltaT = 0.01;                       % s
endTime = 12;                        % s
samplesPerFrame = 10;                % one frame every 10 samples: 0.1 s of the run, a little longer than a frame takes to draw
secondsPerStill = 5;                 % how long the still panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_suspensionOneWheel','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: One wheel on a spring and damper, moved by the road', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The road's height at the wheel's center, over time: the wheel is at
% station speed*t
roadMotion = @(t) fcn_INTERNAL_roadMotion(t, speed, roadRMSHeight, roadWaveLengths, roadSeed);
times = (0:deltaT:endTime)';
[wheelStates, results] = fcn_VD_suspensionOneWheel(roadMotion, times, Mass=mass, NaturalFrequency=naturalFrequency, ...
	DampingRatio=dampingRatio, FigNum=-1);

% The frames, and the two worth jumping to: the spring at its shortest and
% at its longest
frameIndices = 1:samplesPerFrame:numel(times);
frameElongations = results.SpringElongations(frameIndices);
[shortestElongation, shortestFrame] = min(frameElongations);
[longestElongation, longestFrame] = max(frameElongations);

% What the drawing function needs, in one structure
sceneData = struct('Times', times, 'Speed', speed, 'TireRadius', tireRadius, 'WheelHeights', wheelStates(:,1), ...
	'RoadHeights', results.RoadHeights, 'SpringElongations', results.SpringElongations, 'FrameIndices', frameIndices);
% The road drawn under the wheel, longer than the run at both ends
sceneData.RoadStations = (-2:0.02:speed*endTime + 2)';
sceneData.RoadProfile = fcn_VD_roadSurfaceRandomHeight(sceneData.RoadStations, RMSHeight=roadRMSHeight, ...
	WaveLengths=roadWaveLengths, Seed=roadSeed, FigNum=-1);

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['1. At rest: a %g kg wheel on a spring (blue) and a damper (in the motion, but not drawn). ' ...
	'The spring is soft, %g Hz with a damping ratio of %g, so that its motion can be seen; a real tire is far stiffer.'], ...
	mass, naturalFrequency, dampingRatio)}, 1, secondsPerStill, drawStage(1), []); ...
	fcn_INTERNAL_makePanel({sprintf(['2. Driving at %g m/s: the road moves the spring''s lower end, and the wheel follows. The spring gets up to ' ...
	'%.1f cm shorter and %.1f cm longer than at rest (the blue marks on the progress bar).'], ...
	speed, -100*shortestElongation, 100*longestElongation)}, ...
	numel(frameIndices), samplesPerFrame*deltaT, drawStage(2), sort([shortestFrame longestFrame]))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_wheelOnSpring', StartPanel=startPanel);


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

%% fcn_INTERNAL_roadMotion
function [roadHeight, roadHeightRate] = fcn_INTERNAL_roadMotion(t, speed, rmsHeight, waveLengths, seed)
% The road's height under a wheel driving at a constant speed, and that
% height's rate of change: the slope times the speed
[roadHeight, roadSlope] = fcn_VD_roadSurfaceRandomHeight(speed*t, RMSHeight=rmsHeight, WaveLengths=waveLengths, Seed=seed, FigNum=-1);
roadHeightRate = speed*roadSlope;
end % Ends fcn_INTERNAL_roadMotion

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction, markSteps)
% One panel, with the fields fcn_VD_demoPanels reads; markSteps are the
% steps worth jumping to, shown as blue ticks on the progress bar
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
panel.Marks = markSteps;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws one panel, from scratch. Stage 1: at rest on a flat road, with the
% parts named. Stage 2: one frame of the drive
stepLines = {};
roadColor = [0.55 0.55 0.55];
wheelColor = [0.85 0.33 0.10];
springColor = [0 0.4470 0.7410];
[sideAxes, timeAxes] = fcn_INTERNAL_makeAxes(demoAxes);
radius = sceneData.TireRadius;

if stage == 1
	wheelHeight = 0; roadHeight = 0; elongation = 0;
	roadAcross = [-2; 2]; roadUp = [0; 0];
	now = 1;
else
	now = sceneData.FrameIndices(stepIndex);
	wheelHeight = sceneData.WheelHeights(now);
	roadHeight = sceneData.RoadHeights(now);
	elongation = sceneData.SpringElongations(now);
	% The view moves with the wheel, which stays at 0
	roadAcross = sceneData.RoadStations - sceneData.Speed*sceneData.Times(now);
	isSeen = roadAcross >= -1.5 & roadAcross <= 1.5;
	roadAcross = roadAcross(isSeen);
	roadUp = sceneData.RoadProfile(isSeen);
end

% The side view: the road, then the spring, then the wheel as an open ring,
% so the spring shows through it
groundBottom = -0.3;
patch(sideAxes, [roadAcross; roadAcross(end); roadAcross(1)], [roadUp; groundBottom; groundBottom], roadColor, ...
	'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(sideAxes, roadAcross, roadUp, '-', 'LineWidth', 3, 'Color', roadColor);
springPoints = fcn_VD_plotSpringPoints(elongation, NominalHeight=radius, FigNum=-1);
plot(sideAxes, springPoints(:,1), roadHeight + springPoints(:,2), '-', 'LineWidth', 2.5, 'Color', springColor);
circleAngles = linspace(0, 2*pi, 73);
plot(sideAxes, radius*cos(circleAngles), radius + wheelHeight + radius*sin(circleAngles), '-', 'LineWidth', 4, 'Color', wheelColor);
plot(sideAxes, 0, radius + wheelHeight, 'o', 'MarkerSize', 9, 'MarkerFaceColor', wheelColor, 'MarkerEdgeColor', 'k');
plot(sideAxes, 0, roadHeight, 'o', 'MarkerSize', 7, 'MarkerFaceColor', roadColor, 'MarkerEdgeColor', 'k');
if stage == 1
	text(sideAxes, 0.38, 0.48, 'wheel (the mass)', 'Color', wheelColor, 'FontWeight', 'bold');
	text(sideAxes, 0.38, 0.15, 'spring', 'Color', springColor, 'FontWeight', 'bold');
	plot(sideAxes, [0.09 0.36], [0.15 0.15], '-', 'LineWidth', 1, 'Color', springColor);
	text(sideAxes, 0.38, -0.09, 'road (acts at the dot)', 'Color', 0.7*roadColor, 'FontWeight', 'bold');
else
	text(sideAxes, 0.45, 0.62, sprintf('spring: %+.1f cm', 100*elongation), 'Color', springColor, 'FontWeight', 'bold', 'FontSize', 12);
end

% The plot over time, drawn up to this moment
curves = 100*[sceneData.RoadHeights, sceneData.WheelHeights, sceneData.SpringElongations];   % cm
curveColors = [roadColor; wheelColor; springColor];
if stage == 2
	soFar = 1:now;
	for ith_curve = 1:3
		plot(timeAxes, sceneData.Times(soFar), curves(soFar,ith_curve), '-', 'LineWidth', 2.5, 'Color', curveColors(ith_curve,:));
		plot(timeAxes, sceneData.Times(now), curves(now,ith_curve), 'o', 'MarkerSize', 7, 'MarkerFaceColor', curveColors(ith_curve,:), 'MarkerEdgeColor', 'k');
	end
end

% The same limits in every step, so nothing jumps
set(sideAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-1.4 1.4], 'YLim', [-0.25 0.85]);
set(timeAxes, 'XLim', sceneData.Times([1 end])', 'YLim', max(abs(curves), [], 'all')*[-1.1 1.5]);
xlabel(sideAxes, 'Distance from the wheel''s center [m]', 'Interpreter', 'none');
ylabel(sideAxes, 'Height [m]', 'Interpreter', 'none');
ylabel(timeAxes, 'Change from rest [cm]', 'Interpreter', 'none');
xlabel(timeAxes, 'Time [s]', 'Interpreter', 'none');
labelTexts = {'road height', 'wheel height', 'spring length'};
for ith_curve = 1:3
	text(timeAxes, 0.02 + 0.2*(ith_curve - 1), 0.97, labelTexts{ith_curve}, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
		'Color', curveColors(ith_curve,:)*(1 - 0.3*(ith_curve == 1)), 'FontWeight', 'bold');
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makeAxes
function [sideAxes, timeAxes] = fcn_INTERNAL_makeAxes(demoAxes)
% A side view above a plot over time, in the place of the navigator's axes.
% The navigator deletes every axes tagged 'demoPanels_tile' before
% the next step (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
bottoms = [0.46 0];                      % of the plot box: side view, plot over time
heights = [0.54 0.34];
newAxes = gobjects(1,2);
for ith_axes = 1:2
	newAxes(ith_axes) = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', ...
		[plotBox(1), plotBox(2) + bottoms(ith_axes)*plotBox(4), plotBox(3), heights(ith_axes)*plotBox(4)]);
	hold(newAxes(ith_axes), 'on'); grid(newAxes(ith_axes), 'on'); box(newAxes(ith_axes), 'on');
end
sideAxes = newAxes(1);
timeAxes = newAxes(2);
end % Ends fcn_INTERNAL_makeAxes
