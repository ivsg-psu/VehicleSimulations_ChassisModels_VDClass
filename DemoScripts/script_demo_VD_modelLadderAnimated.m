%% script_demo_VD_modelLadderAnimated
% Demo: the animated model ladder (W070). All five vehicle models, from
% the point mass to dt7dof, drive the same winding road at 20 m/s, each on
% its own road, steered by the same path-following driver. The camera
% follows them and climbs from the simplest model to the most detailed,
% so the viewer sees what each step up the ladder adds: the kinematic
% models' wheels roll exactly where they point; st2dof's tires slip and
% push sideways; st5dof's tires also drive and brake; dt7dof's four tires
% each carry their own load.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_modelLadderAnimated
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_VD_modelLadderAnimated
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. The drive is one
% panel, one step per frame; the blue ticks on the progress bar mark the
% moments the camera reaches each model's road. It ends when the reader
% presses Close (or q, or Escape) or closes the figure.
%
% This script was written on 2026_12_17 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.0 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - First write (W070, W095): the five rungs on the winding road (D160),
%   % one driver for all (D149), stick figures (W072), a view about 15 m
%   % wide (D145) that climbs over the roads (D147); played as panels
%   % (Templates v1.6, W109)
% - Sean's first look (3:36 AM): it started slowly, showed one vehicle at
%   % a time, and the vehicle had no name. Now a mockup of two models
%   % (modelsShown: point mass and kinematic bicycle; the others added once
%   % the layout is settled), the view sized to hold roadsInView roads,
%   % each name written beside its vehicle, and the camera climbs only when
%   % there are more roads than the view holds

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - Sean's look: the view's size against the number of roads in view
%   % (Q181), colors, pace


%% Settings for this demo (EDIT HERE)
% The models on the ladder, simplest first. A mockup of two first, the
% layout settled before a third is added (Sean, 2026-12-17 3:36 AM). All
% five: ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"]
modelsShown = ["kinematicPointMass" "kinematicBicycle"];
roadsInView = 2;             % how many roads the view holds at once (its height follows)
viewWidth = 15;              % m, the narrowest the view may be (D145)
roadSpacing = 8;             % m, from one model's road to the next (a 12 ft road, then trees)
roadSeed = 1;                % the winding road's seed (fcn_VD_fillStandardReferencePath)
frameStep = 0.1;             % s of driving per frame of the animation
angleDrawGain = 3;           % wheel and slip angles are drawn this many times larger
secondsPerStep = 3;          % how long each still panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_simulateModel','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: the model ladder, %d models side by side on one winding road', demoLabel, numel(modelsShown));
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% Each model's place on the full ladder: its label, drawing and color
allModels = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
allLabels = ["point mass" "kinematic bicycle" "st2dof" "st5dof" "dt7dof"];
allBodyTypes = ["pointMass" "singleTrack" "singleTrack" "singleTrack" "doubleTrack"];
allSlipDisplays = ["none" "travelLine" "forceArrow" "forceArrow" "forceArrow"];
% Body colors: none green, red or purple (the force arrows' colors)
allColors = [0.45 0.45 0.45; 0.85 0.33 0.10; 0 0.45 0.74; 0.80 0.60 0.05; 0.10 0.10 0.10];
[~, ladderIndex] = ismember(modelsShown, allModels);
if any(ladderIndex == 0)
	error('modelsShown may hold only: %s.', strjoin(allModels, ', '));
end
secondsPerModel = [1 1 1.5 4 4.5];   % about how long each model's run takes (measured 2026-12-17)
fprintf(1, 'Driving %d models along the winding road (about %.0f s)...\n', numel(modelsShown), ...
	sum(secondsPerModel(ladderIndex)) + 1);
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;
[roadPath, roadInfo] = fcn_VD_fillStandardReferencePath('windingRoad', RoadSeed=roadSeed, FigNum=-1);
speed = roadInfo.U;
% One driver for every model (D149): looks 0.75 s ahead, steers toward
% the road (the same setting as Workflow 3a)
driver = struct('Type', 'lookAheadP', 'ReferencePath', roadPath, 'Parameters', ...
	struct('LookAheadDistance', 0.75*speed, 'ProportionalGain', 10^(-1.25), 'MaxSteeringAngle', 30*pi/180));
endTime = floor((roadInfo.PathLength - 30)/speed);
modelNames = modelsShown;
% Start empty: the demo runs in the base workspace, so a runs left by an
% earlier run (with more models) would otherwise keep its extra elements
% (Sean, 2026-12-17 4:43 AM: an error, and the player stopped)
clear runs
for ith_model = 1:numel(modelNames)
	runs(ith_model) = fcn_VD_simulateModel(modelNames(ith_model), [0 0 0; endTime 0 0], vehicleParameters, speed, ...
		DeltaT=0.01, SteeringController=driver, HoldSpeed=true, FigNum=-1); %#ok<SAGROW>
end
% How closely each follows its road
roadErrors = zeros(numel(modelNames), 1);
for ith_model = 1:numel(modelNames)
	errors = fcn_VD_pathTrackingError([runs(ith_model).X runs(ith_model).Y], roadPath, FigNum=-1);
	roadErrors(ith_model) = max(abs(errors));
end
peakSteering = arrayfun(@(run) max(abs(run.SteeringAngles(:,1)))*180/pi, runs);

% The scene: each model's road is the same road moved up by roadSpacing;
% trees and rocks between the roads, from a fixed seed
sceneData = fcn_INTERNAL_scenery(roadPath, roadInfo, numel(modelNames), roadSpacing);
sceneData.Runs = runs;
sceneData.ModelNames = modelNames;
sceneData.Labels = allLabels(ladderIndex);
sceneData.BodyTypes = allBodyTypes(ladderIndex);
sceneData.SlipDisplays = allSlipDisplays(ladderIndex);
sceneData.Colors = allColors(ladderIndex,:);
sceneData.VehicleParameters = vehicleParameters;
sceneData.ViewWidth = viewWidth;
sceneData.RoadsInView = min(roadsInView, numel(modelNames));
sceneData.AngleDrawGain = angleDrawGain;
sceneData.EndTime = endTime;
sceneData.FrameTimes = (0:frameStep:endTime)';
flagClimbs = numel(modelNames) > sceneData.RoadsInView;
% The marks: with a climbing camera, the frames where it arrives on each
% road; otherwise the middle of each bend (the most steering), where the
% models differ most
if flagClimbs
	markTimes = (0:numel(modelNames)-sceneData.RoadsInView)'*endTime/(numel(modelNames)-sceneData.RoadsInView+1);
else
	steeringSize = abs(runs(end).SteeringAngles(:,1));
	[~, peakRows] = findpeaks(steeringSize, 'MinPeakHeight', 0.5*pi/180, 'MinPeakDistance', 200);
	markTimes = runs(end).Time(peakRows);
end
markFrames = unique(max(1, round(markTimes/frameStep) + 1))';
% The largest distance between any two models at the same moment
numRows = min(arrayfun(@(run) numel(run.X), runs));
largestGap = 0;
for ith_model = 2:numel(runs)
	largestGap = max(largestGap, max(hypot(runs(ith_model).X(1:numRows) - runs(1).X(1:numRows), ...
		runs(ith_model).Y(1:numRows) - runs(1).Y(1:numRows))));
end

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
numFrames = numel(sceneData.FrameTimes);
if flagClimbs
	cameraText = 'The camera rests on each road, then climbs to the next; the blue ticks below mark each arrival.';
else
	cameraText = 'The camera follows the models, every road in view; the blue ticks below mark the middle of each bend.';
end
animationPanel = fcn_INTERNAL_makePanel({sprintf(['The drive: %.0f s at %g m/s. %s Wheel and slip angles are drawn %gx; ' ...
	'1 m of arrow is 1000 N (green drives, red brakes, purple pushes sideways).'], endTime, speed, cameraText, angleDrawGain)}, ...
	numFrames, frameStep, drawStage(3));
animationPanel.Marks = markFrames;
setupLines = {sprintf(['Setup: one road (%s), copied %g m apart, one copy per model (%s); the same driver ' ...
	'(looks %.0f m ahead) steers each.'], roadInfo.Name, roadSpacing, strjoin(sceneData.Labels, ', '), ...
	driver.Parameters.LookAheadDistance)};
if any(ismember(modelNames, ["st5dof" "dt7dof"]))
	setupLines{1} = [setupLines{1} sprintf(' st5dof and dt7dof hold %g m/s with a speed controller.', speed)];
end
setupLines{end+1} = 'Bends tighten along the road: the sideways acceleration they need grows from about 2 to about 7 m/s^2.';
steeringText = strjoin(arrayfun(@(k) sprintf('%s %.1f deg', sceneData.Labels(k), peakSteering(k)), 1:numel(modelNames), ...
	'UniformOutput', false), ', ');
if all(ismember(modelNames, ["kinematicPointMass" "kinematicBicycle"]))
	noticeText = ['Notice: the two are one model said two ways: the point mass turns at the yaw rate the bicycle''s ' ...
		'steering makes, so they drive the same path.'];
else
	noticeText = ['Notice: the kinematic wheels roll where they point; every tire model must slip to push, so it ' ...
		'needs more steering for the same bend.'];
end
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['Goal: see what each step up the model ladder adds, with %d models driving the same ' ...
	'winding road side by side.'], numel(modelNames))}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel(setupLines, 1, secondsPerStep, drawStage(2)); ...
	animationPanel; ...
	fcn_INTERNAL_makePanel({sprintf(['Summary: every model stays within %.2f m of its road; at the same moment they are at ' ...
	'most %.2f m apart. Peak steering: %s.'], max(roadErrors), largestGap, steeringText); ...
	noticeText; ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
	1, secondsPerStep, drawStage(4))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_modelLadderAnimated', StartPanel=startPanel);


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
panel.Marks = [];
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws a stage into cleared axes: 1 the goal (the whole road, five
% copies); 2 the setup (the start, every model on its road, with a legend
% of the drawing); 3 the drive, at frame stepIndex; 4 the summary (each
% model's steering along the road)
stepLines = {};
% The navigator clears the axes' contents but keeps their look between
% steps (limits, scaling, ticks, color, labels), so each stage starts from
% MATLAB's defaults
axis(demoAxes, 'normal');
set(demoAxes, 'XLimMode', 'auto', 'YLimMode', 'auto', 'XTickMode', 'auto', 'YTickMode', 'auto', ...
	'XTickLabelMode', 'auto', 'YTickLabelMode', 'auto', 'Color', [1 1 1], 'Box', 'off');
grid(demoAxes, 'off');
xlabel(demoAxes, ''); ylabel(demoAxes, '');
switch stage
	case 1
		fcn_INTERNAL_drawOverview(demoAxes, sceneData);
	case 2
		fcn_INTERNAL_drawStart(demoAxes, sceneData);
	case 3
		timeNow = sceneData.FrameTimes(stepIndex);
		% climb: the lowest road in view, 0 = road 1; it moves only when
		% there are more roads than the view holds
		numClimbs = numel(sceneData.Runs) - sceneData.RoadsInView;
		if numClimbs > 0
			climb = fcn_INTERNAL_climb(timeNow, sceneData.EndTime, numClimbs + 1);
		else
			climb = 0;
		end
		fcn_INTERNAL_drawFrame(demoAxes, sceneData, timeNow, climb);
		inView = (1:sceneData.RoadsInView) + round(climb);
		inView = inView(inView <= numel(sceneData.Runs));
		stepLines = {sprintf('t = %.1f s; in view: %s', timeNow, strjoin(sceneData.Labels(inView), ', '))};
	case 4
		fcn_INTERNAL_drawSteering(demoAxes, sceneData);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawOverview
function fcn_INTERNAL_drawOverview(demoAxes, sceneData)
% The whole road, its five copies, the start
hold(demoAxes, 'on'); grid(demoAxes, 'on'); axis(demoAxes, 'equal');
for ith_road = 1:numel(sceneData.Runs)
	plot(demoAxes, sceneData.Road(:,1), sceneData.Road(:,2) + sceneData.Spacing*(ith_road-1), '-', ...
		'Color', sceneData.Colors(ith_road,:), 'LineWidth', 1.5, 'DisplayName', sceneData.Labels(ith_road));
end
plot(demoAxes, 0, 0, 'k>', 'MarkerFaceColor', 'k', 'DisplayName', 'start');
xlabel(demoAxes, 'X [m]'); ylabel(demoAxes, 'Y [m]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawOverview

%% fcn_INTERNAL_drawStart
function fcn_INTERNAL_drawStart(demoAxes, sceneData)
% The first frame, zoomed out to every road, with a legend of what the
% drawing shows (the animation's own frames have none: Templates rule 10)
zoomedOut = sceneData;
zoomedOut.RoadsInView = numel(sceneData.Runs);   % every road in view
fcn_INTERNAL_drawFrame(demoAxes, zoomedOut, 0, 0, max(2.4*sceneData.Spacing*numel(sceneData.Runs), 40));
plot(demoAxes, NaN, NaN, '-', 'Color', [0 0.80 0], 'LineWidth', 2, 'DisplayName', 'tire force along the wheel: drives');
plot(demoAxes, NaN, NaN, '-', 'Color', [0.90 0 0], 'LineWidth', 2, 'DisplayName', 'along the wheel: brakes');
plot(demoAxes, NaN, NaN, '-', 'Color', [0.55 0 0.55], 'LineWidth', 2, 'DisplayName', 'across the wheel: cornering');
patch(demoAxes, NaN, NaN, [0.13 0.55 0.13], 'FaceAlpha', 0.45, 'DisplayName', 'trees');
legendHandle = legend(demoAxes);
legendHandle.String = legendHandle.String(end-3:end);
end % Ends fcn_INTERNAL_drawStart

%% fcn_INTERNAL_drawSteering
function fcn_INTERNAL_drawSteering(demoAxes, sceneData)
% Each model's steering against the distance along the road
hold(demoAxes, 'on'); grid(demoAxes, 'on');
for ith_model = 1:numel(sceneData.Runs)
	thisRun = sceneData.Runs(ith_model);
	distance = [0; cumsum(sqrt(diff(thisRun.X).^2 + diff(thisRun.Y).^2))];
	lineWidth = 1.5 + 2*(ith_model == 1);
	plot(demoAxes, distance, thisRun.SteeringAngles(:,1)*180/pi, '-', 'Color', sceneData.Colors(ith_model,:), ...
		'LineWidth', lineWidth, 'DisplayName', sceneData.Labels(ith_model));
end
xlabel(demoAxes, 'Distance along the road [m]'); ylabel(demoAxes, 'Steering (road wheels) [deg]');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawSteering

%% fcn_INTERNAL_drawFrame
function fcn_INTERNAL_drawFrame(demoAxes, sceneData, timeNow, climb, viewWidth)
% One frame of the drive. The view holds RoadsInView roads, from road
% climb+1 up (climb 0 = road 1; between two whole numbers while it
% climbs): its height is those roads plus a margin, and its width follows
% from the plot box's shape, but never less than ViewWidth. It follows
% the models in view (the mean of their X), two thirds of the way across,
% so their traces show behind them (W073's style). A fifth input,
% viewWidth, zooms out (the start, with the road ahead).
plotBox = get(demoAxes, 'Position');
figurePixels = getpixelposition(ancestor(demoAxes, 'figure'));
aspect = (plotBox(4)*figurePixels(4))/(plotBox(3)*figurePixels(3));
flagZoomedOut = nargin >= 5;
if ~flagZoomedOut
	viewHeight = sceneData.Spacing*(sceneData.RoadsInView - 1) + 9;   % 4.5 m beyond the outer roads' centers (room for the names)
	viewWidth = max(sceneData.ViewWidth, viewHeight/aspect);
end
viewHeight = viewWidth*aspect;
hold(demoAxes, 'on'); axis(demoAxes, 'equal');
set(demoAxes, 'XTick', [], 'YTick', [], 'Box', 'on', 'Color', [0.93 0.96 0.90]);
runs = sceneData.Runs;
row = min(round(timeNow/0.01) + 1, numel(runs(1).Time));
lowestInView = min(floor(climb) + 1, numel(runs));
inView = lowestInView:min(lowestInView + sceneData.RoadsInView, numel(runs));
vehiclesX = mean(arrayfun(@(run) run.X(min(row, numel(run.X))), runs(inView)));
if flagZoomedOut
	centerX = vehiclesX + viewWidth/4;   % zoomed out at the start: a quarter across, the road ahead
else
	centerX = vehiclesX - viewWidth/6;   % the drive: two thirds across, the traces behind
end
centerY = interp1(sceneData.Road(:,1), sceneData.Road(:,2), vehiclesX) ...
	+ sceneData.Spacing*(climb + (sceneData.RoadsInView - 1)/2);
xlim(demoAxes, centerX + viewWidth/2*[-1 1]); ylim(demoAxes, centerY + viewHeight/2*[-1 1]);

% Roads: light grey 12 ft bands, only the part near the view
nearView = abs(sceneData.Road(:,1) - centerX) < viewWidth;
for ith_road = 1:numel(runs)
	shift = [0 sceneData.Spacing*(ith_road-1)];
	leftEdge = sceneData.Road(nearView,:) + sceneData.LaneWidth/2*sceneData.Normals(nearView,:) + shift;
	rightEdge = sceneData.Road(nearView,:) - sceneData.LaneWidth/2*sceneData.Normals(nearView,:) + shift;
	patch(demoAxes, [leftEdge(:,1); flipud(rightEdge(:,1))], [leftEdge(:,2); flipud(rightEdge(:,2))], [0.80 0.80 0.80], ...
		'EdgeColor', [0.65 0.65 0.65], 'HandleVisibility', 'off');
	plot(demoAxes, sceneData.Road(nearView,1) + shift(1), sceneData.Road(nearView,2) + shift(2), '--', ...
		'Color', [1 1 1], 'LineWidth', 1, 'HandleVisibility', 'off');
end
% Trees and rocks: semi-transparent blocks between the roads
items = sceneData.Items(abs(sceneData.Items(:,1) - centerX) < viewWidth, :);
for ith_item = 1:size(items,1)
	angle = items(ith_item,4);
	corners = items(ith_item,3)/2*[-1 -1; 1 -1; 1 1; -1 1]*[cos(angle) sin(angle); -sin(angle) cos(angle)] + items(ith_item,1:2);
	if items(ith_item,5) == 1
		patch(demoAxes, corners(:,1), corners(:,2), [0.13 0.55 0.13], 'FaceAlpha', 0.45, 'EdgeColor', [0.05 0.35 0.05], ...
			'HandleVisibility', 'off');
	else
		patch(demoAxes, corners(:,1), corners(:,2), [0.5 0.45 0.4], 'FaceAlpha', 0.6, 'EdgeColor', 'none', 'HandleVisibility', 'off');
	end
end
% The vehicles: each a stick figure suited to its model (W072), with the
% trace of the last 3 s behind it
for ith_road = 1:numel(runs)
	thisRun = runs(ith_road);
	k = min(row, numel(thisRun.Time));
	shift = sceneData.Spacing*(ith_road-1);
	traceRows = max(1, k-300):k;
	plot(demoAxes, thisRun.X(traceRows), thisRun.Y(traceRows) + shift, '-', 'Color', sceneData.Colors(ith_road,:), ...
		'LineWidth', 1, 'HandleVisibility', 'off');
	states = struct('X', thisRun.X(k), 'Y', thisRun.Y(k) + shift, 'Phi', thisRun.Phi(k), ...
		'SteeringAngles', thisRun.SteeringAngles(k,:));
	switch sceneData.SlipDisplays(ith_road)
		case "travelLine"
			% A kinematic model: its wheels roll exactly where they point
			states.SlipAngles = [0 0];
		case "forceArrow"
			if sceneData.BodyTypes(ith_road) == "doubleTrack"
				states.SlipAngles = thisRun.SlipAngles(k,:);
				states.TireForces = squeeze(thisRun.TireForces(k,:,:));
			else
				% Single track: one value per axle [front rear]: the C5
				% columns 1 (FL) and 2 (RL), each axle's whole force
				states.SlipAngles = thisRun.SlipAngles(k,[1 2]);
				states.TireForces = 2*squeeze(thisRun.TireForces(k,[1 2],:));
			end
	end
	details = struct('BodyType', sceneData.BodyTypes(ith_road), 'SlipDisplay', sceneData.SlipDisplays(ith_road), ...
		'AngleDrawGain', sceneData.AngleDrawGain, 'Color', sceneData.Colors(ith_road,:), 'AxesHandle', demoAxes, ...
		'BodyHeading', thisRun.Phi(k));
	stickHandles = fcn_VD_plotVehicleStickFigure(sceneData.VehicleParameters, states, PlotDetails=details);
	set(struct2array(rmfield(stickHandles, 'Axes')), 'HandleVisibility', 'off');
	% The model's name next to its own vehicle, just above the road's edge
	% (2026-12-17: at the view's left edge it fell outside the view on a
	% sloping road, and the vehicle had no name)
	text(demoAxes, thisRun.X(k), thisRun.Y(k) + shift + sceneData.LaneWidth/2 + 0.4, sceneData.Labels(ith_road), ...
		'Color', sceneData.Colors(ith_road,:)*0.8, 'FontWeight', 'bold', 'FontSize', 10, 'Clipping', 'on', ...
		'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'BackgroundColor', [1 1 1 0.7], 'Margin', 1);
end
end % Ends fcn_INTERNAL_drawFrame

%% fcn_INTERNAL_climb
function climb = fcn_INTERNAL_climb(timeNow, endTime, numRoads)
% Which road the view is centered on, 0 (road 1) to numRoads-1: it rests
% on each road for 60% of its share of the time, then glides up to the
% next, smoothly (a cosine step)
dwellShare = 0.6;
segmentTime = endTime/numRoads;
segment = min(floor(timeNow/segmentTime), numRoads-1);
withinSegment = (timeNow - segment*segmentTime)/segmentTime;
glide = max(0, (withinSegment - dwellShare)/(1 - dwellShare));
climb = segment + (segment < numRoads-1)*(1 - cos(pi*glide))/2;
end % Ends fcn_INTERNAL_climb

%% fcn_INTERNAL_scenery
function sceneData = fcn_INTERNAL_scenery(roadPath, roadInfo, numRoads, roadSpacing)
% The roads and the roadside items, from a fixed seed. Each model's road
% is the same road moved straight up by roadSpacing, so the middle of the
% strip between road k and road k+1 is the road moved up by
% (k - 0.5) x roadSpacing. Across the road there, the strip is
% roadSpacing x cos(heading) - lane width wide (at least 2.9 m at the
% road's 35 degrees at most): a block up to 1.6 m, jittered 0.3 m, stays
% off both roads.
sceneData.Spacing = roadSpacing;
sceneData.LaneWidth = roadInfo.LaneWidth;
sceneData.Road = roadPath;
stations = [0; cumsum(sqrt(sum(diff(roadPath).^2, 2)))];
tangents = [diff(roadPath); roadPath(end,:) - roadPath(end-1,:)];
tangents = tangents./sqrt(sum(tangents.^2, 2));
sceneData.Normals = [-tangents(:,2) tangents(:,1)];
randomStream = RandStream('mt19937ar', 'Seed', 7);
items = zeros(0, 6);   % [X Y size angle kind strip]: kind 1 tree, 2 rock
for ith_strip = 0:numRoads
	stationList = (5:6:stations(end))';
	for ith_item = 1:numel(stationList)
		if rand(randomStream) < 0.35
			continue
		end
		thisStation = stationList(ith_item) + 4*rand(randomStream);
		base = interp1(stations, roadPath, thisStation);
		normal = interp1(stations, sceneData.Normals, thisStation);
		position = base + [0 (ith_strip - 0.5)*roadSpacing] + 0.3*(2*rand(randomStream) - 1)*normal;
		if rand(randomStream) < 0.8
			items(end+1,:) = [position, 0.8 + 0.8*rand(randomStream), pi/2*rand(randomStream), 1, ith_strip]; %#ok<AGROW>
		else
			items(end+1,:) = [position, 0.3 + 0.4*rand(randomStream), pi/2*rand(randomStream), 2, ith_strip]; %#ok<AGROW>
		end
	end
end
sceneData.Items = items;
end % Ends fcn_INTERNAL_scenery
