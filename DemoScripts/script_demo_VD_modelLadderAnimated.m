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
% - Sean's looks, 4:43 to 5:35 AM: runs starts empty (a stale runs froze
%   % the player; L026); the four-zone ladder road with ice and snow (D163);
%   % US lane markings (D165); faster frames (0.3 s of driving each, 148 to
%   % 82 ms to draw); a zoom that persists; 4 ft shoulders and the crash
%   % rule, a crashed model stopping where it left the shoulder (D166);
%   % crash bars in the summary; an optional animation strip with zoom
%   % buttons, a mockup for Templates (W112)
% - The icy 12 deg downgrade drawn (D167); the driver is one setting,
%   % driverChoice, defaulting to lookAheadPCurvature (W118, D168)
% - Ghost marks (W117, D168): where a grip-free model first asks more than
%   % the road's grip, in each stretch where it does, a dashed body outline
%   % "would have slid here" stays on the road; circles in the summary
% - Unattended, D169 (6:44 to 7:35 AM): one speed plan for every model
%   % (speedChoice, W116; dry grip, 80%); all five rungs; the ice's
%   % friction and the road's grade reach st5dof and dt7dof (W115); the
%   % camera climbs one road at each new zone and follows cars that slid
%   % off; only roads and cars in view are drawn; shorter summary
% - Sean's menu review (D171, W128): panels 1 and 2 swap pictures, the
%   % start first, then the whole road (MF3); buttons under the drive jump
%   % the camera to any two neighboring models, "auto" gives it back to the
%   % zones (MF4); sharp-curve and slippery-road signs where the danger
%   % bend and the ice begin, at the bottom and top of the roads in view
%   % (MF5); the summary's top tile is the lateral acceleration against
%   % the station, and four focus panels follow, one per zone, the crashes
%   % named where they happened (MF6)
% - Sean's look at the menu (D178, 2:07 PM): the whole-road plot shades
%   % the Danger Bend and the Icy Downslope (MF19); those two names used
%   % everywhere in the demo (MF20, fcn_INTERNAL_zoneTitle); zoom out
%   % reaches every road, and the view then centers on all five (MF21);
%   % the comparison choices are check boxes along the bottom of the plot,
%   % each saying which two models (MF22); the zoom strip sits in the
%   % plot's top-right corner, MATLAB's own axes toolbar hidden there on
%   % the drive panel (MF23); the signs twice as large, a column of them
%   % from the right of the lowest road to the left of the highest, 1 s of
%   % driving before each zone (MF24); the last panel's line about the
%   % models that drive on past the ice (MF25), and no "Press the x" line
%   % (MF26)
% - Its steering tile in radians, degrees on a second axis (card #44,
%   % D187)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The slow part is computed once and kept in
%   % Data/demoData_modelLadderAnimated.mat, so the demo opens at once (Sean, 2026-12-23
%   % 5:27 AM); a changed setting or vehicle computes it again

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - Sean's look: the view's size against the number of roads in view
%   % (Q181), colors, pace


%% Settings for this demo (EDIT HERE)
% The models on the ladder, simplest first. A mockup of two came first,
% the layout settled before more were added (Sean, 2026-12-17 3:36 AM);
% all five since 2026-12-17 7:00 AM (D169). With two roads in view, the
% camera climbs one road at each new zone, so each zone shows the two
% rungs it is about. Any subset works, e.g.
% ["kinematicPointMass" "kinematicBicycle"]
modelsShown = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
roadsInView = 2;             % how many roads the view holds at once (its height follows)
viewWidth = 15;              % m, the narrowest the view may be (D145)
roadSpacing = 10;            % m, from one model's road to the next (a 12 ft lane, 4 ft shoulders, then trees)
shoulderWidth = 4*0.3048;    % m, the paved shoulder on each side of the lane (D166: 4 ft)
roadSeed = 1;                % the winding road's seed (fcn_VD_fillStandardReferencePath)
driverChoice = "lookAheadPCurvature";   % the one driver every model gets (D149, D168): "lookAheadPCurvature" shortens
                             % its look-ahead in tight bends; "lookAheadP" keeps it at 0.75 s (it cuts the iced curve)
speedChoice = "plan";        % "plan": one friction-limited speed plan (dry grip) for every model (D168, W116);
                             % "constant": every model holds the cruise speed
frameStep = 0.4;             % s of driving per frame (0.1 drew too many frames to play quickly, Sean 5:27 AM; 0.3 "maybe a bit slow", Sean 5:48 AM; one frame takes about 0.1 s to draw)
angleDrawGain = 3;           % wheel and slip angles are drawn this many times larger
secondsPerStep = 3;          % how long each still panel shows while playing
flagAnimationStrip = true;   % a small strip of animation controls (zoom - and +) on the drive panel: a
                             % mockup of an option Templates' navigator could offer (Sean, 5:35 AM)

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

%% The work: every result the panels show
% Each model's place on the full ladder: its label, drawing and color
allModels = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
allLabels = ["point mass" "kinematic bicycle" "st2dof (linear)" "st5dof" "dt7dof"];   % (D164)
allBodyTypes = ["pointMass" "singleTrack" "singleTrack" "singleTrack" "doubleTrack"];
allSlipDisplays = ["none" "travelLine" "forceArrow" "forceArrow" "forceArrow"];
% Body colors: none green, red or purple (the force arrows' colors)
allColors = [0.45 0.45 0.45; 0.85 0.33 0.10; 0 0.45 0.74; 0.80 0.60 0.05; 0.10 0.10 0.10];
[~, ladderIndex] = ismember(modelsShown, allModels);
if any(ladderIndex == 0)
	error('modelsShown may hold only: %s.', strjoin(allModels, ', '));
end
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;
% The slow part is done once and kept in Data/demoData_modelLadderAnimated.mat, so the
% demo opens at once (fcn_VD_demoStoredResults). It is done again when a
% setting or the vehicle changes, or after typing demoRecompute = true
% before running this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_modelLadderAnimated.mat');
resultSettings = struct('modelsShown', modelsShown, 'roadSeed', roadSeed, 'driverChoice', driverChoice, ...
	'speedChoice', speedChoice, 'shoulderWidth', shoulderWidth, 'vehicleParameters', vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 45 s");
roadPath = storedResults.roadPath;
roadInfo = storedResults.roadInfo;
speed = storedResults.speed;
driverText = storedResults.driverText;
speedText = storedResults.speedText;
endTime = storedResults.endTime;
runs = storedResults.runs;
roadErrors = storedResults.roadErrors;
cornerOffsets = storedResults.cornerOffsets;
crashRows = storedResults.crashRows;
gripFreeModels = storedResults.gripFreeModels;
ghostRows = storedResults.ghostRows;
peakSteering = storedResults.peakSteering;
modelNames = modelsShown;

% The scene: each model's road is the same road moved up by roadSpacing;
% trees and rocks between the roads, from a fixed seed
sceneData = fcn_INTERNAL_scenery(roadPath, roadInfo, numel(modelNames), roadSpacing, shoulderWidth);
sceneData.Runs = runs;
sceneData.CrashRows = crashRows;
sceneData.FlagAnimationStrip = flagAnimationStrip;
sceneData.GhostRows = ghostRows;
sceneData.BodyCorners = cornerOffsets;   % [forward left] of the body box's corners from the CG, m
sceneData.CrashStations = nan(1, numel(runs));
for ith_model = find(isfinite(crashRows))
	travelled = [0; cumsum(hypot(diff(runs(ith_model).X), diff(runs(ith_model).Y)))];
	sceneData.CrashStations(ith_model) = travelled(crashRows(ith_model));
end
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
% The road's zones, and how far along the road each moment is (the first
% model's distance driven; every model keeps pace)
sceneData.Zones = roadInfo.Zones;
sceneData.Speed = speed;
sceneData.DriveStation = [0; cumsum(hypot(diff(runs(1).X), diff(runs(1).Y)))];
% The marks: where each zone after the first begins (the camera's climbs,
% when there are more roads than the view holds, follow their own clock)
zoneStartTimes = interp1(sceneData.DriveStation, runs(1).Time, [roadInfo.Zones(2:end).StationStart], 'linear', 'extrap');
sceneData.ZoneStartTimes = zoneStartTimes;   % when each zone after the first begins: the camera climbs then
markTimes = zoneStartTimes(zoneStartTimes <= endTime);
markFrames = unique(max(1, round(markTimes/frameStep) + 1));
% The largest distance between any two models at the same moment
numRows = min([arrayfun(@(run) numel(run.X), runs), crashRows]);   % up to the first crash
largestGap = 0;
for ith_model = 2:numel(runs)
	largestGap = max(largestGap, max(hypot(runs(ith_model).X(1:numRows) - runs(1).X(1:numRows), ...
		runs(ith_model).Y(1:numRows) - runs(1).Y(1:numRows))));
end

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
numFrames = numel(sceneData.FrameTimes);
if flagClimbs
	cameraText = 'At each new zone the camera climbs to the next pair of rungs.';
else
	cameraText = 'The camera follows the models, every road in view.';
end
animationPanel = fcn_INTERNAL_makePanel({sprintf(['The drive: %.0f s, %s. %s Ticks below: where each zone begins. ' ...
	'Angles drawn %gx; 1 m of arrow is 1000 N (green drives, red brakes, purple sideways).'], ...
	endTime, speedText, cameraText, angleDrawGain)}, ...
	numFrames, frameStep, drawStage(3));
animationPanel.Marks = markFrames;
setupLines = {sprintf(['Setup: one road (%s), copied %g m apart, one copy per model (%s); the same driver ' ...
	'(%s: %s) steers each.'], roadInfo.Name, roadSpacing, strjoin(sceneData.Labels, ', '), driverChoice, driverText)};
if any(ismember(modelNames, ["st5dof" "dt7dof"]))
	setupLines{1} = [setupLines{1} ' st5dof and dt7dof reach their speed through a speed controller (wheel torque).'];
end
setupLines{end+1} = sprintf(['Four zones: gentle bends (%.0f m), tighter bends (%.0f m), the Danger Bend (shaded grey), ' ...
	'which asks more than dry grip at %g m/s unless the car brakes first, and the Icy Downslope (shaded blue), a 12' char(176) ...
	' downgrade on ice (friction %.2f) into a tight curve: on that slope even a fully braked car speeds up, so no driver ' ...
	'could make the curve.'], ...
	diff([roadInfo.Zones(1).StationStart roadInfo.Zones(1).StationEnd]), ...
	diff([roadInfo.Zones(2).StationStart roadInfo.Zones(2).StationEnd]), speed, roadInfo.Zones(4).Friction);
steeringText = [strjoin(arrayfun(@(k) sprintf('%.3f', peakSteering(k)), 1:numel(modelNames), 'UniformOutput', false), ', ') ' rad (' ...
	strjoin(arrayfun(@(k) sprintf('%.1f', peakSteering(k)*180/pi), 1:numel(modelNames), ...
	'UniformOutput', false), ', ') ' deg), in ladder order'];
% Where each model's run ended (D166): the ones that stayed on their roads,
% then each crash with its place, in one short sentence (with five models
% a sentence per model ran the narration over the plot, 2026-12-17)
stayedOn = ~isfinite(crashRows);
crashText = "";
if any(stayedOn)
	crashText = string(sprintf('%s stayed on the road (within %.2f m)', strjoin(sceneData.Labels(stayedOn), ', '), max(roadErrors(stayedOn))));
end
for ith_model = find(~stayedOn)
	crashZone = find(sceneData.CrashStations(ith_model) >= [roadInfo.Zones.StationStart], 1, 'last');
	crashText = crashText + sprintf('; %s crashed at %.0f m (%s)', sceneData.Labels(ith_model), ...
		sceneData.CrashStations(ith_model), roadInfo.Zones(crashZone).Name);
end
crashText = regexprep(crashText, '^; ', '');
if any(~stayedOn)
	crashText = crashText + " (vertical bars)";
end
if all(ismember(modelNames, ["kinematicPointMass" "kinematicBicycle"]))
	noticeText = ['Notice: one model said two ways, so one path. Neither knows grip: where they ask more than the road ' ...
		'holds (the ghost marks), a real car would slide; any crash of theirs is the driver, not the tires.'];
else
	noticeText = ['Notice: models with no grip limit follow every bend, ice too (ghost marks: a real car slides there); ' ...
		'st5dof and dt7dof brake to make the Danger Bend, then, speeding up down the Icy Downslope, slide off the road.'];
end
% The summary's four focus areas, one per zone of the road (MF6, Sean
% 2026-12-17 11:06 AM), each a panel of its own after the whole-road summary
zoneRanges = [[roadInfo.Zones.StationStart]' [roadInfo.Zones.StationEnd]'];
gripFreeShown = sceneData.Labels(ismember(modelNames, gripFreeModels));
passedIce = sceneData.Labels(stayedOn);
crashedInZone = @(zoneIndex) sceneData.Labels(sceneData.CrashStations >= zoneRanges(zoneIndex,1) & sceneData.CrashStations <= zoneRanges(zoneIndex,2));
if isempty(crashedInZone(3))
	dangerCrashText = 'no model crashed here';
else
	dangerCrashText = sprintf('crashed here: %s, at the vertical bars', fcn_INTERNAL_listOrNone(crashedInZone(3)));
end
focusLines = { ...
	sprintf(['Focus 1, gentle bends (%.0f to %.0f m): nearly all the models agree. At this pace no tire is near its ' ...
	'grip, so what the simpler models leave out hardly matters.'], zoneRanges(1,:)); ...
	sprintf(['Focus 2, tighter bends (%.0f to %.0f m): the models differ. The models with more degrees of freedom ' ...
	'predict higher lateral accelerations, with a larger overshoot for the same curve, and need more steering.'], zoneRanges(2,:)); ...
	sprintf(['Focus 3, the Danger Bend (%.0f to %.0f m): a bend tighter than dry grip allows at full speed, made ' ...
	'passable by braking first; %s.'], zoneRanges(3,:), dangerCrashText); ...
	sprintf(['Focus 4, the Icy Downslope (%.0f to %.0f m): made so that no real vehicle can make it, a test of realism. ' ...
	'Crashed here: %s. Passed through: %s; they are clearly wrong here, as models with no grip limit (%s) cannot slide.'], ...
	zoneRanges(4,:), fcn_INTERNAL_listOrNone(crashedInZone(4)), fcn_INTERNAL_listOrNone(passedIce), strjoin(gripFreeShown, ', '))};
focusPanels = [];
for ith_focus = 1:4
	focusPanels = [focusPanels; fcn_INTERNAL_makePanel(focusLines(ith_focus), 1, secondsPerStep, drawStage(4 + ith_focus))]; %#ok<AGROW>
end
% The last panel's second line (MF25, Sean 2026-12-17 2:07 PM, his words;
% his "850m" is where the grip-limited models crash on the ice, so the
% station is the first crash there, or the zone's end if none crashed);
% the "Press the x button" line is gone (MF26: "The navigation through the
% menu is VERY easy")
iceCrashStations = sceneData.CrashStations(sceneData.CrashStations >= zoneRanges(4,1) & sceneData.CrashStations <= zoneRanges(4,2));
if isempty(iceCrashStations)
	iceCrashStations = zoneRanges(4,2);
end
focusPanels(end).Lines{end+1} = sprintf(['The models that continue beyond the %.0f m station all ignore the limits ' ...
	'imposed by turning on ice; they are clearly wrong.'], min(iceCrashStations));
% Panels 1 and 2 show the start (every model on its road) and then the
% whole road (MF3, Sean: "logically they seem to work better that way")
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['Goal: see what each step up the model ladder adds, with %d models driving the same ' ...
	'winding road side by side.'], numel(modelNames))}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel(setupLines, 1, secondsPerStep, drawStage(1)); ...
	animationPanel; ...
	fcn_INTERNAL_makePanel({sprintf('Summary: %s. Peak steering: %s.', crashText, steeringText); ...
	noticeText}, ...
	1, secondsPerStep, drawStage(4)); ...
	focusPanels];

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

%% fcn_INTERNAL_computeResults
function results = fcn_INTERNAL_computeResults(settings)
% The road, the driver, the speed plan and every model's run along it, with
% its crash, if any, and its ghost marks
modelsShown = settings.modelsShown;
roadSeed = settings.roadSeed;
driverChoice = settings.driverChoice;
speedChoice = settings.speedChoice;
shoulderWidth = settings.shoulderWidth;
vehicleParameters = settings.vehicleParameters;

% The ladder road (D163): agree, differ, a danger bend passable only by
% braking first, and a dead man's curve on ice
[roadPath, roadInfo] = fcn_VD_fillStandardReferencePath('ladderRoad', RoadSeed=roadSeed, FigNum=-1);
speed = roadInfo.U;
% One driver for every model (D149): looks 0.75 s ahead, steers toward
% the road (the same setting as Workflow 3a)
driverParameters = struct('LookAheadDistance', 0.75*speed, 'ProportionalGain', 10^(-1.25), 'MaxSteeringAngle', 30*pi/180);
switch driverChoice
	case "lookAheadP"
		driverText = sprintf('looks %.0f m ahead', driverParameters.LookAheadDistance);
	case "lookAheadPCurvature"
		% The look-ahead shortens where the road curves, never below 4 m
		driverParameters.MinLookAheadDistance = 4;
		driverText = sprintf('looks %.0f m ahead, less in tight bends', driverParameters.LookAheadDistance);
	otherwise
		error('driverChoice must be "lookAheadP" or "lookAheadPCurvature".');
end
driver = struct('Type', char(driverChoice), 'ReferencePath', roadPath, 'Parameters', driverParameters);
% The speed (D168, W116): one plan for every model, made for DRY grip (80%
% of mu g, mu 0.75; at 90% dt7dof left the road in the danger bend, at 80%
% every grip-limited model makes it, Claude's probe 2026-12-17 6:58 AM),
% at most the cruise speed: it slows for the danger
% bend, which braking makes passable, and before the iced curve, which no
% plan can make passable (the ice and the downgrade are not in it, D167).
% The planner rounds the path's corners slightly, so its stations are
% within centimeters of the road's (taken as the same).
endStation = roadInfo.PathLength - driver.Parameters.LookAheadDistance;   % where the look-ahead would pass the road's end
switch speedChoice
	case "plan"
		plannedSpeed = fcn_VD_planSpeedFrictionLimited(roadPath, vehicleParameters, MaxSpeed=speed, FrictionUse=0.8, ...
			StartSpeed=speed, EndSpeed=speed, FigNum=-1);
		speedOptions = {'SpeedProfile', [plannedSpeed.Station plannedSpeed.Speed]};
		endTime = floor(interp1(plannedSpeed.Station, plannedSpeed.Time, endStation));
		zoneSpeed = @(zoneName) min(plannedSpeed.Speed(plannedSpeed.Station >= roadInfo.Zones(strcmp({roadInfo.Zones.Name}, zoneName)).StationStart - 40 ...
			& plannedSpeed.Station <= roadInfo.Zones(strcmp({roadInfo.Zones.Name}, zoneName)).StationEnd));
		speedText = sprintf('one speed plan for all: %g m/s, %.1f for the Danger Bend, %.1f for the Icy Downslope', ...
			speed, zoneSpeed('danger'), zoneSpeed('ice'));
	case "constant"
		speedOptions = {'HoldSpeed', true};
		endTime = floor(endStation/speed);
		speedText = sprintf('every model at %g m/s throughout', speed);
	otherwise
		error('speedChoice must be "plan" or "constant".');
end
% The ice for the models that have friction (st5dof, dt7dof): the road's
% friction, dry except one box across the whole width over the ice zone
iceZone = roadInfo.Zones(strcmp({roadInfo.Zones.Name}, 'ice'));
roadSurface = struct('Type', 'flat', 'ReferencePath', roadPath, 'Friction', struct('Type', 'stRegions', ...
	'Regions', [iceZone.StationStart iceZone.StationEnd -Inf Inf iceZone.Friction], 'DefaultValue', 0.75));
speedOptions = [speedOptions, {'RoadSurface', roadSurface}];
% ... and the road's grade, the icy downgrade (W115, D167): only st5dof
% and dt7dof have a grade term
speedOptions = [speedOptions, {'Grade', struct('ReferencePath', roadPath, 'Profile', roadInfo.GradeProfile)}];
modelNames = modelsShown;
for ith_model = 1:numel(modelNames)
	runs(ith_model) = fcn_VD_simulateModel(modelNames(ith_model), [0 0 0; endTime 0 0], vehicleParameters, speed, ...
		'DeltaT', 0.01, 'SteeringController', driver, speedOptions{:}, 'FigNum', -1); %#ok<AGROW>
end
% How closely each follows its road
roadErrors = zeros(numel(modelNames), 1);
for ith_model = 1:numel(modelNames)
	errors = fcn_VD_pathTrackingError([runs(ith_model).X runs(ith_model).Y], roadPath, FigNum=-1);
	roadErrors(ith_model) = max(abs(errors));
end
% The crash rule (D166): a model is crashed the first moment any corner of
% its body box is farther from the road's centerline than half the lane
% plus the shoulder; from then on it stays where it crashed
crashLimit = roadInfo.LaneWidth/2 + shoulderWidth;
frontReach = vehicleParameters.DistancesWheelbase - vehicleParameters.DistancesCGFromRearAxle + vehicleParameters.DistancesFrontOverhang;
rearReach = vehicleParameters.DistancesCGFromRearAxle + vehicleParameters.DistancesRearOverhang;
halfWidth = vehicleParameters.DistancesWidth/2;
cornerOffsets = [frontReach halfWidth; frontReach -halfWidth; -rearReach -halfWidth; -rearReach halfWidth];
crashRows = inf(1, numel(runs));
for ith_model = 1:numel(runs)
	thisRun = runs(ith_model);
	farthest = zeros(numel(thisRun.X), 1);
	for ith_corner = 1:4
		cornerX = thisRun.X + cornerOffsets(ith_corner,1)*cos(thisRun.Phi) - cornerOffsets(ith_corner,2)*sin(thisRun.Phi);
		cornerY = thisRun.Y + cornerOffsets(ith_corner,1)*sin(thisRun.Phi) + cornerOffsets(ith_corner,2)*cos(thisRun.Phi);
		farthest = max(farthest, abs(fcn_VD_pathTrackingError([cornerX cornerY], roadPath, FigNum=-1)));
	end
	firstOut = find(farthest > crashLimit, 1, 'first');
	if ~isempty(firstOut)
		crashRows(ith_model) = firstOut;
	end
end
% Ghost marks (D168, W117): a model with no grip limit (point mass,
% kinematic bicycle, linear st2dof) can ask more sideways acceleration than
% the road's grip, mu g. Where it first does so, in each stretch where it
% does, a real car would have slid; those rows are marked. The road's
% friction comes from its zones (dry 0.75 where a zone gives none).
dryFriction = 0.75;
gripFreeModels = ["kinematicPointMass" "kinematicBicycle" "st2dof"];
ghostRows = cell(1, numel(runs));
for ith_model = 1:numel(runs)
	if ~ismember(modelNames(ith_model), gripFreeModels)
		continue
	end
	thisRun = runs(ith_model);
	travelled = [0; cumsum(hypot(diff(thisRun.X), diff(thisRun.Y)))];
	friction = dryFriction*ones(size(travelled));
	for ith_zone = 1:numel(roadInfo.Zones)
		if ~isnan(roadInfo.Zones(ith_zone).Friction)
			inZone = travelled >= roadInfo.Zones(ith_zone).StationStart & travelled <= roadInfo.Zones(ith_zone).StationEnd;
			friction(inZone) = roadInfo.Zones(ith_zone).Friction;
		end
	end
	pastGrip = abs(thisRun.U.*thisRun.r) > friction*9.81;
	pastGrip(min(crashRows(ith_model), end):end) = false;   % nothing after a crash
	ghostRows{ith_model} = find(diff([false; pastGrip]) == 1)';   % the first row of each stretch
end
% Peak steering, up to each model's crash, if any
peakSteering = zeros(1, numel(runs));
for ith_model = 1:numel(runs)
	keptRows = 1:min(numel(runs(ith_model).X), crashRows(ith_model));
	peakSteering(ith_model) = max(abs(runs(ith_model).SteeringAngles(keptRows,1)));   % rad
end

% The histories above are copies out of these, which no panel uses: left
% out, the stored file is half the size
runs = rmfield(runs, {'States', 'NamedStates', 'Parameters'});

% What the panels need
results = struct;
results.roadPath = roadPath;
results.roadInfo = roadInfo;
results.speed = speed;
results.driverText = driverText;
results.speedText = speedText;
results.endTime = endTime;
results.runs = runs;
results.roadErrors = roadErrors;
results.cornerOffsets = cornerOffsets;
results.crashRows = crashRows;
results.gripFreeModels = gripFreeModels;
results.ghostRows = ghostRows;
results.peakSteering = peakSteering;
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
panel.Marks = [];
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_listOrNone
function listText = fcn_INTERNAL_listOrNone(labels)
% The labels joined with commas, or "none"
if isempty(labels)
	listText = 'none';
else
	listText = char(strjoin(labels, ', '));
end
end % Ends fcn_INTERNAL_listOrNone

%% fcn_INTERNAL_zoneTitle
function zoneTitle = fcn_INTERNAL_zoneTitle(zoneName)
% The one name each zone goes by everywhere in this demo: plots, signs and
% narration (MF20, Sean 2026-12-17 2:07 PM: "verify throughout the demo
% that the same wording is used throughout")
switch zoneName
	case 'agree',  zoneTitle = 'gentle bends';
	case 'differ', zoneTitle = 'tighter bends';
	case 'danger', zoneTitle = 'Danger Bend';
	case 'ice',    zoneTitle = 'Icy Downslope';
	otherwise,     zoneTitle = zoneName;
end
end % Ends fcn_INTERNAL_zoneTitle

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws a stage into cleared axes: 1 the goal (the whole road, five
% copies); 2 the setup (the start, every model on its road, with a legend
% of the drawing); 3 the drive, at frame stepIndex; 4 the summary (each
% model's steering along the road)
stepLines = {};
% The reader's zoom (Sean, 5:30 AM: a scroll-wheel zoom "gets reset back
% to the default value"): before the limits are reset, the width the
% reader left the view at is compared with the width the demo last set;
% the ratio becomes the zoom factor, kept between 0.5x and 3x, and every
% later frame uses it. It starts at 1x on the first panel.
demoFigure = ancestor(demoAxes, 'figure');
if stage <= 2 || ~isappdata(demoFigure, 'ladderZoom')
	setappdata(demoFigure, 'ladderZoom', 1);
	setappdata(demoFigure, 'ladderViewWidth', []);
	setappdata(demoFigure, 'ladderPairChoice', 0);   % the camera follows the zones (MF4)
end
% Only between two drive frames: coming from another panel, the axes hold
% that panel's limits, not a zoom
if stage == 3 && isappdata(demoFigure, 'ladderLastStage') && getappdata(demoFigure, 'ladderLastStage') == 3
	lastWidth = getappdata(demoFigure, 'ladderViewWidth');
	nowWidth = diff(get(demoAxes, 'XLim'));
	if ~isempty(lastWidth) && abs(nowWidth - lastWidth) > 1E-6*lastWidth
		setappdata(demoFigure, 'ladderZoom', min(max(getappdata(demoFigure, 'ladderZoom')*nowWidth/lastWidth, 0.5), ...
			fcn_INTERNAL_zoomMax(demoFigure)));
	end
end
setappdata(demoFigure, 'ladderLastStage', stage);
% The animation strip (zoom - and +), shown on the drive panel only
if sceneData.FlagAnimationStrip
	fcn_INTERNAL_animationStrip(demoFigure, demoAxes, stage == 3);
end
% The pairwise-comparison choices (MF4, MF22), on the drive panel only
fcn_INTERNAL_pairButtons(demoFigure, demoAxes, stage == 3, sceneData);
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
		pairChoice = 0;
		if isappdata(demoFigure, 'ladderPairChoice')
			pairChoice = getappdata(demoFigure, 'ladderPairChoice');
		end
		if numClimbs > 0 && pairChoice > 0
			% The reader chose a pair to compare (MF4): the view jumps to it
			climb = min(pairChoice - 1, numClimbs);
		elseif numClimbs > 0
			climb = fcn_INTERNAL_climbByZone(timeNow, sceneData.ZoneStartTimes, numClimbs);
		else
			climb = 0;
		end
		fcn_INTERNAL_drawFrame(demoAxes, sceneData, timeNow, climb);
		inView = (1:sceneData.RoadsInView) + round(climb);
		inView = inView(inView <= numel(sceneData.Runs));
		stationNow = interp1(sceneData.Runs(1).Time, sceneData.DriveStation, min(timeNow, sceneData.Runs(1).Time(end)));
		zoneNow = find(stationNow >= [sceneData.Zones.StationStart], 1, 'last');
		if isempty(zoneNow), zoneNow = 1; end
		% The step's line changes only when the zone does: redrawing the
		% narration box every frame cost about 30 ms (profiled 2026-12-17)
		stepLines = {sprintf('Now: %s, %s. In view: %s', fcn_INTERNAL_zoneTitle(sceneData.Zones(zoneNow).Name), ...
			regexprep(sceneData.Zones(zoneNow).Description, '^(gentle bends|tighter bends|ice): ?', ''), ...
			strjoin(sceneData.Labels(inView), ', '))};
	case 4
		fcn_INTERNAL_drawSummary(demoAxes, sceneData, 0);
	otherwise
		% 5 to 8: the summary, zoomed to one zone of the road (MF6)
		fcn_INTERNAL_drawSummary(demoAxes, sceneData, stage - 4);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_animationStrip
function fcn_INTERNAL_animationStrip(demoFigure, demoAxes, flagShow)
% A MOCKUP of an optional "animation strip" for Templates' navigator
% (Sean, 5:35 AM: most demos have no animation, so the navigator would
% draw it only when asked, e.g. AnimationControls=true). Here the demo
% makes it itself, the first time it is needed: zoom out (-), the zoom
% now, zoom in (+). Each press changes the view width by 1.25x, kept
% between 0.5x of the default and enough to show every road, and redraws
% the frame at once (also while paused); later frames keep it. Shown only
% on the drive panel, in the plot's top-right corner, where MATLAB's own
% axes toolbar (with its zoom) would appear; that toolbar is hidden on the
% drive panel, so a reader reaches for these buttons instead (MF23, Sean
% 2026-12-17 2:07 PM: "the zoom bar should be ... 'atop' the zoom location
% in figure, to have user avoid hitting the built-in zoom").
stripSize = [150 34];
stripHandle = findobj(demoFigure, 'Tag', 'demoAnimation_strip');
if isempty(stripHandle)
	stripColor = [0.94 0.94 0.94];
	stripHandle = uipanel(demoFigure, 'Units', 'pixels', 'Position', [1 1 stripSize], 'BorderType', 'line', ...
		'Title', '', 'BackgroundColor', stripColor, 'Tag', 'demoAnimation_strip');
	uicontrol(stripHandle, 'Style', 'pushbutton', 'Units', 'pixels', 'Position', [4 4 30 26], 'String', char(8722), ...
		'FontSize', 13, 'FontWeight', 'bold', 'TooltipString', 'Zoom out: see more road, up to every road at once', ...
		'Tag', 'demoAnimation_zoomOut', 'Callback', @(~,~) fcn_INTERNAL_zoomPressed(demoFigure, 1.25));
	uicontrol(stripHandle, 'Style', 'text', 'Units', 'pixels', 'Position', [38 8 72 18], 'String', 'zoom 1.0x', ...
		'FontSize', 9, 'BackgroundColor', stripColor, 'Tag', 'demoAnimation_zoomText');
	uicontrol(stripHandle, 'Style', 'pushbutton', 'Units', 'pixels', 'Position', [114 4 30 26], 'String', '+', ...
		'FontSize', 13, 'FontWeight', 'bold', 'TooltipString', 'Zoom in: see the vehicles closer (up to 2x)', ...
		'Tag', 'demoAnimation_zoomIn', 'Callback', @(~,~) fcn_INTERNAL_zoomPressed(demoFigure, 1/1.25));
end
if flagShow
	axesPixels = getpixelposition(demoAxes, true);
	set(stripHandle, 'Position', [axesPixels(1) + axesPixels(3) - stripSize(1) - 4, ...
		axesPixels(2) + axesPixels(4) - stripSize(2) - 4, stripSize], 'Visible', 'on');
	zoomFactor = 1;
	if isappdata(demoFigure, 'ladderZoom')
		zoomFactor = getappdata(demoFigure, 'ladderZoom');
	end
	set(findobj(stripHandle, 'Tag', 'demoAnimation_zoomText'), 'String', sprintf('zoom %.2gx', 1/zoomFactor));
	set(demoAxes.Toolbar, 'Visible', 'off');
else
	set(stripHandle, 'Visible', 'off');
	set(demoAxes.Toolbar, 'Visible', 'on');
end
end % Ends fcn_INTERNAL_animationStrip

%% fcn_INTERNAL_pairButtons
function fcn_INTERNAL_pairButtons(demoFigure, demoAxes, flagShow, sceneData)
% The comparison choices, one per pair of neighboring models, and "auto"
% (MF4, Sean 2026-12-17: "if they click any of these buttons while the
% animation is taking place, would cause the camera to jump to the view
% that allows that comparison"). A choice keeps the camera on that pair,
% also while paused, until "auto" gives it back to the zones. Only
% neighboring models: the view holds two roads, and a step up the ladder
% is the comparison the demo is about.
% Where and how (MF22, Sean 2026-12-17 2:07 PM: "They should be in the
% panel with the figure, in the bottom ... text beside buttons (that have
% a checkmark on which one was selected) should show meaning: 'point mass
% vs kinematic bicycle'"): check boxes in a band along the bottom of the
% plot itself, each with its meaning beside it, the chosen one ticked;
% as many rows as the plot's width needs. Shown only on the drive panel,
% and only when there are more roads than the view holds.
numRoads = numel(sceneData.Runs);
if numRoads <= sceneData.RoadsInView
	return
end
bandColor = [0.94 0.94 0.94];
pairPanel = findobj(demoFigure, 'Tag', 'demoAnimation_pairs');
if isempty(pairPanel)
	pairPanel = uipanel(demoFigure, 'Units', 'pixels', 'Position', [1 1 100 30], 'BorderType', 'line', ...
		'Title', '', 'BackgroundColor', bandColor, 'Tag', 'demoAnimation_pairs');
	uicontrol(pairPanel, 'Style', 'text', 'Units', 'pixels', 'Position', [1 1 70 18], 'String', 'Camera on:', ...
		'FontSize', 9, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'BackgroundColor', bandColor, ...
		'Tag', 'demoAnimation_pairTitle');
	for ith_pair = 0:numRoads-1
		if ith_pair == 0
			choiceText = 'auto (follows the zones)';
			tipText = 'The camera follows the zones: each zone shows the two models it is about';
		else
			choiceText = sprintf('%s vs %s', sceneData.Labels(ith_pair), sceneData.Labels(ith_pair + 1));
			tipText = sprintf('The camera stays on %s and %s', sceneData.Labels(ith_pair), sceneData.Labels(ith_pair + 1));
		end
		uicontrol(pairPanel, 'Style', 'checkbox', 'Units', 'pixels', 'Position', [1 1 100 18], ...
			'String', choiceText, 'FontSize', 9, 'TooltipString', tipText, 'UserData', ith_pair, 'BackgroundColor', bandColor, ...
			'Tag', sprintf('demoAnimation_pair%d', ith_pair), 'Callback', @(~,~) fcn_INTERNAL_pairPressed(demoFigure, ith_pair));
	end
end
if ~flagShow
	set(pairPanel, 'Visible', 'off');
	return
end
% Lay the choices out in rows across the plot's width (about 7 px a
% character at 9 pt, plus the box), the title first
axesPixels = getpixelposition(demoAxes, true);
bandWidth = axesPixels(3) - 8;
rowHeight = 20;
items = [findobj(pairPanel, 'Tag', 'demoAnimation_pairTitle'); ...
	arrayfun(@(k) findobj(pairPanel, 'Tag', sprintf('demoAnimation_pair%d', k)), (0:numRoads-1)')];
itemWidths = arrayfun(@(h) 7*numel(get(h, 'String')) + 24, items);
itemWidths(1) = 70;
rowOf = ones(numel(items), 1);
xOf = zeros(numel(items), 1);
xNow = 6;
for ith_item = 1:numel(items)
	if xNow + itemWidths(ith_item) > bandWidth && xNow > 6
		rowOf(ith_item:end) = rowOf(ith_item) + 1;
		xNow = 6;
	end
	xOf(ith_item) = xNow;
	xNow = xNow + itemWidths(ith_item) + 10;
end
numRows = max(rowOf);
bandHeight = numRows*rowHeight + 6;
set(pairPanel, 'Position', [axesPixels(1) + 4, axesPixels(2) + 4, bandWidth, bandHeight], 'Visible', 'on');
pairChoice = 0;
if isappdata(demoFigure, 'ladderPairChoice')
	pairChoice = getappdata(demoFigure, 'ladderPairChoice');
end
for ith_item = 1:numel(items)
	set(items(ith_item), 'Position', [xOf(ith_item), bandHeight - 3 - rowOf(ith_item)*rowHeight, itemWidths(ith_item), 18]);
	if ith_item > 1
		% The chosen one ticked, the others not
		set(items(ith_item), 'Value', double(get(items(ith_item), 'UserData') == pairChoice));
	end
end
end % Ends fcn_INTERNAL_pairButtons

%% fcn_INTERNAL_pairPressed
function fcn_INTERNAL_pairPressed(demoFigure, pairChoice)
% One press of a comparison button: the camera's pair (0 = auto), then
% the frame shown is drawn again at once (also while paused)
setappdata(demoFigure, 'ladderPairChoice', pairChoice);
state = getappdata(demoFigure, 'demoPanelsState');
delete(allchild(state.Axes));
hold(state.Axes, 'on');
state.Panels(state.Panel).DrawFcn(state.Axes, state.Step);
drawnow;
end % Ends fcn_INTERNAL_pairPressed

%% fcn_INTERNAL_zoomPressed
function fcn_INTERNAL_zoomPressed(demoFigure, widthFactor)
% One press of zoom - or +: the view width times widthFactor (0.5x to 3x
% of the default), then the frame shown is drawn again. The mockup reads
% the navigator's state to redraw; Templates' version would have its own
% "redraw this step" call (one of the things to ask for, W112).
zoomFactor = 1;
if isappdata(demoFigure, 'ladderZoom')
	zoomFactor = getappdata(demoFigure, 'ladderZoom');
end
setappdata(demoFigure, 'ladderZoom', min(max(zoomFactor*widthFactor, 0.5), fcn_INTERNAL_zoomMax(demoFigure)));
state = getappdata(demoFigure, 'demoPanelsState');
delete(allchild(state.Axes));
hold(state.Axes, 'on');
state.Panels(state.Panel).DrawFcn(state.Axes, state.Step);
drawnow;
end % Ends fcn_INTERNAL_zoomPressed

%% fcn_INTERNAL_zoomMax
function zoomMax = fcn_INTERNAL_zoomMax(demoFigure)
% The widest zoom out: enough to show every road (set by each drive
% frame), at least 3x (MF21)
zoomMax = 3;
if isappdata(demoFigure, 'ladderZoomMax')
	zoomMax = getappdata(demoFigure, 'ladderZoomMax');
end
end % Ends fcn_INTERNAL_zoomMax

%% fcn_INTERNAL_drawOverview
function fcn_INTERNAL_drawOverview(demoAxes, sceneData)
% The whole road, its five copies, the start; the Danger Bend and the Icy
% Downslope shaded across every copy where they lie, so the special places
% show up front (MF19, Sean 2026-12-17 2:07 PM)
hold(demoAxes, 'on'); grid(demoAxes, 'on'); axis(demoAxes, 'equal');
numRoads = numel(sceneData.Runs);
for ith_zone = 1:numel(sceneData.Zones)
	thisZone = sceneData.Zones(ith_zone);
	switch thisZone.Name
		case 'danger', zoneColor = [0.55 0.55 0.55];
		case 'ice',    zoneColor = [0.55 0.75 1.00];
		otherwise,     continue
	end
	inZone = sceneData.Stations >= thisZone.StationStart & sceneData.Stations <= thisZone.StationEnd;
	lowEdge = sceneData.Road(inZone,:) - sceneData.Spacing*[0 0.6];
	highEdge = sceneData.Road(inZone,:) + sceneData.Spacing*[0 numRoads - 0.4];
	patch(demoAxes, [lowEdge(:,1); flipud(highEdge(:,1))], [lowEdge(:,2); flipud(highEdge(:,2))], zoneColor, ...
		'FaceAlpha', 0.35, 'EdgeColor', 'none', 'DisplayName', fcn_INTERNAL_zoneTitle(thisZone.Name));
	labelAt = mean(highEdge, 1);
	text(demoAxes, labelAt(1), max(highEdge(:,2)) + 2, fcn_INTERNAL_zoneTitle(thisZone.Name), 'FontWeight', 'bold', ...
		'FontSize', 10, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', zoneColor*0.6, ...
		'HandleVisibility', 'off');
end
for ith_road = 1:numRoads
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

%% fcn_INTERNAL_drawSummary
function fcn_INTERNAL_drawSummary(demoAxes, sceneData, focusIndex)
% Two tiles against the station (the distance along the road): on top,
% the lateral acceleration each model drove (U x r) against the grip the
% road has (mu g: dry, then ice), with the danger and ice stretches
% shaded; below, each model's steering. focusIndex 0 shows the whole road;
% 1 to 4 zoom both tiles to that zone of the road (MF6), and in a zone
% where a model crashed, its name is written at its crash bar. The
% navigator deletes the tiles before the next step and shows its own axes
% again.
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
gapHeight = 0.08;
tileHeight = (plotBox(4) - gapHeight)/2;
demandAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2)+tileHeight+gapHeight plotBox(3)*0.78 tileHeight]);
steeringAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2) plotBox(3)*0.78 tileHeight]);
hold(demandAxes, 'on'); grid(demandAxes, 'on');
hold(steeringAxes, 'on'); grid(steeringAxes, 'on');
roadEnd = sceneData.DriveStation(end);
% The danger and ice stretches, shaded in both tiles
for theseAxes = [demandAxes steeringAxes]
	for ith_zone = 1:numel(sceneData.Zones)
		switch sceneData.Zones(ith_zone).Name
			case 'danger', zoneColor = [0.75 0.75 0.75];
			case 'ice',    zoneColor = [0.80 0.90 1.00];
			otherwise,     continue
		end
		xRange = [sceneData.Zones(ith_zone).StationStart min(sceneData.Zones(ith_zone).StationEnd, roadEnd)];
		patch(theseAxes, xRange([1 2 2 1]), [-100 -100 100 100], zoneColor, 'FaceAlpha', 0.5, 'EdgeColor', 'none', ...
			'HandleVisibility', 'off');   % named in the narration, not the legend (it grew taller than the plot)
	end
end
% The grip the road has: mu g, dry until the ice, then the ice's
iceZone = sceneData.Zones(strcmp({sceneData.Zones.Name}, 'ice'));
gripStations = [0 iceZone.StationStart iceZone.StationStart roadEnd];
gripValues = 9.81*[0.75 0.75 iceZone.Friction iceZone.Friction];
plot(demandAxes, gripStations, gripValues, '-', 'Color', [0.60 0.20 0.70], 'LineWidth', 2, 'DisplayName', 'grip the road has (\mu g)');
for ith_model = 1:numel(sceneData.Runs)
	thisRun = sceneData.Runs(ith_model);
	% A crashed model's run ends where it crashed (D166)
	keptRows = 1:min(numel(thisRun.X), sceneData.CrashRows(ith_model));
	distance = [0; cumsum(hypot(diff(thisRun.X(keptRows)), diff(thisRun.Y(keptRows))))];
	lineWidth = 1.5 + 2*(ith_model == 1);
	plot(demandAxes, distance, abs(thisRun.U(keptRows).*thisRun.r(keptRows)), '-', 'Color', sceneData.Colors(ith_model,:), ...
		'LineWidth', lineWidth, 'DisplayName', sceneData.Labels(ith_model));
	plot(steeringAxes, distance, thisRun.SteeringAngles(keptRows,1), '-', 'Color', sceneData.Colors(ith_model,:), ...
		'LineWidth', lineWidth, 'HandleVisibility', 'off');
end
% Where each grip-free model first asked more than the grip, in each
% stretch: a hollow circle on its line, in its color (W117); one legend
% entry for all of them, so the legend stays narrow
flagGhostLegend = true;
for ith_model = 1:numel(sceneData.Runs)
	theseRows = sceneData.GhostRows{ith_model};
	if isempty(theseRows)
		continue
	end
	thisRun = sceneData.Runs(ith_model);
	distance = [0; cumsum(hypot(diff(thisRun.X), diff(thisRun.Y)))];
	ghostHandle = plot(demandAxes, distance(theseRows), abs(thisRun.U(theseRows).*thisRun.r(theseRows)), 'o', 'MarkerSize', 9, ...
		'LineWidth', 2, 'Color', sceneData.Colors(ith_model,:), 'MarkerFaceColor', 'none', 'DisplayName', 'would have slid');
	if ~flagGhostLegend
		set(ghostHandle, 'HandleVisibility', 'off');
	end
	flagGhostLegend = false;
end
% Where each crashed model's run ended: a vertical bar in its own color,
% in both tiles (Sean, 5:33 AM); the first bar
% is the widest, so bars at one place all show
flagCrashLegend = true;
crashWidth = 3 + 4*(sum(isfinite(sceneData.CrashStations)) - 1);
for ith_model = find(isfinite(sceneData.CrashStations))
	crashAt = sceneData.CrashStations(ith_model);
	crashHandle = plot(demandAxes, crashAt*[1 1], [0 1000], '-', 'Color', sceneData.Colors(ith_model,:), 'LineWidth', crashWidth, ...
		'DisplayName', 'crashed');
	if ~flagCrashLegend
		set(crashHandle, 'HandleVisibility', 'off');   % one legend entry for every crash bar
	end
	flagCrashLegend = false;
	plot(steeringAxes, crashAt*[1 1], [-1000 1000], '-', 'Color', sceneData.Colors(ith_model,:), 'LineWidth', crashWidth, ...
		'HandleVisibility', 'off');
	crashWidth = crashWidth - 4;
end
% The stations shown: the whole road, or one zone (MF6)
if focusIndex == 0
	stationRange = [0 roadEnd];
else
	stationRange = [sceneData.Zones(focusIndex).StationStart min(sceneData.Zones(focusIndex).StationEnd, roadEnd)];
end
xlim(demandAxes, stationRange); xlim(steeringAxes, stationRange);
% The limits from the rows kept (before the crashes), within the stations
% shown
keptDemand = zeros(0,1); allSteering = zeros(0,1);
for ith_model = 1:numel(sceneData.Runs)
	thisRun = sceneData.Runs(ith_model);
	keptRows = 1:min(numel(thisRun.X), sceneData.CrashRows(ith_model));
	distance = [0; cumsum(hypot(diff(thisRun.X(keptRows)), diff(thisRun.Y(keptRows))))];
	keptRows = keptRows(distance >= stationRange(1) & distance <= stationRange(2));
	keptDemand = [keptDemand; abs(thisRun.U(keptRows).*thisRun.r(keptRows))]; %#ok<AGROW>
	allSteering = [allSteering; thisRun.SteeringAngles(keptRows,1)]; %#ok<AGROW>
end
ylim(demandAxes, [0 1.1*max([keptDemand; 9.81*0.75])]);
ylim(steeringAxes, 1.1*max([abs(allSteering); pi/180])*[-1 1]);
% (MF6: the top tile is the lateral acceleration, against the station)
ylabel(demandAxes, 'Lateral accel. [m/s^2]');
ylabel(steeringAxes, 'Steering [rad]');   % degrees on the right (card #44, D187)
xlabel(steeringAxes, 'Station along the road [m]');
% In a zoomed zone, each crash bar inside it carries its model's name
if focusIndex > 0
	demandLimits = ylim(demandAxes);
	crashedHere = find(sceneData.CrashStations >= stationRange(1) & sceneData.CrashStations <= stationRange(2));
	for ith_label = 1:numel(crashedHere)
		ith_model = crashedHere(ith_label);
		text(demandAxes, sceneData.CrashStations(ith_model), demandLimits(2)*(0.95 - 0.12*(ith_label-1)), ...
			sprintf(' %s crashed', sceneData.Labels(ith_model)), 'Color', sceneData.Colors(ith_model,:)*0.8, ...
			'FontWeight', 'bold', 'FontSize', 9, 'VerticalAlignment', 'top', 'BackgroundColor', [1 1 1 0.7], ...
			'Margin', 1, 'HandleVisibility', 'off');
	end
end
% The legend to the right of the top tile; the tile keeps its width, so
% both tiles' distance axes stay lined up (an 'eastoutside' legend shrank
% the top one)
demandBox = get(demandAxes, 'InnerPosition');
legendHandle = legend(demandAxes, 'FontSize', 8, 'Location', 'none');
legendHandle.Units = 'normalized';
legendHandle.Position(1:2) = [demandBox(1) + demandBox(3) + 0.01, demandBox(2) + demandBox(4) - legendHandle.Position(4)];
set(demandAxes, 'InnerPosition', demandBox);
fcn_VD_plotAddDegreeAxis(steeringAxes, FigNum=-1);
end % Ends fcn_INTERNAL_drawSummary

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
	% The reader's zoom, if any (0.5x of this width up to whatever shows
	% every road, at least 3x: MF21, Sean 2026-12-17 2:07 PM: "Am unable to
	% see all 5 vehicles, even with max zoom out")
	demoFigure = ancestor(demoAxes, 'figure');
	allRoadsHeight = sceneData.Spacing*(numel(sceneData.Runs) - 1) + 9;
	setappdata(demoFigure, 'ladderZoomMax', max(3, 1.05*allRoadsHeight/(viewWidth*aspect)));
	if isappdata(demoFigure, 'ladderZoom')
		viewWidth = viewWidth*getappdata(demoFigure, 'ladderZoom');
	end
end
viewHeight = viewWidth*aspect;
% A fixed 1:1 aspect (axis equal took about 19 ms a frame, profiled)
hold(demoAxes, 'on');
set(demoAxes, 'DataAspectRatio', [1 1 1], 'XTick', [], 'YTick', [], 'Box', 'on', 'Color', [0.93 0.96 0.90]);
runs = sceneData.Runs;
row = min(round(timeNow/0.01) + 1, numel(runs(1).Time));
lowestInView = min(floor(climb) + 1, numel(runs));
inView = lowestInView:min(lowestInView + sceneData.RoadsInView, numel(runs));
% Zoomed out far enough to hold every road: the view centers on all of
% them, every car in it (MF21)
allRoadsHeight = sceneData.Spacing*(numel(runs) - 1) + 9;
flagAllRoads = viewHeight >= allRoadsHeight;
if flagAllRoads
	inView = 1:numel(runs);
end
% Where the cars in view are drawn: a crashed car where it crashed (the
% run's later rows slide on, and the camera followed them away, 2026-12-17)
vehiclesX = mean(arrayfun(@(k) runs(k).X(min([row, numel(runs(k).X), sceneData.CrashRows(k)])), inView));
if flagZoomedOut
	centerX = vehiclesX + viewWidth/4;   % zoomed out at the start: a quarter across, the road ahead
else
	centerX = vehiclesX - viewWidth/6;   % the drive: two thirds across, the traces behind
end
% The height the view centers on, above road 1's centerline: the pair it
% follows, but kept so the view never shows empty ground beyond the lowest
% or the highest road while it could show another road instead (MF21)
centerOffset = sceneData.Spacing*(climb + (sceneData.RoadsInView - 1)/2);
if flagAllRoads
	centerOffset = sceneData.Spacing*(numel(runs) - 1)/2;
else
	centerOffset = min(max(centerOffset, viewHeight/2 - 4.5), allRoadsHeight - 4.5 - viewHeight/2);
end
centerY = interp1(sceneData.Road(:,1), sceneData.Road(:,2), vehiclesX) + centerOffset;
% Cars that slid off their roads (on the ice) went beyond the view's edge:
% the view follows their mean offset from their roads, at most 4 m (about
% 0 while they drive on the road, so the view does not move then)
offRoad = zeros(1, numel(inView));
for ith_view = 1:numel(inView)
	thisRun = runs(inView(ith_view));
	kNow = min([row, numel(thisRun.X), sceneData.CrashRows(inView(ith_view))]);
	offRoad(ith_view) = thisRun.Y(kNow) - interp1(sceneData.Road(:,1), sceneData.Road(:,2), thisRun.X(kNow), 'linear', 'extrap');
end
centerY = centerY + min(max(mean(offRoad), -4), 4);
xlim(demoAxes, centerX + viewWidth/2*[-1 1]); ylim(demoAxes, centerY + viewHeight/2*[-1 1]);
% Only the roads that reach the view are drawn (five roads and their cars
% took 300 ms a frame, 2026-12-17): a road is drawn when some part of it
% across the view's width comes within the view's height, plus 4 m for
% its shoulders and its label
acrossView = abs(sceneData.Road(:,1) - centerX) < viewWidth/2;
roadYsAcross = sceneData.Road(acrossView, 2);
drawnRoads = [];
for ith_road = 1:numel(runs)
	if any(abs(roadYsAcross + sceneData.Spacing*(ith_road - 1) - centerY) < viewHeight/2 + 4)
		drawnRoads(end+1) = ith_road; %#ok<AGROW>
	end
end
if ~flagZoomedOut
	% The width set, so the next frame can tell whether the reader zoomed
	setappdata(ancestor(demoAxes, 'figure'), 'ladderViewWidth', viewWidth);
end

% Roads: 12 ft bands, only the part near the view; grey, but white-blue
% on the ice (D163)
nearView = abs(sceneData.Road(:,1) - centerX) < viewWidth;
iceZone = sceneData.Zones(strcmp({sceneData.Zones.Name}, 'ice'));
dangerZone = sceneData.Zones(strcmp({sceneData.Zones.Name}, 'danger'));
onIce = sceneData.Stations >= iceZone.StationStart & sceneData.Stations <= iceZone.StationEnd;
% Columns: which rows, lane color, lane edge color, shoulder color
% (the 4 ft shoulders, D166, a shade darker than the lane)
roadPieces = {nearView & ~onIce, [0.80 0.80 0.80], [0.65 0.65 0.65], [0.70 0.70 0.70];
	nearView & onIce, [0.86 0.93 1.00], [0.60 0.75 0.90], [0.78 0.86 0.95]};
% The danger stretch: shaded grey across all the roads and the ground
% between them, behind everything else
inDanger = nearView & sceneData.Stations >= dangerZone.StationStart & sceneData.Stations <= dangerZone.StationEnd;
if any(inDanger)
	lowEdge = sceneData.Road(inDanger,:) - sceneData.Spacing*[0 0.6];
	highEdge = sceneData.Road(inDanger,:) + sceneData.Spacing*[0 numel(runs) - 0.4];
	patch(demoAxes, [lowEdge(:,1); flipud(highEdge(:,1))], [lowEdge(:,2); flipud(highEdge(:,2))], [0.55 0.55 0.55], ...
		'FaceAlpha', 0.30, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
% Snow beside the ice: white semi-transparent blobs over the ground, drawn
% before the roads so the roads stay clear of it
% (All blobs are one graphics object: one object per blob made each frame
% too slow to play, Sean 5:27 AM)
snowNear = sceneData.Snow(abs(sceneData.Snow(:,1) - centerX) < viewWidth, :);
if ~isempty(snowNear)
	blobAngles = linspace(0, 2*pi, 13)';
	blobAngles = blobAngles(1:end-1);
	blobX = snowNear(:,1)' + snowNear(:,3)'.*cos(blobAngles);       % 12 corners x blobs
	blobY = snowNear(:,2)' + 0.7*snowNear(:,3)'.*sin(blobAngles);
	patch(demoAxes, 'Vertices', [blobX(:) blobY(:)], 'Faces', reshape(1:numel(blobX), 12, [])', ...
		'FaceColor', [1 1 1], 'FaceAlpha', 0.75, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
for ith_road = drawnRoads
	shift = [0 sceneData.Spacing*(ith_road-1)];
	for ith_piece = 1:size(roadPieces, 1)
	% Each connected stretch is its own polygon: the road turns back on
	% itself, so two stretches far apart along it can both be in view, and
	% one polygon through both drew a false straight band between them
	% (Sean, 5:48 AM: "The road redraws itself weirdly at the ice portion")
	for pieceRowsCell = fcn_INTERNAL_stretches(roadPieces{ith_piece,1})
		pieceRows = pieceRowsCell{1};
		if numel(pieceRows) < 2
			continue
		end
		% The shoulders first: one band, lane plus a shoulder each side;
		% the lane is drawn over its middle
		pavedHalf = sceneData.LaneWidth/2 + sceneData.ShoulderWidth;
		leftEdge = sceneData.Road(pieceRows,:) + pavedHalf*sceneData.Normals(pieceRows,:) + shift;
		rightEdge = sceneData.Road(pieceRows,:) - pavedHalf*sceneData.Normals(pieceRows,:) + shift;
		patch(demoAxes, [leftEdge(:,1); flipud(rightEdge(:,1))], [leftEdge(:,2); flipud(rightEdge(:,2))], roadPieces{ith_piece,4}, ...
			'EdgeColor', 'none', 'HandleVisibility', 'off');
		leftEdge = sceneData.Road(pieceRows,:) + sceneData.LaneWidth/2*sceneData.Normals(pieceRows,:) + shift;
		rightEdge = sceneData.Road(pieceRows,:) - sceneData.LaneWidth/2*sceneData.Normals(pieceRows,:) + shift;
		patch(demoAxes, [leftEdge(:,1); flipud(rightEdge(:,1))], [leftEdge(:,2); flipud(rightEdge(:,2))], roadPieces{ith_piece,2}, ...
			'EdgeColor', roadPieces{ith_piece,3}, 'HandleVisibility', 'off');
	end % Ends the loop over connected stretches
	end % Ends the loop over road pieces
	% The lane's markings (Sean, Q188): one 12 ft lane, so no center
	% stripe; solid edge lines, yellow on the driver's (left) side, white
	% on the passenger's (right) side, as US roads mark them. The normals
	% point to the road's left. A NaN row between connected stretches keeps
	% a line from jumping across from one stretch to the next.
	lineInset = 0.15;   % m, the lines' centers inside the lane's edges
	lineRows = fcn_INTERNAL_stretches(nearView);
	leftLine = zeros(0, 2); rightLine = zeros(0, 2);
	for ith_stretch = 1:numel(lineRows)
		theseRows = lineRows{ith_stretch};
		leftLine = [leftLine; sceneData.Road(theseRows,:) + (sceneData.LaneWidth/2 - lineInset)*sceneData.Normals(theseRows,:) + shift; NaN NaN]; %#ok<AGROW>
		rightLine = [rightLine; sceneData.Road(theseRows,:) - (sceneData.LaneWidth/2 - lineInset)*sceneData.Normals(theseRows,:) + shift; NaN NaN]; %#ok<AGROW>
	end
	plot(demoAxes, leftLine(:,1), leftLine(:,2), '-', 'Color', [0.95 0.75 0.10], 'LineWidth', 1.5, 'HandleVisibility', 'off');
	plot(demoAxes, rightLine(:,1), rightLine(:,2), '-', 'Color', [1 1 1], 'LineWidth', 1.5, 'HandleVisibility', 'off');
	% The downgrade (D167): chevrons down the lane every 5 m, pointing
	% downhill (the way the road runs), and its steepness beside the road.
	% All chevrons of one road are one line object, NaN between them.
	for ith_slope = 1:size(sceneData.GradeProfile, 1)
		slopeStations = (sceneData.GradeProfile(ith_slope,1) + 2.5):5:(sceneData.GradeProfile(ith_slope,2) - 1);
		slopeStations = slopeStations(abs(interp1(sceneData.Stations, sceneData.Road(:,1), slopeStations) - centerX) < viewWidth);
		if isempty(slopeStations)
			continue
		end
		tips = interp1(sceneData.Stations, sceneData.Road, slopeStations) + shift;
		normals = interp1(sceneData.Stations, sceneData.Normals, slopeStations);
		alongs = [normals(:,2) -normals(:,1)];   % the road's direction (normals point left)
		chevronX = [tips(:,1) - 1.2*alongs(:,1) + 0.9*normals(:,1), tips(:,1), tips(:,1) - 1.2*alongs(:,1) - 0.9*normals(:,1), nan(size(tips,1),1)]';
		chevronY = [tips(:,2) - 1.2*alongs(:,2) + 0.9*normals(:,2), tips(:,2), tips(:,2) - 1.2*alongs(:,2) - 0.9*normals(:,2), nan(size(tips,1),1)]';
		plot(demoAxes, chevronX(:), chevronY(:), '-', 'Color', [0.20 0.35 0.60], 'LineWidth', 2, 'HandleVisibility', 'off');
		middle = interp1(sceneData.Stations, sceneData.Road, mean(sceneData.GradeProfile(ith_slope,1:2))) + shift;
		middleNormal = interp1(sceneData.Stations, sceneData.Normals, mean(sceneData.GradeProfile(ith_slope,1:2)));
		labelAt = middle - (sceneData.LaneWidth/2 + sceneData.ShoulderWidth + 0.8)*middleNormal;
		text(demoAxes, labelAt(1), labelAt(2), sprintf('%.0f%s downgrade', abs(sceneData.GradeProfile(ith_slope,3))*180/pi, char(176)), ...
			'Color', [0.20 0.35 0.60], 'FontWeight', 'bold', 'FontSize', 9, 'HorizontalAlignment', 'center', ...
			'Clipping', 'on', 'BackgroundColor', [1 1 1 0.6], 'Margin', 1, 'HandleVisibility', 'off');
	end
end
% Trees and rocks: semi-transparent blocks between the roads
% (each kind one graphics object, for speed)
items = sceneData.Items(abs(sceneData.Items(:,1) - centerX) < viewWidth, :);
itemKinds = {1, [0.13 0.55 0.13], 0.45, [0.05 0.35 0.05];   % trees
	2, [0.50 0.45 0.40], 0.60, 'none'};                     % rocks
for ith_kind = 1:size(itemKinds, 1)
	these = items(items(:,5) == itemKinds{ith_kind,1}, :);
	if isempty(these)
		continue
	end
	unitSquare = [-1 -1; 1 -1; 1 1; -1 1]/2;
	cornerX = these(:,1)' + these(:,3)'.*(unitSquare(:,1).*cos(these(:,4)') + unitSquare(:,2).*sin(these(:,4)'));
	cornerY = these(:,2)' + these(:,3)'.*(-unitSquare(:,1).*sin(these(:,4)') + unitSquare(:,2).*cos(these(:,4)'));
	patch(demoAxes, 'Vertices', [cornerX(:) cornerY(:)], 'Faces', reshape(1:numel(cornerX), 4, [])', ...
		'FaceColor', itemKinds{ith_kind,2}, 'FaceAlpha', itemKinds{ith_kind,3}, 'EdgeColor', itemKinds{ith_kind,4}, ...
		'HandleVisibility', 'off');
end
% Warning signs (MF5; MF24, Sean 2026-12-17 2:07 PM: "at least 2x larger
% ... a 'wall' of them on each side of the road, lined up from bottom to
% top, starting with right-hand side of bottom-most road to left-hand side
% of top-most road. And signs should appear about 1 second in travel
% distance before the patches start"): before the Danger Bend, sharp-curve
% signs; before the Icy Downslope, slippery-road signs. One sign to the
% right of the lowest road, one in each gap between two roads (it warns
% both), and one to the left of the highest road, a column from bottom to
% top, placed 1 s of driving at the cruise speed before the zone begins.
signKinds = {'danger', 'sharpCurve'; 'ice', 'slippery'};
signOffset = sceneData.LaneWidth/2 + sceneData.ShoulderWidth + 2.6;   % m from the outer roads' centers to their signs'
numRoads = numel(runs);
for ith_sign = 1:size(signKinds, 1)
	signZone = sceneData.Zones(strcmp({sceneData.Zones.Name}, signKinds{ith_sign,1}));
	signStation = max(signZone.StationStart - sceneData.Speed*1, 0);
	signBase = interp1(sceneData.Stations, sceneData.Road, signStation);
	if abs(signBase(1) - centerX) > viewWidth
		continue
	end
	signNormal = interp1(sceneData.Stations, sceneData.Normals, signStation);
	% Which way the zone's bend turns, so the sharp-curve arrow points that
	% way (T004, Sean 2026-12-17 9:10 PM: the arrows pointed right, the
	% bend turns left): the heading change from the zone's start to its end
	% (the normals point left; the road's direction is [ny -nx])
	normalsAcross = interp1(sceneData.Stations, sceneData.Normals, [signZone.StationStart; signZone.StationEnd]);
	headingsAcross = atan2(-normalsAcross(:,1), normalsAcross(:,2));
	turnSign = sign(angle(exp(1i*(headingsAcross(2) - headingsAcross(1)))));   % +1 left, -1 right
	if turnSign == 0
		turnSign = -1;   % a straight zone: the usual right-hand arrow
	end
	% The column: right of road 1, the gaps, left of the last road
	signCenters = [signBase - signOffset*signNormal; ...
		signBase + sceneData.Spacing*[zeros(numRoads-1,1) (0.5:1:numRoads-1.5)']; ...
		signBase + [0 sceneData.Spacing*(numRoads-1)] + signOffset*signNormal];
	signCenters = signCenters(abs(signCenters(:,2) - centerY) < viewHeight/2 + 3, :);
	for ith_center = 1:size(signCenters, 1)
		fcn_INTERNAL_drawSign(demoAxes, signCenters(ith_center,:), signKinds{ith_sign,2}, turnSign);
	end
end
% Ghost marks (D168, W117): where a grip-free model first asked more than
% the road's grip, its body outline, hollow in its color, stays
% on the road once it has passed, with "would have slid here"
for ith_road = drawnRoads
	thisRun = runs(ith_road);
	shift = sceneData.Spacing*(ith_road-1);
	for ghostRow = sceneData.GhostRows{ith_road}(sceneData.GhostRows{ith_road} <= row)
		if abs(thisRun.X(ghostRow) - centerX) > viewWidth
			continue
		end
		ghostPhi = thisRun.Phi(ghostRow);
		cornerX = thisRun.X(ghostRow) + sceneData.BodyCorners(:,1)*cos(ghostPhi) - sceneData.BodyCorners(:,2)*sin(ghostPhi);
		cornerY = thisRun.Y(ghostRow) + shift + sceneData.BodyCorners(:,1)*sin(ghostPhi) + sceneData.BodyCorners(:,2)*cos(ghostPhi);
		plot(demoAxes, cornerX([1:end 1]), cornerY([1:end 1]), '-', 'Color', sceneData.Colors(ith_road,:), 'LineWidth', 2, ...
			'HandleVisibility', 'off');
		text(demoAxes, thisRun.X(ghostRow), thisRun.Y(ghostRow) + shift - sceneData.LaneWidth/2 - 0.3, 'would have slid here', ...
			'Color', sceneData.Colors(ith_road,:)*0.8, 'FontSize', 8, 'FontAngle', 'italic', 'HorizontalAlignment', 'center', ...
			'VerticalAlignment', 'top', 'Clipping', 'on', 'BackgroundColor', [1 1 1 0.6], 'Margin', 1, 'HandleVisibility', 'off');
	end
end
% The vehicles: each a stick figure suited to its model (W072), with the
% trace of the last 3 s behind it
for ith_road = drawnRoads
	thisRun = runs(ith_road);
	% A crashed model stays where it crashed (D166)
	flagCrashed = row >= sceneData.CrashRows(ith_road);
	k = min([row, numel(thisRun.Time), sceneData.CrashRows(ith_road)]);
	shift = sceneData.Spacing*(ith_road-1);
	traceRows = max(1, k-300):k;
	plot(demoAxes, thisRun.X(traceRows), thisRun.Y(traceRows) + shift, '-', 'Color', sceneData.Colors(ith_road,:), ...
		'LineWidth', 1, 'HandleVisibility', 'off');
	% The car itself (the slowest part to draw) only when it is in view
	if abs(thisRun.X(k) - centerX) > viewWidth/2 + 3 || abs(thisRun.Y(k) + shift - centerY) > viewHeight/2 + 3
		continue
	end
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
	thisLabel = sceneData.Labels(ith_road);
	if flagCrashed
		thisLabel = thisLabel + ": CRASHED (left the shoulder)";
		% A red ring around the crashed vehicle, so it shows without color names
		ringAngles = linspace(0, 2*pi, 25);
		plot(demoAxes, thisRun.X(k) + 3*cos(ringAngles), thisRun.Y(k) + shift + 3*sin(ringAngles), '-', ...
			'Color', [0.85 0.10 0.10], 'LineWidth', 2, 'HandleVisibility', 'off');
	end
	% Above the car; a crashed car's label goes below its ring (it slid off
	% the outside of a bend, toward the view's edge)
	labelY = thisRun.Y(k) + shift + sceneData.LaneWidth/2 + sceneData.ShoulderWidth + 0.2;
	labelAlignment = 'bottom';
	if flagCrashed
		labelY = thisRun.Y(k) + shift - 3.2;
		labelAlignment = 'top';
	end
	text(demoAxes, thisRun.X(k), labelY, thisLabel, ...
		'Color', sceneData.Colors(ith_road,:)*0.8, 'FontWeight', 'bold', 'FontSize', 10, 'Clipping', 'on', ...
		'HorizontalAlignment', 'center', 'VerticalAlignment', labelAlignment, 'BackgroundColor', [1 1 1 0.7], 'Margin', 1);
end
end % Ends fcn_INTERNAL_drawFrame

%% fcn_INTERNAL_drawSign
function fcn_INTERNAL_drawSign(demoAxes, signCenter, signKind, turnSign)
% A yellow diamond warning sign, about 4.8 m across (2x, MF24), centered
% at signCenter [X Y], upright on the screen: 'sharpCurve' shows an arrow
% that bends sharply the way the bend turns (turnSign +1 left, -1 right);
% 'slippery' shows a car with two wavy skid marks behind it (the US signs
% W1-1 and W8-5, simplified)
halfSize = 2.4;
diamondX = signCenter(1) + halfSize*[0 1 0 -1];
diamondY = signCenter(2) + halfSize*[1 0 -1 0];
patch(demoAxes, diamondX, diamondY, [1.00 0.82 0.10], 'EdgeColor', [0 0 0], 'LineWidth', 1.5, 'HandleVisibility', 'off');
switch signKind
	case 'sharpCurve'
		% The shaft up, then a sharp bend toward the turn, with an arrow
		% head (drawn for a right turn, mirrored for a left one)
		mirror = [-turnSign 1];   % x flips when the bend turns left
		shaft = signCenter + halfSize*[-0.15 -0.55; -0.15 0.05; 0.30 0.35].*mirror;
		head = signCenter + halfSize*[0.12 0.45; 0.30 0.35; 0.22 0.17].*mirror;
		plot(demoAxes, shaft(:,1), shaft(:,2), 'k-', 'LineWidth', 2.5, 'HandleVisibility', 'off');
		patch(demoAxes, head(:,1), head(:,2), [0 0 0], 'EdgeColor', [0 0 0], 'HandleVisibility', 'off');
	case 'slippery'
		% A small car body, then two wavy marks below it
		carX = signCenter(1) + halfSize*[-0.22 0.22 0.22 -0.22];
		carY = signCenter(2) + halfSize*[0.05 0.05 0.40 0.40];
		patch(demoAxes, carX, carY, [0 0 0], 'EdgeColor', 'none', 'HandleVisibility', 'off');
		waveY = linspace(-0.55, 0, 20);
		for waveSide = [-0.12 0.12]
			plot(demoAxes, signCenter(1) + halfSize*(waveSide + 0.10*sin(waveY*4*pi/0.55)), signCenter(2) + halfSize*waveY, ...
				'k-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
		end
end
end % Ends fcn_INTERNAL_drawSign

%% fcn_INTERNAL_stretches
function stretches = fcn_INTERNAL_stretches(rowMask)
% The connected runs of true rows in a logical column, each as a list of
% row numbers: [1 1 0 0 1 1 1] gives {[1 2], [5 6 7]}
rowMask = rowMask(:);
startRows = find(diff([false; rowMask]) == 1);
endRows = find(diff([rowMask; false]) == -1);
stretches = arrayfun(@(a, b) (a:b)', startRows, endRows, 'UniformOutput', false)';
end % Ends fcn_INTERNAL_stretches

%% fcn_INTERNAL_climbByZone
function climb = fcn_INTERNAL_climbByZone(timeNow, zoneStartTimes, numClimbs)
% Which road the view starts from, 0 (road 1) to numClimbs: it climbs at
% each new zone, spread evenly over the zones (with five roads and two in
% view, one road per zone: each zone shows the two rungs it is about),
% gliding over 3 s (a cosine step) from the zone's start
glideTime = 3;
numZones = numel(zoneStartTimes) + 1;
targets = (0:numZones-1)/(numZones-1)*numClimbs;   % the climb in each zone
zoneIndex = sum(timeNow >= zoneStartTimes) + 1;
if zoneIndex == 1
	climb = 0;
	return
end
glide = min(1, (timeNow - zoneStartTimes(zoneIndex-1))/glideTime);
climb = targets(zoneIndex-1) + (targets(zoneIndex) - targets(zoneIndex-1))*(1 - cos(pi*glide))/2;
end % Ends fcn_INTERNAL_climbByZone

%% fcn_INTERNAL_scenery
function sceneData = fcn_INTERNAL_scenery(roadPath, roadInfo, numRoads, roadSpacing, shoulderWidth)
% The roads and the roadside items, from a fixed seed. Each model's road
% is the same road moved straight up by roadSpacing, so the middle of the
% strip between road k and road k+1 is the road moved up by
% (k - 0.5) x roadSpacing. Across the road there, the ground between the
% two pavements (lane and shoulders) is roadSpacing x cos(heading) - lane
% width - 2 shoulders wide (at least 2.1 m at 10 m spacing and the road's
% 35 degrees at most): a block up to 1.0 m, jittered 0.2 m, stays off both.
sceneData.Spacing = roadSpacing;
sceneData.LaneWidth = roadInfo.LaneWidth;
sceneData.ShoulderWidth = shoulderWidth;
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
		position = base + [0 (ith_strip - 0.5)*roadSpacing] + 0.2*(2*rand(randomStream) - 1)*normal;
		if rand(randomStream) < 0.8
			items(end+1,:) = [position, 0.6 + 0.4*rand(randomStream), pi/2*rand(randomStream), 1, ith_strip]; %#ok<AGROW>
		else
			items(end+1,:) = [position, 0.3 + 0.3*rand(randomStream), pi/2*rand(randomStream), 2, ith_strip]; %#ok<AGROW>
		end
	end
end
sceneData.Items = items;
sceneData.Stations = stations;
% The road's grade (D167): rows [station start, station end, grade in rad]
sceneData.GradeProfile = zeros(0, 3);
if isfield(roadInfo, 'GradeProfile')
	sceneData.GradeProfile = roadInfo.GradeProfile;
end
% Snow on the ground beside the ice (D163): white semi-transparent blobs,
% 1 to 4 m across, between and beside the roads along the ice zone
snow = zeros(0, 3);   % [X Y radius]
if isfield(roadInfo, 'Zones') && ~isempty(roadInfo.Zones)
	iceZone = roadInfo.Zones(strcmp({roadInfo.Zones.Name}, 'ice'));
	for thisStation = (iceZone.StationStart - 10):1.5:min(iceZone.StationEnd + 10, stations(end))
		base = interp1(stations, roadPath, thisStation);
		normal = interp1(stations, sceneData.Normals, thisStation);
		for ith_blob = 1:2*numRoads
			side = (rand(randomStream)*(numRoads + 1) - 1)*roadSpacing;
			snow(end+1,:) = [base + [0 side] + 1.5*(2*rand(randomStream) - 1)*normal, 0.5 + 1.5*rand(randomStream)]; %#ok<AGROW>
		end
	end
end
sceneData.Snow = snow;
end % Ends fcn_INTERNAL_scenery
