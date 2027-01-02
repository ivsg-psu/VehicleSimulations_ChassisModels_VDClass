%% script_demo_VD_lowFrictionPatch
% Demo: a car driving over road friction that changes from place to place:
% an ice patch across the road, a slippery patch in one lane, and a
% split-mu road (one side slippery). The road is set up by name with
% fcn_VD_fillStandardRoadSurface, and the vehicle models look up the
% friction under each wheel every step (option RoadSurface, W048).
%
%   1. The roads     the standard roads, by name
%   2. Ice patch     straight braking that crosses an ice patch, st5dof and
%                    dt7dof: the wheels lock on the patch and the stop is
%                    longer
%   3. Lane patch    a closed-loop lane change that starts on a slippery
%                    patch in the right lane, with and without braking
%   4. Split mu      straight braking with the left wheels on ice: with no
%                    steering the car turns toward the grippy side; a
%                    driver (steering controller) holding the lane fights it
%
% What each step shows, and why it is built that way:
% Documents/Documentation_VDClass_DemoLowFrictionPatch.md
%
% Friction patches are boxes in station-transverse coordinates along the
% road's centerline (README C9: t positive to the left of the centerline,
% the double yellow; a car in its own lane has negative t). On the
% standard roads a car at Y = 0 heading +X is centered in the right lane.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_lowFrictionPatch
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_VD_lowFrictionPatch
%
% It loads its stored runs (see The work, below), then shows them as panels
% in one figure, played by fcn_VD_demoPanels: the text at the top narrates
% each panel, and the buttons along the bottom go back and forward, pause,
% and change speed. It ends when the reader presses Close (or q, or
% Escape) or closes the figure.
% Units: speeds in mph or m/s, distances in m, brake torques in N-m, and
% angles in deg; friction (mu) is a ratio, without a unit.
%
% This script was written on 2026_12_05 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lowFrictionPatch
%   % * First write (W048; D067 to D070)
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lowFrictionPatch
%   % * One story figure instead of seven (W050, L010): a story strip on
%   %   top, one panel per step, ending on split mu. Step 1 no longer draws
%   %   each road in its own figure (the "Make it yours" notes say how).
%   %   Same calculations and printed tables as before.
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lowFrictionPatch
%   % * States read by name (laneRun.Y, openRun.Phi), not by column
%   %   number (W006)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first (one line says so, about 10 s), then played as panels
%   % by fcn_VD_demoPanels (goal, the three patched roads drawn as maps,
%   % one panel per step, summary); each panel redraws the scene from
%   % scratch, so the reader can step back and forward; demoStartPanel
%   % opens it at a chosen panel. The story strip and demoPauseSeconds are
%   % gone; the narration wraps (D158). The printed tables are now in the
%   % panels' narration and step lines, so the demo prints only its
%   % "computing" line.

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - No "Press the x button" closing line: the navigation is plain
%   % enough without it (Sean, D187, Q222 A, as MF26 for demo 2)

% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - dt7dof's wheels in README C5's order FL RL RR FR (W018, D223): the
%   rear-left friction on the ice patch is column 2 of FrictionAtWheels
%   (was column 3), and the wheel-speed lists follow the new order

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The slow part is computed once and kept in
%   % Data/demoData_lowFrictionPatch.mat, so the demo opens at once (Sean, 2026-12-23
%   % 5:27 AM); a changed setting or vehicle computes it again
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lowFrictionPatch
%   % * Comments name the shared wheel and brush-tire functions (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lowFrictionPatch
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts
%   %   with its number, a unit on every number, and the summary names the
%   %   panels

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - A step with the friction estimator (fcn_VD_tireBrushFrictionFromMoment)
%   crossing a patch: estimated vs true mu (Q067 D, not chosen yet).


%% Settings for this demo (EDIT HERE)
secondsPerStep = 4;                            % how long each step shows while playing
% Step 2: speed, brake torque (N-m, all four wheels), where the ice patch is
speedStart = 55*0.44704;                       % m/s
patchBrakeTorque = 2500;                       % N-m
patchStartAhead = 30;                          % m ahead of the car
patchLength = 20;                              % m
% Step 3: the patch friction and place, the brake torques (N-m)
lanePatchFriction = 0.3;
lanePatchStation = 90;                         % station 90 m = X 40 m
lanePatchLength = 35;                          % m
laneBrakeTorques = [0 2500];
% Step 4: speed, brake torque, the friction of the ice side
splitSpeed = 20;                               % m/s
splitBrakeTorque = 2000;                       % N-m, all four wheels
splitIceFriction = 0.1;

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_fillStandardRoadSurface','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: driving over low-friction patches', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
% 1. The roads: where is the friction low? Each standard road is one
% call, by name; any number in it can be changed by Name=Value (see
% fcn_VD_fillStandardRoadSurface). The name may be written in any common
% spelling: 'splitMu', 'split mu', 'Split-mu'.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
allRoads = fcn_VD_fillStandardRoadSurface('list');

% The slow part is done once and kept in Data/demoData_lowFrictionPatch.mat, so the
% demo opens at once (fcn_VD_demoStoredResults). It is done again when a
% setting or the vehicle changes, or after typing demoRecompute = true
% before running this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_lowFrictionPatch.mat');
resultSettings = struct('speedStart', speedStart, 'patchBrakeTorque', patchBrakeTorque, 'patchStartAhead', patchStartAhead, ...
	'patchLength', patchLength, 'lanePatchFriction', lanePatchFriction, 'lanePatchStation', lanePatchStation, ...
	'lanePatchLength', lanePatchLength, 'laneBrakeTorques', laneBrakeTorques, 'splitSpeed', splitSpeed, ...
	'splitBrakeTorque', splitBrakeTorque, 'splitIceFriction', splitIceFriction, 'vehicleParameters', vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 10 s");
roadDry = storedResults.roadDry;
roadIce = storedResults.roadIce;
roadLanePatch = storedResults.roadLanePatch;
roadSplit = storedResults.roadSplit;
modelNames = storedResults.modelNames;
stopDistances = storedResults.stopDistances;
lockedTexts = storedResults.lockedTexts;
brakeRuns = storedResults.brakeRuns;
iceFriction = storedResults.iceFriction;
lanePath = storedResults.lanePath;
laneEndsB = storedResults.laneEndsB;
laneFarthestB = storedResults.laneFarthestB;
laneLockedB = storedResults.laneLockedB;
laneRunsB = storedResults.laneRunsB;
openRun = storedResults.openRun;
heldRun = storedResults.heldRun;
openResults = storedResults.openResults;
heldResults = storedResults.heldResults;
mostSteeringDeg = storedResults.mostSteeringDeg;

% What the drawing function needs, in one structure
sceneData.RoadIce = roadIce;
sceneData.RoadLanePatch = roadLanePatch;
sceneData.RoadSplit = roadSplit;
sceneData.BrakeRuns = brakeRuns;
sceneData.ModelNames = modelNames;
sceneData.RoadNamesA = {roadDry.Name, roadIce.Name};
sceneData.IceFriction = iceFriction;
sceneData.PatchStartAhead = patchStartAhead;
sceneData.PatchLength = patchLength;
sceneData.LanePath = lanePath;
sceneData.LaneRunsB = laneRunsB;
sceneData.RoadNamesB = {roadDry.Name, roadLanePatch.Name};
sceneData.LaneBrakeTorques = laneBrakeTorques;
sceneData.OpenXYPhi = [openRun.X openRun.Y openRun.Phi];
sceneData.HeldXY = [heldRun.X heldRun.Y];

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
splitLine = sprintf(['Panel 5: split mu, braking %.0f N-m from %.0f m/s, left wheels on mu %.2f: with no steering the car ' ...
	'turns %.0f deg right (%s). A driver holding the lane needs at most %.1f deg of steering and stays within %.2f m (%s).'], ...
	splitBrakeTorque, splitSpeed, splitIceFriction, abs(openRun.Phi(end))*180/pi, openResults.EndReason, ...
	mostSteeringDeg, max(abs(heldRun.Y)), heldResults.EndReason);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): what happens when the friction changes from place to place under the car? Ice patches, a slippery lane, split friction: the models look up the friction under each wheel at every step.'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: roads by name: road = fcn_VD_fillStandardRoadSurface(name), names: %s. Give it to a model ' ...
	'(RoadSurface=road): the friction under each wheel is looked up every step. The three patched roads of this demo, ' ...
	'shaded by friction (ice almost white):'], strjoin(allRoads, ', '))}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: braking %.0f N-m from %.0f mph: dry road, stopped in %.1f m; ice from %.0f m to %.0f m ahead: ' ...
	'the wheels lock (%s m) and the stop takes %.1f m (st5dof and dt7dof: %.1f m and %.1f m).'], patchBrakeTorque, ...
	speedStart/0.44704, stopDistances(1,1), patchStartAhead, patchStartAhead + patchLength, strrep(lockedTexts{2,2}, ' to ', ' m to '), ...
	stopDistances(2,2), stopDistances(1,2), stopDistances(2,2)); ...
	'Right: dt7dof''s front left wheel reaches the ice first, the rear left wheel about a wheelbase later.'}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: lane change over a mu %.2f patch in the right lane (dt7dof, closed loop): no brake, ' ...
	'farthest off the lane %.2f m (dry %.2f m); braking %.0f N-m on the patch: %.2f m off, ends at Y = %.2f m%s.'], ...
	lanePatchFriction, laneFarthestB(2,1), laneFarthestB(1,1), laneBrakeTorques(2), laneFarthestB(2,2), ...
	laneEndsB(2,2), repmat(', wheels lock', 1, laneLockedB(2,2)))}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({splitLine}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6 (summary): friction is a property of the road, place by place, not of the vehicle (panel 2): the same braking that is safe on one stretch locks the wheels on the next (panel 3).'; ...
	sprintf('Notice: on split friction a driver needs only %.1f deg of steering to stop straight, if they steer (panel 5).', mostSteeringDeg)}, ...
	1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_lowFrictionPatch', StartPanel=startPanel);

%% Make it yours
% * Change the EDIT HERE values: speeds, torques, patch places and frictions.
% * Draw any standard road on its own figure:
%   fcn_VD_fillStandardRoadSurface('icePatch', FigNum=2).
% * Any standard road takes Name=Value changes, for example
%   fcn_VD_fillStandardRoadSurface('gravelShoulder', ShoulderFriction=0.4, FigNum=2).
% * Build your own road: a structure with Friction.Type 'stRegions' and
%   one box per row [sStart sEnd tLow tHigh mu] (fcn_VD_roadSurface). Where
%   boxes overlap, the lowest mu wins.
% * Give the road a curved ReferencePath: the boxes follow the curve.
% * Step 3: move the patch into the left lane (tLow -LaneWidth, tHigh 0),
%   where the lane change ends: is that harder or easier?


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
% Steps 2 to 4: every run of this demo
speedStart = settings.speedStart;
patchBrakeTorque = settings.patchBrakeTorque;
patchStartAhead = settings.patchStartAhead;
patchLength = settings.patchLength;
lanePatchFriction = settings.lanePatchFriction;
lanePatchStation = settings.lanePatchStation;
lanePatchLength = settings.lanePatchLength;
laneBrakeTorques = settings.laneBrakeTorques;
splitSpeed = settings.splitSpeed;
splitBrakeTorque = settings.splitBrakeTorque;
splitIceFriction = settings.splitIceFriction;
vehicleParameters = settings.vehicleParameters;

% 2. Ice patch: braking that crosses it. Firm braking from 55 mph,
% starting at once, below the brake torque that locks the wheels on a dry
% road. An ice patch lies across the whole road, 20 m long, starting 30 m
% ahead. On the patch the same brake torque is far more than the tires
% can carry: the wheels lock, and the car slows only as fast as ice
% allows. Off the patch the wheels spin up again and grip.
roadDry = fcn_VD_fillStandardRoadSurface('dry');
roadIce = fcn_VD_fillStandardRoadSurface('icePatch', PatchStart=50 + patchStartAhead, PatchLength=patchLength);
brakeInputs = [0 0 -patchBrakeTorque; 30 0 -patchBrakeTorque];
roadCasesA = {roadDry, roadIce};
modelNames = {'st5dof', 'dt7dof'};
stopDistances = nan(2, 2);       % (model, road), m
lockedTexts = cell(2, 2);        % where the wheels were locked
brakeRuns = cell(2, 2);          % (model, road): [X U]
for ith_model = 1:2
	for ith_road = 1:2
		if ith_model==1
			[states, ~, ~, results] = fcn_VD_st5dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
				RoadSurface=roadCasesA{ith_road}, FigNum=-1);
			brakeRun = fcn_VD_statesToStruct(states, 'st5dof', FigNum=-1);   % the states by name
			wheelSpeeds = [brakeRun.omegaFront brakeRun.omegaRear];
		else
			[states, ~, ~, results] = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
				RoadSurface=roadCasesA{ith_road}, FigNum=-1);
			brakeRun = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
			wheelSpeeds = [brakeRun.omegaFL brakeRun.omegaRL brakeRun.omegaRR brakeRun.omegaFR];
		end
		flagLocked = any(wheelSpeeds==0, 2);
		lockedText = 'none';
		if any(flagLocked)
			lockedText = sprintf('%.1f to %.1f', min(brakeRun.X(flagLocked)), max(brakeRun.X(flagLocked)));
		end
		stopDistances(ith_model, ith_road) = results.StopDistance;
		lockedTexts{ith_model, ith_road} = lockedText;
		brakeRuns{ith_model, ith_road} = [brakeRun.X brakeRun.U];
		if ith_model==2 && ith_road==2
			% dt7dof on the ice: the friction under its left wheels, and
			% whether any wheel is locked (README C5's order FL RL RR FR:
			% columns 1 and 2 are the left wheels)
			iceFriction = [brakeRun.X results.FrictionAtWheels(:,1) results.FrictionAtWheels(:,2) double(flagLocked)];
		end
	end
end

% 3. Lane patch: a lane change that starts on a slippery patch. The
% driver (steering controller 'stateFeedback', the same as in
% script_demo_VD_brakeAndSwerve step 5) changes from the right lane to the
% left lane over 50 m, from X = 50 m to X = 100 m. A wet, slippery patch
% covers the right lane from X = 40 to 75 m, where the steering for the
% lane change is needed most. Only the right lane is slippery: as the car
% moves left, its left wheels leave the patch first.
laneController = struct('Type', 'stateFeedback', 'Parameters', struct( ...
	'LookAheadDistance', 5, 'ProportionalGain', 0.05, 'HeadingGain', 0.5, 'MaxSteeringAngle', 30*pi/180));
[lanePath, lanePathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=50, FigNum=-1);
laneController.ReferencePath = lanePath;
roadLanePatch = fcn_VD_fillStandardRoadSurface('lanePatch', LowFriction=lanePatchFriction, ...
	PatchStart=lanePatchStation, PatchLength=lanePatchLength, LaneWidth=lanePathInfo.LaneWidth);
roadCasesB = {roadDry, roadLanePatch};
laneTimes = (0:0.01:8)';
brakeStartTime = 50/speedStart;                % the brake comes on where the lane change starts
laneEndsB = nan(2, numel(laneBrakeTorques));      % (road, brake): Y at the end, m
laneFarthestB = nan(2, numel(laneBrakeTorques));  % farthest from the lane, m
laneLockedB = false(2, numel(laneBrakeTorques));
laneRunsB = cell(2, numel(laneBrakeTorques));     % [X Y]
for ith_road = 1:2
	for ith_brake = 1:numel(laneBrakeTorques)
		brakeOn = -laneBrakeTorques(ith_brake)*(laneTimes >= brakeStartTime);
		laneStates = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, laneTimes([1 end])', ...
			[laneTimes zeros(size(laneTimes)) brakeOn], vehicleParameters, RoadSurface=roadCasesB{ith_road}, ...
			SteeringController=laneController, FigNum=-1);
		laneRun = fcn_VD_statesToStruct(laneStates, 'dt7dof', FigNum=-1);   % the states by name
		cgOffsets = nan(size(laneStates,1),1);
		for ith_row = 1:size(laneStates,1)
			cgOffsets(ith_row) = fcn_VD_pathLateralOffset([laneRun.X(ith_row) laneRun.Y(ith_row)], lanePath, FigNum=-1);
		end
		laneEndsB(ith_road, ith_brake) = laneRun.Y(end);
		laneFarthestB(ith_road, ith_brake) = max(abs(cgOffsets));
		laneLockedB(ith_road, ith_brake) = any([laneRun.omegaFL laneRun.omegaRL laneRun.omegaRR laneRun.omegaFR]==0, 'all');
		laneRunsB{ith_road, ith_brake} = [laneRun.X laneRun.Y];
	end
end

% 4. Split mu: the left wheels on ice. Straight braking from 20 m/s, the
% car centered on the line between ice (left) and dry road (right). The
% right tires pull back harder, so the car turns right by itself. With
% the road's friction looked up from where each wheel IS, a wheel that
% crosses the line gets the other side's friction; fixed per-wheel
% friction (script_demo_VD_brakeAndSwerve step 4) cannot do that. Then a
% driver holds the lane: the same steering controller follows a straight
% path along the car's lane and steers against the turn. At this brake
% torque a few degrees of steering are enough to stop straight; at 3000
% N-m even full steering (30 deg) cannot save it (a sweep of 1000 to 3000
% N-m at 20 and 25 m/s: Documents/Documentation_VDClass_DemoLowFrictionPatch.md).
roadSplit = fcn_VD_fillStandardRoadSurface('split mu', LowFriction=splitIceFriction);
splitInputs = [0 0 -splitBrakeTorque; 10 0 -splitBrakeTorque];
straightLane = [-50 0; 500 0];
holdLaneController = laneController;
holdLaneController.ReferencePath = straightLane;
[openStates, ~, ~, openResults] = fcn_VD_dt7dofRK4([splitSpeed 0 0 0 0 0], 0.01, [0 10], splitInputs, vehicleParameters, ...
	RoadSurface=roadSplit, FigNum=-1);
[heldStates, ~, heldInputs, heldResults] = fcn_VD_dt7dofRK4([splitSpeed 0 0 0 0 0], 0.01, [0 10], splitInputs, vehicleParameters, ...
	RoadSurface=roadSplit, SteeringController=holdLaneController, FigNum=-1);
openRun = fcn_VD_statesToStruct(openStates, 'dt7dof', FigNum=-1);   % the states by name
heldRun = fcn_VD_statesToStruct(heldStates, 'dt7dof', FigNum=-1);
mostSteeringDeg = max(abs(heldInputs(:,1)))*180/pi;
openResults = struct('EndReason', openResults.EndReason);   % all the panels need of them
heldResults = struct('EndReason', heldResults.EndReason);

% What the panels need
results = struct;
results.roadDry = roadDry;
results.roadIce = roadIce;
results.roadLanePatch = roadLanePatch;
results.roadSplit = roadSplit;
results.modelNames = modelNames;
results.stopDistances = stopDistances;
results.lockedTexts = lockedTexts;
results.brakeRuns = brakeRuns;
results.iceFriction = iceFriction;
results.lanePath = lanePath;
results.laneEndsB = laneEndsB;
results.laneFarthestB = laneFarthestB;
results.laneLockedB = laneLockedB;
results.laneRunsB = laneRunsB;
results.openRun = openRun;
results.heldRun = heldRun;
results.openResults = openResults;
results.heldResults = heldResults;
results.mostSteeringDeg = mostSteeringDeg;
end % Ends fcn_INTERNAL_computeResults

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
% Draws one stage into tiles that take the place of demoAxes (each step of
% this demo has its own plots): 1 the goal (the four steps, as a list), 2
% the three patched roads as maps, 3 braking across the ice patch (speed,
% and the friction under dt7dof's left wheels), 4 the lane change over the
% lane patch, 5 split mu. Legends sit to the right of each map, outside
% the road (W093).
stepLines = {};
switch stage
	case 1
		textAxes = fcn_INTERNAL_makeTiles(demoAxes, [0 0 1 1]);
		fcn_INTERNAL_textOnly(textAxes);
		stepNames = {'Panel 2, the roads: the standard roads, by name', ...
			'Panel 3, ice patch: straight braking across it, st5dof and dt7dof', ...
			'Panel 4, lane patch: a lane change that starts on a slippery patch', ...
			'Panel 5, split mu: braking with the left wheels on ice, with and without a driver'};
		text(textAxes, 0.05, 0.85, stepNames, 'VerticalAlignment', 'top', 'FontSize', 12);

	case 2
		% The three patched roads, one map each, legend to the right
		mapAxes = fcn_INTERNAL_makeTiles(demoAxes, [0 0.74 0.72 0.24; 0 0.39 0.72 0.24; 0 0.04 0.72 0.24]);
		roadList = {sceneData.RoadIce, sceneData.RoadLanePatch, sceneData.RoadSplit};
		for ith_road = 1:3
			fcn_INTERNAL_drawFrictionBoxes(mapAxes(ith_road), roadList{ith_road});
			xlim(mapAxes(ith_road), [0 160]); ylim(mapAxes(ith_road), [-6 8]);
			title(mapAxes(ith_road), sprintf('''%s''', roadList{ith_road}.Name), 'Interpreter', 'none', 'FontSize', 9);
			ylabel(mapAxes(ith_road), 'Y [m]');
			fcn_INTERNAL_legendRight(mapAxes(ith_road), 7, 'w');
			set(mapAxes(ith_road), 'Layer', 'top');
		end
		xlabel(mapAxes(3), 'X [m]');

	case 3
		% Speed while braking (left), friction under dt7dof's left wheels (right)
		tileAxes = fcn_INTERNAL_makeTiles(demoAxes, [0 0 0.46 1; 0.56 0 0.44 1]);
		speedAxes = tileAxes(1);
		frictionAxes = tileAxes(2);
		% One hue per road; st5dof light and wide, dt7dof dark and thin on top
		runColors = {[0.60 0.75 1.00], [1.00 0.65 0.65]; [0 0 0.75], [0.70 0 0]};
		runWidths = [4.5 1.5];
		patchStart = sceneData.PatchStartAhead;
		patchEnd = patchStart + sceneData.PatchLength;
		xregion(speedAxes, patchStart, patchEnd, 'FaceColor', [0.6 0.8 1], 'DisplayName', 'ice patch');
		for ith_model = 1:2
			for ith_road = 1:2
				runXU = sceneData.BrakeRuns{ith_model, ith_road};
				plot(speedAxes, runXU(:,1), runXU(:,2), '-', 'Color', runColors{ith_model, ith_road}, 'LineWidth', runWidths(ith_model), ...
					'DisplayName', sprintf('%s, %s', sceneData.ModelNames{ith_model}, sceneData.RoadNamesA{ith_road}));
			end
		end
		xlabel(speedAxes, 'X of the CG [m]'); ylabel(speedAxes, 'Speed U [m/s]');
		title(speedAxes, 'Braking across an ice patch', 'FontSize', 9);
		% Upper right is empty: by then every run is slower
		legend(speedAxes, 'Location', 'northeast', 'FontSize', 7);
		iceFriction = sceneData.IceFriction;
		xregion(frictionAxes, patchStart, patchEnd, 'FaceColor', [0.6 0.8 1], 'HandleVisibility', 'off');
		plot(frictionAxes, iceFriction(:,1), iceFriction(:,2), 'r-', 'LineWidth', 4, 'DisplayName', '\mu, front left wheel');
		plot(frictionAxes, iceFriction(:,1), iceFriction(:,3), '-', 'Color', [0.10 0.55 0.25], 'LineWidth', 2, 'DisplayName', '\mu, rear left wheel');
		plot(frictionAxes, iceFriction(:,1), iceFriction(:,4), 'k-', 'LineWidth', 1, 'DisplayName', 'a wheel locked (1 = yes)');
		xlabel(frictionAxes, 'X of the CG [m]'); ylabel(frictionAxes, 'Friction \mu, or locked');
		title(frictionAxes, 'dt7dof on the ice', 'FontSize', 9);
		ylim(frictionAxes, [-0.05 1.45]);
		% (the top band is kept free for the legend)
		legend(frictionAxes, 'Location', 'north', 'FontSize', 7);
		xlim(speedAxes, [0 max(iceFriction(:,1))]);
		xlim(frictionAxes, [0 max(iceFriction(:,1))]);

	case 4
		laneAxes = fcn_INTERNAL_makeTiles(demoAxes, [0 0 0.70 1]);
		fcn_INTERNAL_drawFrictionBoxes(laneAxes, sceneData.RoadLanePatch);
		lanePath = sceneData.LanePath;
		plot(laneAxes, lanePath(:,1), lanePath(:,2), 'w-', 'LineWidth', 5, 'DisplayName', 'lane to follow');
		caseColors = {'b', [0.85 0.5 0]; 'r', [0.5 0 0.5]};
		for ith_road = 1:2
			for ith_brake = 1:numel(sceneData.LaneBrakeTorques)
				runXY = sceneData.LaneRunsB{ith_road, ith_brake};
				plot(laneAxes, runXY(:,1), runXY(:,2), '-', 'Color', caseColors{ith_road, ith_brake}, 'LineWidth', 1.5, ...
					'DisplayName', sprintf('%s road, brake %.0f N-m', sceneData.RoadNamesB{ith_road}, sceneData.LaneBrakeTorques(ith_brake)));
			end
		end
		xlim(laneAxes, [0 160]);
		ylim(laneAxes, [-4 8]);
		xlabel(laneAxes, 'X [m]'); ylabel(laneAxes, 'Y [m]');
		% Grey legend box, so the white lane line shows in it; grid over the road
		fcn_INTERNAL_legendRight(laneAxes, 8, [0.8 0.8 0.8]);
		set(laneAxes, 'Layer', 'top');

	otherwise
		% Drawn true to scale (the heading ticks show real angles), so the
		% map is a long strip: it takes the full width, legend underneath
		splitAxes = fcn_INTERNAL_makeTiles(demoAxes, [0 0.2 1 0.8]);
		fcn_INTERNAL_drawFrictionBoxes(splitAxes, sceneData.RoadSplit);
		openXYPhi = sceneData.OpenXYPhi;
		heldXY = sceneData.HeldXY;
		plot(splitAxes, openXYPhi(:,1), openXYPhi(:,2), 'r-', 'LineWidth', 2, 'DisplayName', 'no steering');
		plot(splitAxes, heldXY(:,1), heldXY(:,2), 'b-', 'LineWidth', 2, 'DisplayName', 'driver holds the lane');
		% The car's heading every half second, as a short line from the CG
		for ith_row = 1:50:size(openXYPhi,1)
			plot(splitAxes, openXYPhi(ith_row,1) + [0 3*cos(openXYPhi(ith_row,3))], ...
				openXYPhi(ith_row,2) + [0 3*sin(openXYPhi(ith_row,3))], 'r-', 'LineWidth', 1, 'HandleVisibility', 'off');
		end
		axis(splitAxes, 'equal');
		xlim(splitAxes, [-5 max([openXYPhi(:,1); heldXY(:,1)]) + 5]);
		ylim(splitAxes, [-8 6]);
		xlabel(splitAxes, 'X [m]'); ylabel(splitAxes, 'Y [m]');
		title(splitAxes, 'Split mu (red ticks: the heading every 0.5 s)', 'FontSize', 9);
		legend(splitAxes, 'Location', 'southoutside', 'Orientation', 'horizontal', 'NumColumns', 4, 'FontSize', 8);
		set(splitAxes, 'Layer', 'top');   % grid over the road
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makeTiles
function tileAxes = fcn_INTERNAL_makeTiles(demoAxes, tileRects)
% Tiles in the place of the navigator's axes, one per row of tileRects,
% [left bottom width height] as fractions of the navigator's plot box.
% The space right of a tile is left for its legend. The navigator deletes
% every axes tagged 'demoPanels_tile' before the next step, and shows its
% own axes again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
numTiles = size(tileRects, 1);
tileAxes = gobjects(numTiles, 1);
for ith_tile = 1:numTiles
	thisRect = tileRects(ith_tile,:);
	tileAxes(ith_tile) = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
		'PositionConstraint', 'innerposition', 'InnerPosition', ...
		[plotBox(1)+thisRect(1)*plotBox(3) plotBox(2)+thisRect(2)*plotBox(4) thisRect(3)*plotBox(3) thisRect(4)*plotBox(4)]);
	hold(tileAxes(ith_tile), 'on');
	grid(tileAxes(ith_tile), 'on');
end
end % Ends fcn_INTERNAL_makeTiles

%% fcn_INTERNAL_legendRight
function fcn_INTERNAL_legendRight(mapAxes, fontSize, boxColor)
% Puts the map's legend just right of its plot box, top aligned, without
% shrinking the plot (a legend placed 'eastoutside' makes MATLAB shrink the
% axes to fit it; Location 'none' does not)
legendHandle = legend(mapAxes, 'Location', 'none', 'FontSize', fontSize, 'Color', boxColor);
set(legendHandle, 'Units', 'normalized');
set(mapAxes, 'Units', 'normalized');
plotBox = get(mapAxes, 'InnerPosition');
legendBox = get(legendHandle, 'Position');
set(legendHandle, 'Position', [plotBox(1)+plotBox(3)+0.015, plotBox(2)+plotBox(4)-legendBox(4), legendBox(3), legendBox(4)]);
end % Ends fcn_INTERNAL_legendRight

%% fcn_INTERNAL_textOnly
function fcn_INTERNAL_textOnly(textAxes)
% Makes the axes a blank page for text, from 0 to 1 both ways: no ticks,
% no box, no background. The axes stay visible (not axis off), so a
% picture made from the figure's visible axes keeps the text.
xlim(textAxes, [0 1]); ylim(textAxes, [0 1]);
set(textAxes, 'XTick', [], 'YTick', [], 'XColor', 'none', 'YColor', 'none', 'Color', 'none', 'Box', 'off');
grid(textAxes, 'off');
end % Ends fcn_INTERNAL_textOnly

%% fcn_INTERNAL_drawFrictionBoxes
function fcn_INTERNAL_drawFrictionBoxes(axesHandle, roadSurface)
% Shades each friction box of a road on an X-Y plot, following the road;
% edges at -Inf/Inf are drawn at the road's ends or 3 lanes out
referencePath = roadSurface.ReferencePath;
pathLength = sum(sqrt(sum(diff(referencePath).^2, 2)));
% The road itself first (the default friction, in no box), then the boxes,
% so a white page is never mistaken for ice
regions = [-Inf Inf -Inf Inf roadSurface.Friction.DefaultValue; roadSurface.Friction.Regions];
% Each box in its friction's color: ice almost white, wet blue-grey, dry grey
[~, boxColors] = fcn_VD_roadFrictionColormap(FrictionValues=regions(:,5), FigNum=-1);
for ith_box = 1:size(regions,1)
	box = regions(ith_box,:);
	box(1:2) = min(max(box(1:2), 0), pathLength);
	box(3:4) = min(max(box(3:4), -12), 12);
	stations = linspace(box(1), box(2), 50)';
	outlineSt = [stations box(3)*ones(50,1); flipud(stations) box(4)*ones(50,1)];
	outlineXY = real(fcn_Path_convertSt2XY(referencePath, outlineSt, [], -1));
	fill(axesHandle, outlineXY(:,1), outlineXY(:,2), boxColors(ith_box,:), 'FaceAlpha', 1, 'EdgeColor', [0.5 0.5 0.5], ...
		'DisplayName', sprintf('\\mu = %.2f%s', box(5), repmat(' (the road)', 1, ith_box==1)));
end
end % Ends fcn_INTERNAL_drawFrictionBoxes
