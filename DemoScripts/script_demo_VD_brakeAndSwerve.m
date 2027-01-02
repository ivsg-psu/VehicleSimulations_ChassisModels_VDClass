%% script_demo_VD_brakeAndSwerve
% Demo: braking, swerving, and both at once, with the vehicle models that
% let the speed change: st5dof (single track, brush tires) and dt7dof
% (double track, brush tires). The st2dof model, which holds the speed
% constant, is the reference for small steering.
%
%   1. Parameters   where the brush-tire numbers come from
%   2. Braking      stopping distance vs brake torque, both models and the
%                   textbook U^2/(2 mu g)
%   3. Swerving     one sine of steering, open loop, at three sizes: the
%                   linear st2dof model against the brush-tire models,
%                   which saturate (not a lane change: see the step)
%   4. Split mu     braking with the left wheels on dry road and the right
%                   on ice (only the double-track model can show this)
%   5. Both         a closed-loop lane change with and without hard
%                   braking, dry and wet: braking uses up the grip that
%                   steering needs, and locked wheels cannot steer
%
% What each step shows, and why it is built that way:
% Documents/Documentation_VDClass_DemoBrakeAndSwerve.md
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_brakeAndSwerve
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 6; script_demo_VD_brakeAndSwerve
%
% It loads its stored runs (see The work, below), then shows them as
% panels in one figure, played by
% fcn_VD_demoPanels: the text at the top narrates each panel, and the
% buttons along the bottom go back and forward, pause, and change speed.
% It ends when the reader presses Close (or q, or Escape) or closes the
% figure.
% Units: speeds in mph or m/s, distances in m, brake torques in N-m (the plot
% in kN-m), and angles in rad and deg.
%
% This script was written on 2026_12_04 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_brakeAndSwerve
%   % * First write (W036, D047): the st5dof and dt7dof wrappers
%   %   (fcn_VD_st5dofRK4, fcn_VD_dt7dofRK4) on braking and swerving.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_brakeAndSwerve
%   % * Step 3 relabeled: one sine of steering, open loop, not a lane
%   %   change (Sean 21:23: its "lane changes" ended 1.7, 5 and 10 m over).
%   % * Step 4 made closed loop (W045, D063 <- Q063 A): a steering
%   %   controller follows a one-lane change while braking.
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_brakeAndSwerve
%   % * One story figure instead of four (W050, L010): a story strip on
%   %   top, one panel per step, ending on the lane change while braking.
%   %   Split mu now comes before it (old step 5 is step 4). Same
%   %   calculations and printed tables as before.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_brakeAndSwerve
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_brakeAndSwerve
%   % * States read by name (laneRun.Y, splitRun.Phi), not by column
%   %   number (W006): Y is column 4, 7 or 9 depending on the model
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first (one line says so, about 10 s), then played as panels
%   % by fcn_VD_demoPanels (goal, one per step, the lane change dry then
%   % wet, summary); each panel redraws the scene from scratch, so the
%   % reader can step back and forward; demoStartPanel opens it at a
%   % chosen panel. The story strip and demoPauseSeconds are gone; the
%   % narration wraps (D158). The printed tables of steps 1 to 5 are now
%   % in the panels (a table drawn in the figure, or labels on the
%   % plots), so the demo prints only its "computing" line; the road
%   % friction table (fcn_VD_roadFrictionCoefficient('list')) is no longer
%   % printed.

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - dt7dof's wheels in README C5's order FL RL RR FR (W018, D223): the
%   split-mu friction is [dry; dry; ice; ice] (left wheels dry, as
%   before), the front / rear parameter rows read wheels [1 2], and the
%   wheel names and the 6-column input comment follow the new order

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The slow part is computed once and kept in
%   % Data/demoData_brakeAndSwerve.mat, so the demo opens at once (Sean, 2026-12-23
%   % 5:27 AM); a changed setting or vehicle computes it again

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, and the summary names the panels

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
secondsPerStep = 4;                            % how long each step shows while playing
% Step 2: the speed and the brake torques (N-m, all four wheels)
speedStart = 55*0.44704;                       % m/s
brakeTorques = [1000 1500 2000 2500 3000 4000 6000];
% Step 3: the steering sizes (degrees at the road wheel) and period
steeringSizesDeg = [0.5 1.5 3];
steeringPeriod = 3;                            % s
laneWidth = 12*0.3048;                         % one lane, 12 ft, in m
% Step 4: the brake torque for split mu
splitBrakeTorque = 4000;                       % N-m, all four wheels
% Step 5: the lane change, the controller, the brake torques
laneChangeLength = 50;                         % m, from X = 50 m to X = 100 m
laneController = struct('Type', 'stateFeedback', 'Parameters', struct( ...
	'LookAheadDistance', 5, 'ProportionalGain', 0.05, 'HeadingGain', 0.5, 'MaxSteeringAngle', 30*pi/180));
swerveBrakeTorques = [0 2500 6000];

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_dt7dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: braking and swerving with st5dof and dt7dof', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
% 1. Parameters: where the brush-tire numbers come from. The standard
% Prius file has no tire stiffnesses, wheel inertia or rolling radius in
% the form the brush model needs, so fcn_VD_brushModelParameters works
% them out from the tire size on the sidewall, the tire pressures and the
% axle loads (README, "Vehicle and road parameters", tables B and C).
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
[vehicleSingleTrack, tireGeometry] = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
vehicleDoubleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
% The road is not part of the vehicle: friction comes from its own table
muDry = fcn_VD_roadFrictionCoefficient('dry');
muWet = fcn_VD_roadFrictionCoefficient('wet');
muIce = fcn_VD_roadFrictionCoefficient('ice');

% The slow part is done once and kept in Data/demoData_brakeAndSwerve.mat, so the
% demo opens at once (fcn_VD_demoStoredResults). It is done again when a
% setting or the vehicle changes, or after typing demoRecompute = true
% before running this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_brakeAndSwerve.mat');
resultSettings = struct('speedStart', speedStart, 'brakeTorques', brakeTorques, 'steeringSizesDeg', steeringSizesDeg, ...
	'steeringPeriod', steeringPeriod, 'splitBrakeTorque', splitBrakeTorque, 'laneChangeLength', laneChangeLength, ...
	'laneController', laneController, 'swerveBrakeTorques', swerveBrakeTorques, 'muDry', muDry, 'muWet', muWet, 'muIce', muIce, ...
	'vehicleParameters', vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 15 s");
stoppingSingleTrack = storedResults.stoppingSingleTrack;
stoppingDoubleTrack = storedResults.stoppingDoubleTrack;
peakDeceleration = storedResults.peakDeceleration;
textbookDistance = storedResults.textbookDistance;
levelIndex = storedResults.levelIndex;
swerveEnds = storedResults.swerveEnds;
splitMu = storedResults.splitMu;
splitTimes = storedResults.splitTimes;
splitRun = storedResults.splitRun;
splitResults = storedResults.splitResults;
roadCases = storedResults.roadCases;
lanePath = storedResults.lanePath;
lanePathInfo = storedResults.lanePathInfo;
laneEnds = storedResults.laneEnds;
laneLocked = storedResults.laneLocked;
laneFarthest = storedResults.laneFarthest;
laneStops = storedResults.laneStops;
laneXY = storedResults.laneXY;

% What the drawing function needs, in one structure. Per-wheel values are
% in README C5's order [FL RL RR FR]: [1 2] is one front and one rear wheel
sceneData.ParameterRows = {
	'Tire (sidewall)',                 vehicleParameters.TireSidewallMarkings;
	'Cornering stiffness Ca',          sprintf('%.0f N/rad / %.0f N/rad', vehicleDoubleTrack.Ca([1 2]));
	'Longitudinal stiffness Cx',       sprintf('%.0f N / %.0f N', vehicleDoubleTrack.Cx([1 2]));
	'Contact patch length',            sprintf('%.1f mm / %.1f mm', 1000*tireGeometry.ContactPatchLength);
	'Rolling radius Re',               sprintf('%.4f m / %.4f m', vehicleDoubleTrack.Re([1 2]));
	'Wheel spin inertia Iw',           sprintf('%.3f kg-m^2 / %.3f kg-m^2', vehicleDoubleTrack.Iw([1 2]));
	'CG height',                       sprintf('%.3f m', vehicleSingleTrack.h_cg);
	'Drag factor',                     sprintf('%.3f N/(m/s)^2', vehicleSingleTrack.AeroDragFactor);
	'Rolling resistance',              sprintf('%.4f', vehicleSingleTrack.RollingResistanceCoefficient);
	'Road friction: dry / wet / ice',  sprintf('%.2f / %.2f / %.2f', muDry, muWet, muIce)};
sceneData.BrakeTorques = brakeTorques;
sceneData.StoppingSingleTrack = stoppingSingleTrack;
sceneData.StoppingDoubleTrack = stoppingDoubleTrack;
sceneData.PeakDeceleration = peakDeceleration;
sceneData.TextbookDistance = textbookDistance;
sceneData.SpeedStart = speedStart;
sceneData.SteeringSizesDeg = steeringSizesDeg;
sceneData.SwerveEnds = swerveEnds;
sceneData.LaneWidth = laneWidth;
sceneData.SplitTimes = splitTimes;
sceneData.SplitHeading = splitRun.Phi;   % rad (card #44)
sceneData.SplitEndReason = splitResults.EndReason;
sceneData.LanePath = lanePath;
sceneData.LaneXY = laneXY;
sceneData.LaneLocked = laneLocked;
sceneData.LaneEnds = laneEnds;
sceneData.LaneFarthest = laneFarthest;
sceneData.LaneStops = laneStops;
sceneData.RoadCases = roadCases;
sceneData.SwerveBrakeTorques = swerveBrakeTorques;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
lockText = fcn_INTERNAL_lockText(laneLocked, swerveBrakeTorques, roadCases);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): what do the brush-tire models (st5dof, dt7dof) show that the linear-tire st2dof cannot? Braking, sliding, split friction, and braking and steering competing for the same grip.'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: brush tires from the sidewall (%s) by fcn_VD_brushModelParameters: per wheel, cornering ' ...
	'stiffness %.0f kN/rad front, %.0f kN/rad rear. Roads: dry friction %.2f, wet %.2f (fcn_VD_roadFrictionCoefficient).'], ...
	vehicleParameters.TireSidewallMarkings, vehicleDoubleTrack.Ca([1 2])/1000, muDry, muWet)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: braking from %.0f mph (st5dof; dt7dof the same): %.0f m at %.0f N-m; from %.0f N-m on, ' ...
	'more torque no longer helps: %.0f m, near the textbook locked-wheel U^2/(2 mu g) = %.0f m.'], speedStart/0.44704, ...
	stoppingSingleTrack(1), brakeTorques(1), brakeTorques(levelIndex), stoppingSingleTrack(end), textbookDistance)}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: one sine of steering, open loop (not a lane change): at %.4f rad (%.1f deg) the models end ' ...
	'%.2f m / %.2f m / %.2f m over (st2dof / st5dof / dt7dof); at %.4f rad (%.1f deg) %.1f m / %.1f m / %.1f m. Linear and brush ' ...
	'tires part as the steer grows.'], ...
	steeringSizesDeg(1)*pi/180, steeringSizesDeg(1), swerveEnds(1,:), steeringSizesDeg(end)*pi/180, steeringSizesDeg(end), ...
	swerveEnds(end,:))}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: split mu (dt7dof only: one wheel per side): braking %.0f N-m from 20 m/s, left wheels dry, ' ...
	'right on ice. No steering, yet after %.1f s the car points %.2f rad (%.0f deg) left; ended: %s.'], splitBrakeTorque, ...
	splitTimes(end), splitRun.Phi(end), splitRun.Phi(end)*180/pi, splitResults.EndReason)}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: a driver steers a %.2f m lane change at %.0f mph while braking (dt7dof, closed loop), ' ...
	'brakes on where the lane change starts: %s.'], lanePathInfo.LaneWidth, speedStart/0.44704, ...
	strjoin(compose('%.0f N-m', swerveBrakeTorques), ' / '))}, ...
	numel(roadCases), secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7 (summary): the lane changes end left (panel 6), brake %s: dry %s; wet %s. %s'], ...
	strjoin(compose('%.0f N-m', swerveBrakeTorques), ' / '), strjoin(compose('%.2f m', laneEnds(1,:)), ' / '), ...
	strjoin(compose('%.2f m', laneEnds(2,:)), ' / '), lockText); ...
	'Notice: braking uses the grip steering needs (panel 6); a locked wheel cannot steer at all.'}, ...
	1, secondsPerStep, drawStage(7))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_brakeAndSwerve', StartPanel=startPanel);

%% Make it yours
% * Change the EDIT HERE values: speeds, torques, steering sizes, roads.
% * Pass your own brush parameters: change a choice in
%   fcn_VD_brushModelParameters (for example TirePressureFront=45*6894.76,
%   or WheelMass) and give the resulting structure to the RK4 functions.
% * Give each wheel its own torque: inputsVsTime with 6 columns
%   [t steer torqueFL torqueRL torqueRR torqueFR] for fcn_VD_dt7dofRK4
%   (try braking only the left wheels).
% * Grade and BankAngle (radians) tilt the road.
% * Step 5: try another controller ('lookAheadP' with LookAheadDistance 10
%   and ProportionalGain 0.05), a shorter lane change (40 m), or a brake
%   torque between 2500 and 6000 N-m: where does the lane change fail?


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
% Steps 2 to 5: every run of this demo
speedStart = settings.speedStart;
brakeTorques = settings.brakeTorques;
steeringSizesDeg = settings.steeringSizesDeg;
steeringPeriod = settings.steeringPeriod;
splitBrakeTorque = settings.splitBrakeTorque;
laneChangeLength = settings.laneChangeLength;
laneController = settings.laneController;
swerveBrakeTorques = settings.swerveBrakeTorques;
muDry = settings.muDry;
muWet = settings.muWet;
muIce = settings.muIce;
vehicleParameters = settings.vehicleParameters;

% 2. Braking: stopping distance vs brake torque. Straight braking from 55
% mph. One total brake torque is split front and rear by the load on each
% axle at that moment (the "ideal" split, D053). More torque stops
% shorter, until the tires lock and slide; then the distance is about
% U^2/(2 mu g) (plus a little from drag).
stoppingSingleTrack = nan(size(brakeTorques));
stoppingDoubleTrack = nan(size(brakeTorques));
peakDeceleration = nan(size(brakeTorques));
for ith_torque = 1:numel(brakeTorques)
	brakeInputs = [0 0 -brakeTorques(ith_torque); 30 0 -brakeTorques(ith_torque)];   % [t steer totalTorque]
	[~, ~, ~, resultsST] = fcn_VD_st5dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
		FrictionCoefficient=muDry, FigNum=-1);
	[~, ~, ~, resultsDT] = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
		FrictionCoefficient=muDry, FigNum=-1);
	stoppingSingleTrack(ith_torque) = resultsST.StopDistance;
	stoppingDoubleTrack(ith_torque) = resultsDT.StopDistance;
	peakDeceleration(ith_torque) = max(-resultsST.Acceleration(:,1))/9.81;
end
textbookDistance = speedStart^2/(2*muDry*9.81);
% The torque past which more braking no longer helps (within 1 percent of
% the distance at the largest torque)
levelIndex = find(stoppingSingleTrack <= 1.01*stoppingSingleTrack(end), 1);

% 3. Swerving open loop: when does the linear model stop being right? One
% sine of steering at three sizes, no braking, given to all three models.
% This is OPEN LOOP: the steering is fixed ahead of time and nobody
% corrects it, which is exactly what a fair comparison of models needs
% (the same input to each). These are NOT lane changes: nothing chose the
% steering sizes to move the car one lane (3.66 m), so the car ends
% wherever that steering takes it. To change lanes, a driver must steer
% toward the lane: that is closed loop, step 5.
swerveTimes = (0:0.01:6)';
swerveEnds = nan(numel(steeringSizesDeg), 3);   % [st2dof st5dof dt7dof], sideways move at the end
for ith_size = 1:numel(steeringSizesDeg)
	steering = fcn_VD_steeringFillTestCase(1, {steeringSizesDeg(ith_size), steeringPeriod, 0.5}, swerveTimes, -1);
	linearStates = fcn_VD_st2dofRK4([0 0 0 0 0], 0.01, swerveTimes([1 end])', steering, vehicleParameters, speedStart, -1);
	singleStates = fcn_VD_st5dofRK4([speedStart 0 0 0 0 0], 0.01, swerveTimes([1 end])', [steering zeros(size(swerveTimes))], ...
		vehicleParameters, FrictionCoefficient=muDry, FigNum=-1);
	doubleStates = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, swerveTimes([1 end])', [steering zeros(size(swerveTimes))], ...
		vehicleParameters, FrictionCoefficient=muDry, FigNum=-1);
	% Each model keeps its states in its own order; naming them avoids
	% picking the wrong column (Y is column 4, 7 and 9 here)
	linearRun = fcn_VD_statesToStruct(linearStates, 'st2dof', FigNum=-1);
	singleRun = fcn_VD_statesToStruct(singleStates, 'st5dof', FigNum=-1);
	doubleRun = fcn_VD_statesToStruct(doubleStates, 'dt7dof', FigNum=-1);
	swerveEnds(ith_size, :) = [linearRun.Y(end) singleRun.Y(end) doubleRun.Y(end)];
end

% 4. Split mu: left wheels on dry road, right wheels on ice. Brake hard in
% a straight line with no steering. The left tires can pull much harder
% than the right, so the car turns left by itself and spins. The run ends
% when the car's forward speed is gone while it still slides sideways
% (EndReason "spun out"): past that, the tire equations, which divide by
% the forward speed, no longer hold. Friction per wheel in README C5's
% order [FL; RL; RR; FR]: left wheels first, then right.
splitMu = [muDry; muDry; muIce; muIce];
splitInputs = [0 0 -splitBrakeTorque; 10 0 -splitBrakeTorque];
[splitStates, splitTimes, ~, splitResults] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 10], splitInputs, vehicleParameters, ...
	FrictionCoefficient=splitMu, FigNum=-1);
splitRun = fcn_VD_statesToStruct(splitStates, 'dt7dof', FigNum=-1);   % the states by name

% 5. Both, closed loop: a lane change while braking. A driver STEERS
% TOWARD the lane: a steering controller (fcn_VD_controllerDriverPath,
% 'stateFeedback') follows a one-lane change from
% fcn_VD_fillStandardReferencePath, once per time step, from where the car
% really is. The brakes come on where the lane change starts: not at all,
% firmly (below lock-up on a dry road), and hard enough to lock the
% wheels. A tire has only so much grip (the friction circle): what braking
% uses, steering cannot, and a locked wheel cannot steer at all.
roadCases = struct('Name', {'dry', 'wet'}, 'Mu', {muDry, muWet});
[lanePath, lanePathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=laneChangeLength, FigNum=-1);
laneController.ReferencePath = lanePath;
laneTimes = (0:0.01:8)';
brakeStartTime = 50/speedStart;                % s: the lane change starts 50 m ahead
laneEnds = nan(numel(roadCases), numel(swerveBrakeTorques));     % how far left each run ended, m
laneLocked = false(numel(roadCases), numel(swerveBrakeTorques)); % did any wheel lock
laneFarthest = nan(numel(roadCases), numel(swerveBrakeTorques)); % farthest the CG got from the lane, m
laneStops = nan(numel(roadCases), numel(swerveBrakeTorques));    % stopping distance, m
laneXY = cell(numel(roadCases), numel(swerveBrakeTorques));      % each run's [X Y]
for ith_road = 1:numel(roadCases)
	for ith_brake = 1:numel(swerveBrakeTorques)
		brakeOn = -swerveBrakeTorques(ith_brake)*(laneTimes >= brakeStartTime);
		% The steering column (zeros) is ignored: the controller steers
		[laneStates, ~, ~, laneResults] = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, laneTimes([1 end])', ...
			[laneTimes zeros(size(laneTimes)) brakeOn], vehicleParameters, FrictionCoefficient=roadCases(ith_road).Mu, ...
			SteeringController=laneController, FigNum=-1);
		laneRun = fcn_VD_statesToStruct(laneStates, 'dt7dof', FigNum=-1);   % the states by name
		% How far the CG got from the lane, and whether any wheel locked
		cgOffsets = nan(size(laneStates,1),1);
		for ith_row = 1:size(laneStates,1)
			cgOffsets(ith_row) = fcn_VD_pathLateralOffset([laneRun.X(ith_row) laneRun.Y(ith_row)], lanePath, FigNum=-1);
		end
		wheelSpeeds = [laneRun.omegaFL laneRun.omegaRL laneRun.omegaRR laneRun.omegaFR];
		laneEnds(ith_road, ith_brake) = laneRun.Y(end);
		laneLocked(ith_road, ith_brake) = any(wheelSpeeds==0, 'all');
		laneFarthest(ith_road, ith_brake) = max(abs(cgOffsets));
		laneStops(ith_road, ith_brake) = laneResults.StopDistance;
		laneXY{ith_road, ith_brake} = [laneRun.X laneRun.Y];
	end
end
splitResults = struct('EndReason', splitResults.EndReason);   % all the panels need of it

% What the panels need
results = struct;
results.stoppingSingleTrack = stoppingSingleTrack;
results.stoppingDoubleTrack = stoppingDoubleTrack;
results.peakDeceleration = peakDeceleration;
results.textbookDistance = textbookDistance;
results.levelIndex = levelIndex;
results.swerveEnds = swerveEnds;
results.splitMu = splitMu;
results.splitTimes = splitTimes;
results.splitRun = splitRun;
results.splitResults = splitResults;
results.roadCases = roadCases;
results.lanePath = lanePath;
results.lanePathInfo = lanePathInfo;
results.laneEnds = laneEnds;
results.laneLocked = laneLocked;
results.laneFarthest = laneFarthest;
results.laneStops = laneStops;
results.laneXY = laneXY;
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
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws one stage into cleared axes (each step of this demo has its own
% plot, so a stage draws only its own): 1 the goal (the five steps, as a
% list), 2 the brush-tire parameters (a table), 3 stopping distance, 4
% the open-loop swerve, 5 split-mu heading, 6 the closed-loop lane change
% (one road per step, as two tiles), 7 the summary (both roads).
stepLines = {};
% The navigator keeps its axes from step to step (it deletes only what is
% drawn in them), so their look is reset first; and it clears the axes'
% title after drawing, so the stages put their words in the narration and
% the axis labels instead
set(demoAxes, 'XLimMode', 'auto', 'YLimMode', 'auto', 'XTickMode', 'auto', 'YTickMode', 'auto', ...
	'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], 'Color', 'w', 'Box', 'on');
xlabel(demoAxes, ''); ylabel(demoAxes, '');
grid(demoAxes, 'off');
switch stage
	case 1
		fcn_INTERNAL_textOnly(demoAxes);
		stepNames = {'Panel 2, parameters: the brush-tire numbers, from the sidewall', ...
			'Panel 3, braking: stopping distance against brake torque', ...
			'Panel 4, swerving: one sine of steering, open loop, three models', ...
			'Panel 5, split mu: left wheels dry, right on ice', ...
			'Panel 6, both: a lane change while braking, closed loop, dry and wet'};
		text(demoAxes, 0.08, 0.85, stepNames, 'VerticalAlignment', 'top', 'FontSize', 12);

	case 2
		% The parameters as a table drawn in the plot area: names on the
		% left, values (front / rear where there are two) on the right
		fcn_INTERNAL_textOnly(demoAxes);
		parameterRows = sceneData.ParameterRows;
		numRows = size(parameterRows, 1);
		rowHeights = linspace(0.95, 0.05, numRows);
		text(demoAxes, 0.05, 1.04, 'Per wheel, front / rear', 'FontWeight', 'bold', 'FontSize', 10);
		for ith_row = 1:numRows
			text(demoAxes, 0.05, rowHeights(ith_row), parameterRows{ith_row,1}, 'FontSize', 10, 'Interpreter', 'none');
			text(demoAxes, 0.55, rowHeights(ith_row), parameterRows{ith_row,2}, 'FontSize', 10, 'Interpreter', 'none');
		end

	case 3
		grid(demoAxes, 'on');
		brakeTorquesKilo = sceneData.BrakeTorques/1000;
		plot(demoAxes, brakeTorquesKilo, sceneData.StoppingSingleTrack, 'bo-', 'LineWidth', 3, 'DisplayName', 'st5dof');
		plot(demoAxes, brakeTorquesKilo, sceneData.StoppingDoubleTrack, 'rx-', 'LineWidth', 1.5, 'DisplayName', 'dt7dof');
		yline(demoAxes, sceneData.TextbookDistance, '-', 'textbook U^2/(2 \mu g)', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
			'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
		% Each point's peak deceleration, the old table's last column
		for ith_torque = 1:numel(brakeTorquesKilo)
			text(demoAxes, brakeTorquesKilo(ith_torque), sceneData.StoppingSingleTrack(ith_torque), ...
				sprintf('  %.2f g', sceneData.PeakDeceleration(ith_torque)), 'FontSize', 8, ...
				'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
		end
		xlabel(demoAxes, sprintf('Total brake torque [kN-m]   (from %.0f mph, dry road; labels: peak deceleration)', ...
			sceneData.SpeedStart/0.44704));
		ylabel(demoAxes, 'Stopping distance [m]');
		xlim(demoAxes, [0 1.1*max(brakeTorquesKilo)]);
		ylim(demoAxes, [0 1.15*max(sceneData.StoppingSingleTrack)]);
		legend(demoAxes);

	case 4
		grid(demoAxes, 'on');
		steeringSizes = sceneData.SteeringSizesDeg*pi/180;   % rad, degrees on top (card #44, D187)
		swerveEnds = sceneData.SwerveEnds;
		plot(demoAxes, steeringSizes, swerveEnds(:,1), 'ko-', 'LineWidth', 1.5, 'DisplayName', 'st2dof (linear tires)');
		plot(demoAxes, steeringSizes, swerveEnds(:,2), 'bs-', 'LineWidth', 3, 'DisplayName', 'st5dof (brush)');
		plot(demoAxes, steeringSizes, swerveEnds(:,3), 'rx-', 'LineWidth', 1.5, 'DisplayName', 'dt7dof (brush)');
		yline(demoAxes, sceneData.LaneWidth, '-', 'one lane', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
		xlabel(demoAxes, 'Steering size [rad], one sine, open loop'); ylabel(demoAxes, 'Sideways move at the end [m]');
		xlim(demoAxes, [0 1.1*max(steeringSizes)]);
		ylim(demoAxes, [0 1.15*max(swerveEnds(:))]);
		legend(demoAxes);
		fcn_VD_plotAddDegreeAxis(demoAxes, Axis='x', Label='Steering size [deg]', FigNum=-1);

	case 5
		grid(demoAxes, 'on');
		% The CG hardly moves sideways while the car turns, so the heading tells it
		plot(demoAxes, sceneData.SplitTimes, sceneData.SplitHeading, 'b-', 'LineWidth', 2, 'DisplayName', 'dt7dof, heading');
		plot(demoAxes, sceneData.SplitTimes(end), sceneData.SplitHeading(end), 'bo', 'MarkerFaceColor', 'b', ...
			'DisplayName', sprintf('end: %s', sceneData.SplitEndReason));
		xlabel(demoAxes, 'Time [s]   (braking: left wheels dry, right on ice)'); ylabel(demoAxes, 'Heading [rad] (+ = left)');
		legend(demoAxes);
		fcn_VD_plotAddDegreeAxis(demoAxes, FigNum=-1);   % degrees on the right (card #44, D187)

	otherwise
		% 6 and 7: the lane change while braking, dry on the left, wet on
		% the right; at stage 6, step 1 shows the dry road only
		if 6 == stage
			numRoadsShown = stepIndex;
		else
			numRoadsShown = numel(sceneData.RoadCases);
		end
		[dryAxes, wetAxes] = fcn_INTERNAL_makeTiles(demoAxes);
		roadAxes = [dryAxes wetAxes];
		brakeColors = {'b', [0.85 0.5 0], 'r'};
		lanePath = sceneData.LanePath;
		for ith_road = 1:numel(sceneData.RoadCases)
			bothAxes = roadAxes(ith_road);
			xlabel(bothAxes, 'X [m]'); ylabel(bothAxes, 'Y [m]');
			title(bothAxes, sprintf('%s road, \\mu = %.2f', sceneData.RoadCases(ith_road).Name, sceneData.RoadCases(ith_road).Mu));
			xlim(bothAxes, [0 max(lanePath(:,1))]);
			ylim(bothAxes, [-1 6]);
			if ith_road > numRoadsShown
				continue
			end
			plot(bothAxes, lanePath(:,1), lanePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 5, 'DisplayName', 'lane to follow');
			for ith_brake = 1:numel(sceneData.SwerveBrakeTorques)
				if sceneData.LaneLocked(ith_road, ith_brake)
					lockWords = ', locks';
				else
					lockWords = '';
				end
				runXY = sceneData.LaneXY{ith_road, ith_brake};
				plot(bothAxes, runXY(:,1), runXY(:,2), '-', 'Color', brakeColors{ith_brake}, 'LineWidth', 1.5, ...
					'DisplayName', sprintf('%.0f N-m%s', sceneData.SwerveBrakeTorques(ith_brake), lockWords));
			end
			% Upper left is empty: the lane change starts at X = 50 m
			legend(bothAxes, 'Location', 'northwest', 'FontSize', 8);
		end
		if 6 == stage
			ith_road = stepIndex;
			stepLines = {sprintf(['%s road: ends %s left, farthest from the lane %s, stopped in %s ' ...
				'(brake %s).'], sceneData.RoadCases(ith_road).Name, ...
				strjoin(compose('%.2f m', sceneData.LaneEnds(ith_road,:)), ' / '), ...
				strjoin(compose('%.2f m', sceneData.LaneFarthest(ith_road,:)), ' / '), ...
				strrep(strjoin(compose('%.0f m', sceneData.LaneStops(ith_road,:)), ' / '), 'NaN m', '(no stop)'), ...   % NaN: it never stopped
				strjoin(compose('%.0f N-m', sceneData.SwerveBrakeTorques), ' / '))};
		end
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_textOnly
function fcn_INTERNAL_textOnly(demoAxes)
% Makes the axes a blank page for text, from 0 to 1 both ways: no ticks,
% no box, no background. The axes stay visible (not axis off), so a
% picture made from the figure's visible axes keeps the text.
xlim(demoAxes, [0 1]); ylim(demoAxes, [0 1]);
set(demoAxes, 'XTick', [], 'YTick', [], 'XColor', 'none', 'YColor', 'none', 'Color', 'none', 'Box', 'off');
grid(demoAxes, 'off');
end % Ends fcn_INTERNAL_textOnly

%% fcn_INTERNAL_makeTiles
function [leftAxes, rightAxes] = fcn_INTERNAL_makeTiles(demoAxes)
% Two tiles side by side in the place of the navigator's axes. The
% navigator deletes every axes tagged 'demoPanels_tile' before the next
% step, and shows its own axes again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
gapWidth = 0.08;
tileWidth = (plotBox(3) - gapWidth)/2;
leftAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2) tileWidth plotBox(4)]);
rightAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1)+tileWidth+gapWidth plotBox(2) tileWidth plotBox(4)]);
hold(leftAxes, 'on'); grid(leftAxes, 'on');
hold(rightAxes, 'on'); grid(rightAxes, 'on');
end % Ends fcn_INTERNAL_makeTiles

%% fcn_INTERNAL_lockText
function textOut = fcn_INTERNAL_lockText(laneLocked, brakeTorques, roadCases)
% Which runs locked their wheels, in words, from the results
lockedParts = {};
for ith_road = 1:numel(roadCases)
	lockedTorques = brakeTorques(laneLocked(ith_road, :));
	if ~isempty(lockedTorques)
		lockedParts{end+1} = sprintf('%s at %s', roadCases(ith_road).Name, ...
			strjoin(compose('%.0f N-m', lockedTorques), ' and ')); %#ok<AGROW>
	end
end
if isempty(lockedParts)
	textOut = 'No wheel locked.';
else
	textOut = sprintf('Wheels locked: %s; those runs slide on instead of changing lanes.', strjoin(lockedParts, '; '));
end
end % Ends fcn_INTERNAL_lockText
