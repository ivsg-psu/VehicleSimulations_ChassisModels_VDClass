%% script_demo_VD_rk4VsSimulink
% Demo: every model of the ladder, run two ways: by the plainly exposed
% Runge-Kutta (RK4) solvers in MATLAB and by their Simulink twins. One
% simple maneuver per model, the two paths drawn on top of each other, and
% the largest difference between the two tools against the repo's
% tolerance (fcn_VD_getTestTolerances('MATLABvsSimulink')):
%
%   1. The goal and the maneuver: a sine steer
%   2. to 7. One panel per model, simplest first: point mass, kinematic
%      bicycle, st2dof, st5dof, dt7dof, dt14dof. For st2dof, a coarser time
%      step is shown too, for scale: which matters more, the tool or the step?
%   8. dt14dof braking without and with its swing arms, and turning without and
%      with a higher roll axis, in both tools
%   9. With a steering actuator, in both tools
%  10. Other inputs, time steps and limits, in both tools: what changes the
%      answer, and what does not
%  11. Summary: the largest difference per model, on a log scale
%
% st5dof and dt7dof are compared with drag and rolling resistance off and
% the wheel torque given per axle or wheel, as their Simulink models take
% it (D175, Q197 A): the public solvers' extras (drag, rolling resistance,
% the braking split) have no Simulink twin, and stay MATLAB-only.
%
% Needs Simulink.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_rk4VsSimulink
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 8; script_demo_VD_rk4VsSimulink
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, steering in rad; a difference of any
% state is in that state's own SI unit.
%
% This script was written on 2026_12_06 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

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
% - All five models (W069, D175): one panel per model, MATLAB and
%   % Simulink overlaid, the largest difference of any state against the
%   % tolerance; a summary of the five. st5dof and dt7dof use the public
%   % solvers with drag and rolling resistance off and the torque per
%   % axle or wheel (W066 part b).

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - dt7dof's wheels in README C5's order FL RL RR FR (W018, D223): the
%   per-wheel cornering stiffness, the rear-wheel torque and the state
%   comment follow the new order

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - New panel before the summary: the three models whose Simulink version
%   takes a steering actuator (st2dof with a driver, st5dof, dt7dof), with
%   one, in both tools (W145, W150, D272)
% - Solid lines only (L037)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The actuator panel has a second step: dt7dof with a driver following a
%   path, actuator off and on, in both tools (W146, Q364 A)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The car comes from fcn_VD_fillTestCar2021, with normal tire
%   stiffnesses (W154)
% - The path-following driver (actuator panel, step 2) has a smaller gain
%   for those tires, and no longer weaves with the actuator on (W154)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - New panel before the summary, three steps in dt7dof: a steering that is
%   not a sine, given as a table; three time steps; a lower steering limit
%   (W135)
% - No longer silences a PathClass warning: the call behind it is gone
% - Opens at once: the runs are kept in Data/demoData_rk4VsSimulink.mat
%   (Sean, 5:27 AM; L041)

% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - New panel after dt7dof: dt14dof, the four-wheel car on its suspension,
%   steering over a bump (W156); later panels' numbers go up by one

% 2026_12_31 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The summary states only what the panels show (Q437, L042)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - New panel after dt14dof: the same car braking, without and with swing arms
%   (W157, Q447); later panels' numbers go up by one
% - That panel's second step: a turn, without and with a higher roll axis (W197)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, and the summary names the panels

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
steeringCaseName = 'singleSine';     % names: fcn_VD_fillStandardTestCase (the first three models)
steeringAmplitudeDegrees = 3;        % road-wheel angle
coarseDeltaT = 0.1;                  % s, the coarser step, for comparison (st2dof)
timeStepsToCompare = [0.005 0.01 0.02]; % s, dt7dof with inputs from a table; finest first
lowerSteeringLimit = 0.025;          % rad, for the path-following driver (it needs about 0.038)
bumpHeight = 0.05;                   % m, under the right wheels of dt14dof
armPivots = [1.5 0.45; 1.4 0.84];    % m, dt14dof's swing arms: [distance from the axle, height] in front; at the rear
brakingInG = 0.5;                    % g, of dt14dof in that panel
rollAxisHeight = 0.2;                % m, in that panel's second step
secondsPerStep = 4;                  % how long each panel shows while playing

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
goalText = sprintf('%s: every model run by RK4 in MATLAB and by Simulink', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
tolerance = fcn_VD_getTestTolerances('MATLABvsSimulink');
% The first three models: the standard sine steer on the Prius
testCase = fcn_VD_fillStandardTestCase(steeringCaseName, AmplitudeDegrees=steeringAmplitudeDegrees, FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
speed = testCase.U;
deltaT = testCase.DeltaT;
timeInterval = testCase.TimeInterval;
steeringInputsVsTime = testCase.SteeringInputsVsTime;

% The runs are done once and kept in Data/demoData_rk4VsSimulink.mat, so the
% demo opens at once (fcn_VD_demoStoredResults). To run every model again,
% type demoRecompute = true before running this script; the menu's test does
runsFile = fullfile('Data', 'demoData_rk4VsSimulink.mat');
resultSettings = struct('steeringAmplitudeDegrees', steeringAmplitudeDegrees, 'coarseDeltaT', coarseDeltaT, ...
	'timeStepsToCompare', timeStepsToCompare, 'lowerSteeringLimit', lowerSteeringLimit, 'bumpHeight', bumpHeight, 'armPivots', armPivots, 'brakingInG', brakingInG, 'rollAxisHeight', rollAxisHeight, 'speed', speed, 'deltaT', deltaT, ...
	'timeInterval', timeInterval, 'steeringInputsVsTime', steeringInputsVsTime, 'vehicleParameters', vehicleParameters, ...
	'testCarSt5dof', fcn_VD_fillTestCar2021("st5dof"), 'testCarDt7dof', fcn_VD_fillTestCar2021("dt7dof"));
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedRuns = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, Recompute=flagRecompute);
comparisons = storedRuns.comparisons;                   % the six models
timeCoarse = storedRuns.timeCoarse;                     % st2dof with the coarse step
differenceCoarse = storedRuns.differenceCoarse;
maxDifferenceCoarse = storedRuns.maxDifferenceCoarse;
armComparisons = storedRuns.armComparisons;             % braking, without and with swing arms
axisComparisons = storedRuns.axisComparisons;           % turning, without and with a higher roll axis
actuatorComparisons = storedRuns.actuatorComparisons;   % with a steering actuator
followingComparisons = storedRuns.followingComparisons; % a driver on a path
tableRuns = storedRuns.tableRuns;                       % other inputs, three time steps
limitRun = storedRuns.limitRun;                         % a lower steering limit

%% The panels: one per step of the story
drawPanel = @(panelKind, modelIndex) @(demoAxes, stepIndex) fcn_INTERNAL_draw(demoAxes, comparisons, panelKind, modelIndex, stepIndex, ...
	tolerance, timeCoarse, differenceCoarse, coarseDeltaT, steeringInputsVsTime, armComparisons, axisComparisons, actuatorComparisons, followingComparisons, tableRuns, limitRun);
panels = fcn_INTERNAL_makePanel({['Panel 1 (goal): does it matter whether a model runs in MATLAB (RK4, plain code) or in Simulink? ' ...
	'Each of the six models, the same maneuver and step in both tools.']; ...
	sprintf(['The maneuver for the first three: a %g%s sine steer at %g m/s (below). st5dof and dt7dof: the settings ' ...
	'their Simulink models were built with, drag and rolling resistance off. dt14dof: this sine steer over a bump.'], steeringAmplitudeDegrees, char(176), speed)}, ...
	1, secondsPerStep, drawPanel("maneuver", 0));
for ith_model = 1:numel(comparisons)
	thisLine = sprintf(['Panel %d: %s (%s): MATLAB (thick) and Simulink (thin, red) lie on top of each other; the largest ' ...
		'difference of any state is %.1g, the tolerance %.0g (SI units).'], numel(panels) + 1, comparisons(ith_model).Label, ...
		comparisons(ith_model).Setup, comparisons(ith_model).MaxDifference, tolerance);
	if strcmp(comparisons(ith_model).Name, 'st2dof')
		thisLine = [thisLine sprintf(' For scale: a %g s step instead of %g s changes Y by %.1g m (green).', ...
			coarseDeltaT, deltaT, maxDifferenceCoarse)]; %#ok<AGROW>
	end
	if ~isnan(comparisons(ith_model).HeldMaxDifference)
		thisLine = [thisLine sprintf([' Here MATLAB takes the steering at each Runge-Kutta stage, as Simulink does; ' ...
			'fcn_VD_%sRK4 holds it for each 0.01 s step instead, and then differs by %.1g (green, SI units): how an input is ' ...
			'sampled matters, the tool does not.'], comparisons(ith_model).Name, comparisons(ith_model).HeldMaxDifference)]; %#ok<AGROW>
	end
	panels(end+1) = fcn_INTERNAL_makePanel({thisLine}, 1, secondsPerStep, drawPanel("model", ith_model)); %#ok<SAGROW>
end
panels(end+1) = fcn_INTERNAL_makePanel({[sprintf('Panel %d: what', numel(panels) + 1) ' the suspension''s arms do to dt14dof, in both tools: the swing arms when it brakes (option ArmPivots), ' ...
	'then a higher roll axis when it turns (option RollCenterHeights).']}, 2, secondsPerStep, drawPanel("arms", 0));
panels(end+1) = fcn_INTERNAL_makePanel({[sprintf('Panel %d: with', numel(panels) + 1) ' a steering actuator (3 Hz, critically damped) between the command and the tires: ' ...
	'the option SteeringSubsystem. MATLAB and Simulink call the same actuator function, so this compares its wiring and timing.']}, ...
	2, secondsPerStep, drawPanel("actuator", 0));
panels(end+1) = fcn_INTERNAL_makePanel({[sprintf('Panel %d: what', numel(panels) + 1) ' changes the answer? Three tries with dt7dof at 25 m/s: other inputs, other time steps, ' ...
	'another steering limit. Each is set in the call, the same way in both tools.']}, ...
	3, secondsPerStep, drawPanel("settings", 0));
allPass = all([comparisons.MaxDifference] < tolerance) && all([armComparisons.MaxDifference axisComparisons.MaxDifference actuatorComparisons.MaxDifference followingComparisons.MaxDifference tableRuns.MaxDifference limitRun.MaxDifference] < tolerance);
if allPass
	verdictText = sprintf(['all six agree within the tolerance %.0g (SI units; panels 2 to 7), and so do the runs with swing arms and a higher roll axis (panel 8), ' ...
		'an actuator (panel 9), other inputs, time steps and limits (panel 10): the two tools do the same calculation.'], tolerance);
else
	verdictText = sprintf('not all agree within %.0g (SI units): see the red bars.', tolerance);
end
panels(end+1) = fcn_INTERNAL_makePanel({[sprintf('Panel %d (summary): ', numel(panels) + 1) verdictText ' The tool does not matter here; the time step does (panels 4 and 10), ' ...
	'and so does how an input is sampled within a step (panels 5 and 6).']}, ...
	1, secondsPerStep, drawPanel("summary", 0));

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

%% fcn_INTERNAL_computeResults
function results = fcn_INTERNAL_computeResults(settings)
% Every run the panels show, in MATLAB and in Simulink (about 40 s)
steeringAmplitudeDegrees = settings.steeringAmplitudeDegrees;
coarseDeltaT = settings.coarseDeltaT;
speed = settings.speed;
deltaT = settings.deltaT;
timeInterval = settings.timeInterval;
steeringInputsVsTime = settings.steeringInputsVsTime;
vehicleParameters = settings.vehicleParameters;
wheelbase = vehicleParameters.DistancesWheelbase;
comparisons = struct('Name', {}, 'Label', {}, 'Time', {}, 'MATLAB', {}, 'Simulink', {}, 'PathMATLAB', {}, 'PathSimulink', {}, ...
	'Difference', {}, 'MaxDifference', {}, 'Setup', {}, 'HeldDifference', {}, 'HeldMaxDifference', {});

% 1. The point mass: given the yaw rate the kinematic bicycle's steering
% makes, r = U tan(delta)/L, so it drives the same path
yawRateInputs = [steeringInputsVsTime(:,1) speed*tan(steeringInputsVsTime(:,2))/wheelbase];
pointMassParameters = struct('U', speed);
[statesMATLAB, timeMATLAB] = fcn_VD_kinematicPointMassRK4([0 0 0], deltaT, timeInterval, yawRateInputs, pointMassParameters, -1);
[statesSimulink, timeSimulink] = fcn_VD_kinematicPointMassSimulink([0 0 0], deltaT, timeInterval, yawRateInputs, pointMassParameters, -1);
comparisons(end+1) = fcn_INTERNAL_compare('kinematicPointMass', 'point mass', timeMATLAB, statesMATLAB, timeSimulink, statesSimulink, ...
	[1 2], sprintf('the yaw rate of a %g%s sine steer, %g m/s', steeringAmplitudeDegrees, char(176), speed));

% 2. The kinematic bicycle
bicycleParameters = struct('U', speed, 'L', wheelbase);
[statesMATLAB, timeMATLAB] = fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, timeInterval, steeringInputsVsTime, bicycleParameters, -1);
[statesSimulink, timeSimulink] = fcn_VD_kinematicBicycleSimulink([0 0 0], deltaT, timeInterval, steeringInputsVsTime, bicycleParameters, -1);
comparisons(end+1) = fcn_INTERNAL_compare('kinematicBicycle', 'kinematic bicycle', timeMATLAB, statesMATLAB, timeSimulink, statesSimulink, ...
	[1 2], sprintf('a %g%s sine steer, %g m/s', steeringAmplitudeDegrees, char(176), speed));

% 3. st2dof, and the same model with a coarser step (for scale)
[statesMATLAB, timeMATLAB] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, vehicleParameters, speed, -1);
[statesSimulink, timeSimulink] = fcn_VD_st2dofSimulink([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, vehicleParameters, speed, -1);
comparisons(end+1) = fcn_INTERNAL_compare('st2dof', 'st2dof', timeMATLAB, statesMATLAB, timeSimulink, statesSimulink, ...
	[3 4], sprintf('a %g%s sine steer, %g m/s', steeringAmplitudeDegrees, char(176), speed));
[statesCoarse, timeCoarse] = fcn_VD_st2dofRK4([0 0 0 0 0], coarseDeltaT, timeInterval, steeringInputsVsTime, vehicleParameters, speed, -1);
coarseY = statesCoarse(:,4);
differenceCoarse = abs(coarseY - interp1(timeMATLAB, statesMATLAB(:,4), timeCoarse));
maxDifferenceCoarse = max(differenceCoarse(~isnan(differenceCoarse)));

% 4 and 5. st5dof and dt7dof: the settings their Simulink models were
% built with (the 2021 comparison's vehicle: 1600 kg, 25 m/s, one period
% of a 2 degree sine steer, a little rear torque), no drag or rolling
% resistance (the vehicle structure has no such fields), torque per axle
% or wheel, one RK4 step per time step (Substeps 1, as Simulink's ode4)
[st5Comparison, dt7Comparison] = fcn_INTERNAL_brushModels();
comparisons(end+1) = st5Comparison;
comparisons(end+1) = dt7Comparison;

% 6. dt14dof: the sine steer of the first three, on the same car, while the right
% wheels drive over a bump, 0.5 m long, as the steering starts. Both
% tools take the same call and the same small steps of 1 ms
bumpStation = 30;                                           % m
bumpRoad = struct('Type', 'stGrid', 'ReferencePath', [0 0; 1000 0], 'Stations', [0 bumpStation+[0 0.25 0.5] 1000], ...
	'Transverse', [-50 -0.1 0.1 50], 'Heights', [1; 1; 0; 0]*[0 0 settings.bumpHeight 0 0]);
dt14Call = {[0 0 0 speed 0 0], deltaT, timeInterval, [steeringInputsVsTime(:,1:2) zeros(size(steeringInputsVsTime,1),1)], vehicleParameters, ...
	'SpeedToHold', speed, 'RoadSurface', bumpRoad, 'FigNum', -1};
[statesMATLAB, timeMATLAB] = fcn_VD_dt14dofRK4(dt14Call{:});
[statesSimulink, timeSimulink] = fcn_VD_dt14dofSimulink(dt14Call{:});
comparisons(end+1) = fcn_INTERNAL_compare('dt14dof', 'dt14dof', timeMATLAB, statesMATLAB, timeSimulink, statesSimulink, ...
	[1 2], sprintf('a %g%s sine steer, %g m/s, a %g cm bump under the right wheels', steeringAmplitudeDegrees, char(176), speed, 100*settings.bumpHeight));

% dt14dof braking in a straight line, without and with swing arms
armComparisons = fcn_INTERNAL_armRuns(settings);

% dt14dof in a turn, without and with a higher roll axis
axisComparisons = fcn_INTERNAL_axisRuns(settings);

% The three models whose Simulink version takes a steering actuator, with
% one: the same actuator function, called once per time step in both tools
actuatorComparisons = fcn_INTERNAL_actuatorRuns(vehicleParameters);

% dt7dof with a driver following a path, with that actuator off and on
followingComparisons = fcn_INTERNAL_followingRuns();

% dt7dof with any inputs, from a table, at three time steps; then the
% path-following driver with a lower steering limit
tableRuns = fcn_INTERNAL_tableRuns(settings.timeStepsToCompare);
limitRun = fcn_INTERNAL_limitRun(settings.lowerSteeringLimit);

results = struct('comparisons', comparisons, 'timeCoarse', timeCoarse, 'differenceCoarse', differenceCoarse, 'maxDifferenceCoarse', maxDifferenceCoarse, ...
	'armComparisons', armComparisons, 'axisComparisons', axisComparisons, 'actuatorComparisons', actuatorComparisons, 'followingComparisons', followingComparisons, 'tableRuns', tableRuns, 'limitRun', limitRun);
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_armRuns
function armComparisons = fcn_INTERNAL_armRuns(settings)
% dt14dof braking, 2/3 of it in front, in MATLAB and in Simulink: first without
% swing arms, then with them
pivots = {[], settings.armPivots};
labels = {'without swing arms', 'with swing arms'};
for ith_run = 2:-1:1
	car = fcn_VD_dt14dofParameters(settings.vehicleParameters, ArmPivots=pivots{ith_run});
	wheelTorques = -settings.brakingInG*car.Vehicle.m*9.81*car.Vehicle.Re'/2.*[2/3 1/3 1/3 2/3];      % N-m, FL RL RR FR
	braking = [0 0 0 0 0 0; 0.5 0 0 0 0 0; 0.7 0 wheelTorques; 9 0 wheelTorques];                     % [t steering torques]
	armCall = {[0 0 0 settings.speed 0 0], 0.01, [0 2.5], braking, car, 'FigNum', -1};
	[statesMATLAB, times] = fcn_VD_dt14dofRK4(armCall{:});
	statesSimulink = fcn_VD_dt14dofSimulink(armCall{:});
	armComparisons(ith_run) = fcn_INTERNAL_compareAngle(labels{ith_run}, times, statesMATLAB, statesSimulink, 15); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_armRuns

%% fcn_INTERNAL_axisRuns
function axisComparisons = fcn_INTERNAL_axisRuns(settings)
% dt14dof in a turn to the left, 2 degrees of steering, in MATLAB and in Simulink:
% first with its roll axis on the road, then higher
heights = [0 settings.rollAxisHeight];
labels = {'roll axis on the road', sprintf('roll axis %g m up', settings.rollAxisHeight)};
turning = [0 0 0; 0.5 0 0; 1 2*pi/180 0; 9 2*pi/180 0];                                     % [t steering torque]
for ith_run = 2:-1:1
	car = fcn_VD_dt14dofParameters(settings.vehicleParameters, RollCenterHeights=heights(ith_run));
	turnCall = {[0 0 0 settings.speed 0 0], 0.01, [0 4], turning, car, 'SpeedToHold', settings.speed, 'FigNum', -1};
	[statesMATLAB, times] = fcn_VD_dt14dofRK4(turnCall{:});
	statesSimulink = fcn_VD_dt14dofSimulink(turnCall{:});
	axisComparisons(ith_run) = fcn_INTERNAL_compareAngle(labels{ith_run}, times, statesMATLAB, statesSimulink, 13); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_axisRuns

%% fcn_INTERNAL_compareAngle
function comparison = fcn_INTERNAL_compareAngle(label, times, statesMATLAB, statesSimulink, angleColumn)
% One drive of dt14dof in both tools: one angle of its body, in degrees, and the
% largest difference of any state
difference = max(abs(statesMATLAB - statesSimulink), [], 2);
comparison = struct('Label', label, 'Time', times, 'AngleMATLAB', 180/pi*statesMATLAB(:,angleColumn), 'AngleSimulink', 180/pi*statesSimulink(:,angleColumn), ...
	'Difference', difference, 'MaxDifference', max(difference));
end % Ends fcn_INTERNAL_compareAngle

%% fcn_INTERNAL_compare
function comparison = fcn_INTERNAL_compare(modelName, modelLabel, timeMATLAB, statesMATLAB, timeSimulink, statesSimulink, xyColumns, setupText)
% One model's two runs, compared at every time step on every state: the
% largest difference of any state at each time, and over the whole run
numRows = min(numel(timeMATLAB), numel(timeSimulink));
comparison.Name = modelName;
comparison.Label = modelLabel;
comparison.Time = timeMATLAB(1:numRows);
comparison.MATLAB = statesMATLAB(1:numRows,:);
comparison.Simulink = statesSimulink(1:numRows,:);
comparison.PathMATLAB = statesMATLAB(1:numRows, xyColumns);
comparison.PathSimulink = statesSimulink(1:numRows, xyColumns);
comparison.Difference = max(abs(comparison.MATLAB - comparison.Simulink), [], 2);
comparison.MaxDifference = max(comparison.Difference);
comparison.Setup = setupText;
% Filled in only for st5dof and dt7dof: the public solver's difference,
% inputs held for each step
comparison.HeldDifference = [];
comparison.HeldMaxDifference = NaN;
end % Ends fcn_INTERNAL_compare

%% fcn_INTERNAL_brushModels
function [st5Comparison, dt7Comparison] = fcn_INTERNAL_brushModels()
% st5dof and dt7dof, each run by its public RK4 solver and by its Simulink
% model, with the settings of script_compare_st5dofOpenLoop_MATvsSIM and
% script_compare_dt7dofOpenLoop_MATvsSIM, longitudinal load transfer on
% (and lateral, for dt7dof)
amplitude = 2*pi/180; period = 3; deltaT = 0.01; totalTime = 1.5*period; speed = 25;
inputTimes = (0:deltaT/10:totalTime)';
steering = (inputTimes <= period).*amplitude.*sin(2*pi/period*inputTimes);
setupText = sprintf('a 2%s sine steer at %g m/s, a little rear torque, no drag', char(176), speed);
roadProperties = struct('grade', 0, 'bank_angle', 0);

% st5dof: [U V r omegaFront omegaRear X Y Phi]; Simulink States [U V r
% omegaFront omegaRear ax ay] and Pose [X Y Phi]
st5Vehicle = fcn_VD_fillTestCar2021("st5dof");   % no drag or rolling-resistance fields: both off
initial = struct('longitudinalSpeed', speed, 'wheelSpeeds', speed*ones(1,2)/st5Vehicle.Re, 'east', 0, 'north', 0, 'heading', 0);
modelVariables = struct('vehicle', st5Vehicle, 'initial', initial, 'road_properties', roadProperties, ...
	'friction_coefficient', [0.9 0.9], 'vdParam', struct('longitudinalTransfer', 1), 'steering_amplitude', amplitude, ...
	'Period', period, 'wheel_torque', [0 5], 'deltaT', deltaT);
simulinkResults = fcn_VD_st5dofSimulink(modelVariables, totalTime, FigNum=-1);
simulinkStates = [simulinkResults.States(:,1:5) simulinkResults.Pose];
% The model's equations, stepped by RK4 with the steering taken at each
% stage's time, as Simulink's sine block gives it (fcn_INTERNAL_rk4Stages)
[states, t] = fcn_INTERNAL_rk4Stages(@fcn_VD_st5dofDerivatives, [speed 0 0 speed/st5Vehicle.Re*[1 1] 0 0 0]', ...
	@(time) [(time <= period)*amplitude*sin(2*pi/period*time) 0 5], st5Vehicle, [0.9; 0.9], 'longitudinal', deltaT, totalTime, 4:5);
st5Comparison = fcn_INTERNAL_compare('st5dof', 'st5dof', t, states, simulinkResults.Time, simulinkStates, [6 7], setupText);
% The public solver, which holds each input for the whole step
inputs = [inputTimes steering zeros(size(inputTimes)) 5*ones(size(inputTimes))];
[states, t] = fcn_VD_st5dofRK4([speed 0 0 speed/st5Vehicle.Re*[1 1] 0 0 0], deltaT, [0 totalTime], inputs, st5Vehicle, ...
	FrictionCoefficient=[0.9; 0.9], LoadTransfer="longitudinal", Substeps=1, StopSpeed=0.1, FigNum=-1);
heldComparison = fcn_INTERNAL_compare('st5dof', 'st5dof', t, states, simulinkResults.Time, simulinkStates, [6 7], setupText);
st5Comparison.HeldDifference = heldComparison.Difference;
st5Comparison.HeldMaxDifference = heldComparison.MaxDifference;

% dt7dof: [U V r omegaFL omegaRL omegaRR omegaFR X Y Phi], README C5's
% wheel order (fcn_VD_dt7dofSimulink takes and returns the same order)
dt7Vehicle = fcn_VD_fillTestCar2021("dt7dof");
initial.wheelSpeeds = speed*ones(1,4)/dt7Vehicle.Re;
modelVariables = struct('vehicle', dt7Vehicle, 'initial', initial, 'road_properties', roadProperties, ...
	'friction_coefficient', 0.9*ones(1,4), 'vdParam', struct('longitudinalTransfer', 1, 'lateralTransfer', 1), ...
	'steering_amplitude', amplitude, 'Period', period, 'wheel_torque', [0 3 3 0], 'deltaT', deltaT);   % rear wheels RL, RR
simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, totalTime, FigNum=-1);
simulinkStates = [simulinkResults.States(:,1:7) simulinkResults.Pose];
[states, t] = fcn_INTERNAL_rk4Stages(@fcn_VD_dt7dofDerivatives, [speed 0 0 speed/dt7Vehicle.Re*ones(1,4) 0 0 0]', ...
	@(time) [(time <= period)*amplitude*sin(2*pi/period*time) 0 3 3 0], dt7Vehicle, 0.9*ones(4,1), 'both', deltaT, totalTime, 4:7);
dt7Comparison = fcn_INTERNAL_compare('dt7dof', 'dt7dof', t, states, simulinkResults.Time, simulinkStates, [8 9], setupText);
inputs = [inputTimes steering zeros(size(inputTimes)) 3*ones(size(inputTimes)) 3*ones(size(inputTimes)) zeros(size(inputTimes))];
[states, t] = fcn_VD_dt7dofRK4([speed 0 0 speed/dt7Vehicle.Re*ones(1,4) 0 0 0], deltaT, [0 totalTime], inputs, dt7Vehicle, ...
	FrictionCoefficient=0.9*ones(4,1), LoadTransfer="both", Substeps=1, StopSpeed=0.1, FigNum=-1);
heldComparison = fcn_INTERNAL_compare('dt7dof', 'dt7dof', t, states, simulinkResults.Time, simulinkStates, [8 9], setupText);
dt7Comparison.HeldDifference = heldComparison.Difference;
dt7Comparison.HeldMaxDifference = heldComparison.MaxDifference;
end % Ends fcn_INTERNAL_brushModels

%% fcn_INTERNAL_actuatorRuns
function actuatorComparisons = fcn_INTERNAL_actuatorRuns(vehicleParameters)
% st2dof with a driver in a lane change, and st5dof and dt7dof with a sine
% steer, each with a steering actuator, in MATLAB and in Simulink
actuatorParameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
actuatorParameters.NaturalFrequency = 3/sqrt(sqrt(2) - 1);   % Hz: a 3 Hz bandwidth
actuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', actuatorParameters);
actuatorComparisons = struct('Label', {}, 'Time', {}, 'Difference', {}, 'MaxDifference', {}, 'Command', {}, 'SteeringMATLAB', {}, 'SteeringSimulink', {});

% st2dof, a driver following the standard lane change at 20 m/s
lanePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
driver = struct('LookAheadDistance', 10, 'SteeringGain', 0.1, 'MaxSteeringAngle', 30*pi/180);
[statesMATLAB, timeMATLAB, steeringMATLAB, ~, command] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [0 7], @fcn_VD_controllerDriverPathLookAhead, ...
	lanePath, driver, vehicleParameters, 20, SteeringSubsystem=actuator, FigNum=-1);
[statesSimulink, ~, steeringSimulink] = fcn_VD_st2dofClosedLoopSimulink([0 0 0 0 0], 0.01, [0 7], 'fcn_VD_controllerDriverPathLookAhead', ...
	lanePath, driver, vehicleParameters, 20, SteeringSubsystem=actuator, FigNum=-1);
actuatorComparisons(end+1) = fcn_INTERNAL_compareActuator('st2dof with a driver', timeMATLAB, statesMATLAB, statesSimulink, command, steeringMATLAB, steeringSimulink);

% st5dof and dt7dof: the car and the sine steer of their own panels
amplitude = 2*pi/180; period = 3; totalTime = 1.5*period; speed = 25;
inputTimes = (0:0.001:totalTime)';
steering = (inputTimes <= period).*amplitude.*sin(2*pi/period*inputTimes);
modelNames = {'st5dof', 'dt7dof'};
numWheels = [2 4];
torques = {[0 5], [0 3 3 0]};
transfers = {struct('longitudinalTransfer', 1), struct('longitudinalTransfer', 1, 'lateralTransfer', 1)};
transferNames = ["longitudinal" "both"];
for ith_model = 1:2
	vehicle = fcn_VD_fillTestCar2021(modelNames{ith_model});
	n = numWheels(ith_model);
	initial = struct('longitudinalSpeed', speed, 'wheelSpeeds', speed*ones(1,n)/vehicle.Re, 'east', 0, 'north', 0, 'heading', 0);
	modelVariables = struct('vehicle', vehicle, 'initial', initial, 'road_properties', struct('grade', 0, 'bank_angle', 0), ...
		'friction_coefficient', 0.9*ones(1,n), 'vdParam', transfers{ith_model}, 'steering_amplitude', amplitude, 'Period', period, ...
		'wheel_torque', torques{ith_model}, 'deltaT', 0.01);
	inputs = [inputTimes steering repmat(torques{ith_model}, numel(inputTimes), 1)];
	startingStates = [speed 0 0 initial.wheelSpeeds 0 0 0];
	solverOptions = {'FrictionCoefficient', 0.9*ones(n,1), 'LoadTransfer', transferNames(ith_model), 'Substeps', 1, 'StopSpeed', 0.1, ...
		'SteeringSubsystem', actuator, 'FigNum', -1};
	if ith_model == 1
		[statesMATLAB, timeMATLAB, inputsUsed, runResults] = fcn_VD_st5dofRK4(startingStates, 0.01, [0 totalTime], inputs, vehicle, solverOptions{:});
		simulinkResults = fcn_VD_st5dofSimulink(modelVariables, totalTime, SteeringSubsystem=actuator, FigNum=-1);
	else
		[statesMATLAB, timeMATLAB, inputsUsed, runResults] = fcn_VD_dt7dofRK4(startingStates, 0.01, [0 totalTime], inputs, vehicle, solverOptions{:});
		simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, totalTime, SteeringSubsystem=actuator, FigNum=-1);
	end
	actuatorComparisons(end+1) = fcn_INTERNAL_compareActuator(modelNames{ith_model}, timeMATLAB, statesMATLAB, ...
		[simulinkResults.States(:,1:3+n) simulinkResults.Pose], runResults.SteeringCommand, inputsUsed(:,1), simulinkResults.Delta(:,1)); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_actuatorRuns

%% fcn_INTERNAL_followingRuns
function followingComparisons = fcn_INTERNAL_followingRuns()
% dt7dof with a driver following a path at 25 m/s, in both tools: first
% with the driver's angle straight to the wheels, then through the actuator
checksBack = fcn_INTERNAL_pauseInputChecks(); %#ok<NASGU>
actuatorParameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
actuatorParameters.NaturalFrequency = 3/sqrt(sqrt(2) - 1);   % Hz: a 3 Hz bandwidth
actuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', actuatorParameters);
labels = {'without actuator', 'with actuator'};
actuators = {[], actuator};
for ith_run = 2:-1:1
	resultsMATLAB = fcn_VD_dt7dofPathFollowing("MATLAB", 6, SteeringSubsystem=actuators{ith_run}, FigNum=-1);
	resultsSimulink = fcn_VD_dt7dofPathFollowing("Simulink", 6, SteeringSubsystem=actuators{ith_run}, FigNum=-1);
	thisRun = fcn_INTERNAL_compareActuator(labels{ith_run}, resultsMATLAB.Time, ...
		[resultsMATLAB.States resultsMATLAB.Pose], [resultsSimulink.States resultsSimulink.Pose], ...
		resultsMATLAB.SteeringCommanded, resultsMATLAB.Delta(:,1), resultsSimulink.Delta(:,1));
	thisRun.Pose = resultsMATLAB.Pose;
	followingComparisons(ith_run) = thisRun; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_followingRuns

%% fcn_INTERNAL_pauseInputChecks
function checksBack = fcn_INTERNAL_pauseInputChecks()
% Switches off the repo's input checks until checksBack is cleared (when
% the calling function ends): the MATLAB drive calls each part of the car
% thousands of times with inputs that are right, and checking them took
% most of its time
flagNames = ["MATLABFLAG_VD_FLAG_CHECK_INPUTS" "MATLABFLAG_VD_FLAG_DO_DEBUG"];
oldValues = {getenv(flagNames(1)), getenv(flagNames(2))};
checksBack = onCleanup(@() cellfun(@setenv, cellstr(flagNames), oldValues));
setenv(flagNames(1), '0');
setenv(flagNames(2), '0');
end % Ends fcn_INTERNAL_pauseInputChecks

%% fcn_INTERNAL_tableRuns
function tableRuns = fcn_INTERNAL_tableRuns(timeSteps)
% dt7dof at 25 m/s with its steering and wheel torques from a table: a turn
% to the left, one to the right, with straight sides; at each time step, in
% both tools. The same table goes into both
vehicle = fcn_VD_fillTestCar2021("dt7dof");
speed = 25; totalTime = 5;
cornersTime  = [0 0.5 0.7 1.7 2.0 3.2 3.5 totalTime]';          % s
cornersAngle = [0 0 0.03 0.03 -0.02 -0.02 0 0]';                % rad
tableTimes = (0:0.005:totalTime)';
driveTorque = 60*ones(size(tableTimes));                         % N-m, each rear wheel
inputsVsTime = [tableTimes interp1(cornersTime, cornersAngle, tableTimes) 0*tableTimes driveTorque driveTorque 0*tableTimes]; % [t steering FL RL RR FR]
initial = struct('longitudinalSpeed', speed, 'wheelSpeeds', speed*ones(1,4)/vehicle.Re, 'east', 0, 'north', 0, 'heading', 0);
modelVariables = struct('vehicle', vehicle, 'initial', initial, 'road_properties', struct('grade', 0, 'bank_angle', 0), ...
	'friction_coefficient', 0.9*ones(1,4), 'vdParam', struct('longitudinalTransfer', 1, 'lateralTransfer', 1), 'deltaT', NaN);
for ith_step = numel(timeSteps):-1:1
	modelVariables.deltaT = timeSteps(ith_step);
	simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, totalTime, InputsVsTime=inputsVsTime, FigNum=-1);
	[states, times] = fcn_VD_dt7dofRK4([speed 0 0 initial.wheelSpeeds 0 0 0], timeSteps(ith_step), [0 totalTime], inputsVsTime, vehicle, ...
		FrictionCoefficient=0.9*ones(4,1), LoadTransfer="both", Substeps=1, StopSpeed=0.1, FigNum=-1);
	tableRuns(ith_step) = struct('TimeStep', timeSteps(ith_step), 'Time', times, 'Steering', interp1(tableTimes, inputsVsTime(:,2), times), ...
		'SteeringSimulink', simulinkResults.Delta(:,1), 'Y', states(:,9), 'YSimulink', simulinkResults.Pose(:,2), ...
		'YToolDifference', max(abs(states(:,9) - simulinkResults.Pose(:,2))), 'YStepDifference', NaN, ...
		'MaxDifference', max(abs(states - [simulinkResults.States(:,1:7) simulinkResults.Pose]), [], 'all')); %#ok<AGROW>
end
% How far each time step's path is from the finest one's
for ith_step = 1:numel(timeSteps)
	tableRuns(ith_step).YStepDifference = max(abs(tableRuns(ith_step).Y - interp1(tableRuns(1).Time, tableRuns(1).Y, tableRuns(ith_step).Time)));
end
end % Ends fcn_INTERNAL_tableRuns

%% fcn_INTERNAL_limitRun
function limitRun = fcn_INTERNAL_limitRun(steeringLimit)
% The path-following drive of the actuator panel (without the actuator),
% with a lower steering limit, in both tools
checksBack = fcn_INTERNAL_pauseInputChecks(); %#ok<NASGU>
resultsMATLAB = fcn_VD_dt7dofPathFollowing("MATLAB", 6, Controller=struct('MaxSteeringAngle', steeringLimit), FigNum=-1);
resultsSimulink = fcn_VD_dt7dofPathFollowing("Simulink", 6, Controller=struct('MaxSteeringAngle', steeringLimit), FigNum=-1);
limitRun = fcn_INTERNAL_compareActuator('lower limit', resultsMATLAB.Time, ...
	[resultsMATLAB.States resultsMATLAB.Pose], [resultsSimulink.States resultsSimulink.Pose], ...
	resultsMATLAB.SteeringCommanded, resultsMATLAB.Delta(:,1), resultsSimulink.Delta(:,1));
limitRun.Limit = steeringLimit;
limitRun.Pose = resultsMATLAB.Pose;
limitRun.PoseSimulink = resultsSimulink.Pose;
limitRun.ReferencePath = resultsMATLAB.ReferencePath;
end % Ends fcn_INTERNAL_limitRun

%% fcn_INTERNAL_compareActuator
function comparison = fcn_INTERNAL_compareActuator(label, times, statesMATLAB, statesSimulink, command, steeringMATLAB, steeringSimulink)
% One model's two runs with the actuator: the largest difference of any
% state at each time, and the steering asked for and reached
comparison = struct('Label', label, 'Time', times, 'Difference', max(abs(statesMATLAB - statesSimulink), [], 2), 'MaxDifference', NaN, ...
	'Command', command, 'SteeringMATLAB', steeringMATLAB, 'SteeringSimulink', steeringSimulink);
comparison.MaxDifference = max(comparison.Difference);
end % Ends fcn_INTERNAL_compareActuator

%% fcn_INTERNAL_rk4Stages
function [stateHistory, times] = fcn_INTERNAL_rk4Stages(derivativeFunction, states, inputsAt, vehicle, mu, loadTransfer, deltaT, totalTime, omegaRows)
% Classic Runge-Kutta, written out: the loop of fcn_VD_st5dofRK4 and
% fcn_VD_dt7dofRK4 (one substep per step, load transfer from the previous
% step's acceleration, a braked wheel never spins backward), except that
% the inputs are taken at each stage's time, t, t + dt/2 and t + dt, as
% Simulink's ode4 takes a signal that changes within the step. The public
% solvers instead hold each input for the whole step.
roadProperties = struct('grade', 0, 'bank_angle', 0);
times = (0:deltaT:totalTime)';
stateHistory = nan(numel(times), numel(states));
delayedAcceleration = [0; 0];
for ith_time = 1:numel(times)
	t0 = times(ith_time);
	stateHistory(ith_time,:) = states';
	[k1, accelerationNow] = derivativeFunction(states, inputsAt(t0), vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
	k2 = derivativeFunction(states + deltaT/2*k1, inputsAt(t0 + deltaT/2), vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
	k3 = derivativeFunction(states + deltaT/2*k2, inputsAt(t0 + deltaT/2), vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
	k4 = derivativeFunction(states + deltaT*k3,   inputsAt(t0 + deltaT),   vehicle, delayedAcceleration, mu, roadProperties, loadTransfer, -1);
	states = states + deltaT/6*(k1 + 2*k2 + 2*k3 + k4);
	states(omegaRows) = max(states(omegaRows), 0);
	delayedAcceleration = accelerationNow(1:2);
end
end % Ends fcn_INTERNAL_rk4Stages

%% fcn_INTERNAL_draw
function stepLines = fcn_INTERNAL_draw(demoAxes, comparisons, panelKind, modelIndex, stepIndex, tolerance, timeCoarse, differenceCoarse, coarseDeltaT, steeringInputsVsTime, armComparisons, axisComparisons, actuatorComparisons, followingComparisons, tableRuns, limitRun)
% Draws one panel into two tiles that take the place of demoAxes:
%   "maneuver": the steering against time (top), nothing below
%   "model":    that model's two paths (top) and the largest difference of
%               any state against time, log scale, with the tolerance
%   "arms":     dt14dof braking: its pitch without and with swing arms (step 1);
%               turning: its roll without and with a higher roll axis (step 2)
%   "actuator": the steering asked for and reached, in both tools, and the
%               difference of the three models that take an actuator
%               (step 1); a driver following a path, actuator off and on
%               (step 2)
%   "settings": dt7dof with other inputs (step 1), time steps (step 2) and a
%               lower steering limit (step 3)
%   "summary":  each model's largest difference, as bars on a log scale
stepLines = {};
[topAxes, bottomAxes] = fcn_INTERNAL_makeTiles(demoAxes, 0.5);
modelColors = [0.45 0.45 0.45; 0.85 0.33 0.10; 0 0.45 0.74; 0.80 0.60 0.05; 0.10 0.10 0.10; 0.49 0.18 0.56];
dt7Color = modelColors(5,:);
switch panelKind
	case "maneuver"
		plot(topAxes, steeringInputsVsTime(:,1), steeringInputsVsTime(:,2), 'k-', 'LineWidth', 2);
		xlabel(topAxes, 'Time [s]'); ylabel(topAxes, 'Steering [rad]');
		fcn_VD_plotAddDegreeAxis(topAxes, FigNum=-1);   % degrees on the right (card #44, D187)
		set(bottomAxes, 'Visible', 'off');
	case "model"
		thisComparison = comparisons(modelIndex);
		plot(topAxes, thisComparison.PathMATLAB(:,1), thisComparison.PathMATLAB(:,2), '-', 'Color', modelColors(modelIndex,:), ...
			'LineWidth', 5, 'DisplayName', 'RK4 in MATLAB');
		plot(topAxes, thisComparison.PathSimulink(:,1), thisComparison.PathSimulink(:,2), '-', 'Color', [0.85 0.10 0.10], ...
			'LineWidth', 2, 'DisplayName', 'Simulink');
		xlabel(topAxes, 'X [m]'); ylabel(topAxes, 'Y [m]  (stretched)');
		legend(topAxes, 'Location', 'southeast', 'FontSize', 8);
		set(bottomAxes, 'YScale', 'log');
		plot(bottomAxes, thisComparison.Time, max(thisComparison.Difference, 1E-17), '-', 'Color', modelColors(modelIndex,:), ...
			'LineWidth', 2, 'DisplayName', 'largest difference of any state, MATLAB - Simulink');
		if strcmp(thisComparison.Name, 'st2dof')
			plot(bottomAxes, timeCoarse, max(differenceCoarse, 1E-17), '-', 'Color', [0.35 0.65 0.25], 'LineWidth', 1.5, ...
				'DisplayName', sprintf('Y with a %g s step, minus Y with the fine step', coarseDeltaT));
		end
		if ~isempty(thisComparison.HeldDifference)
			plot(bottomAxes, thisComparison.Time, max(thisComparison.HeldDifference, 1E-17), '-', 'Color', [0.35 0.65 0.25], 'LineWidth', 1.5, ...
				'DisplayName', sprintf('fcn_VD_%sRK4 (inputs held each step) minus Simulink', thisComparison.Name));
		end
		plot(bottomAxes, thisComparison.Time([1 end]), tolerance*[1 1], 'r-', 'LineWidth', 1, 'DisplayName', 'tolerance');
		xlim(bottomAxes, thisComparison.Time([1 end]));
		ylim(bottomAxes, [1E-17 1E4]);
		set(bottomAxes, 'YTick', 10.^(-15:5:0));
		xlabel(bottomAxes, 'Time [s]'); ylabel(bottomAxes, 'Difference [SI units]');
		legend(bottomAxes, 'Location', 'north', 'FontSize', 8, 'NumColumns', 2, 'Interpreter', 'none');
	case "arms"
		armColors = [0.65 0.65 0.65; modelColors(6,:)];     % without: gray; with: dt14dof's color
		set(bottomAxes, 'YScale', 'log');
		shownRuns = armComparisons;
		angleName = 'Pitch, nose down [deg]';
		if stepIndex == 2
			shownRuns = axisComparisons;
			angleName = 'Roll, right side down [deg]';
		end
		angles = arrayfun(@(run) run.AngleMATLAB(end), shownRuns);                 % deg, once steady
		if stepIndex == 1
			stepLines = {sprintf(['1. Braking: the arms hold the nose up. It pitches %.2f%s instead of %.2f%s. MATLAB and Simulink agree both times; ' ...
				'the largest difference of any state is %.1g (SI units).'], angles(2), char(176), angles(1), char(176), max([shownRuns.MaxDifference]))};
		else
			stepLines = {sprintf(['2. Turning: with the higher roll axis the body leans %.2f%s instead of %.2f%s. MATLAB and Simulink agree both times; ' ...
				'the largest difference of any state is %.1g (SI units).'], angles(2), char(176), angles(1), char(176), max([shownRuns.MaxDifference]))};
		end
		for ith_run = 1:2
			run = shownRuns(ith_run);
			plot(topAxes, run.Time, run.AngleMATLAB, '-', 'Color', armColors(ith_run,:), 'LineWidth', 5, 'DisplayName', [run.Label ', MATLAB']);
			plot(bottomAxes, run.Time, max(run.Difference, 1E-17), '-', 'Color', armColors(ith_run,:), 'LineWidth', 2, 'DisplayName', run.Label);
		end
		for ith_run = 1:2
			lineHandle = plot(topAxes, shownRuns(ith_run).Time, shownRuns(ith_run).AngleSimulink, '-', 'Color', [0.85 0.10 0.10], 'LineWidth', 1.5, 'DisplayName', 'Simulink');
			if ith_run > 1, set(lineHandle, 'HandleVisibility', 'off'); end
		end
		xlim(topAxes, shownRuns(1).Time([1 end]));
		ylabel(topAxes, angleName);
		legendPlaces = ["east" "southeast"];                                       % where no curve is
		legend(topAxes, 'Location', legendPlaces(stepIndex), 'FontSize', 8);
		plot(bottomAxes, shownRuns(1).Time([1 end]), tolerance*[1 1], 'r-', 'LineWidth', 1, 'DisplayName', 'tolerance');
		xlim(bottomAxes, shownRuns(1).Time([1 end])); ylim(bottomAxes, [1E-18 1E4]);
		set(bottomAxes, 'YTick', 10.^(-15:5:0));
		xlabel(bottomAxes, 'Time [s]'); ylabel(bottomAxes, 'Difference [SI units]');
		legend(bottomAxes, 'Location', 'north', 'FontSize', 8, 'NumColumns', 3);
	case "actuator"
		if stepIndex == 1
			shownRuns = actuatorComparisons(end);   % dt7dof
			compared = actuatorComparisons;
			differenceColors = modelColors(3:5,:);
			stepLines = {sprintf('A sine of steering into dt7dof (above), and three models (below): the largest difference of any state is %.1g (SI units).', max([compared.MaxDifference]))};
		else
			shownRuns = followingComparisons;
			compared = followingComparisons;
			differenceColors = [0.55 0.35 0.75; dt7Color];
			stepLines = {sprintf(['A driver now steers dt7dof along a path at 25 m/s. With the actuator the wheels turn ' ...
				'a little later and a little more, and the drive still settles. MATLAB and Simulink agree both times. Largest difference of any state: %.1g (SI units).'], max([compared.MaxDifference]))};
		end
		if stepIndex == 1
			plot(topAxes, shownRuns.Time, shownRuns.Command, '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 2, 'DisplayName', 'steering asked for');
		else
			plot(topAxes, shownRuns(1).Time, shownRuns(1).SteeringMATLAB, '-', 'Color', differenceColors(1,:), 'LineWidth', 5, 'DisplayName', 'without actuator, MATLAB');
		end
		plot(topAxes, shownRuns(end).Time, shownRuns(end).SteeringMATLAB, '-', 'Color', dt7Color, 'LineWidth', 5, 'DisplayName', 'after the actuator, MATLAB');
		plot(topAxes, shownRuns(end).Time, shownRuns(end).SteeringSimulink, '-', 'Color', [0.85 0.10 0.10], 'LineWidth', 1.5, 'DisplayName', 'Simulink');
		if stepIndex == 2
			plot(topAxes, shownRuns(1).Time, shownRuns(1).SteeringSimulink, '-', 'Color', [0.85 0.10 0.10], 'LineWidth', 1.5, 'HandleVisibility', 'off');
		end
		xlim(topAxes, shownRuns(1).Time([1 end]));
		ylim(topAxes, 1.25*max(abs(shownRuns(end).SteeringMATLAB))*[-1 1]);
		ylabel(topAxes, 'Road-wheel angle [rad]');
		legend(topAxes, 'Location', 'northeast', 'FontSize', 8);
		fcn_VD_plotAddDegreeAxis(topAxes, FigNum=-1);
		set(bottomAxes, 'YScale', 'log');
		lastTime = max(arrayfun(@(run) run.Time(end), compared));
		for ith_model = 1:numel(compared)
			thisLabel = compared(ith_model).Label;
			if compared(ith_model).MaxDifference == 0
				thisLabel = [thisLabel ' (exactly 0)']; %#ok<AGROW>
			end
			plot(bottomAxes, compared(ith_model).Time, max(compared(ith_model).Difference, 1E-17), '-', ...
				'Color', differenceColors(ith_model,:), 'LineWidth', 2, 'DisplayName', thisLabel);
		end
		plot(bottomAxes, [0 lastTime], tolerance*[1 1], 'r-', 'LineWidth', 1, 'DisplayName', 'tolerance');
		xlim(bottomAxes, [0 lastTime]); ylim(bottomAxes, [1E-18 1E4]);
		set(bottomAxes, 'YTick', 10.^(-15:5:0));
		xlabel(bottomAxes, 'Time [s]'); ylabel(bottomAxes, 'Difference [SI units]');
		legend(bottomAxes, 'Location', 'north', 'FontSize', 8, 'NumColumns', 2);
	case "settings"
		simulinkRed = [0.85 0.10 0.10];
		stepColors = [0.30 0.75 0.93; dt7Color; 0.35 0.65 0.25];   % finest, usual, coarse (green, as in the st2dof panel)
		stepWidths = [8 4 4];
		if stepIndex == 1
			usual = tableRuns(2);
			plot(topAxes, usual.Time, usual.Steering, '-', 'Color', dt7Color, 'LineWidth', 5, 'DisplayName', 'the table, as MATLAB uses it');
			plot(topAxes, usual.Time, usual.SteeringSimulink, '-', 'Color', simulinkRed, 'LineWidth', 1.5, 'DisplayName', 'as Simulink uses it');
			ylim(topAxes, [-0.04 0.05]); xlim(topAxes, usual.Time([1 end]));
			ylabel(topAxes, 'Road-wheel angle [rad]');
			legend(topAxes, 'Location', 'northeast', 'FontSize', 8);
			fcn_VD_plotAddDegreeAxis(topAxes, FigNum=-1);
			plot(bottomAxes, usual.Time, usual.Y, '-', 'Color', dt7Color, 'LineWidth', 5, 'DisplayName', 'dt7dof, MATLAB');
			plot(bottomAxes, usual.Time, usual.YSimulink, '-', 'Color', simulinkRed, 'LineWidth', 1.5, 'DisplayName', 'dt7dof, Simulink');
			xlim(bottomAxes, usual.Time([1 end]));
			xlabel(bottomAxes, 'Time [s]'); ylabel(bottomAxes, 'Sideways position Y [m]');
			legend(bottomAxes, 'Location', 'southeast', 'FontSize', 8);
			stepLines = {sprintf(['1. Other inputs: any steering works, not only a sine. The same table (option InputsVsTime) goes into both tools, ' ...
				'time step %g s. Largest difference of any state: %.0g (SI units).'], usual.TimeStep, usual.MaxDifference)};
		elseif stepIndex == 2
			for ith_run = 1:numel(tableRuns)
				plot(topAxes, tableRuns(ith_run).Time, tableRuns(ith_run).Y, '-', 'Color', stepColors(ith_run,:), 'LineWidth', stepWidths(ith_run), ...
					'DisplayName', sprintf('step %g s, MATLAB', tableRuns(ith_run).TimeStep));
			end
			for ith_run = 1:numel(tableRuns)
				lineHandle = plot(topAxes, tableRuns(ith_run).Time, tableRuns(ith_run).YSimulink, '-', 'Color', simulinkRed, 'LineWidth', 1, 'DisplayName', 'Simulink');
				if ith_run > 1, set(lineHandle, 'HandleVisibility', 'off'); end
			end
			xlim(topAxes, [2 tableRuns(1).Time(end)]);   % the first 2 s look the same
			xlabel(topAxes, 'Time [s]'); ylabel(topAxes, 'Sideways position Y [m]');
			legend(topAxes, 'Location', 'northwest', 'FontSize', 8);
			barHeights = [tableRuns(2:3).YStepDifference tableRuns.YToolDifference];
			barHandle = bar(bottomAxes, max(barHeights, 1E-17), 0.6, 'FaceColor', 'flat');
			barHandle.CData = [stepColors(2:3,:); repmat(simulinkRed, 3, 1)];
			set(bottomAxes, 'YScale', 'log', 'YLim', [1E-17 1E3], 'YTick', 10.^(-15:5:0), 'XLim', [0.4 5.6], 'XTick', 1:5, 'TickLabelInterpreter', 'tex', ...
				'XTickLabel', {sprintf('%g s, not\\newline%g s', tableRuns(2).TimeStep, tableRuns(1).TimeStep), sprintf('%g s, not\\newline%g s', tableRuns(3).TimeStep, tableRuns(1).TimeStep), ...
				sprintf('other tool,\\newline%g s', tableRuns(1).TimeStep), sprintf('other tool,\\newline%g s', tableRuns(2).TimeStep), sprintf('other tool,\\newline%g s', tableRuns(3).TimeStep)});
			for ith_bar = 1:5
				text(bottomAxes, ith_bar, max(barHeights(ith_bar), 1E-17)*5, sprintf('%.2g m', barHeights(ith_bar)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
			end
			ylabel(bottomAxes, 'Change of Y [m]');
			stepLines = {sprintf(['2. Other time steps, same inputs: %g s instead of %g s moves the car by up to %.2g m, but %g s by %.2g m: too long to ' ...
				'follow the wheels'' fast spin. Changing the tool moves it by %.1g m at most: Simulink makes the same mistake.'], ...
				tableRuns(2).TimeStep, tableRuns(1).TimeStep, tableRuns(2).YStepDifference, tableRuns(3).TimeStep, tableRuns(3).YStepDifference, max([tableRuns.YToolDifference]))};
		else
			free = followingComparisons(1);
			freeColor = [0.55 0.35 0.75]; limitedColor = [0 0.60 0.60];   % free: purple, as in the actuator panel
			plot(topAxes, free.Time, free.SteeringMATLAB, '-', 'Color', freeColor, 'LineWidth', 5, 'DisplayName', sprintf('limit 30%s (not reached), MATLAB', char(176)));
			plot(topAxes, limitRun.Time, limitRun.SteeringMATLAB, '-', 'Color', limitedColor, 'LineWidth', 5, 'DisplayName', sprintf('limit %g rad (%.1f%s), MATLAB', limitRun.Limit, limitRun.Limit*180/pi, char(176)));
			plot(topAxes, limitRun.Time, limitRun.SteeringSimulink, '-', 'Color', simulinkRed, 'LineWidth', 1.5, 'DisplayName', 'Simulink');
			plot(topAxes, free.Time, free.SteeringSimulink, '-', 'Color', simulinkRed, 'LineWidth', 1.5, 'HandleVisibility', 'off');
			xlim(topAxes, free.Time([1 end])); ylim(topAxes, [-0.045 0.065]);
			ylabel(topAxes, 'Road-wheel angle [rad]');
			legend(topAxes, 'Location', 'northeast', 'FontSize', 8);
			fcn_VD_plotAddDegreeAxis(topAxes, FigNum=-1);
			xlabel(topAxes, 'Time [s]');
			plot(bottomAxes, limitRun.ReferencePath(:,1), limitRun.ReferencePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 9, 'DisplayName', 'the path to follow');
			plot(bottomAxes, free.Pose(:,1), free.Pose(:,2), '-', 'Color', freeColor, 'LineWidth', 4, 'DisplayName', sprintf('limit 30%s', char(176)));
			plot(bottomAxes, limitRun.Pose(:,1), limitRun.Pose(:,2), '-', 'Color', limitedColor, 'LineWidth', 4, 'DisplayName', sprintf('limit %g rad', limitRun.Limit));
			plot(bottomAxes, limitRun.PoseSimulink(:,1), limitRun.PoseSimulink(:,2), '-', 'Color', simulinkRed, 'LineWidth', 1.5, 'DisplayName', 'Simulink');
			xlim(bottomAxes, [0 max(limitRun.Pose(:,1))]);
			xlabel(bottomAxes, 'X [m]'); ylabel(bottomAxes, 'Y [m]  (stretched)');
			legend(bottomAxes, 'Location', 'southeast', 'FontSize', 8);
			stepLines = {sprintf(['3. Another limit: a driver on a path needs %.2g rad. Held to %g rad (setting MaxSteeringAngle), the car cannot turn back ' ...
				'in time and runs %.1f m past the path. Both tools stop at the same angle (time step 0.01 s; largest difference of any state: %.0g, SI units).'], ...
				max(abs(free.SteeringMATLAB)), limitRun.Limit, max(limitRun.Pose(:,2)) - max(limitRun.ReferencePath(:,2)), limitRun.MaxDifference)};
		end
	case "summary"
		maxDifferences = max([comparisons.MaxDifference], 1E-17);
		barHandle = bar(topAxes, maxDifferences, 'FaceColor', 'flat');
		barHandle.CData = modelColors(1:numel(comparisons),:);
		barHandle.CData(maxDifferences >= tolerance,:) = repmat([0.85 0.10 0.10], sum(maxDifferences >= tolerance), 1);
		set(topAxes, 'YScale', 'log', 'XTick', 1:numel(comparisons), 'XTickLabel', {comparisons.Label});
		plot(topAxes, [0.5 numel(comparisons) + 0.5], tolerance*[1 1], 'r-', 'LineWidth', 1.5);
		text(topAxes, numel(comparisons) + 0.45, tolerance, 'tolerance', 'Color', [0.85 0.10 0.10], ...
			'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
		ylim(topAxes, [1E-17 1]);
		set(topAxes, 'YTick', 10.^(-15:5:0));
		ylabel(topAxes, 'Largest difference [SI units]');
		set(bottomAxes, 'Visible', 'off');
end
end % Ends fcn_INTERNAL_draw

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
