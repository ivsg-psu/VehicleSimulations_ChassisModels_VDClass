%% script_demo_VD_steeringActuatorDynamics
% Demo: what a steering actuator does to the steering, to a car nobody
% corrects, and to a car with a driver. The road wheels do not jump to the
% angle asked for: an actuator turns them there.
% Panel 1: the road-wheel angle against time after a step of the steering
% command, instantaneous and through an actuator (3 Hz bandwidth,
% critically damped: typical of industrial steering systems).
% Panel 2 (open loop): the same two inputs into dt7dof at 20 m/s: yaw
% rate, lateral velocity and path. Nearly the same motion, a little later.
% Panel 3 (closed loop): a driver tuned without the actuator, then the same
% driver, same gain and preview, with it: the car no longer settles.
%
% The actuator is fcn_VD_controllerSubsystemSteeringSecondOrder, put
% between the driver and the tires by the solvers' option
% SteeringSubsystem= (W010, D175). Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_steeringActuatorDynamics.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_steeringActuatorDynamics
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 2; script_demo_VD_steeringActuatorDynamics
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, steering in rad and times in s.
%
% This script was written on 2026_12_21 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringActuatorDynamics
%   % * First write (W010, card #3 stage 1, D241): the same driver and
%   %   lane change with no steering lag and with growing lag
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringActuatorDynamics
%   % * Rebuilt on Sean's two panels: what lag means (a step, ideal and
%   %   through a second-order actuator), then both into st2dof at 20 m/s.
%   %   The first version (a driver in the loop on dt7dof, growing lag) is
%   %   in commit 728fabd; its numbers are in
%   %   Documentation_VDClass_SteeringSubsystem.md, section 3.6
%   % * Panel 2 says the lag can matter more with a driver in the loop
%   %   (Sean, Q332 A; that section has the numbers)
%   % * Rebuilt on Sean's three panels (Q344, D270): the step; the same two
%   %   inputs into dt7dof, open loop; a driver tuned without the actuator,
%   %   then with it. One actuator throughout, 3 Hz bandwidth
%   % * Renamed from script_demo_VD_steeringLag: a lag usually means a pure
%   %   delay (Sean, 9:38 PM). Solid lines only, black without and orange
%   %   with the actuator in every panel; the gain is shown the same way in
%   %   every step of panel 3
%   % * Its results are stored in Data and loaded, so it starts at once
%   %   (Sean, 11:10 PM; D275)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number as the figure counts it; the degree axis of panel 3 is labeled

% TO-DO:
%
% (none)



%% Settings for this demo (EDIT HERE)
speed = 20;                          % m/s, held by a speed controller in panels 2 and 3
stepAngle = 2*pi/180;                % rad, road-wheel angle (2 deg: about 0.3 g, well within the tires' grip)
stepTime = 0.5;                      % s, when the step comes; straight driving before it
actuatorBandwidth = 3;               % Hz: where the actuator's response is down to 71 percent (-3 dB)
dampingRatio = 1;                    % critically damped: no overshoot (the bandwidth formula below is for 1)
previewTime = 0.3;                   % s: the driver looks this far ahead (0.3 s is 6 m at 20 m/s)
tunedGain = 0.7;                     % rad of steering per m of error: with previewTime, the smallest worst-case
                                     % error on this lane change without an actuator (about 100 settings tried, Q344)
gentleGain = 0.2;                    % rad/m: a more careful driver, for comparison
maxSteeringAngle = 30*pi/180;        % rad, the most the driver can ask for
deltaT = 0.005;                      % s
openLoopEndTime = 3;                 % s
closedLoopEndTime = 9;               % s
secondsPerStep = 5;                  % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_controllerSubsystemSteeringSecondOrder','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Steering actuator dynamics, and what they do to a car and its driver', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
% Computed once and stored in Data; loaded after that, so the demo starts at
% once. It is computed again when a setting below or the vehicle differs, or
% when demoRecompute is set to true first (after a change in the library)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
runsFile = fullfile('Data', 'demoData_steeringActuatorDynamics.mat');
resultSettings = struct('speed', speed, 'stepAngle', stepAngle, 'stepTime', stepTime, 'actuatorBandwidth', actuatorBandwidth,  ...
	'dampingRatio', dampingRatio, 'previewTime', previewTime, 'tunedGain', tunedGain,  ...
	'gentleGain', gentleGain, 'maxSteeringAngle', maxSteeringAngle, 'deltaT', deltaT,  ...
	'openLoopEndTime', openLoopEndTime, 'closedLoopEndTime', closedLoopEndTime, ...
	'vehicleParameters', loadedVehicle.vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
sceneData = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, Recompute=flagRecompute);

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 1: the steering: the road wheels are asked to step to %.3f rad (%.0f deg). Instantaneous ' ...
	'steering jumps there. Real wheels are turned there by an actuator, here %g Hz bandwidth and critically damped.'], ...
	stepAngle, stepAngle*180/pi, actuatorBandwidth)}, 2, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: open loop: the same two steering inputs into a four-wheel car (dt7dof) at %g m/s, with ' ...
	'nobody correcting. The actuator makes the car do the same thing, %.2f s later.'], speed, sceneData.YawRateDelay)}, ...
	2, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: closed loop: a driver steers in proportion (the gain) to the path error seen %g s ahead (the preview), ' ...
	'through a lane change at %g m/s. Same gain and preview without and with the actuator.'], previewTime, speed)}, ...
	3, secondsPerStep, drawStage(3))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_steeringActuatorDynamics', StartPanel=startPanel);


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
function sceneData = fcn_INTERNAL_computeResults(settings)
% Everything the panels show, from the settings at the top of this script
speed = settings.speed;
stepAngle = settings.stepAngle;
stepTime = settings.stepTime;
actuatorBandwidth = settings.actuatorBandwidth;
dampingRatio = settings.dampingRatio;
previewTime = settings.previewTime;
tunedGain = settings.tunedGain;
gentleGain = settings.gentleGain;
maxSteeringAngle = settings.maxSteeringAngle;
deltaT = settings.deltaT;
openLoopEndTime = settings.openLoopEndTime;
closedLoopEndTime = settings.closedLoopEndTime;
vehicleParameters = settings.vehicleParameters;


% The actuator. Its bandwidth is the frequency where it follows a sine at
% 71 percent of its size (-3 dB). Critically damped, that is
% sqrt(sqrt(2) - 1) = 0.64 times its natural frequency
actuatorParameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
actuatorParameters.DampingRatio = dampingRatio;
actuatorParameters.NaturalFrequency = actuatorBandwidth/sqrt(sqrt(2) - 1);   % Hz
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', actuatorParameters);

% 1. The step, through the actuator alone: one call per time step, the
% command held over the step; the actuator keeps its own states
times = (0:deltaT:openLoopEndTime)';
steeringCommands = stepAngle*(times >= stepTime - deltaT/1000);
actuatorAngles = zeros(numel(times), 1);   % rad, at each time
actuatorStates = [];
for ith_time = 1:numel(times)-1
	[~, actuatorStates] = fcn_VD_controllerSubsystemSteeringSecondOrder(steeringCommands(ith_time), ...
		actuatorStates, actuatorParameters, deltaT, FigNum=-1);
	actuatorAngles(ith_time+1) = actuatorStates.SteeringAngle;
end
timeTo90Percent = times(find(actuatorAngles >= 0.9*stepAngle, 1)) - stepTime;   % s after the step

% 2. The same two inputs into dt7dof, open loop: the steering is given in
% advance, and a speed controller keeps the car at its speed
speedParameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
speedParameters.TargetSpeed = speed;
speedKeeper = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', speedParameters);
openLoopInputs = [times steeringCommands zeros(size(times))];
startingStates = [speed 0 0 0 0 0];        % [U V r X Y Phi], wheels rolling freely
steeringChoices = {[], steeringActuator};  % instantaneous, then through the actuator
openLoop = cell(1,2);
for ith_run = 1:2
	states = fcn_VD_dt7dofRK4(startingStates, deltaT, [0 openLoopEndTime], openLoopInputs, vehicleParameters, ...
		TorqueController=speedKeeper, SteeringSubsystem=steeringChoices{ith_run}, FigNum=-1);
	openLoop{ith_run} = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);   % the states by name
end
finalYawRate = openLoop{1}.r(end);                                    % rad/s
halfwayTimes = cellfun(@(run) times(find(run.r >= 0.5*finalYawRate, 1)), openLoop);
yawRateDelay = diff(halfwayTimes);                                    % s, at half the final yaw rate
peakYawRates = cellfun(@(run) max(run.r), openLoop);                  % rad/s
nearestGaps = min(hypot(openLoop{1}.X - openLoop{2}.X', openLoop{1}.Y - openLoop{2}.Y'), [], 1);
gapBetweenPaths = max(nearestGaps(1:end - ceil(0.2/deltaT)));         % m, between the two curves on the road

% 3. Closed loop: a driver who looks previewTime ahead and steers in
% proportion to the error there, through a lane change. The same gain and
% preview without and with the actuator; then a gentler driver, the same
[lanePath, ~] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
lanePath = [lanePath; lanePath(end,:) + (1:150)'*[1 0]];              % straight road after it, to settle
gains = [tunedGain gentleGain];
closedLoop = cell(2,2);                                               % {gain, without / with the actuator}
for ith_gain = 1:2
	driver = struct('Type', 'lookAheadP', 'ReferencePath', lanePath, 'Parameters', ...
		struct('LookAheadDistance', speed*previewTime, 'ProportionalGain', gains(ith_gain), 'MaxSteeringAngle', maxSteeringAngle));
	for ith_run = 1:2
		[states, runTimes, inputsUsed] = fcn_VD_dt7dofRK4(startingStates, deltaT, [0 closedLoopEndTime], [0 0 0; closedLoopEndTime 0 0], ...
			vehicleParameters, SteeringController=driver, TorqueController=speedKeeper, ...
			SteeringSubsystem=steeringChoices{ith_run}, FigNum=-1);
		run = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
		lateralErrors = fcn_VD_pathTrackingError([run.X run.Y], lanePath, FigNum=-1);
		run.LateralOffset = -lateralErrors(:);                        % m, + when left of the path
		run.Steering = inputsUsed(:,1);                               % rad, what the tires got
		run.Times = runTimes;
		run.WorstError = max(abs(run.LateralOffset));
		run.EndError = max(abs(run.LateralOffset(runTimes >= closedLoopEndTime - 2)));   % m, over the last 2 s
		closedLoop{ith_gain, ith_run} = run;
	end
end
worstErrors = cellfun(@(run) run.WorstError, closedLoop);             % m, rows: gains; columns: without, with
endErrors = cellfun(@(run) run.EndError, closedLoop);

% What the drawing function needs, in one structure
sceneData = struct('Times', times, 'StepAngle', stepAngle, 'StepTime', stepTime, 'ActuatorAngles', actuatorAngles, ...
	'Bandwidth', actuatorBandwidth, 'NaturalFrequency', actuatorParameters.NaturalFrequency, 'TimeTo90Percent', timeTo90Percent, ...
	'OpenLoop', {openLoop}, 'YawRateDelay', yawRateDelay, 'GapBetweenPaths', gapBetweenPaths, 'PeakYawRates', peakYawRates, ...
	'FinalYawRate', finalYawRate, 'Speed', speed, 'LanePath', lanePath, 'ClosedLoop', {closedLoop}, 'Gains', gains, ...
	'WorstErrors', worstErrors, 'EndErrors', endErrors, 'PreviewTime', previewTime, 'MaxSteeringAngle', maxSteeringAngle);
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws one panel, from scratch: 1 the steering step against time; 2 the
% car's answer, open loop; 3 the driver's lane change, closed loop. The
% same two lines in every panel: black and thick without the actuator,
% orange and thin on top with it, so both show where they coincide
colors = [0 0 0; 0.85 0.33 0.10];
names = {'without actuator', sprintf('with actuator, %g Hz', sceneData.Bandwidth)};
switch stage
	case 1
		stepLines = fcn_INTERNAL_drawSteering(demoAxes, sceneData, stepIndex, colors, names);
	case 2
		stepLines = fcn_INTERNAL_drawOpenLoop(demoAxes, sceneData, stepIndex, colors, names);
	otherwise
		stepLines = fcn_INTERNAL_drawClosedLoop(demoAxes, sceneData, stepIndex, colors, names);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawSteering
function stepLines = fcn_INTERNAL_drawSteering(demoAxes, sceneData, stepIndex, colors, names)
% Panel 1: road-wheel angle against time, one large plot
stepAxes = fcn_INTERNAL_makeTiles(demoAxes, 1, 1);
stepAngle = sceneData.StepAngle;
plot(stepAxes, [0 sceneData.StepTime sceneData.StepTime sceneData.Times(end)], [0 0 stepAngle stepAngle], '-', ...
	'LineWidth', 4, 'Color', colors(1,:), 'DisplayName', names{1});
stepLines = {'Without the actuator, the road wheels are at the new angle the moment it is asked for.'};
if stepIndex > 1
	plot(stepAxes, sceneData.Times, sceneData.ActuatorAngles, '-', 'LineWidth', 2, 'Color', colors(2,:), 'DisplayName', names{2});
	stepLines = {sprintf(['With it: no overshoot, the same final angle, and 90 percent of the step after %.2f s. ' ...
		'(%g Hz bandwidth, critically damped, is a natural frequency of %.1f Hz.)'], sceneData.TimeTo90Percent, ...
		sceneData.Bandwidth, sceneData.NaturalFrequency)};
end
xlim(stepAxes, sceneData.StepTime + [-0.2 0.6]);
ylim(stepAxes, [-0.1 1.25]*stepAngle);
xlabel(stepAxes, 'Time [s]', 'Interpreter', 'none');
ylabel(stepAxes, 'Road-wheel angle [rad]', 'Interpreter', 'none');
legend(stepAxes, 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 10);
fcn_VD_plotAddDegreeAxis(stepAxes, Axis='y', FigNum=-1);
end % Ends fcn_INTERNAL_drawSteering

%% fcn_INTERNAL_drawOpenLoop
function stepLines = fcn_INTERNAL_drawOpenLoop(demoAxes, sceneData, stepIndex, colors, names)
% Panel 2: yaw rate and lateral velocity against time, and the path, side
% by side (Sean's 1 x 3 grid)
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 3);
times = sceneData.Times;
runs = sceneData.OpenLoop;
widths = [4 2];
for ith_run = 1:stepIndex
	details = {'-', 'LineWidth', widths(ith_run), 'Color', colors(ith_run,:), 'DisplayName', names{ith_run}};
	plot(tiles(1), times, runs{ith_run}.r, details{:});
	plot(tiles(2), times, runs{ith_run}.V, details{:});
	plot(tiles(3), runs{ith_run}.X, runs{ith_run}.Y, details{:});
end
% The same limits in both steps, so the second curve lands on a still plot
allVelocities = [runs{1}.V; runs{2}.V];
velocityRange = max(allVelocities) - min(allVelocities);
set(tiles(1), 'XLim', times([1 end]), 'YLim', [-0.05 1.35]*max(sceneData.PeakYawRates));
set(tiles(2), 'XLim', times([1 end]), 'YLim', [min(allVelocities) - 0.1*velocityRange, max(allVelocities) + 0.35*velocityRange]);
set(tiles(3), 'XLim', [0 1.05*max(runs{1}.X)], 'YLim', [-0.05 1.35]*max(runs{1}.Y));
titles = {'Yaw rate [rad/s]', 'Lateral velocity [m/s]', 'Path: Y [m] (stretched)'};
xLabels = {'Time [s]', 'Time [s]', 'X [m]'};
for ith_tile = 1:3
	title(tiles(ith_tile), titles{ith_tile}, 'Interpreter', 'none', 'FontSize', 10);
	xlabel(tiles(ith_tile), xLabels{ith_tile}, 'Interpreter', 'none');
	legend(tiles(ith_tile), 'Location', 'north', 'Interpreter', 'none', 'FontSize', 7);
end
if stepIndex == 1
	stepLines = {sprintf(['Without the actuator: the yaw rate overshoots to %.3f rad/s, then the car settles into a steady ' ...
		'turn of %.3f rad/s, %.1f g.'], sceneData.PeakYawRates(1), sceneData.FinalYawRate, ...
		sceneData.Speed*sceneData.FinalYawRate/9.81)};
else
	stepLines = {sprintf(['With it: the same overshoot (%.3f rad/s) and the same steady turn, %.2f s later. The paths are at most ' ...
		'%.1f m apart on the road after %g s.'], sceneData.PeakYawRates(2), sceneData.YawRateDelay, sceneData.GapBetweenPaths, times(end))};
end
end % Ends fcn_INTERNAL_drawOpenLoop

%% fcn_INTERNAL_drawClosedLoop
function stepLines = fcn_INTERNAL_drawClosedLoop(demoAxes, sceneData, stepIndex, colors, names)
% Panel 3: the path, the lateral error and the road-wheel angle, one under
% the other. Steps 1 and 2: the tuned driver without, then with the
% actuator. Step 3: a gentler driver, both
tiles = fcn_INTERNAL_makeTiles(demoAxes, 3, 1);
gainRow = 1 + (stepIndex == 3);
runs = sceneData.ClosedLoop(gainRow,:);
plot(tiles(1), sceneData.LanePath(:,1), sceneData.LanePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 8, 'DisplayName', 'the path to follow');
widths = [4 2];
for ith_run = 1:min(stepIndex,2)
	details = {'LineWidth', widths(ith_run), 'Color', colors(ith_run,:), 'DisplayName', names{ith_run}};
	plot(tiles(1), runs{ith_run}.X, runs{ith_run}.Y, '-', details{:});
	plot(tiles(2), runs{ith_run}.Times, runs{ith_run}.LateralOffset, '-', details{:});
	plot(tiles(3), runs{ith_run}.Times, runs{ith_run}.Steering, '-', details{:});
end
% The same limits in every step, so the steps can be compared
endTime = sceneData.ClosedLoop{1,1}.Times(end);
largestError = 1.15*max(sceneData.WorstErrors(:));
largestSteering = 1.15*max(cellfun(@(run) max(abs(run.Steering)), sceneData.ClosedLoop(:)));
set(tiles(1), 'XLim', [0 endTime*sceneData.Speed], 'YLim', [-0.7 max(sceneData.LanePath(:,2)) + 0.7]);
set(tiles(2), 'XLim', [0 endTime], 'YLim', largestError*[-1 1]);
set(tiles(3), 'XLim', [0 endTime], 'YLim', largestSteering*[-1 1]);
driverText = sprintf('gain %g rad/m, preview %g s', sceneData.Gains(gainRow), sceneData.PreviewTime);
titles = {['Driver: ' driverText '.  Path: Y [m] against X [m]'], 'Lateral offset from the path [m], + left', 'Road-wheel angle [rad] against time [s]'};
for ith_tile = 1:3
	title(tiles(ith_tile), titles{ith_tile}, 'Interpreter', 'none', 'FontSize', 9);
end
legend(tiles(1), 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 8);
fcn_VD_plotAddDegreeAxis(tiles(3), Axis='y', Label='Angle [deg]', FigNum=-1);
switch stepIndex
	case 1
		stepLines = {sprintf(['Driver with %s, tuned without the actuator (the best of about 100 settings). Without the ' ...
			'actuator: at most %.2f m off the path, and it settles.'], driverText, sceneData.WorstErrors(1,1))};
	case 2
		stepLines = {sprintf(['The same driver, %s. With the actuator: the steering arrives late, the driver overcorrects, and ' ...
			'the swings grow to the %.0f deg steering limit. Still %.2f m off in the last 2 s: it never settles.'], ...
			driverText, sceneData.MaxSteeringAngle*180/pi, sceneData.EndErrors(1,2))};
	otherwise
		stepLines = {sprintf(['A gentler driver, %s (%.2g times less gain). At most %.2f m off without the actuator, %.2f m with it, ' ...
			'and both settle. Tune with the actuator in the loop, or leave room for it.'], driverText, ...
			sceneData.Gains(1)/sceneData.Gains(2), sceneData.WorstErrors(2,1), sceneData.WorstErrors(2,2))};
end
end % Ends fcn_INTERNAL_drawClosedLoop

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel
%% fcn_INTERNAL_makeTiles
function tiles = fcn_INTERNAL_makeTiles(demoAxes, numberOfRows, numberOfColumns)
% Axes in rows and columns in the place of the navigator's axes, which
% deletes every axes tagged 'demoPanels_tile' before the next step
% (fcn_VD_demoPanels, DrawFcn). Numbered along the rows.
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
rowGap = 0.13*plotBox(4)*(numberOfRows > 1);
columnGap = 0.075*(numberOfColumns > 1);
tileWidth = (plotBox(3) - 0.04 - (numberOfColumns - 1)*columnGap)/numberOfColumns;
tileHeight = (0.96*plotBox(4) - (numberOfRows - 1)*rowGap)/numberOfRows;
tiles = gobjects(1, numberOfRows*numberOfColumns);
for ith_tile = 1:numel(tiles)
	column = mod(ith_tile - 1, numberOfColumns);
	row = floor((ith_tile - 1)/numberOfColumns);
	tiles(ith_tile) = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', ...
		[plotBox(1) + column*(tileWidth + columnGap), plotBox(2) + (numberOfRows - 1 - row)*(tileHeight + rowGap), tileWidth, tileHeight]);
	hold(tiles(ith_tile), 'on'); grid(tiles(ith_tile), 'on'); box(tiles(ith_tile), 'on');
end
end % Ends fcn_INTERNAL_makeTiles
