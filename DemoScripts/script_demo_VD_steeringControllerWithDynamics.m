%% script_demo_VD_steeringControllerWithDynamics
% Demo: tuning a driver for a car whose side force arrives late. Two
% things delay it: the steering actuator, and the distance a tire must
% roll before its force has built up (its relaxation length).
% Panel 1: the front tires' side force after a step of the steering,
% without either, with the actuator, and with both. Panel 2: the search
% for a driver (preview time and gain), first without these dynamics, then
% with both in the loop. Panel 3: the driver tuned without them, then the
% one tuned with them, through a lane change. Panel 4: the same two
% drivers in a more detailed car than the one they were tuned on.
%
% The search is fcn_VD_controllerDriverPathTune with its options
% SteeringSubsystem= and TireRelaxationLength= (W145, W149). Explained
% panel by panel in
% Documents/Documentation_VD_DemoExplanation_steeringControllerWithDynamics.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_steeringControllerWithDynamics
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 2; script_demo_VD_steeringControllerWithDynamics
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: forces in kN, distances in m, speeds in m/s, times in s (short
% delays in ms), angles in rad with deg beside them.
%
% This script was written on 2026_12_22 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringControllerWithDynamics
%   % * First write (W149, D272)
%   % * Its results are stored in Data and loaded, so it starts at once
%   %   (Sean, 11:10 PM; D275)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, the tables' titles give the unit of their numbers, and the axes'
%   % units are in square brackets

% TO-DO:
%
% (none)



%% Settings for this demo (EDIT HERE)
speed = 20;                                   % m/s
actuatorBandwidth = 3;                        % Hz, critically damped (as in script_demo_VD_steeringActuatorDynamics)
relaxationLength = "rollingRadius";           % the tire's rolling radius, about 0.3 m
previewTimes = [0.3 0.4 0.5 0.6 0.75];        % s, the search's rows
proportionalGains = [0.1 0.15 0.2 0.3 0.5 0.7];   % rad of steering per m of error, its columns
maxSteeringAngle = 30*pi/180;                 % rad, the most a driver can ask for
stepAngle = 2*pi/180;                         % rad, the steering step of panel 1
stepTime = 0.2;                               % s
deltaT = 0.01;                                % s
endTime = 9;                                  % s, panels 3 and 4
secondsPerStep = 6;                           % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_controllerDriverPathTune','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Tuning a driver with actuator dynamics and tire relaxation in the loop', demoLabel);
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
runsFile = fullfile('Data', 'demoData_steeringControllerWithDynamics.mat');
resultSettings = struct('speed', speed, 'actuatorBandwidth', actuatorBandwidth, 'relaxationLength', relaxationLength,  ...
	'previewTimes', previewTimes, 'proportionalGains', proportionalGains,  ...
	'maxSteeringAngle', maxSteeringAngle, 'stepAngle', stepAngle, 'stepTime', stepTime, 'deltaT', deltaT,  ...
	'endTime', endTime, ...
	'vehicleParameters', loadedVehicle.vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
sceneData = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, Recompute=flagRecompute);

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 1: Why the side force is late: the steering steps to %.3f rad (%.0f deg) at %g m/s. An actuator turns ' ...
	'the wheels (%g Hz), and a tire must roll about 0.3 m before its force is there.'], stepAngle, stepAngle*180/pi, speed, actuatorBandwidth)}, ...
	3, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({['Panel 2: Searching for a driver: every preview time with every gain, through a lane change. Numbers: the ' ...
	'largest path error [m]. Green settles; red does not.']}, 3, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: The drivers on the road, in the model they were tuned on (st2dof), at %g m/s.', speed)}, ...
	3, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({['Panel 4: Does it hold in a more detailed car? The same drivers, not retuned, in dt7dof: four tires that ' ...
	'can slide, and load transfer.']}, 3, secondsPerStep, drawStage(4))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_steeringControllerWithDynamics', StartPanel=startPanel);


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
actuatorBandwidth = settings.actuatorBandwidth;
relaxationLength = settings.relaxationLength;
previewTimes = settings.previewTimes;
proportionalGains = settings.proportionalGains;
maxSteeringAngle = settings.maxSteeringAngle;
stepAngle = settings.stepAngle;
stepTime = settings.stepTime;
deltaT = settings.deltaT;
endTime = settings.endTime;
vehicleParameters = settings.vehicleParameters;


% The two things that delay the side force
actuatorParameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
actuatorParameters.NaturalFrequency = actuatorBandwidth/sqrt(sqrt(2) - 1);   % Hz, critically damped
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', actuatorParameters);

% 1. A step of the steering into dt7dof, open loop: the front tires' side
% force without either, with the actuator, with both
stepFineTime = 0.002;                         % s, finer, to see the force build up
stepTimes = (0:stepFineTime:stepTime + 0.5)';
stepInputs = [stepTimes, stepAngle*(stepTimes >= stepTime - stepFineTime/10), zeros(size(stepTimes))];
dynamicsChoices = {[], []; steeringActuator, []; steeringActuator, relaxationLength};
frontForces = zeros(numel(stepTimes), 3);     % N, both front tires together
for ith_choice = 1:3
	[~, ~, ~, stepResults] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], stepFineTime, [0 stepTimes(end)], stepInputs, vehicleParameters, ...
		SteeringSubsystem=dynamicsChoices{ith_choice,1}, TireRelaxationLength=dynamicsChoices{ith_choice,2}, FigNum=-1);
	frontForces(:,ith_choice) = sum(stepResults.TireForcesLateral(:,[1 4]), 2);
end
halfForce = 0.5*max(frontForces(:,1));
halfForceDelays = arrayfun(@(column) stepTimes(find(frontForces(:,column) >= halfForce, 1)), 1:3) - stepTime;   % s after the step

% 2. The search: every preview time with every gain, on st2dof, through the
% standard lane change; first without the dynamics, then with both. A
% setting passes if it stays within 1 m and settles to 1 cm
scenario = struct('PathName', 'laneChange', 'Speed', speed);
baseParameters = struct('LookAheadTime', NaN, 'ProportionalGain', NaN, 'MaxSteeringAngle', maxSteeringAngle);
searchedGains = {'LookAheadTime', 'ProportionalGain'};
searchedValues = {previewTimes, proportionalGains};
[driverWithout, errorWithout, searchWithout] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, searchedGains, searchedValues, ...
	vehicleParameters, scenario, FigNum=-1);
[driverWith, errorWith, searchWith] = fcn_VD_controllerDriverPathTune('lookAheadP', baseParameters, searchedGains, searchedValues, ...
	vehicleParameters, scenario, SteeringSubsystem=steeringActuator, TireRelaxationLength=relaxationLength, FigNum=-1);
searchSize = [numel(previewTimes) numel(proportionalGains)];
passes = {reshape(searchWithout.FlagPass, searchSize), reshape(searchWith.FlagPass, searchSize)};
worstErrors = {reshape(searchWithout.WorstError, searchSize), reshape(searchWith.WorstError, searchSize)};   % m

% 3. The drives on st2dof, and 4. the same two drivers in dt7dof, which has
% four tires that can slide, load transfer and a speed that must be held
drivers = [driverWithout driverWith];
[lanePath, ~] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
lanePath = [lanePath; lanePath(end,:) + (1:150)'*[1 0]];                 % straight road after it, to settle
speedParameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
speedParameters.TargetSpeed = speed;
speedKeeper = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', speedParameters);
runDriver = [1 1 2];                          % the driver of each run: tuned without, the same, tuned with
runDynamics = {[], []; steeringActuator, relaxationLength; steeringActuator, relaxationLength};
drives = cell(2,3);                           % {st2dof / dt7dof, run}
for ith_run = 1:3
	thisDriver = struct('LookAheadDistance', speed*drivers(runDriver(ith_run)).LookAheadTime, ...
		'ProportionalGain', drivers(runDriver(ith_run)).ProportionalGain, 'MaxSteeringAngle', maxSteeringAngle);
	[states, ~, runTimes, steeringUsed] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], deltaT, [0 endTime], 'lookAheadP', lanePath, ...
		thisDriver, vehicleParameters, speed, SteeringSubsystem=runDynamics{ith_run,1}, TireRelaxationLength=runDynamics{ith_run,2}, FigNum=-1);
	drives{1,ith_run} = fcn_INTERNAL_describeDrive(fcn_VD_statesToStruct(states, 'st2dof', FigNum=-1), runTimes, steeringUsed, lanePath);
	[states, runTimes, inputsUsed] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], deltaT, [0 endTime], [0 0 0; endTime 0 0], vehicleParameters, ...
		SteeringController=struct('Type', 'lookAheadP', 'ReferencePath', lanePath, 'Parameters', thisDriver), TorqueController=speedKeeper, ...
		SteeringSubsystem=runDynamics{ith_run,1}, TireRelaxationLength=runDynamics{ith_run,2}, FigNum=-1);
	drives{2,ith_run} = fcn_INTERNAL_describeDrive(fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1), runTimes, inputsUsed(:,1), lanePath);
end
driveErrors = cellfun(@(drive) drive.WorstError, drives);                 % m
driveEndErrors = cellfun(@(drive) drive.EndError, drives);                % m, over the last 2 s

% What the drawing function needs, in one structure
sceneData = struct('StepTimes', stepTimes - stepTime, 'FrontForces', frontForces, 'HalfForceDelays', halfForceDelays, ...
	'PreviewTimes', previewTimes, 'Gains', proportionalGains, 'Passes', {passes}, 'WorstErrors', {worstErrors}, ...
	'Drivers', drivers, 'SearchErrors', [errorWithout errorWith], 'Drives', {drives}, 'DriveErrors', driveErrors, ...
	'DriveEndErrors', driveEndErrors, 'RunDriver', runDriver, 'EndTime', endTime);
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_describeDrive
function drive = fcn_INTERNAL_describeDrive(namedStates, runTimes, steering, lanePath)
% One drive, as the panels show it: its offset from the path (+ left), its
% steering, and its largest error, over the whole drive and the last 2 s
lateralErrors = fcn_VD_pathTrackingError([namedStates.X namedStates.Y], lanePath, FigNum=-1);
drive = struct('Times', runTimes, 'LateralOffset', -lateralErrors(:), 'Steering', steering, ...
	'WorstError', max(abs(lateralErrors)), 'EndError', max(abs(lateralErrors(runTimes >= runTimes(end) - 2))));
end % Ends fcn_INTERNAL_describeDrive

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws one panel, from scratch. The same colors throughout: black without
% the dynamics, orange with both and the driver tuned without them, blue
% with both and the driver tuned with them (green: the actuator alone)
colors = struct('Without', [0 0 0], 'With', [0.85 0.33 0.10], 'Tuned', [0 0.45 0.74], 'Actuator', [0.35 0.65 0.25]);
switch stage
	case 1
		stepLines = fcn_INTERNAL_drawForces(demoAxes, sceneData, stepIndex, colors);
	case 2
		stepLines = fcn_INTERNAL_drawSearch(demoAxes, sceneData, stepIndex, colors);
	otherwise
		stepLines = fcn_INTERNAL_drawDrives(demoAxes, sceneData, stage - 2, stepIndex, colors);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_driverText
function text = fcn_INTERNAL_driverText(driver)
% A driver's setting, the same way wherever it is shown
text = sprintf('gain %g rad/m, preview %g s', driver.ProportionalGain, driver.LookAheadTime);
end % Ends fcn_INTERNAL_driverText

%% fcn_INTERNAL_drawForces
function stepLines = fcn_INTERNAL_drawForces(demoAxes, sceneData, stepIndex, colors)
% Panel 1: the front tires' side force against time, one curve per step
forceAxes = fcn_INTERNAL_makeTiles(demoAxes, 1, 1);
lineColors = [colors.Without; colors.Actuator; colors.With];
names = {'without either', 'with the actuator', 'with the actuator and the tires'' relaxation'};
for ith_line = 1:stepIndex
	plot(forceAxes, sceneData.StepTimes, sceneData.FrontForces(:,ith_line)/1000, '-', 'LineWidth', 2.5, 'Color', lineColors(ith_line,:), 'DisplayName', names{ith_line});
end
xlim(forceAxes, [-0.05 0.4]);
ylim(forceAxes, [-0.1 1.25]*max(sceneData.FrontForces(:))/1000);
xlabel(forceAxes, 'Time after the step [s]'); ylabel(forceAxes, 'Side force of the two front tires [kN]');
legend(forceAxes, 'Location', 'southeast', 'FontSize', 9);
delays = 1000*sceneData.HalfForceDelays;
switch stepIndex
	case 1
		stepLines = {'Without either: the side force is there the moment the steering steps.'};
	case 2
		stepLines = {sprintf('With the actuator: half of that force is there after %.0f ms.', delays(2))};
	otherwise
		stepLines = {sprintf(['With the tires'' relaxation as well: after %.0f ms. The tires add %.0f ms, little next to the actuator, ' ...
			'but a driver has to live with the sum.'], delays(3), delays(3) - delays(2))};
end
end % Ends fcn_INTERNAL_drawForces

%% fcn_INTERNAL_drawSearch
function stepLines = fcn_INTERNAL_drawSearch(demoAxes, sceneData, stepIndex, colors)
% Panel 2: the two searches as tables of colored cells, side by side
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
titles = {'Without the dynamics: error [m]', 'With actuator and relaxation: error [m]'};
numRows = numel(sceneData.PreviewTimes); numColumns = numel(sceneData.Gains);
passColor = [0.78 0.92 0.76]; failColor = [0.97 0.76 0.73];
for ith_tile = 1:1 + (stepIndex > 1)
	for ith_row = 1:numRows
		for ith_column = 1:numColumns
			cellColor = failColor;
			if sceneData.Passes{ith_tile}(ith_row, ith_column)
				cellColor = passColor;
			end
			rectangle(tiles(ith_tile), 'Position', [ith_column - 0.5, ith_row - 0.5, 1, 1], 'FaceColor', cellColor, 'EdgeColor', 'w');
			text(tiles(ith_tile), ith_column, ith_row, sprintf('%.2f', sceneData.WorstErrors{ith_tile}(ith_row, ith_column)), ...
				'HorizontalAlignment', 'center', 'FontSize', 8);
		end
	end
end
% The driver tuned without the dynamics, in both tables; the other, in its own
fcn_INTERNAL_markDriver(tiles(1), sceneData, 1, colors.Without);
if stepIndex > 1
	fcn_INTERNAL_markDriver(tiles(2), sceneData, 1, colors.With);
end
if stepIndex > 2
	fcn_INTERNAL_markDriver(tiles(2), sceneData, 2, colors.Tuned);
end
for ith_tile = 1:2
	set(tiles(ith_tile), 'XLim', [0.5 numColumns + 0.5], 'YLim', [0.5 numRows + 0.5], 'XTick', 1:numColumns, 'XTickLabel', sceneData.Gains, ...
		'YTick', 1:numRows, 'YTickLabel', sceneData.PreviewTimes, 'XGrid', 'off', 'YGrid', 'off');
	xlabel(tiles(ith_tile), 'Gain [rad/m]'); ylabel(tiles(ith_tile), 'Preview time [s]');
	title(tiles(ith_tile), titles{ith_tile}, 'FontSize', 10);
end
if stepIndex == 1
	set(tiles(2), 'Visible', 'off'); set(findall(tiles(2), 'Type', 'text'), 'Visible', 'off');
end
switch stepIndex
	case 1
		stepLines = {sprintf('Without the dynamics every setting tried settles. The best (black frame): %s, %.3f m.', ...
			fcn_INTERNAL_driverText(sceneData.Drivers(1)), sceneData.SearchErrors(1))};
	case 2
		stepLines = {sprintf('With both, the high gains no longer settle. That includes the same driver (orange frame): %s.', ...
			fcn_INTERNAL_driverText(sceneData.Drivers(1)))};
	otherwise
		stepLines = {sprintf('The best driver with both in the loop (blue frame): %s, %.3f m. As good as before, at a lower gain and looking farther ahead.', ...
			fcn_INTERNAL_driverText(sceneData.Drivers(2)), sceneData.SearchErrors(2))};
end
end % Ends fcn_INTERNAL_drawSearch

%% fcn_INTERNAL_markDriver
function fcn_INTERNAL_markDriver(axesHandle, sceneData, driverNumber, color)
% A thick frame around a driver's cell
column = find(sceneData.Gains == sceneData.Drivers(driverNumber).ProportionalGain);
row = find(sceneData.PreviewTimes == sceneData.Drivers(driverNumber).LookAheadTime);
rectangle(axesHandle, 'Position', [column - 0.46, row - 0.46, 0.92, 0.92], 'EdgeColor', color, 'LineWidth', 3.5);
end % Ends fcn_INTERNAL_markDriver

%% fcn_INTERNAL_drawDrives
function stepLines = fcn_INTERNAL_drawDrives(demoAxes, sceneData, modelRow, stepIndex, colors)
% Panels 3 and 4: the offset from the path and the steering, one drive more
% per step; modelRow 1 is st2dof, 2 is dt7dof
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 1);
lineColors = [colors.Without; colors.With; colors.Tuned];
widths = [5 2 2];   % the first is thick, so it shows where the third lies on it
names = {'tuned without the dynamics, driving without them', 'tuned without them, driving with them', 'tuned with them, driving with them'};
drives = sceneData.Drives(modelRow,:);
for ith_run = [1 2 3]
	if ith_run > stepIndex
		continue
	end
	driverText = fcn_INTERNAL_driverText(sceneData.Drivers(sceneData.RunDriver(ith_run)));
	details = {'-', 'LineWidth', widths(ith_run), 'Color', lineColors(ith_run,:), 'DisplayName', sprintf('%s (%s)', names{ith_run}, driverText)};
	plot(tiles(1), drives{ith_run}.Times, drives{ith_run}.LateralOffset, details{:});
	plot(tiles(2), drives{ith_run}.Times, drives{ith_run}.Steering, details{:});
end
% The same limits in every step, so the steps can be compared
largestError = max(sceneData.DriveErrors(modelRow,:));
largestSteering = max(cellfun(@(drive) max(abs(drive.Steering)), drives));
set(tiles(1), 'XLim', [2 sceneData.EndTime], 'YLim', largestError*[-1.15 2.9]);
set(tiles(2), 'XLim', [2 sceneData.EndTime], 'YLim', 1.15*largestSteering*[-1 1]);
title(tiles(1), 'Lateral offset from the path [m], + left', 'FontSize', 9);
title(tiles(2), 'Road-wheel angle [rad] against time [s]', 'FontSize', 9);
legend(tiles(1), 'Location', 'north', 'FontSize', 8);
fcn_VD_plotAddDegreeAxis(tiles(2), Axis='y', Label='Angle [deg]', FigNum=-1);
errors = sceneData.DriveErrors(modelRow,:);
endErrors = sceneData.DriveEndErrors(modelRow,:);
switch stepIndex
	case 1
		stepLines = {sprintf('Tuned without the dynamics, driving without them: at most %.2f m off, and it settles.', errors(1))};
	case 2
		stepLines = {sprintf('The same driver with actuator and relaxation: the car weaves, up to %.2f m off, still %.2f m in the last 2 s.', errors(2), endErrors(2))};
	otherwise
		stepLines = {sprintf('The driver tuned with both in the loop, driving with both: at most %.2f m off, and it settles.', errors(3))};
end
end % Ends fcn_INTERNAL_drawDrives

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
