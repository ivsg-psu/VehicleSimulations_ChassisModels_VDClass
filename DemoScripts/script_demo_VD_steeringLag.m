%% script_demo_VD_steeringLag
% Demo: what steering lag means, and what it does to a car. The road
% wheels do not jump to the angle asked for: an actuator turns them there.
% Panel 1: a 5-degree step of the road-wheel angle, against time, as an
% ideal step and through a second-order position-tracking actuator (3.5 Hz,
% critically damped; then a fast 7 Hz one). Panel 2: the ideal step and the
% 3.5 Hz one, both into st2dof (linear tires) driving straight at 20 m/s:
% the car's motion is nearly the same, about a tenth of a second later.
%
% The actuator is fcn_VD_controllerSubsystemSteeringSecondOrder, put
% between the driver and the tires by the solvers' option
% SteeringSubsystem= (W010, D175). Explained panel by panel in
% Documents/Documentation_VDClass_DemoExplanation_SteeringLag.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_steeringLag
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 2; script_demo_VD_steeringLag
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
%
% This script was written on 2026_12_21 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.0 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringLag
%   % * First write (W010, card #3 stage 1, D241): the same driver and
%   %   lane change with no steering lag and with growing lag

%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringLag
%   % * Rebuilt on Sean's two panels: what lag means (a step, ideal and
%   %   through a second-order actuator), then both into st2dof at 20 m/s.
%   %   The first version (a driver in the loop on dt7dof, growing lag) is
%   %   in commit 728fabd; its numbers are in
%   %   Documentation_VDClass_SteeringSubsystem.md, section 3.6
%   % * Panel 2 says the lag can matter more with a driver in the loop
%   %   (Sean, Q332 A; that section has the numbers)

% TO-DO:
%
% (none)



%% Settings for this demo (EDIT HERE)
speed = 20;                          % m/s
stepAngle = 5*pi/180;                % rad, road-wheel angle (5 deg)
stepTime = 0.5;                      % s, when the step comes; straight driving before it
naturalFrequencies = [3.5 7];        % Hz: a usual steering actuator, then a fast one
dampingRatio = 1;                    % critically damped: no overshoot
maxSteeringRate = Inf;               % rad/s, the actuator's slew rate (Inf: no limit)
deltaT = 0.005;                      % s
endTime = 3;                         % s
secondsPerStep = 4;                  % how long each step shows while playing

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
goalText = sprintf('%s: Steering lag: what it is, and what it does to the car', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;

% 1. The step, ideal and through each actuator: one call per time step, the
% command held over the step; the actuator keeps its own states
times = (0:deltaT:endTime)';
steeringCommands = stepAngle*(times >= stepTime - deltaT/1000);
numberOfActuators = numel(naturalFrequencies);
actuatorAngles = zeros(numel(times), numberOfActuators);   % rad, at each time
actuatorParameters = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
actuatorParameters.DampingRatio = dampingRatio;
actuatorParameters.MaxSteeringRate = maxSteeringRate;
timesTo90Percent = zeros(1, numberOfActuators);            % s after the step
for ith_actuator = 1:numberOfActuators
	actuatorParameters.NaturalFrequency = naturalFrequencies(ith_actuator);
	actuatorStates = [];
	for ith_time = 1:numel(times)-1
		[~, actuatorStates] = fcn_VD_controllerSubsystemSteeringSecondOrder(steeringCommands(ith_time), ...
			actuatorStates, actuatorParameters, deltaT, FigNum=-1);
		actuatorAngles(ith_time+1, ith_actuator) = actuatorStates.SteeringAngle;
	end
	timesTo90Percent(ith_actuator) = times(find(actuatorAngles(:,ith_actuator) >= 0.9*stepAngle, 1)) - stepTime;
end

% 2. The same step into the car: st2dof (linear tires) at a constant speed,
% straight until the step. The "driver" only makes the step; it does not
% watch the road. The solver puts the actuator between the two
stepDriver = @(vehicleState, referencePath, controllerParameters) ...
	controllerParameters.StepAngle*(vehicleState.X >= controllerParameters.StepStation);   % straight driving: X = speed x time
stepParameters = struct('StepAngle', stepAngle, 'StepStation', speed*(stepTime - deltaT/2));
actuatorParameters.NaturalFrequency = naturalFrequencies(1);
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', actuatorParameters);
straightRoad = [0 0; 1000 0];
[statesIdeal, ~, steeringIdeal] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 endTime], ...
	stepDriver, straightRoad, stepParameters, vehicleParameters, speed, FigNum=-1);
[statesLagged, ~, steeringLagged] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 endTime], ...
	stepDriver, straightRoad, stepParameters, vehicleParameters, speed, SteeringSubsystem=steeringActuator, FigNum=-1);
ideal = fcn_VD_statesToStruct(statesIdeal, 'st2dof', FigNum=-1);     % the states by name
lagged = fcn_VD_statesToStruct(statesLagged, 'st2dof', FigNum=-1);

% How different they are
finalYawRates = [ideal.r(end) lagged.r(end)];                         % rad/s
halfwayTimes = [times(find(ideal.r >= 0.5*ideal.r(end), 1)) times(find(lagged.r >= 0.5*ideal.r(end), 1))];
yawRateDelay = diff(halfwayTimes);                                    % s, at half the final yaw rate
largestPathGap = max(hypot(ideal.X - lagged.X, ideal.Y - lagged.Y));  % m, at the same time
nearestGaps = min(hypot(ideal.X - lagged.X', ideal.Y - lagged.Y'), [], 1);
gapBetweenPaths = max(nearestGaps(1:end - ceil(0.2/deltaT)));         % m, between the two curves on the road
lateralAcceleration = speed*ideal.r(end)/9.81;                        % g, once steady

% What the drawing function needs, in one structure
sceneData = struct('Times', times, 'StepAngle', stepAngle, 'StepTime', stepTime, 'ActuatorAngles', actuatorAngles, ...
	'NaturalFrequencies', naturalFrequencies, 'SteeringIdeal', steeringIdeal, 'SteeringLagged', steeringLagged, ...
	'Ideal', ideal, 'Lagged', lagged, 'YawRateDelay', yawRateDelay, 'LargestPathGap', largestPathGap, ...
	'GapBetweenPaths', gapBetweenPaths, 'FinalYawRates', finalYawRates, 'LateralAcceleration', lateralAcceleration, ...
	'TimesTo90Percent', timesTo90Percent, 'Speed', speed);

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['1. What steering lag means: the road wheels are asked to step to %.3f rad (%.0f deg). An ideal ' ...
	'steering jumps there. A real one is turned there by an actuator that tracks the position, and arrives late.'], ...
	stepAngle, stepAngle*180/pi)}, 1 + numberOfActuators, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['2. Both steps into the same car: st2dof with linear tires, driving straight at %g m/s until ' ...
	'the step. The actuator hardly changes what the car does, only when: about %.2f s later. ' ...
	'With a driver steering by what the car does, the same lag can matter more.'], speed, yawRateDelay)}, ...
	2, secondsPerStep, drawStage(2))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_steeringLag', StartPanel=startPanel);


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
% Draws one panel, from scratch: 1 the steering step against time (the
% ideal, then one actuator more per step); 2 the car's answer (the ideal
% steering, then the lagging one)
colors = [0 0 0; 0.85 0.33 0.10; 0 0.45 0.74];   % ideal; 3.5 Hz; 7 Hz
if stage == 1
	stepLines = fcn_INTERNAL_drawSteps(demoAxes, sceneData, stepIndex, colors);
else
	stepLines = fcn_INTERNAL_drawCar(demoAxes, sceneData, stepIndex, colors);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawSteps
function stepLines = fcn_INTERNAL_drawSteps(demoAxes, sceneData, stepIndex, colors)
% Panel 1: road-wheel angle against time, one large plot
stepAxes = fcn_INTERNAL_makeTiles(demoAxes, 1, 1);
stepAngle = sceneData.StepAngle;
plot(stepAxes, [0 sceneData.StepTime sceneData.StepTime sceneData.Times(end)], [0 0 stepAngle stepAngle], '--', ...
	'LineWidth', 2, 'Color', colors(1,:), 'DisplayName', 'ideal: the step asked for');
stepLines = {'Ideal: the road wheels are at the new angle the moment it is asked for.'};
for ith_actuator = 1:(stepIndex - 1)
	thisFrequency = sceneData.NaturalFrequencies(ith_actuator);
	plot(stepAxes, sceneData.Times, sceneData.ActuatorAngles(:,ith_actuator), '-', 'LineWidth', 2.5, ...
		'Color', colors(ith_actuator + 1,:), 'DisplayName', sprintf('through an actuator, %g Hz', thisFrequency));
	stepLines = {sprintf(['Actuator, %g Hz, critically damped: no overshoot, the same final angle, and 90 percent of ' ...
		'the step after %.2f s.'], thisFrequency, sceneData.TimesTo90Percent(ith_actuator))};
end
xlim(stepAxes, sceneData.StepTime + [-0.2 0.6]);
ylim(stepAxes, [-0.1 1.25]*stepAngle);
xlabel(stepAxes, 'Time [s]', 'Interpreter', 'none');
ylabel(stepAxes, 'Road-wheel angle [rad]', 'Interpreter', 'none');
legend(stepAxes, 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 9);
fcn_VD_plotAddDegreeAxis(stepAxes, Axis='y', FigNum=-1);
end % Ends fcn_INTERNAL_drawSteps

%% fcn_INTERNAL_drawCar
function stepLines = fcn_INTERNAL_drawCar(demoAxes, sceneData, stepIndex, colors)
% Panel 2: the steering, the yaw rate and the lateral velocity against
% time, and the path on the road
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 2);
times = sceneData.Times;
runs = {sceneData.Ideal, sceneData.Lagged};
steering = {sceneData.SteeringIdeal, sceneData.SteeringLagged};
styles = {'--', '-'};
names = {'ideal steering', sprintf('with the %g Hz actuator', sceneData.NaturalFrequencies(1))};
for ith_run = 1:stepIndex
	details = {styles{ith_run}, 'LineWidth', 2, 'Color', colors(ith_run,:), 'DisplayName', names{ith_run}};
	stairs(tiles(1), times, steering{ith_run}, details{:});
	plot(tiles(2), times, runs{ith_run}.r, details{:});
	plot(tiles(3), times, runs{ith_run}.V, details{:});
	plot(tiles(4), runs{ith_run}.X, runs{ith_run}.Y, details{:});
end
% The same limits in both steps, so the second curve lands on a still plot
allYawRates = [runs{1}.r; runs{2}.r];
allVelocities = [runs{1}.V; runs{2}.V];
set(tiles(1), 'XLim', times([1 end]), 'YLim', [-0.1 1.6]*sceneData.StepAngle);
set(tiles(2), 'XLim', times([1 end]), 'YLim', [-0.1 1.2]*max(allYawRates));
set(tiles(3), 'XLim', times([1 end]), 'YLim', [min(allVelocities) max(allVelocities)] + 0.15*(max(allVelocities) - min(allVelocities))*[-1 1]);
axis(tiles(4), 'equal');
xlim(tiles(4), [0 1.1*max(runs{2}.X)]);
labels = {'Road-wheel angle [rad]', 'Yaw rate [rad/s]', 'Lateral velocity [m/s]', 'Y [m]'};
titles = {'Steering', 'Yaw rate', 'Lateral velocity at the CG', 'Path on the road'};
for ith_tile = 1:4
	ylabel(tiles(ith_tile), labels{ith_tile}, 'Interpreter', 'none');
	title(tiles(ith_tile), titles{ith_tile}, 'Interpreter', 'none', 'FontSize', 9);
	if ith_tile < 4
		xlabel(tiles(ith_tile), 'Time [s]', 'Interpreter', 'none');
	else
		xlabel(tiles(ith_tile), 'X [m]', 'Interpreter', 'none');
	end
end
legend(tiles(1), 'Location', 'northwest', 'Interpreter', 'none', 'FontSize', 7);
if stepIndex == 1
	stepLines = {sprintf(['Ideal steering: the car turns in and settles into a steady turn of %.2f rad/s, %.1f g. No real tire ' ...
		'holds that; linear tires do, which makes this model the quickest to answer the steering.'], ...
		sceneData.FinalYawRates(1), sceneData.LateralAcceleration)};
else
	stepLines = {sprintf(['With the actuator: the same steady turn, %.2f s later. The two paths are at most %.1f m apart ' ...
		'on the road after %.1f s of driving.'], sceneData.YawRateDelay, sceneData.GapBetweenPaths, times(end))};
end
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_makeTiles
function tiles = fcn_INTERNAL_makeTiles(demoAxes, numberOfRows, numberOfColumns)
% Axes in rows and columns in the place of the navigator's axes, which
% deletes every axes tagged 'demoPanels_tile' before the next step
% (fcn_VD_demoPanels, DrawFcn). Numbered along the rows.
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
rowGap = 0.20*plotBox(4)*(numberOfRows > 1);
columnGap = 0.13*(numberOfColumns > 1);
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
