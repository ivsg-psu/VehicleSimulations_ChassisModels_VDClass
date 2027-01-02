%% script_demo_VD_tireRelaxation
% Demo: what a tire's relaxation length means, and what it does to a car. A
% tire does not make its force the instant its slip changes: it must first
% roll some distance, its relaxation length. Panel 1: one tire, its slip
% angle stepped, at two speeds: over the distance rolled the two forces
% build up alike, over time the slow one takes longer. Panel 2: the same
% steering step, through the 3.5 Hz steering actuator, into st2dof (linear
% tires) at both speeds, with and without the tires' relaxation: the slow car is
% changed the most, and not much.
%
% It is the solvers' option TireRelaxationLength= (W131, D261), here
% "rollingRadius", the tire's rolling radius (an estimate). Explained panel by
% panel in Documents/Documentation_VD_DemoExplanation_tireRelaxation.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_tireRelaxation
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 2; script_demo_VD_tireRelaxation
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, forces in N and times in s.
%
% This script was written on 2026_12_22 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tireRelaxation
%   % * First write (W131, Q336 A), in the style of
%   %   script_demo_VD_steeringActuatorDynamics
%   % * One rolling radius in place of one circumference, which made the
%   %   slow car swing for seconds; the steering through its actuator, not
%   %   a jump; solid lines on panel 2 (Sean, B016, Q339 A)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)
% - "Lag" only for a pure delay: actuators and tires have
%   dynamics (L038, W148); words only

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, and a unit on every number

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
speeds = [20 5];                     % m/s: the first is shown first in panel 1
relaxationLength = "rollingRadius";  % or a number in m
slipAngleStep = 0.02;                % rad, panel 1
frictionCoefficient = 0.75;          % panel 1
steeringStep = 2*pi/180;             % rad, road-wheel angle, panel 2 (2 deg)
stepTime = 0.5;                      % s, when the steering steps; straight driving before it
deltaT = 0.005;                      % s
endTime = 2.5;                       % s
secondsPerStep = 4;                  % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_tireRelaxationLength','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Tire relaxation length: what it is, and what it does to the car', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;
axleValues = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);                  % [front; rear]
lengthInMeters = fcn_VD_tireRelaxationLength(relaxationLength, axleValues.Re(:));        % m, [front; rear]
numberOfSpeeds = numel(speeds);

% 1. One front tire at its static load: the slip angle steps, the tire
% model's force steps with it, and the force on the ground follows
tireLoad = axleValues.m*9.81*axleValues.b/axleValues.L/2;                                % N
steadyForces = fcn_VD_tireModel('brush', [slipAngleStep 0], tireLoad, frictionCoefficient, vehicleParameters.TireFront, FigNum=-1);
steadyForce = abs(steadyForces(2));                                                      % N, its size
oneTurn = 2*pi*axleValues.Re(1);                                                         % m, one full turn of the tire
tireRuns = struct('Times', cell(1, numberOfSpeeds), 'Distances', [], 'Forces', []);
for ith_speed = 1:numberOfSpeeds
	tireTimes = linspace(0, oneTurn/speeds(ith_speed), 501)';                    % s after the slip step
	tireRuns(ith_speed).Times = tireTimes;
	tireRuns(ith_speed).Distances = speeds(ith_speed)*tireTimes;                         % m rolled
	tireRuns(ith_speed).Forces = fcn_VD_tireRelaxation(tireTimes, steadyForce*ones(size(tireTimes)), lengthInMeters(1), ...
		speeds(ith_speed), InitialForce=0, FigNum=-1);
end
timeConstants = lengthInMeters(1)./speeds;                                               % s, to 63 percent
shareAfterOneTurn = 100*(1 - exp(-oneTurn/lengthInMeters(1)));                            % percent of the steady force

% 2. The same steering step into the car: st2dof (linear tires) at each
% speed, straight until the step, through the 3.5 Hz steering actuator
% (script_demo_VD_steeringActuatorDynamics), without and with the tires' relaxation. The "driver"
% only makes the step; it does not watch the road
stepDriver = @(vehicleState, referencePath, controllerParameters) ...
	controllerParameters.StepAngle*(vehicleState.X >= controllerParameters.StepStation);   % straight driving: X = speed x time
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, ...
	'Parameters', fcn_VD_controllerSubsystemSteeringSecondOrder("defaults"));
times = (0:deltaT:endTime)';
carRuns = cell(2, numberOfSpeeds);           % (1 without, 2 with relaxation; speed)
overshoots = zeros(2, numberOfSpeeds);       % percent of the steady yaw rate
halfwayTimes = zeros(2, numberOfSpeeds);     % s after the step, to half the steady yaw rate
steadyYawRates = zeros(1, numberOfSpeeds);   % rad/s
for ith_speed = 1:numberOfSpeeds
	speed = speeds(ith_speed);
	stepParameters = struct('StepAngle', steeringStep, 'StepStation', speed*(stepTime - deltaT/2));
	% The steady yaw rate of the linear car: derivatives are zero there
	[stateMatrix, inputMatrix] = fcn_VD_st2dofStateSpace(vehicleParameters, speed, -1);
	steadyMotion = -stateMatrix\(inputMatrix*[steeringStep; 0]);                         % [V; r]
	steadyYawRates(ith_speed) = steadyMotion(2);
	for ith_case = 1:2
		if ith_case == 1
			carStates = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 endTime], stepDriver, [0 0; 1000 0], ...
				stepParameters, vehicleParameters, speed, SteeringSubsystem=steeringActuator, FigNum=-1);
		else
			carStates = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 endTime], stepDriver, [0 0; 1000 0], ...
				stepParameters, vehicleParameters, speed, SteeringSubsystem=steeringActuator, TireRelaxationLength=relaxationLength, FigNum=-1);
		end
		carRuns{ith_case, ith_speed} = fcn_VD_statesToStruct(carStates, 'st2dof', FigNum=-1);   % the states by name
		yawRates = carRuns{ith_case, ith_speed}.r;
		overshoots(ith_case, ith_speed) = 100*max(max(yawRates)/steadyMotion(2) - 1, 0);
		halfwayTimes(ith_case, ith_speed) = times(find(yawRates >= 0.5*steadyMotion(2), 1)) - stepTime;
	end
end
[~, slowest] = min(speeds);
[~, fastest] = max(speeds);

% What the drawing functions need, in one structure
sceneData = struct('Speeds', speeds, 'LengthInMeters', lengthInMeters(1),'ShareAfterOneTurn', shareAfterOneTurn,  'SteadyForce', steadyForce, 'TireRuns', {tireRuns}, ...
	'TimeConstants', timeConstants, 'Times', times, 'CarRuns', {carRuns}, 'Overshoots', overshoots, 'HalfwayTimes', halfwayTimes, ...
	'SteadyYawRates', steadyYawRates, 'PanelOrder', [slowest fastest]);

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 1: a tire makes its force only after rolling some distance, its relaxation length (here %.2f m, its ' ...
	'rolling radius). The slip angle steps to %.2f rad: the tire model''s force steps at once, the force on the ground follows.'], ...
	lengthInMeters(1), slipAngleStep)}, numberOfSpeeds, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: relaxation changes a slow car the most, and even that one little. The same %.0f deg steering step at %g m/s and ' ...
	'%g m/s, turned by the 3.5 Hz steering actuator (st2dof, linear tires, nobody correcting the steering).'], ...
	steeringStep*180/pi, speeds(slowest), speeds(fastest))}, ...
	2, secondsPerStep, drawStage(2))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_tireRelaxation', StartPanel=startPanel);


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
% Draws one panel, from scratch: 1 one tire's force after a slip step (one
% speed more per step); 2 the car's answer (without relaxation, then with it)
if stage == 1
	stepLines = fcn_INTERNAL_drawTire(demoAxes, sceneData, stepIndex);
else
	stepLines = fcn_INTERNAL_drawCar(demoAxes, sceneData, stepIndex);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawTire
function stepLines = fcn_INTERNAL_drawTire(demoAxes, sceneData, stepIndex)
% Panel 1: the force against the distance rolled (left) and time (right)
speedColors = [0 0.45 0.74; 0.85 0.33 0.10];
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
largestTime = max(arrayfun(@(run) run.Times(end), sceneData.TireRuns));
plot(tiles(1), [0 sceneData.TireRuns(1).Distances(end)], sceneData.SteadyForce*[1 1], 'k-', 'LineWidth', 1.5, 'DisplayName', 'the tire model: at once');
plot(tiles(2), [0 largestTime], sceneData.SteadyForce*[1 1], 'k-', 'LineWidth', 1.5);
for ith_speed = 1:stepIndex
	thisRun = sceneData.TireRuns(ith_speed);
	details = {'LineWidth', 5 - 2.5*(ith_speed - 1), 'Color', speedColors(ith_speed,:)};   % the first wider, to show under the second
	plot(tiles(1), thisRun.Distances, thisRun.Forces, '-', details{:}, 'DisplayName', sprintf('on the ground, %g m/s', sceneData.Speeds(ith_speed)));
	plot(tiles(2), thisRun.Times, thisRun.Forces, '-', details{:});
	plot(tiles(2), sceneData.TimeConstants(ith_speed), (1 - exp(-1))*sceneData.SteadyForce, 'ko', 'MarkerFaceColor', speedColors(ith_speed,:), 'MarkerSize', 7);
end
plot(tiles(1), sceneData.LengthInMeters, (1 - exp(-1))*sceneData.SteadyForce, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 8, 'LineWidth', 1.5, ...
	'DisplayName', sprintf('63%% after %.2f m', sceneData.LengthInMeters));
xlim(tiles(1), [0 sceneData.TireRuns(1).Distances(end)]);
xlim(tiles(2), [0 largestTime]);
xlabel(tiles(1), 'Distance rolled since the slip step [m]', 'Interpreter', 'none');
xlabel(tiles(2), 'Time since the slip step [s]', 'Interpreter', 'none');
titles = {'Over distance', 'Over time'};
for ith_tile = 1:2
	ylim(tiles(ith_tile), [0 1.15]*sceneData.SteadyForce);
	ylabel(tiles(ith_tile), 'Size of the lateral force [N]', 'Interpreter', 'none');
	title(tiles(ith_tile), titles{ith_tile}, 'Interpreter', 'none', 'FontSize', 10);
end
legend(tiles(1), 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 8);
if stepIndex == 1
	stepLines = {sprintf('At %g m/s the force is 63%% of the way there after %.3f s, and %.1f%% after one full turn of the tire (where the plots end).', ...
		sceneData.Speeds(1), sceneData.TimeConstants(1), sceneData.ShareAfterOneTurn)};
else
	stepLines = {sprintf(['At %g m/s the force needs the same distance, so the curves on the left lie on each other; ' ...
		'in time it needs %.3f s instead of %.3f s.'], sceneData.Speeds(stepIndex), sceneData.TimeConstants(stepIndex), sceneData.TimeConstants(1))};
end
end % Ends fcn_INTERNAL_drawTire

%% fcn_INTERNAL_drawCar
function stepLines = fcn_INTERNAL_drawCar(demoAxes, sceneData, stepIndex)
% Panel 2: one column per speed (slow, fast): the yaw rate against time,
% and the path on the road; without relaxation, then with it
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 2);
caseColors = [0 0 0; 0.85 0.33 0.10];
lineWidths = [4 2];   % both solid (Sean); the first wider, to show under the second
names = {'no relaxation', sprintf('relaxation length %.2f m', sceneData.LengthInMeters)};
for ith_column = 1:2
	thisSpeed = sceneData.PanelOrder(ith_column);
	yawAxes = tiles(ith_column);
	pathAxes = tiles(ith_column + 2);
	for ith_case = 1:stepIndex
		thisRun = sceneData.CarRuns{ith_case, thisSpeed};
		details = {'-', 'LineWidth', lineWidths(ith_case), 'Color', caseColors(ith_case,:), 'DisplayName', names{ith_case}};
		plot(yawAxes, sceneData.Times, thisRun.r, details{:});
		plot(pathAxes, thisRun.X, thisRun.Y, details{:});
	end
	% The same limits in both steps, so the second curve lands on a still plot
	bothRuns = [sceneData.CarRuns{:, thisSpeed}];
	xlim(yawAxes, sceneData.Times([1 end]));
	ylim(yawAxes, [-0.1 1.35]*sceneData.SteadyYawRates(thisSpeed));
	xlim(pathAxes, [0 1.02*max([bothRuns.X], [], 'all')]);
	ylim(pathAxes, [-0.05 1.15]*max([bothRuns.Y], [], 'all'));
	title(yawAxes, sprintf('%g m/s', sceneData.Speeds(thisSpeed)), 'Interpreter', 'none', 'FontSize', 10);
	xlabel(yawAxes, 'Time [s]', 'Interpreter', 'none');
	ylabel(yawAxes, 'Yaw rate [rad/s]', 'Interpreter', 'none');
	xlabel(pathAxes, 'X [m]', 'Interpreter', 'none');
	ylabel(pathAxes, 'Y [m] (stretched)', 'Interpreter', 'none');
end
legend(tiles(2), 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 8);
slow = sceneData.PanelOrder(1); fast = sceneData.PanelOrder(2);
if stepIndex == 1
	stepLines = {sprintf('Tires without relaxation: the yaw rate passes its steady value by %.0f%% at %g m/s and %.0f%% at %g m/s.', ...
		sceneData.Overshoots(1,slow), sceneData.Speeds(slow), sceneData.Overshoots(1,fast), sceneData.Speeds(fast))};
else
	addedDelays = 1000*(sceneData.HalfwayTimes(2,:) - sceneData.HalfwayTimes(1,:));   % ms
	stepLines = {sprintf(['With relaxation: the turn builds %.0f ms later at %g m/s and %.0f ms later at %g m/s; the yaw rate passes its ' ...
		'steady value by %.0f%% and %.0f%%, and settles.'], addedDelays(slow), sceneData.Speeds(slow), addedDelays(fast), ...
		sceneData.Speeds(fast), sceneData.Overshoots(2,slow), sceneData.Overshoots(2,fast))};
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
