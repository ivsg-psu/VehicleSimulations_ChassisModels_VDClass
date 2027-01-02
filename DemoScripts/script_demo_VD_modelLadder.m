%% script_demo_VD_modelLadder
% Demo: models from simple to detailed (D030). The same steering, at the
% same speed, goes into three vehicle models, one rung of the ladder at a
% time:
%
%   1. Point mass         a dot that moves forward and turns at a yaw rate
%                         it is given (it has no steering at all)
%   2. Kinematic bicycle  the same dot, plus one rule: steering sets the
%                         yaw rate, yaw rate = speed x tan(steering)/wheelbase
%   3. st2dof             a bicycle with mass, yaw inertia and tires; a tire
%                         makes sideways force only when it slips
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_modelLadder
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_modelLadder
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m and yaw rates in rad/s.
%
% This script was written on 2026_12_06 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_modelLadder
%   % * First write (W033, D030): menu item "Models from simple to
%   %   detailed", one narrative figure (L010)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_modelLadder
%   % * States read by name (st2dof.Y, st2dof.r), not by column number
%   %   (W006)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first, then played as panels by fcn_VD_demoPanels (goal,
%   % setup, one panel per rung, the low-speed check, summary); each panel
%   % redraws the scene from scratch, so the reader can step back and
%   % forward; demoStartPanel opens it at a chosen panel. The story strip
%   % and demoPauseSeconds are gone (the navigator's speed buttons replace
%   % them); the narration wraps to the figure's width (D158).

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)
% - "Lag" only for a pure delay: actuators and tires have
%   dynamics (L038, W148); words only

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, and the summary names the panels

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
% The steering: a standard test case (names: fcn_VD_fillStandardTestCase)
steeringCaseName = 'singleSine';         % one sine period, like a lane change
steeringAmplitudeDegrees = 3;            % road-wheel angle
speed = 20;                              % m/s (about 45 mph)
speedLow = 5;                            % m/s, the same run at a low speed, for comparison
secondsPerStep = 3;                      % how long each panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_st2dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: models from simple to detailed, the same steering into three', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The same steering and speed for every model
testCase = fcn_VD_fillStandardTestCase(steeringCaseName, AmplitudeDegrees=steeringAmplitudeDegrees, FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
steeringInputsVsTime = testCase.SteeringInputsVsTime;   % [t, steering in rad]
deltaT = testCase.DeltaT;
timeInterval = testCase.TimeInterval;
wheelbase = vehicleParameters.DistancesWheelbase;

% 1. Point mass: it turns at the yaw rate it is given. A point mass has no
% steering, so it is given the yaw rate a kinematic bicycle would have
% with this steering: speed x tan(steering)/wheelbase.
yawRateInputsVsTime = [steeringInputsVsTime(:,1), speed*tan(steeringInputsVsTime(:,2))/wheelbase];
[pointMassStates, timePointMass] = fcn_VD_kinematicPointMassRK4([0 0 0], deltaT, timeInterval, ...
	yawRateInputsVsTime, struct('U', speed), -1);
pointMass = fcn_VD_statesToStruct(pointMassStates, 'kinematicPointMass', FigNum=-1);   % states by name: [X Y Phi]

% 2. Kinematic bicycle: steering sets the yaw rate
kinematicParameters = struct('U', speed, 'L', wheelbase);
[bicycleStates, timeBicycle, steeringBicycle] = fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, timeInterval, ...
	steeringInputsVsTime, kinematicParameters, -1);
bicycle = fcn_VD_statesToStruct(bicycleStates, 'kinematicBicycle', FigNum=-1);
yawRateBicycle = speed*tan(steeringBicycle)/wheelbase;
gapKinematic = max(abs(bicycle.Y - interp1(timePointMass, pointMass.Y, timeBicycle)));

% 3. st2dof: mass, yaw inertia, and tires that must slip. States [V r X Y
% Phi]: lateral velocity, yaw rate, position, yaw angle
[st2dofStates, timeSt2dof] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, ...
	vehicleParameters, speed, -1);
st2dof = fcn_VD_statesToStruct(st2dofStates, 'st2dof', FigNum=-1);

% How far apart do the kinematic and st2dof models end, here and at a low
% speed? (The first, positive, peak of each: the sine's two lobes have
% equal size.)
endGap = bicycle.Y(end) - st2dof.Y(end);
[peakKinematic, peakIndexKinematic] = max(yawRateBicycle);
[peakSt2dof, peakIndexSt2dof] = max(st2dof.r);
peakDelay = timeSt2dof(peakIndexSt2dof) - timeBicycle(peakIndexKinematic);
bicycleLow = fcn_VD_statesToStruct(fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, timeInterval, steeringInputsVsTime, ...
	struct('U', speedLow, 'L', wheelbase), -1), 'kinematicBicycle', FigNum=-1);
st2dofLow = fcn_VD_statesToStruct(fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, ...
	vehicleParameters, speedLow, -1), 'st2dof', FigNum=-1);
endGapLow = bicycleLow.Y(end) - st2dofLow.Y(end);

% What the drawing function needs, in one structure
sceneData.Steering = steeringInputsVsTime;
sceneData.PointMass = pointMass;
sceneData.YawRatePointMass = yawRateInputsVsTime;
sceneData.Bicycle = bicycle;
sceneData.TimeBicycle = timeBicycle;
sceneData.YawRateBicycle = yawRateBicycle;
sceneData.St2dof = st2dof;
sceneData.TimeSt2dof = timeSt2dof;
sceneData.BicycleLow = bicycleLow;
sceneData.St2dofLow = st2dofLow;
sceneData.YawRateBicycleLow = speedLow*tan(steeringBicycle)/wheelbase;
sceneData.Speed = speed;
sceneData.SpeedLow = speedLow;
sceneData.ModelColors = {[0.6 0.6 0.6], [0.85 0.33 0.10], [0 0.45 0.74]};

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): how much model does a simulation need? The same steering, at the same speed, goes into three models of growing detail, one rung of the "model ladder" at a time.'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2 (setup): the same steering for every model: %s, %g deg at the road wheels, ' ...
	'at %g m/s (%.0f mph), from %g s to %g s.'], steeringCaseName, steeringAmplitudeDegrees, speed, ...
	speed/0.44704, timeInterval(1), timeInterval(2))}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: rung 1, the point mass (thick grey): a dot that turns at the yaw rate it is given (it has no steering, so it is given the yaw rate a kinematic bicycle would have).'}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: rung 2, the kinematic bicycle (orange, thin): lies ON the point mass (largest gap %.1g m). ' ...
	'It is the point mass plus one rule: steering sets the yaw rate.'], gapKinematic)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: rung 3, st2dof (blue): its tires make sideways force only when they slip, so its yaw ' ...
	'rate peaks %.2f s later and at %.0f%% of the kinematic one. It ends %.2f m from the kinematic path.'], ...
	peakDelay, 100*peakSt2dof/peakKinematic, abs(endGap))}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: the same steering at %g m/s (axes rescaled to this shorter, gentler run): the kinematic ' ...
	'and st2dof paths end only %.2f m apart, and their yaw rates nearly match. At low speed a kinematic model is enough.'], ...
	speedLow, abs(endGapLow))}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7 (summary): at %g m/s the two kinematic models are the same model said two ways (panel 4); ' ...
	'the first real difference, %.2f m sideways, comes from tires and inertia (panel 5). At %g m/s it is %.2f m (panel 6).'], ...
	speed, abs(endGap), speedLow, abs(endGapLow)); ...
	'Notice: the st2dof yaw rate comes later and is smaller: a tire must slip before it pushes (panel 5).'}, ...
	1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_modelLadder', StartPanel=startPanel);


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
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, ~)
% Draws the scene up to a stage (1 the goal: the steering alone; 2 the
% setup; 3 the point mass; 4 the kinematic bicycle; 5 st2dof; 6 the
% low-speed runs, on their own scale) into two tiles that take the place
% of demoAxes: the paths on top, the yaw rates below.
stepLines = {};
modelColors = sceneData.ModelColors;
[pathAxes, yawAxes] = fcn_INTERNAL_makeTiles(demoAxes);
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]  (stretched)');
xlabel(yawAxes, 'Time [s]'); ylabel(yawAxes, 'Yaw rate [rad/s]');   % degrees on the right (card #44, D187)

if stage >= 6
	% The low-speed runs travel a quarter as far and turn more gently, so
	% they get axes of their own scale
	plot(pathAxes, sceneData.BicycleLow.X, sceneData.BicycleLow.Y, '-', 'Color', modelColors{2}, 'LineWidth', 2, ...
		'DisplayName', sprintf('kinematic bicycle, %g m/s', sceneData.SpeedLow));
	plot(pathAxes, sceneData.St2dofLow.X, sceneData.St2dofLow.Y, '-', 'Color', modelColors{3}, 'LineWidth', 2, ...
		'DisplayName', sprintf('st2dof, %g m/s', sceneData.SpeedLow));
	plot(yawAxes, sceneData.TimeBicycle, sceneData.YawRateBicycleLow, '-', 'Color', modelColors{2}, ...
		'LineWidth', 2, 'DisplayName', sprintf('kinematic bicycle, %g m/s', sceneData.SpeedLow));
	plot(yawAxes, sceneData.TimeSt2dof, sceneData.St2dofLow.r, '-', 'Color', modelColors{3}, 'LineWidth', 2, ...
		'DisplayName', sprintf('st2dof, %g m/s', sceneData.SpeedLow));
	xlim(pathAxes, [0 max(sceneData.BicycleLow.X)]);
	xlim(yawAxes, sceneData.Steering([1 end],1)');
	legend(pathAxes, 'Location', 'northwest', 'FontSize', 8);
	legend(yawAxes, 'Location', 'southwest', 'FontSize', 8);
	fcn_VD_plotAddDegreeAxis(yawAxes, FigNum=-1);
	return
end
xlim(pathAxes, [0 max(sceneData.PointMass.X)]);
ylim(pathAxes, [-1 1.15*max(abs([sceneData.PointMass.Y; sceneData.St2dof.Y]))+0.5]);
xlim(yawAxes, sceneData.Steering([1 end],1)');
peakYawRate = max(abs(sceneData.YawRateBicycle));
ylim(yawAxes, 1.2*peakYawRate*[-1 1]);

% Stages 1 and 2: the steering every model gets, drawn faintly on the yaw
% axes (scaled to the yaw rate's peak), so the input is in view
steeringScaled = sceneData.Steering(:,2)/max(abs(sceneData.Steering(:,2)))*peakYawRate;
plot(yawAxes, sceneData.Steering(:,1), steeringScaled, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1, ...
	'DisplayName', 'steering (shape only)');

if stage >= 3
	plot(pathAxes, sceneData.PointMass.X, sceneData.PointMass.Y, '-', 'Color', modelColors{1}, 'LineWidth', 5, ...
		'DisplayName', '1. point mass');
	plot(yawAxes, sceneData.YawRatePointMass(:,1), sceneData.YawRatePointMass(:,2), '-', 'Color', modelColors{1}, ...
		'LineWidth', 5, 'DisplayName', '1. point mass (yaw rate given)');
end
if stage >= 4
	plot(pathAxes, sceneData.Bicycle.X, sceneData.Bicycle.Y, '-', 'Color', modelColors{2}, 'LineWidth', 2, ...
		'DisplayName', '2. kinematic bicycle');
	plot(yawAxes, sceneData.TimeBicycle, sceneData.YawRateBicycle, '-', 'Color', modelColors{2}, ...
		'LineWidth', 2, 'DisplayName', '2. kinematic bicycle');
end
if stage >= 5
	plot(pathAxes, sceneData.St2dof.X, sceneData.St2dof.Y, '-', 'Color', modelColors{3}, 'LineWidth', 2, ...
		'DisplayName', '3. st2dof');
	plot(yawAxes, sceneData.TimeSt2dof, sceneData.St2dof.r, '-', 'Color', modelColors{3}, 'LineWidth', 2, ...
		'DisplayName', '3. st2dof');
end
if stage >= 3
	legend(pathAxes, 'Location', 'northwest', 'FontSize', 8);
end
% (lower left: the yaw rates are still zero there, so no curve is hidden)
legend(yawAxes, 'Location', 'southwest', 'FontSize', 8);
fcn_VD_plotAddDegreeAxis(yawAxes, FigNum=-1);
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makeTiles
function [pathAxes, yawAxes] = fcn_INTERNAL_makeTiles(demoAxes)
% Two tiles in the place of the navigator's axes, the paths above the yaw
% rates. The navigator deletes every axes tagged 'demoPanels_tile' before
% the next step, and shows its own axes again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
gapHeight = 0.07;
tileHeight = (plotBox(4) - gapHeight)/2;
pathAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2)+tileHeight+gapHeight plotBox(3) tileHeight]);
yawAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2) plotBox(3) tileHeight]);
hold(pathAxes, 'on'); grid(pathAxes, 'on');
hold(yawAxes, 'on'); grid(yawAxes, 'on');
end % Ends fcn_INTERNAL_makeTiles
