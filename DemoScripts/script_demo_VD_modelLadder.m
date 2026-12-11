% script_demo_VD_modelLadder.m
% Models from simple to detailed (D030): the same steering, at the same
% speed, goes into three vehicle models, one rung of the ladder at a time,
% and the story is told on ONE figure that fills in as the demo goes:
%
%   1. Point mass         a dot that moves forward and turns at a yaw rate
%                         it is given (it has no steering at all)
%   2. Kinematic bicycle  the same dot, plus one rule: steering sets the
%                         yaw rate, yaw rate = speed x tan(steering)/wheelbase
%   3. st2dof             a bicycle with mass, yaw inertia and tires; a tire
%                         makes sideways force only when it slips
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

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

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% Settings (EDIT HERE)
% The steering: a standard test case (names: fcn_VD_fillStandardTestCase)
steeringCaseName = 'singleSine';         % one sine period, like a lane change
steeringAmplitudeDegrees = 3;            % road-wheel angle
speed = 20;                              % m/s (about 45 mph)
speedLow = 5;                            % m/s, the same run at a low speed, for comparison
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The one figure: the paths on top, the yaw rates below
figLadder = figure(1); clf(figLadder);
set(figLadder, 'Name', 'Models from simple to detailed', 'NumberTitle', 'off');
tilesLadder = tiledlayout(figLadder, 5, 1, 'TileSpacing', 'compact');
storyAxes = nexttile(tilesLadder);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'none');
pathAxes = nexttile(tilesLadder, [2 1]);
hold(pathAxes, 'on'); grid(pathAxes, 'on');
yawAxes = nexttile(tilesLadder, [2 1]);
hold(yawAxes, 'on'); grid(yawAxes, 'on');
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]  (stretched)');
xlabel(yawAxes, 'Time [s]'); ylabel(yawAxes, 'Yaw rate [deg/s]');
modelColors = {[0.6 0.6 0.6], [0.85 0.33 0.10], [0 0.45 0.74]};

%% The same steering and speed for every model
testCase = fcn_VD_fillStandardTestCase(steeringCaseName, AmplitudeDegrees=steeringAmplitudeDegrees, FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
steeringInputsVsTime = testCase.SteeringInputsVsTime;   % [t, steering in rad]
deltaT = testCase.DeltaT;
timeInterval = testCase.TimeInterval;
wheelbase = vehicleParameters.DistancesWheelbase;
storyLines = {sprintf(['The same steering for every model: %s, %g deg at the road wheels, ' ...
	'at %g m/s (%.0f mph), from %g to %g s.'], steeringCaseName, steeringAmplitudeDegrees, speed, ...
	speed/0.44704, timeInterval(1), timeInterval(2))};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 1. Point mass: it turns at the yaw rate it is given
% A point mass has no steering, so it is given the yaw rate a kinematic
% bicycle would have with this steering: speed x tan(steering)/wheelbase.
yawRateInputsVsTime = [steeringInputsVsTime(:,1), speed*tan(steeringInputsVsTime(:,2))/wheelbase];
[pointMassStates, timePointMass] = fcn_VD_kinematicPointMassRK4([0 0 0], deltaT, timeInterval, ...
	yawRateInputsVsTime, struct('U', speed), -1);
pointMass = fcn_VD_statesToStruct(pointMassStates, 'kinematicPointMass', FigNum=-1);   % states by name: [X Y Phi]
plot(pathAxes, pointMass.X, pointMass.Y, '-', 'Color', modelColors{1}, 'LineWidth', 5, ...
	'DisplayName', '1. point mass');
plot(yawAxes, yawRateInputsVsTime(:,1), yawRateInputsVsTime(:,2)*180/pi, '-', 'Color', modelColors{1}, ...
	'LineWidth', 5, 'DisplayName', '1. point mass (yaw rate given)');
legend(pathAxes, 'Location', 'southeast'); legend(yawAxes, 'Location', 'northeast');
storyLines{end+1} = '1. Point mass (thick grey): a dot that turns at the yaw rate it is given.';
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. Kinematic bicycle: steering sets the yaw rate
kinematicParameters = struct('U', speed, 'L', wheelbase);
[bicycleStates, timeBicycle, steeringBicycle] = fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, timeInterval, ...
	steeringInputsVsTime, kinematicParameters, -1);
bicycle = fcn_VD_statesToStruct(bicycleStates, 'kinematicBicycle', FigNum=-1);
plot(pathAxes, bicycle.X, bicycle.Y, '--', 'Color', modelColors{2}, 'LineWidth', 2, ...
	'DisplayName', '2. kinematic bicycle');
plot(yawAxes, timeBicycle, speed*tan(steeringBicycle)/wheelbase*180/pi, '--', 'Color', modelColors{2}, ...
	'LineWidth', 2, 'DisplayName', '2. kinematic bicycle');
gapKinematic = max(abs(bicycle.Y - interp1(timePointMass, pointMass.Y, timeBicycle)));
storyLines{end+1} = sprintf(['2. Kinematic bicycle (dashed): lies ON the point mass (largest gap %.1g m). ' ...
	'It is the point mass plus one rule: steering sets the yaw rate.'], gapKinematic);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 3. st2dof: mass, yaw inertia, and tires that must slip
% States [V r X Y Phi]: lateral velocity, yaw rate, position, yaw angle
[st2dofStates, timeSt2dof] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, ...
	vehicleParameters, speed, -1);
st2dof = fcn_VD_statesToStruct(st2dofStates, 'st2dof', FigNum=-1);
plot(pathAxes, st2dof.X, st2dof.Y, '-', 'Color', modelColors{3}, 'LineWidth', 2, ...
	'DisplayName', '3. st2dof');
plot(yawAxes, timeSt2dof, st2dof.r*180/pi, '-', 'Color', modelColors{3}, 'LineWidth', 2, ...
	'DisplayName', '3. st2dof');

% How far apart do the kinematic and st2dof models end, here and at a low speed?
endGap = bicycle.Y(end) - st2dof.Y(end);
% (the first, positive, peak of each: the sine's two lobes have equal size)
[peakKinematic, peakIndexKinematic] = max(speed*tan(steeringBicycle)/wheelbase);
[peakSt2dof, peakIndexSt2dof] = max(st2dof.r);
bicycleLow = fcn_VD_statesToStruct(fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, timeInterval, steeringInputsVsTime, ...
	struct('U', speedLow, 'L', wheelbase), -1), 'kinematicBicycle', FigNum=-1);
st2dofLow = fcn_VD_statesToStruct(fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, steeringInputsVsTime, ...
	vehicleParameters, speedLow, -1), 'st2dof', FigNum=-1);
endGapLow = bicycleLow.Y(end) - st2dofLow.Y(end);
storyLines{end+1} = sprintf(['3. st2dof (blue): its tires make sideways force only when they slip, so its yaw ' ...
	'rate peaks %.2f s later and at %.0f%% of the kinematic one.'], timeSt2dof(peakIndexSt2dof) - ...
	timeBicycle(peakIndexKinematic), 100*peakSt2dof/peakKinematic);
storyLines{end+1} = sprintf(['   It ends %.2f m from the kinematic path at %g m/s; at %g m/s the same steering ' ...
	'leaves only %.2f m (run with speed = %g to see it).'], abs(endGap), speed, speedLow, abs(endGapLow), speedLow);
fprintf(1, '%s\n', storyLines{end-1});   % (tellStory prints only the newest line)
fcn_INTERNAL_tellStory(storyText, storyLines, 0);
title(pathAxes, sprintf('The same steering into three models, %g m/s: the simple ones agree, the tires make the difference', ...
	speed));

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

%% fcn_INTERNAL_tellStory
function fcn_INTERNAL_tellStory(storyText, storyLines, pauseSeconds)
% Shows the story so far on the figure and prints its newest line, then
% waits so it can be read
set(storyText, 'String', storyLines);
fprintf(1, '%s\n', storyLines{end});
drawnow;
if pauseSeconds > 0
	pause(pauseSeconds);
end
end % Ends fcn_INTERNAL_tellStory
