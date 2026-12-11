% script_demo_VD_plotting.m
% Plotting: every fcn_VD_plot* time-history function on ONE run. A driver
% (a look-ahead steering controller) takes dt7dof through a lane change at
% 20 m/s and brakes lightly halfway through, over a wet patch, so every
% signal moves. Then
% each plotting function draws into its own tile of one figure:
%
%   where it went and how fast  fcn_VD_plotTrajectory, ...TimeLongitudinalVelocity,
%                               ...TimeLateralVelocity
%   how it turned               ...TimeYawRate, ...TimeYaw
%   what the driver did         ...TimeSteeringInputs, ...TimeWheelTorque
%   what the body felt          ...TimeLongitudinalAcceleration, ...TimeLateralAcceleration
%   the wheels                  ...TimeWheelSpeed, ...TimeWheelSlip
%   the tires                   ...TimeSlipAngle, ...TimeNormalForce,
%                               ...TimeLongitudinalTireForce, ...TimeLateralTireForce,
%                               ...TimeAligningMoment, ...TimeFriction
%
% The point to take away: the last input of every one of them is EITHER a
% figure number (as before: its own figure) OR an axes handle (a tile or a
% subplot of your own figure, W051), for example
%   fcn_VD_plotTimeYawRate(timeHistory, yawRate, yawRateAxes)
%
% dt7dof returns the states, inputs, accelerations and the friction under
% each wheel. The tire signals (slips, loads, forces) are found again
% after the run, step by step, by the same dt7dof tire functions.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_plotting
%   % * First write (W051, W033 menu item "Plotting"): one narrative figure
%   %   (L010), every plotting function drawing into a tile
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_plotting
%   % * States read by name (vehicle.r, vehicle.X), not by column number
%   %   (W006); the closing story line shows the named form

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% Settings (EDIT HERE)
speed = 20;                          % m/s at the start
lookAheadTime = 0.75;                % s: look-ahead distance = speed x time
proportionalGain = 10^(-1.25);       % rad of steering per m of look-ahead error
brakeTorque = -1000;                 % N-m, all four wheels together (negative brakes)
brakeStart = 2;                      % s
brakeEnd = 3.5;                      % s
patchFriction = 0.5;                 % a wet patch on a dry road...
patchStart = 50;                     % m along the path: ...where the braking starts
patchLength = 20;                    % m
deltaT = 0.01;                       % s
endTime = 6;                         % s
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The one run (dt7dof, closed-loop steering, open-loop braking)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
referencePath = [referencePath; referencePath(end,:) + 150*[1 0]];   % straight road after it
controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
	struct('LookAheadDistance', speed*lookAheadTime, 'ProportionalGain', proportionalGain, 'MaxSteeringAngle', 30*pi/180));
% [time steering totalTorque]: the steering column is not used (the driver steers)
inputsVsTime = [0 0 0; brakeStart 0 0; brakeStart+deltaT 0 brakeTorque; brakeEnd 0 brakeTorque; ...
	brakeEnd+deltaT 0 0; endTime 0 0];
% The road: dry, with one wet patch across the lane (the friction under
% each wheel is looked up every step, and returned)
roadSurface = fcn_VD_fillStandardRoadSurface('icePatch', LowFriction=patchFriction, PatchStart=patchStart, ...
	PatchLength=patchLength, ReferencePath=referencePath, FigNum=-1);
[states, timeHistory, inputsUsed, runResults] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], deltaT, [0 endTime], ...
	inputsVsTime, vehicleParameters, SteeringController=controller, RoadSurface=roadSurface, FigNum=-1);
% The outputs share one time grid (trimmed to the shortest, to be safe)
numPoints = min([size(states,1), numel(timeHistory), size(inputsUsed,1), size(runResults.Acceleration,1), ...
	size(runResults.FrictionAtWheels,1)]);
states = states(1:numPoints,:);
timeHistory = timeHistory(1:numPoints);
inputsUsed = inputsUsed(1:numPoints,:);
bodyAcceleration = runResults.Acceleration(1:numPoints,:);     % [ax ay], m/s^2
frictionAtWheels = runResults.FrictionAtWheels(1:numPoints,:);  % [FL FR RL RR]
% The states by name (vehicle.U, vehicle.X, ...), instead of by column
vehicle = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
wheelSpeeds = [vehicle.omegaFL vehicle.omegaFR vehicle.omegaRL vehicle.omegaRR];   % rad/s, [FL FR RL RR]

%% The tire signals, found again from the run, one step at a time
% The same tire functions dt7dof is built from; the loads use the previous
% step's accelerations, as in the model
brushVehicle = runResults.Vehicle;
flatRoad = struct('grade', 0, 'bank_angle', 0);
slipAngles = zeros(numPoints, 4);
wheelSlips = zeros(numPoints, 4);
normalForces = zeros(numPoints, 4);
longitudinalTireForces = zeros(numPoints, 4);
lateralTireForces = zeros(numPoints, 4);
aligningMoments = zeros(numPoints, 4);
for ith_point = 1:numPoints
	U = vehicle.U(ith_point); V = vehicle.V(ith_point); r = vehicle.r(ith_point);
	wheelOmega = wheelSpeeds(ith_point,:)';
	steeringAngles = inputsUsed(ith_point,1)*[1; 1; 0; 0];   % front wheels steer
	frictionHere = frictionAtWheels(ith_point,:)';
	thisSlipAngle = fcn_VD_dt7dofSlipAngles(U, V, r, steeringAngles, brushVehicle);
	thisWheelSlip = fcn_VD_dt7dofWheelSlips(U, V, r, wheelOmega, steeringAngles, brushVehicle);
	thisNormalForce = fcn_VD_dt7dofNormalForces(bodyAcceleration(max(ith_point-1,1),1:2)', brushVehicle, flatRoad, 'both');
	thisTireForce = fcn_VD_dt7dofTireForcesBrush(thisSlipAngle, thisWheelSlip, thisNormalForce, frictionHere, brushVehicle);
	slipAngles(ith_point,:) = thisSlipAngle';
	wheelSlips(ith_point,:) = thisWheelSlip';
	normalForces(ith_point,:) = thisNormalForce';
	longitudinalTireForces(ith_point,:) = thisTireForce(:,1)';
	lateralTireForces(ith_point,:) = thisTireForce(:,2)';
	aligningMoments(ith_point,:) = fcn_VD_dt7dofAligningMomentsBrush(thisSlipAngle, thisNormalForce, frictionHere, brushVehicle)';
end

%% The one figure: a story line on top, then one tile per plotting function
figPlotting = figure(1); clf(figPlotting);
set(figPlotting, 'Name', 'Plotting', 'NumberTitle', 'off');
tilesPlotting = tiledlayout(figPlotting, 6, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
storyAxes = nexttile(tilesPlotting, [1 4]);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 9, 'Interpreter', 'none');

storyLines = {sprintf(['The run: a look-ahead driver takes dt7dof through the %s path at %g m/s, braking ' ...
	'(%g N-m) from %g to %g s over a wet patch; %d steps. Each tile is one fcn_VD_plot* function, given that tile''s axes ' ...
	'as its last input.'], pathInfo.Name, speed, brakeTorque, brakeStart, brakeEnd, numPoints)};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 1. Where it went and how fast
trajectoryAxes = nexttile(tilesPlotting, [1 2]);
fcn_VD_plotTrajectory([vehicle.X vehicle.Y], trajectoryAxes);
plot(trajectoryAxes, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1, 'DisplayName', 'reference path');
axis(trajectoryAxes, 'normal');   % the lane change is long and narrow: stretch it to see it
xlim(trajectoryAxes, [0 max(vehicle.X)]);
ylim(trajectoryAxes, [min(vehicle.Y) - 1, max(vehicle.Y) + 1]);
fcn_INTERNAL_tidyTile(trajectoryAxes, 'fcn_VD_plotTrajectory');
longitudinalVelocityAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeLongitudinalVelocity(timeHistory, vehicle.U, longitudinalVelocityAxes);
fcn_INTERNAL_tidyTile(longitudinalVelocityAxes, 'fcn_VD_plotTimeLongitudinalVelocity');
lateralVelocityAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeLateralVelocity(timeHistory, vehicle.V, lateralVelocityAxes);
fcn_INTERNAL_tidyTile(lateralVelocityAxes, 'fcn_VD_plotTimeLateralVelocity');
storyLines{end+1} = sprintf(['1. Where and how fast: fcn_VD_plotTrajectory([X Y], axes) and the dashed reference ' ...
	'path added to the same axes; U falls from %.1f to %.1f m/s while braking.'], vehicle.U(1), min(vehicle.U));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. How it turned
yawRateAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeYawRate(timeHistory, vehicle.r, yawRateAxes);
fcn_INTERNAL_tidyTile(yawRateAxes, 'fcn_VD_plotTimeYawRate');
yawAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeYaw(timeHistory, vehicle.Phi, yawAxes);
fcn_INTERNAL_tidyTile(yawAxes, 'fcn_VD_plotTimeYaw');

%% 3. What the driver did
steeringAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeSteeringInputs(timeHistory, inputsUsed(:,1), steeringAxes);
fcn_INTERNAL_tidyTile(steeringAxes, 'fcn_VD_plotTimeSteeringInputs');
wheelTorqueAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeWheelTorque(timeHistory, inputsUsed(:,2:5), wheelTorqueAxes);
fcn_INTERNAL_tidyTile(wheelTorqueAxes, 'fcn_VD_plotTimeWheelTorque');
storyLines{end+1} = sprintf(['2-3. How it turned, and what the driver did: yaw rate up to %.1f deg/s; steering ' ...
	'up to %.1f deg; the brake torque, split over the four wheels.'], max(abs(vehicle.r))*180/pi, ...
	max(abs(inputsUsed(:,1)))*180/pi);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 4. What the body felt
longitudinalAccelerationAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeLongitudinalAcceleration(timeHistory, bodyAcceleration(:,1), longitudinalAccelerationAxes);
fcn_INTERNAL_tidyTile(longitudinalAccelerationAxes, 'fcn_VD_plotTimeLongitudinalAcceleration');
lateralAccelerationAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeLateralAcceleration(timeHistory, bodyAcceleration(:,2), lateralAccelerationAxes);
fcn_INTERNAL_tidyTile(lateralAccelerationAxes, 'fcn_VD_plotTimeLateralAcceleration');

%% 5. The wheels
wheelSpeedAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeWheelSpeed(timeHistory, wheelSpeeds, wheelSpeedAxes);
fcn_INTERNAL_tidyTile(wheelSpeedAxes, 'fcn_VD_plotTimeWheelSpeed');
wheelSlipAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeWheelSlip(timeHistory, wheelSlips, wheelSlipAxes);
fcn_INTERNAL_tidyTile(wheelSlipAxes, 'fcn_VD_plotTimeWheelSlip');
storyLines{end+1} = sprintf(['4-5. What the body felt, and the wheels: ax down to %.2f m/s^2, ay up to %.2f m/s^2; ' ...
	'wheel slip down to %.3f while braking (four lines: FL FR RL RR).'], min(bodyAcceleration(:,1)), ...
	max(abs(bodyAcceleration(:,2))), min(wheelSlips(:)));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 6. The tires
slipAngleAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeSlipAngle(timeHistory, slipAngles, slipAngleAxes);
fcn_INTERNAL_tidyTile(slipAngleAxes, 'fcn_VD_plotTimeSlipAngle');
normalForceAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeNormalForce(timeHistory, normalForces, normalForceAxes);
fcn_INTERNAL_tidyTile(normalForceAxes, 'fcn_VD_plotTimeNormalForce');
longitudinalTireForceAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeLongitudinalTireForce(timeHistory, longitudinalTireForces, longitudinalTireForceAxes);
fcn_INTERNAL_tidyTile(longitudinalTireForceAxes, 'fcn_VD_plotTimeLongitudinalTireForce');
lateralTireForceAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeLateralTireForce(timeHistory, lateralTireForces, lateralTireForceAxes);
fcn_INTERNAL_tidyTile(lateralTireForceAxes, 'fcn_VD_plotTimeLateralTireForce');
aligningMomentAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeAligningMoment(timeHistory, aligningMoments, aligningMomentAxes);
fcn_INTERNAL_tidyTile(aligningMomentAxes, 'fcn_VD_plotTimeAligningMoment');
frictionAxes = nexttile(tilesPlotting);
fcn_VD_plotTimeFriction(timeHistory, frictionAtWheels, frictionAxes);
fcn_INTERNAL_tidyTile(frictionAxes, 'fcn_VD_plotTimeFriction');
storyLines{end+1} = sprintf(['6. The tires: slip angles up to %.2f deg, loads from %.0f to %.0f N, and the forces ' ...
	'and aligning moments they make; the friction under each wheel, %.2f, drops to %.2f on the wet patch ' ...
	'(front wheels first, then rear).'], max(abs(slipAngles(:)))*180/pi, min(normalForces(:)), ...
	max(normalForces(:)), max(frictionAtWheels(:)), min(frictionAtWheels(:)));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);
storyLines{end+1} = ['To use: the last input is a figure number (its own figure, as before) or an axes handle ' ...
	'(a tile, as here): fcn_VD_plotTimeYawRate(timeHistory, vehicle.r, yawRateAxes).'];
fcn_INTERNAL_tellStory(storyText, storyLines, 0);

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

%% fcn_INTERNAL_tidyTile
function fcn_INTERNAL_tidyTile(axesHandle, functionName)
% The plotting functions use large fonts, sized for a figure of their own;
% in a small tile they are made smaller, and the tile is titled with the
% function that drew it. (The axes stay the caller's to change.)
set(axesHandle, 'FontSize', 7);
set(axesHandle.XLabel, 'FontSize', 8);
set(axesHandle.YLabel, 'FontSize', 8);
title(axesHandle, functionName, 'FontSize', 8, 'Interpreter', 'none');
legendHandle = axesHandle.Legend;
if ~isempty(legendHandle)
	set(legendHandle, 'FontSize', 6, 'Location', 'best');
end
end % Ends fcn_INTERNAL_tidyTile
