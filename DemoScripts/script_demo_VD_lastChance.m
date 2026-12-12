% script_demo_VD_lastChance.m
% The last chance to avoid an obstacle in the lane, at every speed (W042,
% D059). A car drives straight at a 10 in cube in its lane: how close can
% it get before nothing the driver does will miss it? The answer is the
% gap from the front bumper to the cube at the POINT OF NO RETURN, for
% braking only, steering only, and either, on a dry and a wet road.
% It is step 8 of script_demo_VD_maneuverEnvelopes, on its own; that demo
% explains the envelopes and the point of no return step by step.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lastChance
%   % * First write: moved out of the demo list in fcn_VD_demoRunExample,
%   %   so every menu option calls a script (Sean, 2026-12-05 23:45)
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lastChance
%   % * The window has a name (fcn_VD_demoFigure, W106, D137)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% The vehicle and the 10 in (0.254 m) test cube, 160 m ahead
load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
cube = 0.127*[-1 -1; 1 -1; 1 1; -1 1];
cubeFar = cube + [160 0];
pathXFar = (0:0.1:159)';
pathPosesFar = [pathXFar zeros(size(pathXFar)) zeros(size(pathXFar))];
timesLong = (0:0.01:3)';
[~, growthPrius] = fcn_VD_maneuverEnvelopesGrowObstacle(cubeFar, VehicleParameters=vehicleParameters, FigNum=-1);
nearFace = 160 - 0.127;

%% EDIT HERE: the speeds and the surfaces
speedsLastChance = 2:2:36;   % m/s
surfaces = ["dry" "wet"];

%% The point of no return at each speed, on each surface
gapBraking = nan(numel(surfaces), numel(speedsLastChance));
gapSteering = nan(numel(surfaces), numel(speedsLastChance));
gapEither = nan(numel(surfaces), numel(speedsLastChance));
for ith_surface = 1:numel(surfaces)
	muHere = fcn_VD_roadFrictionCoefficient(surfaces(ith_surface));
	for ith_speed = 1:numel(speedsLastChance)
		capabilityHere = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedsLastChance(ith_speed), ...
			FrictionCoefficient=muHere, FigNum=-1);
		envelopeHere = fcn_VD_maneuverEnvelopesSimulate(capabilityHere, timesLong, ...
			fcn_VD_maneuverEnvelopesPrimitives(capabilityHere, timesLong, NumberOfPrimitives=41, FigNum=-1), FigNum=-1);
		noReturn = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelopeHere, pathPosesFar, cubeFar, ...
			FrictionCoefficient=muHere, VehicleParameters=vehicleParameters, FigNum=-1);
		% Gap from the front bumper to the cube at the point of no return
		gapBraking(ith_surface, ith_speed) = nearFace - noReturn.StationBraking - growthPrius.CGToFrontBumper;
		gapSteering(ith_surface, ith_speed) = nearFace - noReturn.StationSteering - growthPrius.CGToFrontBumper;
		gapEither(ith_surface, ith_speed) = nearFace - noReturn.StationEither - growthPrius.CGToFrontBumper;
	end
end

%% The plot: dashed braking only, dotted steering only, thick either
figLastChance = fcn_VD_demoFigure("The last chance to avoid an obstacle");
axesLastChance = axes(figLastChance);
hold(axesLastChance, 'on'); grid(axesLastChance, 'on');
surfaceColors = {[0 0.45 0.74], [0.85 0.33 0.10]};
for ith_surface = 1:numel(surfaces)
	plot(axesLastChance, speedsLastChance/0.44704, gapBraking(ith_surface,:), '--', 'Color', surfaceColors{ith_surface}, ...
		'LineWidth', 1, 'DisplayName', surfaces(ith_surface) + ": braking only");
	plot(axesLastChance, speedsLastChance/0.44704, gapSteering(ith_surface,:), ':', 'Color', surfaceColors{ith_surface}, ...
		'LineWidth', 1.5, 'DisplayName', surfaces(ith_surface) + ": steering only");
	plot(axesLastChance, speedsLastChance/0.44704, gapEither(ith_surface,:), '-', 'Color', surfaceColors{ith_surface}, ...
		'LineWidth', 2.5, 'DisplayName', surfaces(ith_surface) + ": last chance (either)");
end
xlabel(axesLastChance, 'Speed (mph)'); ylabel(axesLastChance, 'Gap from front bumper to the cube (m)');
title(axesLastChance, 'Last chance to avoid a 10 in cube in the lane, 2013 Prius');
legend(axesLastChance, 'Location', 'northwest');

%% Where steering starts to beat braking
for ith_surface = 1:numel(surfaces)
	crossoverIndex = find(gapSteering(ith_surface,:) < gapBraking(ith_surface,:), 1, 'first');
	fprintf(1, '%s: steering beats braking from about %.0f m/s (%.0f mph) up\n', surfaces(ith_surface), ...
		speedsLastChance(crossoverIndex), speedsLastChance(crossoverIndex)/0.44704);
end
