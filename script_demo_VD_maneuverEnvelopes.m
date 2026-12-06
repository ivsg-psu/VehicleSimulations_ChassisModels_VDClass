% script_demo_VD_maneuverEnvelopes.m
% What can this vehicle do from here, and what can it no longer avoid?
% Signals that run UP from the vehicle to whoever plans its motion
% (design note Documents/Documentation_VDClass_ManeuverEnvelopes.md; D039,
% D040):
%
%   1. Capability       tightest turn and fastest steering, from the
%                       vehicle's parameters and its speed
%   2. Primitives       a family of steering commands within that capability
%   3. One solver call  all primitives integrated at once (one column each),
%                       timed against the loop in
%                       fcn_VD_forwardReachabilityTreeRK4
%   4. Envelope         where the vehicle can be: steering rate, and what
%                       the tires add (st2dof vs the kinematic bicycle)
%   5. Placing it       the envelope moved to any pose by a transform, no
%                       new simulation
%   6. The inverse map  an obstacle moved into the vehicle's frame: which
%                       maneuvers it blocks
%   7. Point of no return  the 10 in highway test cube, grown by the
%                       vehicle's size; braking only, steering only, either
%   8. The last chance, at every speed: how close to the cube can the
%                       driver still avoid it, dry and wet? (D059)
%   9. Make it yours
%
% Everything is told on ONE figure that fills in as the demo goes, and
% ends on step 8, the practical answer (L010). Each library function can
% also draw its own figure: give it FigNum=<a number>.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path. The whole
% demo runs in a few seconds.

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_maneuverEnvelopes
%   % * First write (W040 step 9, D039 to D045, D058)
%   % * Step 8, the last chance to avoid the cube at every speed, dry and
%   %   wet (D059: "It illustrates how the toolset gives very practical
%   %   answers.")
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_maneuverEnvelopes
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_maneuverEnvelopes
%   % * One story figure instead of nine (W050, L010): a story strip on
%   %   top, a panel each for capability, primitives, envelopes and the
%   %   placed envelope with the parked car, ending on the last chance.
%   %   The library functions no longer draw their own figures here. Same
%   %   calculations and printed tables as before.

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - The 7 m corner at about 6 m/s, where the heading change breaks the
%   grown-obstacle shortcut (design note 7.4).

%% Settings (EDIT HERE)
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The one figure: a story strip, three small panels, then two big ones
figEnvelopeStory = figure(1); clf(figEnvelopeStory);
set(figEnvelopeStory, 'Name', 'Maneuver envelopes', 'NumberTitle', 'off');
tilesEnvelope = tiledlayout(figEnvelopeStory, 7, 6, 'TileSpacing', 'compact');
storyAxes = nexttile(tilesEnvelope, [1 6]);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 8, 'Interpreter', 'none');
capabilityAxes = nexttile(tilesEnvelope, [2 2]);
primitivesAxes = nexttile(tilesEnvelope, [2 2]);
axesEnvelopes = nexttile(tilesEnvelope, [2 2]);
axesPlaced = nexttile(tilesEnvelope, [4 3]);
axesLastChance = nexttile(tilesEnvelope, [4 3]);
for thisAxes = [capabilityAxes primitivesAxes axesEnvelopes axesPlaced axesLastChance]
	hold(thisAxes, 'on'); grid(thisAxes, 'on');
end

%% 1. Capability: how sharply, and how fast, can this vehicle turn?
% Two limits on curvature (1 / turn radius): the steering stops,
% tan(30 deg)/L, and the tires' grip, mu g / U^2. Above about 6 m/s the
% grip is the smaller one: at highway speed the steering wheel has far
% more travel than the tires can use.
% EDIT HERE: the vehicle, the speeds, the limits (D058: the steering rate
% depends on comfort settings and the vehicle's build; pass your own)
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
speeds = [3 6 10 20 55*0.44704 30];               % m/s
maxSteeringAngle = 30*pi/180;                    % rad, road wheels
maxSteeringRate = 30*pi/180;                     % rad/s (D020, D058)
frictionCoefficient = fcn_VD_roadFrictionCoefficient('dry');

capabilities = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speeds, MaxSteeringAngle=maxSteeringAngle, ...
	MaxSteeringRate=maxSteeringRate, FrictionCoefficient=frictionCoefficient);
fprintf(1, '\nStep 1: turning capability of the Prius (wheelbase %.2f m, mu = %.2f)\n', capabilities.Wheelbase, frictionCoefficient);
fprintf(1, '   %8s %10s %12s %10s %12s %12s\n', 'U (m/s)', 'radius (m)', 'limited by', 'steer (deg)', 'time to it', 'lat. acc (g)');
for ith_speed = 1:numel(speeds)
	fprintf(1, '   %8.2f %10.1f %12s %10.2f %10.3f s %12.2f\n', speeds(ith_speed), 1/capabilities.MaxCurvature(ith_speed), ...
		capabilities.LimitedBy(ith_speed), capabilities.MaxUsableSteeringAngle(ith_speed)*180/pi, ...
		capabilities.TimeToMaxCurvature(ith_speed), capabilities.MaxLateralAcceleration(ith_speed)/9.81);
end
% The two limits drawn over a smooth range of speeds
speedsSmooth = linspace(1, 36, 200)';
capabilitiesSmooth = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedsSmooth, MaxSteeringAngle=maxSteeringAngle, ...
	MaxSteeringRate=maxSteeringRate, FrictionCoefficient=frictionCoefficient, FigNum=-1);
plot(capabilityAxes, speedsSmooth, 1./capabilitiesSmooth.MaxCurvatureSteering, 'k--', 'LineWidth', 1, ...
	'DisplayName', 'steering stops');
plot(capabilityAxes, speedsSmooth, 1./capabilitiesSmooth.MaxCurvatureFriction, 'b:', 'LineWidth', 1.5, ...
	'DisplayName', 'tire grip');
plot(capabilityAxes, speedsSmooth, 1./capabilitiesSmooth.MaxCurvature, 'r-', 'LineWidth', 2, 'DisplayName', 'tightest turn');
set(capabilityAxes, 'YScale', 'log');
xlabel(capabilityAxes, 'Speed [m/s]'); ylabel(capabilityAxes, 'Turn radius [m]');
title(capabilityAxes, '1. Tightest turn');
legend(capabilityAxes, 'Location', 'southeast', 'FontSize', 7);
% Where grip takes over from the steering stops: mu g / U^2 = tan(30 deg)/L
crossoverSpeed = sqrt(frictionCoefficient*9.81/capabilities.MaxCurvatureSteering(1));
highwayIndex = find(abs(speeds - 55*0.44704) < 1E-9);
storyLines = {sprintf(['1. Capability (fcn_VD_maneuverEnvelopesCapability): the steering stops limit the turn below %.1f m/s, ' ...
	'grip above. At 55 mph: radius %.0f m, steering %.2f deg, reached in %.3f s at %.0f deg/s.'], crossoverSpeed, ...
	1/capabilities.MaxCurvature(highwayIndex), capabilities.MaxUsableSteeringAngle(highwayIndex)*180/pi, ...
	capabilities.TimeToMaxCurvature(highwayIndex), maxSteeringRate*180/pi)};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. Primitives: what the steering can ask for
% From straight ahead the wheels cannot jump to the limit; each primitive
% ramps at the steering rate to its own target, then holds it. The
% targets run evenly from full right to full left.
% EDIT HERE: the speed, how far ahead (s), the time step, how many
speedDemo = 55*0.44704;                          % m/s
horizon = 2;                                     % s
deltaT = 0.01;                                   % s
numberOfPrimitives = 21;

capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedDemo, MaxSteeringAngle=maxSteeringAngle, ...
	MaxSteeringRate=maxSteeringRate, FrictionCoefficient=frictionCoefficient);
times = (0:deltaT:horizon)';
steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=numberOfPrimitives);
fprintf(1, '\nStep 2: %d primitives at %.1f m/s, up to %.2f deg, reached in %.3f s\n', numberOfPrimitives, ...
	speedDemo, capability.MaxUsableSteeringAngle*180/pi, capability.TimeToMaxCurvature);
plot(primitivesAxes, times, steeringHistories*180/pi, 'b-', 'LineWidth', 1);
xlim(primitivesAxes, [0 4*capability.TimeToMaxCurvature]);
xlabel(primitivesAxes, 'Time [s]'); ylabel(primitivesAxes, 'Road-wheel steering [deg]');
title(primitivesAxes, sprintf('2. %d primitives at 55 mph (first %.2f s)', numberOfPrimitives, 4*capability.TimeToMaxCurvature));
storyLines{end+1} = sprintf(['2. Primitives (fcn_VD_maneuverEnvelopesPrimitives): %d steering commands, each ramping at the ' ...
	'steering rate to its own target, from %.2f deg right to %.2f deg left.'], numberOfPrimitives, ...
	capability.MaxUsableSteeringAngle*180/pi, capability.MaxUsableSteeringAngle*180/pi);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 3. One solver call for all of them
% fcn_VD_simulateRungeKutta takes the states as a matrix, one column per
% primitive (MultipleRuns=true, D044): the same four Runge-Kutta lines
% integrate 10 or 100 000 at once. The older tree function loops, one
% model call per steering value.
timesCoarse = (0:0.05:horizon)';
treeVehicle = struct('U', speedDemo, 'L', capability.Wheelbase);
fprintf(1, '\nStep 3: time for K maneuvers, %d time steps (this computer)\n', numel(timesCoarse)-1);
fprintf(1, '   %8s %16s %16s\n', 'K', 'one call (s)', 'tree loop (s)');
timingK = [10 1000 100000];
timingVector = nan(size(timingK));
timingLoop = nan(size(timingK));
for ith_K = 1:numel(timingK)
	K = timingK(ith_K);
	tic;
	envelopeK = fcn_VD_maneuverEnvelopesSimulate(capability, timesCoarse, ...
		fcn_VD_maneuverEnvelopesPrimitives(capability, timesCoarse, NumberOfPrimitives=K, FigNum=-1), FigNum=-1);
	timingVector(ith_K) = toc;
	if K <= 1000
		[~, targetSteering] = fcn_VD_maneuverEnvelopesPrimitives(capability, timesCoarse, NumberOfPrimitives=K, Shape="constant", FigNum=-1);
		tic;
		fcn_VD_forwardReachabilityTreeRK4([0 0 0], 0.05, [0 horizon], targetSteering', treeVehicle, 1, -1);
		timingLoop(ith_K) = toc;
		fprintf(1, '   %8d %16.3f %16.3f\n', K, timingVector(ith_K), timingLoop(ith_K));
	else
		fprintf(1, '   %8d %16.3f %16s\n', K, timingVector(ith_K), '(not run)');
	end
end
clear envelopeK
storyLines{end+1} = sprintf(['3. One solver call (fcn_VD_maneuverEnvelopesSimulate, MultipleRuns): %d maneuvers in %.3f s, ' ...
	'%d in %.3f s (the old loop: %.3f s for %d). Times are from this computer.'], timingK(2), timingVector(2), ...
	timingK(3), timingVector(3), timingLoop(2), timingK(2));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 4. The envelope: where the vehicle can be in the next 2 s
% Three versions at 55 mph:
%   - the kinematic bicycle with the steering-rate limit,
%   - the same with a slow, comfortable steering rate (3 deg/s),
%   - st2dof, starting with no sideways velocity and no yaw rate (the usual
%     highway assumption, D044): the tires take time to build up yaw.
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories);
capabilityComfort = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedDemo, MaxSteeringRate=3*pi/180, ...
	FrictionCoefficient=frictionCoefficient);
envelopeComfort = fcn_VD_maneuverEnvelopesSimulate(capabilityComfort, times, fcn_VD_maneuverEnvelopesPrimitives(capabilityComfort, times, ...
	NumberOfPrimitives=numberOfPrimitives));
envelopeSt2dof = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories, Model="st2dof", VehicleParameters=vehicleParameters);

plot(axesEnvelopes, envelope.OutlinePath(:,1), envelope.OutlinePath(:,2), 'b-', 'LineWidth', 1.5, 'DisplayName', 'kinematic, 30 deg/s');
plot(axesEnvelopes, envelopeComfort.OutlinePath(:,1), envelopeComfort.OutlinePath(:,2), 'g-', 'LineWidth', 1.5, 'DisplayName', 'kinematic, 3 deg/s');
plot(axesEnvelopes, envelopeSt2dof.OutlinePath(:,1), envelopeSt2dof.OutlinePath(:,2), 'r-', 'LineWidth', 1.5, 'DisplayName', 'st2dof, 30 deg/s');
xlabel(axesEnvelopes, 'x, vehicle frame [m]'); ylabel(axesEnvelopes, 'y, vehicle frame [m]');
title(axesEnvelopes, sprintf('4. Where it can be in %.0f s at %.0f mph', horizon, speedDemo/0.44704));
legend(axesEnvelopes, 'Location', 'southwest', 'FontSize', 7);

fprintf(1, '\nStep 4: envelopes at %.0f mph, %.0f s ahead\n', speedDemo/0.44704, horizon);
fprintf(1, '   %-24s %14s %14s\n', '', 'reach (m)', 'area (m^2)');
fprintf(1, '   %-24s %14.2f %14.1f\n', 'kinematic, 30 deg/s', max(envelope.EndPoses(:,2)), envelope.SweptArea);
fprintf(1, '   %-24s %14.2f %14.1f\n', 'kinematic, 3 deg/s', max(envelopeComfort.EndPoses(:,2)), envelopeComfort.SweptArea);
fprintf(1, '   %-24s %14.2f %14.1f\n', 'st2dof, 30 deg/s', max(envelopeSt2dof.EndPoses(:,2)), envelopeSt2dof.SweptArea);
storyLines{end+1} = sprintf(['4. The envelope: sideways reach in %.0f s at 55 mph, %.1f m (kinematic, %.0f deg/s), %.1f m ' ...
	'(3 deg/s, comfortable), %.1f m (st2dof: the tires take time to build up yaw).'], horizon, ...
	max(envelope.EndPoses(:,2)), maxSteeringRate*180/pi, max(envelopeComfort.EndPoses(:,2)), max(envelopeSt2dof.EndPoses(:,2)));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 5. Placing it: a transform, not a new simulation
% At one speed, the motion does not depend on where the vehicle is or
% which way it points, so the envelope computed once is turned and moved
% to each pose along a bend.
% EDIT HERE: the bend's radius and the poses along it
bendRadius = 150;                                % m
bendAngles = linspace(0, pi/2, 6);               % rad
bendPoses = [bendRadius*sin(bendAngles') bendRadius*(1-cos(bendAngles')) bendAngles'];

plot(axesPlaced, bendRadius*sin(linspace(0,pi/2,100)), bendRadius*(1-cos(linspace(0,pi/2,100))), 'k-', ...
	'DisplayName', 'the bend');
for ith_pose = 1:size(bendPoses,1)
	placedEnvelope = fcn_VD_maneuverEnvelopesPlace(envelope, bendPoses(ith_pose,:));
	plot(axesPlaced, placedEnvelope.OutlinePath(:,1), placedEnvelope.OutlinePath(:,2), 'b-', 'LineWidth', 1, ...
		'DisplayName', 'envelope, placed', 'HandleVisibility', fcn_INTERNAL_onlyFirst(ith_pose));
end
axis(axesPlaced, 'equal');

% Timing, without plotting: transform vs re-simulating from each pose
tic;
for ith_pose = 1:size(bendPoses,1)
	fcn_VD_maneuverEnvelopesPlace(envelope, bendPoses(ith_pose,:), FigNum=-1);
end
placeTime = toc;
tic;
for ith_pose = 1:size(bendPoses,1)
	derivativeFunction = @(t, poses, steering) fcn_VD_kinematicBicycleDerivatives(poses, steering, speedDemo, capability.Wheelbase, -1);
	fcn_VD_simulateRungeKutta(derivativeFunction, repmat(bendPoses(ith_pose,:)', 1, numberOfPrimitives), times, ...
		Inputs=reshape(steeringHistories, numel(times), 1, numberOfPrimitives), MultipleRuns=true, FigNum=-1);
end
resimulateTime = toc;
fprintf(1, '\nStep 5: placing at %d poses: %.4f s by transform, %.4f s by re-simulating\n', ...
	size(bendPoses,1), placeTime, resimulateTime);

%% 6. The inverse map: an obstacle, seen from the vehicle
% A parked car (a 4.5 m x 1.8 m box) in the world is moved INTO the
% vehicle's frame (the inverse transform), grown by the Prius's size, and
% every maneuver is checked against it at once.
% EDIT HERE: the vehicle's pose and the obstacle
vehiclePose = bendPoses(3,:);
parkedCarCenter = fcn_VD_maneuverEnvelopesTransform([30 -1.5], vehiclePose);    % 30 m ahead, 1.5 m right
parkedCar = fcn_VD_maneuverEnvelopesTransform([-2.25 -0.9; 2.25 -0.9; 2.25 0.9; -2.25 0.9], [parkedCarCenter vehiclePose(3)]);

parkedCarSeen = fcn_VD_maneuverEnvelopesTransform(parkedCar, vehiclePose, Direction="worldToVehicle");
grownParkedCar = fcn_VD_maneuverEnvelopesGrowObstacle(parkedCarSeen, VehicleParameters=vehicleParameters);
flagBlocked = fcn_VD_maneuverEnvelopesBlocked(envelope, grownParkedCar);
fprintf(1, '\nStep 6: a parked car 30 m ahead, 1.5 m to the right: %d of %d maneuvers blocked\n', ...
	sum(flagBlocked), numberOfPrimitives);
fprintf(1, '   blocked targets (deg): %s\n', mat2str(round(steeringHistories(end, flagBlocked)*180/pi, 2)));

% Drawn in the world: the parked car, and each maneuver from the vehicle's
% pose, red where the car blocks it
placedHere = fcn_VD_maneuverEnvelopesPlace(envelope, vehiclePose);
for ith_maneuver = 1:numberOfPrimitives
	if flagBlocked(ith_maneuver)
		lineColor = 'r'; lineName = 'blocked maneuver'; firstOfKind = find(flagBlocked, 1);
	else
		lineColor = [0 0.6 0]; lineName = 'clear maneuver'; firstOfKind = find(~flagBlocked, 1);
	end
	plot(axesPlaced, placedHere.Poses(:,1,ith_maneuver), placedHere.Poses(:,2,ith_maneuver), '-', 'Color', lineColor, ...
		'LineWidth', 1, 'DisplayName', lineName, 'HandleVisibility', fcn_INTERNAL_onlyFirst(ith_maneuver - firstOfKind + 1));
end
% The parked car last, so it shows on top of the maneuvers
fill(axesPlaced, parkedCar(:,1), parkedCar(:,2), 'k', 'EdgeColor', 'k', 'DisplayName', 'parked car');
xlabel(axesPlaced, 'X [m]'); ylabel(axesPlaced, 'Y [m]');
title(axesPlaced, '5-6. One envelope placed along a bend; a parked car blocks some maneuvers');
legend(axesPlaced, 'Location', 'northwest', 'FontSize', 7);
storyLines{end+1} = sprintf(['5-6. Placing (fcn_VD_maneuverEnvelopesPlace) at %d poses: %.4f s, against %.4f s to simulate again. ' ...
	'A parked car 30 m ahead, 1.5 m right, moved into the vehicle''s frame: it blocks %d of %d maneuvers (red).'], ...
	size(bendPoses,1), placeTime, resimulateTime, sum(flagBlocked), numberOfPrimitives);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 7. The point of no return
% The 10 in (0.254 m) highway test cube, grown by the Prius's size so the
% vehicle can be treated as one point (D041 to D043): about 8 times wider
% and 19 times longer, and not centered.
cube = 0.127*[-1 -1; 1 -1; 1 1; -1 1];

% Driving straight at the cube, 80 m ahead: from which point can neither
% braking nor steering avoid it? Braking needs U^2/(2 mu g), which grows
% with the square of the speed; steering needs only to move one
% half-width sideways, which grows about linearly. So at speed, steering
% saves you later; at low speed, braking does.
% EDIT HERE: the speeds and the path
cubeAhead = cube + [80 0];
pathX = (0:0.05:79)';
pathPoses = [pathX zeros(size(pathX)) zeros(size(pathX))];
timesLong = (0:0.01:3)';
fprintf(1, '\nStep 7: points of no return, driving straight at the 10 in cube (stations from 80 m out)\n');
fprintf(1, '   %8s %14s %14s %14s\n', 'U (m/s)', 'braking (m)', 'steering (m)', 'either (m)');
speedsNoReturn = [6 15 55*0.44704 30];
metersBeforeCube = nan(size(speedsNoReturn));
for ith_speed = 1:numel(speedsNoReturn)
	speedHere = speedsNoReturn(ith_speed);
	capabilityHere = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedHere, FrictionCoefficient=frictionCoefficient);
	envelopeHere = fcn_VD_maneuverEnvelopesSimulate(capabilityHere, timesLong, ...
		fcn_VD_maneuverEnvelopesPrimitives(capabilityHere, timesLong, NumberOfPrimitives=41), FigNum=-1);
	noReturn = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelopeHere, pathPoses, cubeAhead, ...
		FrictionCoefficient=frictionCoefficient, VehicleParameters=vehicleParameters, FigNum=-1);
	metersBeforeCube(ith_speed) = 80 - noReturn.StationEither;
	fprintf(1, '   %8.2f %14.2f %14.2f %14.2f   (%.1f m before the cube)\n', speedHere, noReturn.StationBraking, ...
		noReturn.StationSteering, noReturn.StationEither, 80 - noReturn.StationEither);
end
storyLines{end+1} = sprintf(['7. Point of no return (fcn_VD_maneuverEnvelopesPointOfNoReturn), driving at a 10 in cube: ' ...
	'the last moment to act comes %.1f m before it (CG) at %.0f m/s, but %.1f m before it at 55 mph.'], ...
	metersBeforeCube(1), speedsNoReturn(1), metersBeforeCube(3));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 8. The last chance, at every speed (D059), the money plot
% A practical question: driving straight at a small object in the lane,
% how close can it get before nothing the driver does will miss it? The
% answer is the gap from the front bumper to the object at the point of
% no return, found as in step 7 for many speeds, on a dry and a wet road.
% Braking needs U^2/(2 mu g) and so wins at low speed; steering needs only
% about one half-width sideways and wins above a crossover speed. On a wet
% road both need more room.
% EDIT HERE: the speeds and the surfaces
speedsLastChance = 2:2:36;                         % m/s
surfaces = ["dry" "wet"];

cubeFar = cube + [160 0];                          % far enough for braking from 36 m/s
pathXFar = (0:0.1:159)';
pathPosesFar = [pathXFar zeros(size(pathXFar)) zeros(size(pathXFar))];
[~, growthPrius] = fcn_VD_maneuverEnvelopesGrowObstacle(cubeFar, VehicleParameters=vehicleParameters, FigNum=-1);
nearFace = 160 - 0.127;
gapBraking = nan(numel(surfaces), numel(speedsLastChance));
gapSteering = nan(numel(surfaces), numel(speedsLastChance));
gapEither = nan(numel(surfaces), numel(speedsLastChance));
for ith_surface = 1:numel(surfaces)
	muHere = fcn_VD_roadFrictionCoefficient(surfaces(ith_surface));
	for ith_speed = 1:numel(speedsLastChance)
		speedHere = speedsLastChance(ith_speed);
		capabilityHere = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedHere, FrictionCoefficient=muHere, FigNum=-1);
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

surfaceColors = {[0 0.45 0.74], [0.85 0.33 0.10]};
for ith_surface = 1:numel(surfaces)
	thisColor = surfaceColors{ith_surface};
	plot(axesLastChance, speedsLastChance/0.44704, gapBraking(ith_surface,:), '--', 'Color', thisColor, 'LineWidth', 1, ...
		'DisplayName', sprintf('%s: braking only', surfaces(ith_surface)));
	plot(axesLastChance, speedsLastChance/0.44704, gapSteering(ith_surface,:), ':', 'Color', thisColor, 'LineWidth', 1.5, ...
		'DisplayName', sprintf('%s: steering only', surfaces(ith_surface)));
	plot(axesLastChance, speedsLastChance/0.44704, gapEither(ith_surface,:), '-', 'Color', thisColor, 'LineWidth', 2.5, ...
		'DisplayName', sprintf('%s: last chance (either)', surfaces(ith_surface)));
end
ylim(axesLastChance, [0 1.2*max(gapEither, [], 'all')]);   % the braking-only lines go far higher
xlabel(axesLastChance, 'Speed [mph]');
ylabel(axesLastChance, 'Gap from front bumper to the cube [m]');
title(axesLastChance, '8. Last chance to avoid a 10 in cube in the lane, 2013 Prius');
legend(axesLastChance, 'Location', 'northwest', 'FontSize', 7);

fprintf(1, '\nStep 8: last chance to avoid the cube: gap from the front bumper (m)\n');
fprintf(1, '   %6s %6s | %8s %9s %8s | %8s %9s %8s\n', 'm/s', 'mph', 'dry: brake', 'steer', 'either', 'wet: brake', 'steer', 'either');
for ith_speed = 1:numel(speedsLastChance)
	fprintf(1, '   %6.1f %6.1f | %10.1f %9.1f %8.1f | %10.1f %9.1f %8.1f\n', speedsLastChance(ith_speed), ...
		speedsLastChance(ith_speed)/0.44704, gapBraking(1,ith_speed), gapSteering(1,ith_speed), gapEither(1,ith_speed), ...
		gapBraking(2,ith_speed), gapSteering(2,ith_speed), gapEither(2,ith_speed));
end
crossoverSpeeds = nan(1, numel(surfaces));
for ith_surface = 1:numel(surfaces)
	crossoverIndex = find(gapSteering(ith_surface,:) < gapBraking(ith_surface,:), 1, 'first');
	crossoverSpeeds(ith_surface) = speedsLastChance(crossoverIndex);
	fprintf(1, '   %s: steering beats braking from about %.0f m/s (%.0f mph) up\n', surfaces(ith_surface), ...
		speedsLastChance(crossoverIndex), speedsLastChance(crossoverIndex)/0.44704);
end
gapsAtHighway = interp1(speedsLastChance', gapEither', 55*0.44704)';   % [dry; wet]
storyLines{end+1} = sprintf(['8. The last chance at every speed: steering beats braking from about %.0f mph (dry) and ' ...
	'%.0f mph (wet). At 55 mph the driver must act at least %.0f m (dry) or %.0f m (wet) before the cube.'], ...
	crossoverSpeeds(1)/0.44704, crossoverSpeeds(2)/0.44704, gapsAtHighway(1), gapsAtHighway(2));
fcn_INTERNAL_tellStory(storyText, storyLines, 0);

%% 9. Make it yours
% * Another vehicle: load another parameter file in step 1, or change the
%   wheelbase; the body sizes for step 7 come from the same structure.
% * Comfort: lower maxSteeringRate in step 1 (D058) and watch the envelope
%   in step 4 shrink and the point of no return in step 7 move out.
% * A wet road: frictionCoefficient = fcn_VD_roadFrictionCoefficient('wet').
% * A moving obstacle: in fcn_VD_maneuverEnvelopesBlocked, give one grown box per
%   time row (its TO-DO).
% * See any step on its own figure: give its function FigNum=<a number>,
%   for example fcn_VD_maneuverEnvelopesGrowObstacle(cube,
%   VehicleParameters=vehicleParameters, FigNum=2) for the grown cube.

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

%% fcn_INTERNAL_onlyFirst
function visibleText = fcn_INTERNAL_onlyFirst(countOfKind)
% 'on' for the first line of a kind, so the legend lists each kind once
if 1 == countOfKind
	visibleText = 'on';
else
	visibleText = 'off';
end
end % Ends fcn_INTERNAL_onlyFirst
