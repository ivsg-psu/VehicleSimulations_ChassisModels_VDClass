%% script_demo_VD_maneuverEnvelopes
% Demo: what can this vehicle do from here, and what can it no longer
% avoid? Signals that run UP from the vehicle to whoever plans its motion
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
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_maneuverEnvelopes
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 10; script_demo_VD_maneuverEnvelopes
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure. Each
% library function can also draw its own figure: give it FigNum=<a
% number>.
% Units: speeds in m/s or mph, distances in m, times in s, and angles in rad
% and deg; the cube is 10 in (0.254 m).
%
% This script was written on 2026_12_04 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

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
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first, then played as panels by fcn_VD_demoPanels (goal,
%   % setup, one panel per step, summary), each a full-size plot of its
%   % own instead of a small tile; each panel redraws from scratch, so
%   % the reader can step back and forward; demoStartPanel opens it at a
%   % chosen panel. The story strip, demoPauseSeconds and the printed
%   % tables are gone: their numbers are in the panels' narration (it
%   % wraps to the figure's width, D158). Steps 3 (the timing) and 7 (the
%   % point of no return), which had only printed tables, now have plots.

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The slow part is computed once and kept in
%   % Data/demoData_maneuverEnvelopes.mat, so the demo opens at once (Sean, 2026-12-23
%   % 5:27 AM); a changed setting or vehicle computes it again

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, and the summary names the panels

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - The 7 m corner at about 6 m/s, where the heading change breaks the
%   grown-obstacle shortcut (design note 7.4).


%% Settings for this demo (EDIT HERE)
secondsPerStep = 4;                              % how long each panel shows while playing
% The vehicle, the speeds, the limits (D058: the steering rate depends on
% comfort settings and the vehicle's build; pass your own)
vehicleParametersFile = fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat');
speeds = [3 6 10 20 55*0.44704 30];               % m/s, the table of step 1
maxSteeringAngle = 30*pi/180;                    % rad, road wheels
maxSteeringRate = 30*pi/180;                     % rad/s (D020, D058)
surfaceName = 'dry';                             % 'dry' or 'wet'
% The primitives: the speed, how far ahead (s), the time step, how many
speedDemo = 55*0.44704;                          % m/s
horizon = 2;                                     % s
deltaT = 0.01;                                   % s
numberOfPrimitives = 21;
% The bend of step 5: its radius and the poses along it
bendRadius = 150;                                % m
bendAngles = linspace(0, pi/2, 6);               % rad
% The speeds of step 7 and step 8, and the surfaces of step 8
speedsNoReturn = [6 15 55*0.44704 30];           % m/s
speedsLastChance = 2:2:36;                       % m/s
surfaces = ["dry" "wet"];

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_maneuverEnvelopesCapability','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: maneuver envelopes and the point of no return', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
% (Steps 1 to 6 are computed each time, about 2 s, so that the times in
% steps 3 and 5 are this computer's; the points of no return of steps 7
% and 8 are stored.)

% 1. Capability: how sharply, and how fast, can this vehicle turn? Two
% limits on curvature (1 / turn radius): the steering stops, tan(30
% deg)/L, and the tires' grip, mu g / U^2. Above about 6 m/s the grip is
% the smaller one: at highway speed the steering wheel has far more
% travel than the tires can use.
load(vehicleParametersFile, 'vehicleParameters');
frictionCoefficient = fcn_VD_roadFrictionCoefficient(surfaceName);
capabilities = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speeds, MaxSteeringAngle=maxSteeringAngle, ...
	MaxSteeringRate=maxSteeringRate, FrictionCoefficient=frictionCoefficient, FigNum=-1);
% The two limits over a smooth range of speeds, for the plot
speedsSmooth = linspace(1, 36, 200)';
capabilitiesSmooth = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedsSmooth, MaxSteeringAngle=maxSteeringAngle, ...
	MaxSteeringRate=maxSteeringRate, FrictionCoefficient=frictionCoefficient, FigNum=-1);
% Where grip takes over from the steering stops: mu g / U^2 = tan(30 deg)/L
crossoverSpeed = sqrt(frictionCoefficient*9.81/capabilities.MaxCurvatureSteering(1));
highwayIndex = find(abs(speeds - 55*0.44704) < 1E-9);

% 2. Primitives: what the steering can ask for. From straight ahead the
% wheels cannot jump to the limit; each primitive ramps at the steering
% rate to its own target, then holds it. The targets run evenly from full
% right to full left.
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedDemo, MaxSteeringAngle=maxSteeringAngle, ...
	MaxSteeringRate=maxSteeringRate, FrictionCoefficient=frictionCoefficient, FigNum=-1);
times = (0:deltaT:horizon)';
steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=numberOfPrimitives, FigNum=-1);

% 3. One solver call for all of them. fcn_VD_simulateRungeKutta takes the
% states as a matrix, one column per primitive (MultipleRuns=true, D044):
% the same four Runge-Kutta lines integrate 10 or 100 000 at once. The
% older tree function loops, one model call per steering value.
timesCoarse = (0:0.05:horizon)';
treeVehicle = struct('U', speedDemo, 'L', capability.Wheelbase);
timingK = [10 1000 100000];
timingVector = nan(size(timingK));
timingLoop = nan(size(timingK));
% One untimed call first, so the first timed call does not also pay for
% MATLAB loading and compiling the functions (it made 10 maneuvers look
% slower than 1000)
fcn_VD_maneuverEnvelopesSimulate(capability, timesCoarse, ...
	fcn_VD_maneuverEnvelopesPrimitives(capability, timesCoarse, NumberOfPrimitives=10, FigNum=-1), FigNum=-1);
[~, targetSteering] = fcn_VD_maneuverEnvelopesPrimitives(capability, timesCoarse, NumberOfPrimitives=10, Shape="constant", FigNum=-1);
fcn_VD_forwardReachabilityTreeRK4([0 0 0], 0.05, [0 horizon], targetSteering', treeVehicle, 1, -1);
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
	end
end
clear envelopeK

% 4. The envelope: where the vehicle can be in the next 2 s, three ways at
% 55 mph: the kinematic bicycle with the steering-rate limit; the same
% with a slow, comfortable steering rate (3 deg/s); st2dof, starting with
% no sideways velocity and no yaw rate (the usual highway assumption,
% D044): the tires take time to build up yaw.
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories, FigNum=-1);
capabilityComfort = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedDemo, MaxSteeringRate=3*pi/180, ...
	FrictionCoefficient=frictionCoefficient, FigNum=-1);
envelopeComfort = fcn_VD_maneuverEnvelopesSimulate(capabilityComfort, times, fcn_VD_maneuverEnvelopesPrimitives(capabilityComfort, times, ...
	NumberOfPrimitives=numberOfPrimitives, FigNum=-1), FigNum=-1);
envelopeSt2dof = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories, Model="st2dof", ...
	VehicleParameters=vehicleParameters, FigNum=-1);

% 5. Placing it: a transform, not a new simulation. At one speed, the
% motion does not depend on where the vehicle is or which way it points,
% so the envelope computed once is turned and moved to each pose along a
% bend.
bendPoses = [bendRadius*sin(bendAngles') bendRadius*(1-cos(bendAngles')) bendAngles'];
placedEnvelopes = cell(size(bendPoses,1), 1);
for ith_pose = 1:size(bendPoses,1)
	placedEnvelopes{ith_pose} = fcn_VD_maneuverEnvelopesPlace(envelope, bendPoses(ith_pose,:), FigNum=-1);
end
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

% 6. The inverse map: an obstacle, seen from the vehicle. A parked car (a
% 4.5 m x 1.8 m box) in the world is moved INTO the vehicle's frame (the
% inverse transform), grown by the Prius's size, and every maneuver is
% checked against it at once.
vehiclePose = bendPoses(3,:);
parkedCarCenter = fcn_VD_maneuverEnvelopesTransform([30 -1.5], vehiclePose, FigNum=-1);    % 30 m ahead, 1.5 m right
parkedCar = fcn_VD_maneuverEnvelopesTransform([-2.25 -0.9; 2.25 -0.9; 2.25 0.9; -2.25 0.9], [parkedCarCenter vehiclePose(3)], FigNum=-1);
parkedCarSeen = fcn_VD_maneuverEnvelopesTransform(parkedCar, vehiclePose, Direction="worldToVehicle", FigNum=-1);
grownParkedCar = fcn_VD_maneuverEnvelopesGrowObstacle(parkedCarSeen, VehicleParameters=vehicleParameters, FigNum=-1);
flagBlocked = fcn_VD_maneuverEnvelopesBlocked(envelope, grownParkedCar, FigNum=-1);
placedHere = fcn_VD_maneuverEnvelopesPlace(envelope, vehiclePose, FigNum=-1);

% 7 and 8. The points of no return
% The slow part is done once and kept in Data/demoData_maneuverEnvelopes.mat, so the
% demo opens at once (fcn_VD_demoStoredResults). It is done again when a
% setting or the vehicle changes, or after typing demoRecompute = true
% before running this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_maneuverEnvelopes.mat');
resultSettings = struct('speedsNoReturn', speedsNoReturn, 'speedsLastChance', speedsLastChance, 'surfaces', surfaces, ...
	'frictionCoefficient', frictionCoefficient, 'vehicleParameters', vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 10 s");
metersBeforeBraking = storedResults.metersBeforeBraking;
metersBeforeSteering = storedResults.metersBeforeSteering;
metersBeforeCube = storedResults.metersBeforeCube;
gapBraking = storedResults.gapBraking;
gapSteering = storedResults.gapSteering;
gapEither = storedResults.gapEither;
crossoverSpeeds = storedResults.crossoverSpeeds;
gapsAtHighway = storedResults.gapsAtHighway;

% What the drawing function needs, in one structure
sceneData.SpeedsSmooth = speedsSmooth;
sceneData.CapabilitiesSmooth = capabilitiesSmooth;
sceneData.CrossoverSpeed = crossoverSpeed;
sceneData.HighwaySpeed = speeds(highwayIndex);
sceneData.HighwayRadius = 1/capabilities.MaxCurvature(highwayIndex);
sceneData.Times = times;
sceneData.SteeringHistories = steeringHistories;
sceneData.TimeToMaxCurvature = capability.TimeToMaxCurvature;
sceneData.TimingK = timingK;
sceneData.TimingVector = timingVector;
sceneData.TimingLoop = timingLoop;
sceneData.Envelope = envelope;
sceneData.EnvelopeComfort = envelopeComfort;
sceneData.EnvelopeSt2dof = envelopeSt2dof;
sceneData.BendRadius = bendRadius;
sceneData.PlacedEnvelopes = placedEnvelopes;
sceneData.PlacedHere = placedHere;
sceneData.FlagBlocked = flagBlocked;
sceneData.ParkedCar = parkedCar;
sceneData.SpeedsNoReturn = speedsNoReturn;
sceneData.MetersBeforeBraking = metersBeforeBraking;
sceneData.MetersBeforeSteering = metersBeforeSteering;
sceneData.MetersBeforeCube = metersBeforeCube;
sceneData.SpeedsLastChance = speedsLastChance;
sceneData.Surfaces = surfaces;
sceneData.GapBraking = gapBraking;
sceneData.GapSteering = gapSteering;
sceneData.GapEither = gapEither;
sceneData.Horizon = horizon;
sceneData.SpeedDemo = speedDemo;
sceneData.NumberOfPrimitives = numberOfPrimitives;

%% The panels: one per step of the story
% Each panel's drawing function draws its scene from scratch, so any
% panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): what can this vehicle still do from here, and what can it no longer avoid? The answer is built in eight steps, fast enough to use while driving.'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2 (setup): the 2013 Prius (wheelbase %.2f m) on a %s road (mu = %.2f); steering at most %.3f rad (%.0f deg) at the ' ...
	'road wheels, turned at most %.2f rad/s (%.0f deg/s). Two limits on how tight it can turn: the steering stops, and the tires'' grip.'], ...
	capabilities.Wheelbase, surfaceName, frictionCoefficient, maxSteeringAngle, maxSteeringAngle*180/pi, maxSteeringRate, maxSteeringRate*180/pi)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: capability (fcn_VD_maneuverEnvelopesCapability): the steering stops limit the turn below %.1f m/s, ' ...
	'grip above. At 55 mph: radius %.0f m, steering %.4f rad (%.2f deg), reached in %.3f s at %.2f rad/s (%.0f deg/s).'], crossoverSpeed, ...
	1/capabilities.MaxCurvature(highwayIndex), capabilities.MaxUsableSteeringAngle(highwayIndex), ...
	capabilities.MaxUsableSteeringAngle(highwayIndex)*180/pi, ...
	capabilities.TimeToMaxCurvature(highwayIndex), maxSteeringRate, maxSteeringRate*180/pi)}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: primitives (fcn_VD_maneuverEnvelopesPrimitives): %d steering commands at 55 mph, each ramping at the ' ...
	'steering rate to its own target, from %.4f rad (%.2f deg) right to the same left: the set of things a driver could do.'], numberOfPrimitives, ...
	capability.MaxUsableSteeringAngle, capability.MaxUsableSteeringAngle*180/pi)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: one solver call (fcn_VD_maneuverEnvelopesSimulate, MultipleRuns): %d maneuvers in %.3f s, ' ...
	'%d in %.3f s (the old loop: %.3f s for %d). Times are from this computer.'], timingK(2), timingVector(2), ...
	timingK(3), timingVector(3), timingLoop(2), timingK(2))}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: the envelope, where it can be in %.0f s at 55 mph. Sideways reach: %.1f m (kinematic, %.2f rad/s, %.0f deg/s), %.1f m ' ...
	'(0.05 rad/s, 3 deg/s, comfortable), %.1f m (st2dof: the tires take time to build up yaw). The simpler model promises more than the car can do.'], ...
	horizon, max(envelope.EndPoses(:,2)), maxSteeringRate, maxSteeringRate*180/pi, max(envelopeComfort.EndPoses(:,2)), max(envelopeSt2dof.EndPoses(:,2)))}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7: placing (fcn_VD_maneuverEnvelopesPlace): the same envelope, moved by a transform to %d poses along a ' ...
	'%.0f m bend: %.4f s, against %.4f s to simulate again. Computed once, used anywhere.'], ...
	size(bendPoses,1), bendRadius, placeTime, resimulateTime)}, ...
	1, secondsPerStep, drawStage(7)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 8: an obstacle: a parked car 30 m ahead and 1.5 m right, moved into the vehicle''s frame and grown by ' ...
	'the Prius''s size (fcn_VD_maneuverEnvelopesBlocked): it blocks %d of %d maneuvers (red); the green ones are still open.'], ...
	sum(flagBlocked), numberOfPrimitives)}, ...
	1, secondsPerStep, drawStage(8)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 9: point of no return (fcn_VD_maneuverEnvelopesPointOfNoReturn), driving at a 10 in cube: ' ...
	'the last moment to act comes %.1f m before it (CG) at %.0f m/s, but %.1f m before it at 55 mph. Braking needs room that grows ' ...
	'with the square of the speed; steering, only about linearly.'], metersBeforeCube(1), speedsNoReturn(1), metersBeforeCube(3))}, ...
	1, secondsPerStep, drawStage(9)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 10: the last chance at every speed (D059): the gap from the front bumper at the point of no return. ' ...
	'Steering beats braking from about %.0f mph (dry) and %.0f mph (wet). At 55 mph the driver must act at least %.0f m (dry) ' ...
	'or %.0f m (wet) before the cube.'], crossoverSpeeds(1)/0.44704, crossoverSpeeds(2)/0.44704, gapsAtHighway(1), gapsAtHighway(2))}, ...
	1, secondsPerStep, drawStage(10)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 11 (summary): "what can it still do" is a set of shapes, computed once and fast (panel 5), and moved by a transform (panel 7); ' ...
	'obstacles cut maneuvers out of the set (panel 8); when the set is empty, the point of no return has passed (panel 9). At 55 mph that is ' ...
	'%.0f m (dry) before a small object in the lane (panel 10).'], gapsAtHighway(1)); ...
	'Notice: braking wins at low speed, steering at high speed, and a wet road needs more room for both (panel 10).'}, ...
	1, secondsPerStep, drawStage(10))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_maneuverEnvelopes', StartPanel=startPanel);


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
function results = fcn_INTERNAL_computeResults(settings)
% Steps 7 and 8: the points of no return
speedsNoReturn = settings.speedsNoReturn;
speedsLastChance = settings.speedsLastChance;
surfaces = settings.surfaces;
frictionCoefficient = settings.frictionCoefficient;
vehicleParameters = settings.vehicleParameters;

% 7. The point of no return. The 10 in (0.254 m) highway test cube, grown
% by the Prius's size so the vehicle can be treated as one point (D041 to
% D043). Driving straight at the cube, 80 m ahead: from which point can
% neither braking nor steering avoid it? Braking needs U^2/(2 mu g), which
% grows with the square of the speed; steering needs only to move one
% half-width sideways, which grows about linearly.
cube = 0.127*[-1 -1; 1 -1; 1 1; -1 1];
cubeAhead = cube + [80 0];
pathX = (0:0.05:79)';
pathPoses = [pathX zeros(size(pathX)) zeros(size(pathX))];
timesLong = (0:0.01:3)';
metersBeforeBraking = nan(size(speedsNoReturn));
metersBeforeSteering = nan(size(speedsNoReturn));
metersBeforeCube = nan(size(speedsNoReturn));
for ith_speed = 1:numel(speedsNoReturn)
	speedHere = speedsNoReturn(ith_speed);
	capabilityHere = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedHere, FrictionCoefficient=frictionCoefficient, FigNum=-1);
	envelopeHere = fcn_VD_maneuverEnvelopesSimulate(capabilityHere, timesLong, ...
		fcn_VD_maneuverEnvelopesPrimitives(capabilityHere, timesLong, NumberOfPrimitives=41, FigNum=-1), FigNum=-1);
	noReturn = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelopeHere, pathPoses, cubeAhead, ...
		FrictionCoefficient=frictionCoefficient, VehicleParameters=vehicleParameters, FigNum=-1);
	metersBeforeBraking(ith_speed) = 80 - noReturn.StationBraking;
	metersBeforeSteering(ith_speed) = 80 - noReturn.StationSteering;
	metersBeforeCube(ith_speed) = 80 - noReturn.StationEither;
end

% 8. The last chance, at every speed (D059). Driving straight at a small
% object in the lane, how close can it get before nothing the driver does
% will miss it? The gap from the front bumper to the object at the point
% of no return, found as in step 7 for many speeds, on a dry and a wet
% road.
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
crossoverSpeeds = nan(1, numel(surfaces));
for ith_surface = 1:numel(surfaces)
	crossoverIndex = find(gapSteering(ith_surface,:) < gapBraking(ith_surface,:), 1, 'first');
	crossoverSpeeds(ith_surface) = speedsLastChance(crossoverIndex);
end
gapsAtHighway = interp1(speedsLastChance', gapEither', 55*0.44704)';   % [dry; wet]

% What the panels need
results = struct;
results.metersBeforeBraking = metersBeforeBraking;
results.metersBeforeSteering = metersBeforeSteering;
results.metersBeforeCube = metersBeforeCube;
results.gapBraking = gapBraking;
results.gapSteering = gapSteering;
results.gapEither = gapEither;
results.crossoverSpeeds = crossoverSpeeds;
results.gapsAtHighway = gapsAtHighway;
end % Ends fcn_INTERNAL_computeResults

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
% Draws one step's plot into cleared axes: 1 the goal and 2 the setup (the
% two limits on the turn), 3 the tightest turn, 4 the primitives, 5 the
% solver timing, 6 the envelopes, 7 the envelope placed along a bend, 8
% the parked car and the blocked maneuvers, 9 the point of no return, 10
% the last chance at every speed. The navigator puts each legend under
% the plot.
stepLines = {};
% Each step sets its own scales: undo the last step's (log axes, equal
% axes) before drawing
set(demoAxes, 'XScale', 'linear', 'YScale', 'linear');
axis(demoAxes, 'normal');
xlim(demoAxes, 'auto'); ylim(demoAxes, 'auto');
grid(demoAxes, 'on');

switch stage
	case {1, 2, 3}
		% The tightest turn against speed: the steering stops, the grip, and
		% (from stage 3) the smaller of the two
		if stage >= 2
			plot(demoAxes, sceneData.SpeedsSmooth, 1./sceneData.CapabilitiesSmooth.MaxCurvatureSteering, 'k-', 'LineWidth', 1.5, ...
				'DisplayName', 'steering stops');
			plot(demoAxes, sceneData.SpeedsSmooth, 1./sceneData.CapabilitiesSmooth.MaxCurvatureFriction, 'b-', 'LineWidth', 1.5, ...
				'DisplayName', 'tire grip');
		end
		if stage >= 3
			plot(demoAxes, sceneData.SpeedsSmooth, 1./sceneData.CapabilitiesSmooth.MaxCurvature, 'r-', 'LineWidth', 2, ...
				'DisplayName', 'tightest turn');
			xline(demoAxes, sceneData.CrossoverSpeed, '-', sprintf('grip takes over, %.1f m/s', sceneData.CrossoverSpeed), ...
				'Color', [0.5 0.5 0.5], 'LabelVerticalAlignment', 'top', 'HandleVisibility', 'off');
			plot(demoAxes, sceneData.HighwaySpeed, sceneData.HighwayRadius, 'ko', 'MarkerFaceColor', 'k', ...
				'DisplayName', sprintf('55 mph: radius %.0f m', sceneData.HighwayRadius));
		end
		set(demoAxes, 'YScale', 'log');
		xlim(demoAxes, [0 36]);
		ylim(demoAxes, [1 2000]);
		xlabel(demoAxes, 'Speed [m/s]'); ylabel(demoAxes, 'Turn radius [m] (log scale)');

	case 4
		% The primitives' steering, the first moments (the ramps)
		% (in radians, degrees on the right: card #44, D187)
		plot(demoAxes, sceneData.Times, sceneData.SteeringHistories, 'b-', 'LineWidth', 1, 'HandleVisibility', 'off');
		plot(demoAxes, NaN, NaN, 'b-', 'LineWidth', 1, 'DisplayName', sprintf('%d primitives (each its own target)', sceneData.NumberOfPrimitives));
		xlim(demoAxes, [0 4*sceneData.TimeToMaxCurvature]);
		xlabel(demoAxes, 'Time [s]'); ylabel(demoAxes, 'Road-wheel steering [rad]');
		fcn_VD_plotAddDegreeAxis(demoAxes, FigNum=-1);

	case 5
		% Time against the number of maneuvers: one call, and the old loop
		plot(demoAxes, sceneData.TimingK, sceneData.TimingVector, 'bo-', 'LineWidth', 2, 'MarkerFaceColor', 'b', ...
			'DisplayName', 'one solver call (all maneuvers at once)');
		isRun = ~isnan(sceneData.TimingLoop);
		plot(demoAxes, sceneData.TimingK(isRun), sceneData.TimingLoop(isRun), 'rs-', 'LineWidth', 2, 'MarkerFaceColor', 'r', ...
			'DisplayName', 'the old tree loop (one model call per steering)');
		for ith_K = 1:numel(sceneData.TimingK)
			text(demoAxes, sceneData.TimingK(ith_K), sceneData.TimingVector(ith_K), sprintf('  %.3f s', sceneData.TimingVector(ith_K)), ...
				'Color', 'b', 'VerticalAlignment', 'top');
		end
		set(demoAxes, 'XScale', 'log', 'YScale', 'log');
		xlim(demoAxes, [5 3E5]);
		xlabel(demoAxes, 'Number of maneuvers'); ylabel(demoAxes, 'Time [s] (log scale, this computer)');

	case 6
		% The three envelopes, in the vehicle's frame
		plot(demoAxes, sceneData.Envelope.OutlinePath(:,1), sceneData.Envelope.OutlinePath(:,2), 'b-', 'LineWidth', 1.5, ...
			'DisplayName', 'kinematic, 0.52 rad/s (30 deg/s)');
		plot(demoAxes, sceneData.EnvelopeComfort.OutlinePath(:,1), sceneData.EnvelopeComfort.OutlinePath(:,2), 'g-', 'LineWidth', 1.5, ...
			'DisplayName', 'kinematic, 0.05 rad/s (3 deg/s)');
		plot(demoAxes, sceneData.EnvelopeSt2dof.OutlinePath(:,1), sceneData.EnvelopeSt2dof.OutlinePath(:,2), 'r-', 'LineWidth', 1.5, ...
			'DisplayName', 'st2dof, 0.52 rad/s (30 deg/s)');
		plot(demoAxes, 0, 0, 'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'the vehicle, now');
		xlabel(demoAxes, 'x, vehicle frame [m]'); ylabel(demoAxes, 'y, vehicle frame [m] (stretched)');

	case {7, 8}
		% The bend, and the envelope placed at each pose along it
		bendAngleSmooth = linspace(0, pi/2, 100);
		plot(demoAxes, sceneData.BendRadius*sin(bendAngleSmooth), sceneData.BendRadius*(1-cos(bendAngleSmooth)), 'k-', ...
			'DisplayName', 'the bend');
		for ith_pose = 1:numel(sceneData.PlacedEnvelopes)
			plot(demoAxes, sceneData.PlacedEnvelopes{ith_pose}.OutlinePath(:,1), sceneData.PlacedEnvelopes{ith_pose}.OutlinePath(:,2), ...
				'b-', 'LineWidth', 1, 'DisplayName', 'envelope, placed', 'HandleVisibility', fcn_INTERNAL_onlyFirst(ith_pose));
		end
		if stage >= 8
			% Each maneuver from the vehicle's pose, red where the car blocks it
			flagBlocked = sceneData.FlagBlocked;
			for ith_maneuver = 1:numel(flagBlocked)
				if flagBlocked(ith_maneuver)
					lineColor = 'r'; lineName = 'blocked maneuver'; firstOfKind = find(flagBlocked, 1);
				else
					lineColor = [0 0.6 0]; lineName = 'clear maneuver'; firstOfKind = find(~flagBlocked, 1);
				end
				plot(demoAxes, sceneData.PlacedHere.Poses(:,1,ith_maneuver), sceneData.PlacedHere.Poses(:,2,ith_maneuver), '-', ...
					'Color', lineColor, 'LineWidth', 1, 'DisplayName', lineName, ...
					'HandleVisibility', fcn_INTERNAL_onlyFirst(ith_maneuver - firstOfKind + 1));
			end
			% The parked car last, so it shows on top of the maneuvers
			fill(demoAxes, sceneData.ParkedCar(:,1), sceneData.ParkedCar(:,2), 'k', 'EdgeColor', 'k', 'DisplayName', 'parked car');
			% Zoomed to the vehicle and the car, where the maneuvers are
			placedPoses = reshape(permute(sceneData.PlacedHere.Poses(:,1:2,:), [1 3 2]), [], 2);
			axis(demoAxes, 'equal');
			xlim(demoAxes, [min(placedPoses(:,1))-5 max(placedPoses(:,1))+5]);
			ylim(demoAxes, [min(placedPoses(:,2))-5 max(placedPoses(:,2))+5]);
		else
			axis(demoAxes, 'equal');
		end
		xlabel(demoAxes, 'X [m]'); ylabel(demoAxes, 'Y [m]');

	case 9
		% How far before the cube the last moment to act comes, at four speeds
		speedsMph = sceneData.SpeedsNoReturn/0.44704;
		plot(demoAxes, speedsMph, sceneData.MetersBeforeBraking, 'b-o', 'LineWidth', 1.5, 'DisplayName', 'braking only');
		plot(demoAxes, speedsMph, sceneData.MetersBeforeSteering, 'm-s', 'LineWidth', 1.5, 'DisplayName', 'steering only');
		plot(demoAxes, speedsMph, sceneData.MetersBeforeCube, 'k-o', 'LineWidth', 2.5, 'MarkerFaceColor', 'k', ...
			'DisplayName', 'the last chance (either)');
		for ith_speed = 1:numel(speedsMph)
			text(demoAxes, speedsMph(ith_speed), sceneData.MetersBeforeCube(ith_speed), ...
				sprintf('  %.1f m', sceneData.MetersBeforeCube(ith_speed)), 'VerticalAlignment', 'top');
		end
		ylim(demoAxes, [0 1.3*max(sceneData.MetersBeforeCube)]);
		xlabel(demoAxes, 'Speed [mph]'); ylabel(demoAxes, 'Last moment to act, before the cube (CG) [m]');

	case 10
		% The last chance at every speed, dry and wet (the money plot)
		surfaceColors = {[0 0.45 0.74], [0.85 0.33 0.10]};
		speedsMph = sceneData.SpeedsLastChance/0.44704;
		for ith_surface = 1:numel(sceneData.Surfaces)
			thisColor = surfaceColors{ith_surface};
			% Wide first, then braking (light) and steering (dark) on top,
			% as in script_demo_VD_lastChance
			plot(demoAxes, speedsMph, sceneData.GapEither(ith_surface,:), '-', 'Color', thisColor, 'LineWidth', 4, ...
				'DisplayName', sprintf('%s: last chance (either)', sceneData.Surfaces(ith_surface)));
			plot(demoAxes, speedsMph, sceneData.GapBraking(ith_surface,:), '-', 'Color', 0.45*thisColor + 0.55, 'LineWidth', 1.2, ...
				'DisplayName', sprintf('%s: braking only', sceneData.Surfaces(ith_surface)));
			plot(demoAxes, speedsMph, sceneData.GapSteering(ith_surface,:), '-', 'Color', 0.45*thisColor, 'LineWidth', 1.2, ...
				'DisplayName', sprintf('%s: steering only', sceneData.Surfaces(ith_surface)));
		end
		ylim(demoAxes, [0 1.2*max(sceneData.GapEither, [], 'all')]);   % the braking-only lines go far higher
		xlabel(demoAxes, 'Speed [mph]');
		ylabel(demoAxes, 'Gap from front bumper to the cube [m]');
end
if stage >= 2
	legend(demoAxes); % fcn_VD_demoPanels places it under the plot, centered
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_onlyFirst
function visibleText = fcn_INTERNAL_onlyFirst(countOfKind)
% 'on' for the first line of a kind, so the legend lists each kind once
if 1 == countOfKind
	visibleText = 'on';
else
	visibleText = 'off';
end
end % Ends fcn_INTERNAL_onlyFirst
