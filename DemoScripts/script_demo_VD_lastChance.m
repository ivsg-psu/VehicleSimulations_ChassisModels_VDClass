%% script_demo_VD_lastChance
% Demo: the last chance to avoid an obstacle in the lane, at every speed
% (W042, D059). A car drives straight at a 10 in cube in its lane: how
% close can it get before nothing the driver does will miss it? The answer
% is the gap from the front bumper to the cube at the POINT OF NO RETURN,
% for braking only, steering only, and either, on a dry and a wet road.
% It is step 8 of script_demo_VD_maneuverEnvelopes, on its own; that demo
% explains the envelopes and the point of no return step by step.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_lastChance
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_VD_lastChance
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in mph and distances in m, as a driver in the US would say
% them; the cube is 10 in (0.254 m).
%
% This script was written on 2026_12_05 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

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
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first, then played as panels by fcn_VD_demoPanels (goal,
%   % setup, braking only, steering only, either, where they cross,
%   % summary); the navigator owns the figure, so fcn_VD_demoFigure is no
%   % longer called; the crossover speeds are told in the panels, not
%   % printed.

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - No "Press the x button" closing line: the navigation is plain
%   % enough without it (Sean, D187, Q222 A, as MF26 for demo 2)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The slow part is computed once and kept in
%   % Data/demoData_lastChance.mat, so the demo opens at once (Sean, 2026-12-23
%   % 5:27 AM); a changed setting or vehicle computes it again

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, and the axes' units in square brackets

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
speedsLastChance = 2:2:36;   % m/s
surfaces = ["dry" "wet"];
secondsPerStep = 3;          % how long each panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_maneuverEnvelopesPointOfNoReturn','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: the last chance to avoid a 10 in cube in the lane, at every speed', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');

% The slow part is done once and kept in Data/demoData_lastChance.mat, so the
% demo opens at once (fcn_VD_demoStoredResults). It is done again when a
% setting or the vehicle changes, or after typing demoRecompute = true
% before running this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_lastChance.mat');
resultSettings = struct('speedsLastChance', speedsLastChance, 'surfaces', surfaces, 'vehicleParameters', vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 10 s");
gapBraking = storedResults.gapBraking;
gapSteering = storedResults.gapSteering;
gapEither = storedResults.gapEither;
crossoverSpeed = storedResults.crossoverSpeed;
mphPerMps = 1/0.44704;

% What the drawing function needs, in one structure
sceneData.SpeedsMph = speedsLastChance*mphPerMps;
sceneData.Surfaces = surfaces;
sceneData.GapBraking = gapBraking;
sceneData.GapSteering = gapSteering;
sceneData.GapEither = gapEither;
sceneData.CrossoverSpeedMph = crossoverSpeed*mphPerMps;
sceneData.SurfaceColors = {[0 0.45 0.74], [0.85 0.33 0.10]};
sceneData.GapLimit = 1.05*max([gapBraking(:); gapSteering(:)]);

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
topSpeedMph = speedsLastChance(end)*mphPerMps;
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1 (goal): a car drives straight at a 10 in cube in its lane. How close can it get before nothing ' ...
	'the driver does will miss it? The answer: the gap from the front bumper to the cube at the point of no return.']}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2 (setup): a 2013 Prius at %.0f speeds from %.0f mph to %.0f mph, on a dry and a wet road; ' ...
	'for each, the maneuver envelope (41 steering commands, 3 s) finds the last place where braking, steering, or either still avoids the cube.'], ...
	numel(speedsLastChance), speedsLastChance(1)*mphPerMps, topSpeedMph)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: braking only (light) grows with the square of speed: the stopping distance. ' ...
	'At %.0f mph it is %.0f m dry and %.0f m wet.'], topSpeedMph, gapBraking(1,end), gapBraking(2,end))}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: steering only (dark) grows about in proportion to speed: the car needs a fixed sideways ' ...
	'distance, and covers ground faster. At low speed it is the worse choice (about %.0f m even at %.0f mph).'], ...
	gapSteering(1,1), speedsLastChance(1)*mphPerMps)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({'Panel 5: either (wide) is the smaller of the two at each speed: the last chance is whichever still works.'}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: the curves cross where steering starts to beat braking: about %.0f mph dry and %.0f mph wet ' ...
	'(circles). Above that, only steering still works close to the cube.'], sceneData.CrossoverSpeedMph(1), sceneData.CrossoverSpeedMph(2))}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7 (summary): above about %.0f mph (wet) or %.0f mph (dry), steering, not braking, is the last chance (panel 6). ' ...
	'At %.0f mph the driver must act at least %.0f m (dry) or %.0f m (wet) before the cube (panel 5).'], ...
	sceneData.CrossoverSpeedMph(2), sceneData.CrossoverSpeedMph(1), topSpeedMph, gapEither(1,end), gapEither(2,end)); ...
	sprintf('A driver (or automated system) that only brakes must act much earlier: %.0f m (dry) or %.0f m (wet) before (panel 3).', ...
	gapBraking(1,end), gapBraking(2,end))}, ...
	1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_lastChance', StartPanel=startPanel);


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
% The point of no return at each speed, on each surface
speedsLastChance = settings.speedsLastChance;
surfaces = settings.surfaces;
vehicleParameters = settings.vehicleParameters;

% The 10 in (0.254 m) test cube, 160 m ahead
cube = 0.127*[-1 -1; 1 -1; 1 1; -1 1];
cubeFar = cube + [160 0];
pathXFar = (0:0.1:159)';
pathPosesFar = [pathXFar zeros(size(pathXFar)) zeros(size(pathXFar))];
timesLong = (0:0.01:3)';
[~, growthPrius] = fcn_VD_maneuverEnvelopesGrowObstacle(cubeFar, VehicleParameters=vehicleParameters, FigNum=-1);
nearFace = 160 - 0.127;

% The point of no return at each speed, on each surface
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

% Where steering starts to beat braking, on each surface
crossoverSpeed = nan(1, numel(surfaces));
for ith_surface = 1:numel(surfaces)
	crossoverIndex = find(gapSteering(ith_surface,:) < gapBraking(ith_surface,:), 1, 'first');
	if ~isempty(crossoverIndex)
		crossoverSpeed(ith_surface) = speedsLastChance(crossoverIndex);
	end
end

% What the panels need
results = struct;
results.gapBraking = gapBraking;
results.gapSteering = gapSteering;
results.gapEither = gapEither;
results.crossoverSpeed = crossoverSpeed;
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
% Draws the scene up to a stage (1 the goal and 2 the setup: empty axes;
% 3 braking only; 4 steering only; 5 either; 6 the crossings) into
% cleared axes
stepLines = {};
grid(demoAxes, 'on');
xlim(demoAxes, [0 ceil(max(sceneData.SpeedsMph)/10)*10]);
ylim(demoAxes, [0 sceneData.GapLimit]);
xlabel(demoAxes, 'Speed [mph]');
ylabel(demoAxes, 'Gap from the front bumper to the cube [m]');
colors = sceneData.SurfaceColors;
for ith_surface = 1:numel(sceneData.Surfaces)
	surfaceName = sceneData.Surfaces(ith_surface);
	% Blue for dry, orange for wet: light for braking, dark for steering.
	% The last chance is wide and drawn first, so the thin line it follows
	% stays visible on top of it
	if stage >= 5
		plot(demoAxes, sceneData.SpeedsMph, sceneData.GapEither(ith_surface,:), '-', 'Color', colors{ith_surface}, ...
			'LineWidth', 4, 'DisplayName', surfaceName + ": last chance (either)");
	end
	if stage >= 3
		plot(demoAxes, sceneData.SpeedsMph, sceneData.GapBraking(ith_surface,:), '-', 'Color', 0.45*colors{ith_surface} + 0.55, ...
			'LineWidth', 1.2, 'DisplayName', surfaceName + ": braking only");
	end
	if stage >= 4
		plot(demoAxes, sceneData.SpeedsMph, sceneData.GapSteering(ith_surface,:), '-', 'Color', 0.45*colors{ith_surface}, ...
			'LineWidth', 1.2, 'DisplayName', surfaceName + ": steering only");
	end
end
if stage >= 6
	for ith_surface = 1:numel(sceneData.Surfaces)
		crossMph = sceneData.CrossoverSpeedMph(ith_surface);
		crossGap = interp1(sceneData.SpeedsMph, sceneData.GapEither(ith_surface,:), crossMph);
		plot(demoAxes, crossMph, crossGap, 'o', 'MarkerSize', 10, 'LineWidth', 2, 'Color', colors{ith_surface}, ...
			'DisplayName', sprintf('%s: steering beats braking from %.0f mph', sceneData.Surfaces(ith_surface), crossMph));
	end
end
if stage >= 3
	legend(demoAxes); % fcn_VD_demoPanels places it under the plot, centered
end
end % Ends fcn_INTERNAL_drawScene
