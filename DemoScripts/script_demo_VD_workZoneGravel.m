%% script_demo_VD_workZoneGravel
% Demo: does a steering controller tuned on pavement struggle when a work
% zone moves traffic onto a gravel shoulder? A 45 mph work zone whose
% cones shift the right lane onto the shoulder, driven by dt7dof (brush
% tires) with two look-ahead steering controllers ("drivers") that were
% tuned on a paved shoulder and are never retuned: the TUNED one (the best
% of 54 settings on pavement) and a GENTLE one.
%
%   1. The work zone    the road, its cones, and the path to follow
%   2. Two drivers      the shoulder turns to gravel; each driver's
%                       look-ahead point
%   3. Standard taper   both drivers on the MUTCD taper, gravel shoulder
%   4. Shorter tapers   the taper squeezed from 82.3 m to 20.6 m: tuned
%                       driver, paved vs gravel shoulder
%   5. The worst case   tuned vs gentle on gravel, 20.6 m taper
%   6. Driven           the worst case, animated
%   7. Where the gravel is   one 20 m gravel patch moved along the road,
%                       tuned driver (each place a new run)
%   8. Same patch       the gentle driver over the same patch
%   9. Softer tires     gravel also lowers the tires' cornering stiffness
%  10. What it means    the answer to the question
%
% Everything is simulated first (about 170 live runs, a few minutes; the
% script says so and counts them), then played as panels in one figure:
% each step's narration is its claim, and the charts under the road map
% are the evidence (assertion-evidence style). Lateral error is signed: up
% (+) is toward the cones, as on the map, down (-) toward the shoulder's
% edge. Leaving the lane onto the shoulder is usually forgiving; a car
% that hits a cone sends it into the work zone, where people work.
%
% What each step shows, and why it is built that way:
% Documents/Documentation_VDClass_DemoWorkZoneGravel.md
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_workZoneGravel
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 12; script_demo_VD_workZoneGravel
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in mph, distances in m (the cones' spacing in ft), and gains
% in rad/m; friction, and how much of it is used, are ratios, without a unit.
%
% This script was written on 2026_12_08 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workZoneGravel
%   % * First write (W061; design D089 to D100): from Claude's study of
%   %   2026-12-08 and the storyboard Sean reviewed in five rounds
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workZoneGravel
%   % * States read by name (vehicle.X), not by column number (W006)
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workZoneGravel
%   % * The window stays where the user put it when the demo is run again
%   %   (fcn_VD_demoFigure, W106, D137)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): every run is simulated
%   % first (with a count of the runs printed), then the story is played
%   % as panels by fcn_VD_demoPanels: the goal, then one panel per step;
%   % the two drives are animations, one step per frame, with marks at
%   % the taper corners and at the tuned car's worst moment; the shorter
%   % tapers and the moving patch step through each taper or place. Each
%   % panel redraws from scratch, so the reader can step back and forward;
%   % demoStartPanel opens it at a chosen panel. The claims and their
%   % numbers are the same; the headline is now the panel's narration
%   % (it wraps, D158). fcn_VD_demoFigure and demoPauseSeconds are no
%   % longer used. The variables zone and headline (the last step's)
%   % stay in the workspace, as before.
% - The two cars in the drives are the library's stick figure,
%   % fcn_VD_plotVehicleStickFigure (double track, front wheels at their
%   % true angle), in place of colored body boxes; each run keeps its
%   % steering for it (W093)
% - The 168 runs are stored in Data/demoData_workZoneGravel.mat the first
%   % time and loaded after that, with the settings they were made with;
%   % any change of setting or car simulates them again (W128, MF16)

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - No "Press the x button" closing line: the navigation is plain
%   % enough without it (Sean, D187, Q222 A, as MF26 for demo 2)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workZoneGravel
%   % * Shows the CG's lateral offset (README C2: + to the LEFT), the
%   %   negative of fcn_VD_pathTrackingError's error r - y, so its plots
%   %   and numbers are unchanged (W130)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workZoneGravel
%   % * Step 10 and the summary name the exception to "never toward the
%   %   cones": a gravel patch can push the tuned driver that way (Q328 A)
%   % * The gentle driver's note takes the color of its line (purple where
%   %   only the softer-tire run is drawn)
%   % * Every chart: the gray lines from earlier steps are in the legend
%   %   (panels 6, 10 to 13; Q328, Q330)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, and the summary names the panels. The
%   % claims (headline1 to headline10) no longer carry the step's number: the
%   % panel adds its own

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - Which tire model is closer to real gravel (step 9) needs tire data.


%% Settings for this demo (EDIT HERE)
workZoneSpeed = 45*0.44704;                    % m/s (45 mph)
shorterTapers = [70 60 50 41.1 35 30 25 20.6]; % m, after the MUTCD taper (the last one is used from step 5 on)
highFriction = 0.75;                           % pavement
gravelFriction = 0.40;                         % gravel
driverNames = {'tuned', 'gentle'};
lookAheadTimes = [0.25 0.75];                  % s: the look-ahead distance is this times the speed
proportionalGains = [10^-0.25 10^-1.5];        % rad/m: 0.56 and 0.032
patchLength = 20;                              % m, the gravel patch of steps 7 and 8
patchStarts = 60:5:340;                        % m, where the patch starts, one run each
secondsPerStep = 5;                            % how long each still panel shows while playing
secondsPerFrame = 0.1;                         % the drives: each frame is 0.25 s of driving (2.5x real time)
secondsPerSweepStep = 0.5;                     % the taper and patch sweeps: each taper or place

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_dt7dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: a work zone moves traffic onto a gravel shoulder', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work, part 1: the car, the roads, the drivers
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% The standard work-zone path: MUTCD tapers at this speed (82.3 m at 45 mph)
[~, mutcdInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', WorkZoneSpeed=workZoneSpeed, FigNum=-1);
laneWidth = mutcdInfo.LaneWidth;
% The road: two lanes our way and a shoulder. Its centerline (the double
% yellow) is 1.5 lanes left of the car's lane center (README C9), so the
% shoulder (t from -3 to -2 lanes) is the lane the cones move traffic onto.
roadReference = [-50 1.5*laneWidth; 1000 1.5*laneWidth];
roadPaved = fcn_VD_fillStandardRoadSurface('dry', HighFriction=highFriction, ReferencePath=roadReference);
roadGravel = fcn_VD_fillStandardRoadSurface('gravelShoulder', HighFriction=highFriction, ...
	ShoulderFriction=gravelFriction, LaneWidth=laneWidth, ReferencePath=roadReference);
% A speed controller holds 45 mph
speedParameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
speedParameters.TargetSpeed = workZoneSpeed;
speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', speedParameters);

% Everything the steps and the drawing share, in one structure
zone = struct();
zone.Speed = workZoneSpeed;
zone.LW = laneWidth;
zone.Body = struct('Front', vehicleParameters.DistancesWheelbase - vehicleParameters.DistancesCGFromRearAxle + vehicleParameters.DistancesFrontOverhang, ...
	'Rear', vehicleParameters.DistancesCGFromRearAxle + vehicleParameters.DistancesRearOverhang, 'Width', vehicleParameters.DistancesWidth);
zone.LaneMargin = (laneWidth - zone.Body.Width)/2;   % how far the CG can move before a tire leaves the lane
zone.VehicleParameters = vehicleParameters;          % the car's sizes, for its stick figure (W093)
zone.Tapers = [mutcdInfo.TaperLength shorterTapers];
zone.LookAhead = workZoneSpeed*lookAheadTimes;
zone.Gains = proportionalGains;
zone.Names = driverNames;
zone.HighFriction = highFriction;
zone.GravelFriction = gravelFriction;
zone.Colors = {[0.85 0.10 0.10], [0.00 0.35 0.80]};   % tuned red, gentle blue
zone.PavedColor = [0.35 0.35 0.35];
zone.SoftColor = [0.55 0.15 0.70];
zone.FaintColor = [0.78 0.78 0.78];
zone.Goal = sprintf(['does a steering controller tuned on pavement struggle when a work zone moves traffic ' ...
	'onto a gravel shoulder?  (%.0f mph, gains never retuned)'], workZoneSpeed/0.44704);
zone.XLimits = [50 480];
zone.YLimits = [-1.5*laneWidth - 1, 0.5*laneWidth + laneWidth/3];
zone.PatchStarts = patchStarts;
zone.PatchLength = patchLength;
numTapers = numel(zone.Tapers);
mutcd = 1; shortest = numTapers;
zone.Sweep = cell(numTapers, 2, 2);            % (taper, driver, road): road 1 paved, 2 gravel
zone.SweepSoft = cell(numTapers, 2);           % (taper, driver): gravel, softer tires
zone.PatchRuns = {cell(numel(patchStarts),1), cell(numel(patchStarts),1)};
zone.SafeIndex = numTapers;
zone.TunedPeakRow = [];
m = zone.LaneMargin;

%% The work, part 2: every run, simulated first
% Each run is a closed-loop dt7dof drive through the work zone. Long: the
% count is printed every 20 runs (rule 8 of Templates' demo rules).
numRunsTotal = numTapers*2*2 + numel(patchStarts)*2 + numTapers*2;
% The runs are stored in a data file, made the first time, and loaded
% after that (MF16, Sean 2026-12-17: "why didn't we store these
% trajectories? ... And if it doesn't [exist], only then would we run the
% simulations to refill the data file"). The file keeps the settings its
% runs were made with; if any setting, the car, or runsVersion differs,
% the runs are simulated again and the file is rewritten. Change
% runsVersion when fcn_INTERNAL_simulate (below) changes what it keeps.
runsVersion = 1;
% The shortest taper's path (steps 7 and 8, and the claims below need it)
[shortPath, shortInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=zone.Tapers(shortest), FigNum=-1);
runsFile = fullfile('Data', 'demoData_workZoneGravel.mat');
runSettings = struct('RunsVersion', runsVersion, 'Speed', workZoneSpeed, 'Tapers', zone.Tapers, ...
	'HighFriction', highFriction, 'GravelFriction', gravelFriction, 'LookAhead', zone.LookAhead, 'Gains', zone.Gains, ...
	'PatchStarts', patchStarts, 'PatchLength', patchLength, 'VehicleParameters', vehicleParameters);
flagRunsLoaded = false;
if isfile(runsFile)
	storedRuns = load(runsFile, 'runSettings', 'storedSweep', 'storedSweepSoft', 'storedPatchRuns');
	if isfield(storedRuns, 'runSettings') && isequaln(storedRuns.runSettings, runSettings)
		zone.Sweep = storedRuns.storedSweep;
		zone.SweepSoft = storedRuns.storedSweepSoft;
		zone.PatchRuns = storedRuns.storedPatchRuns;
		flagRunsLoaded = true;
		fprintf(1, 'Loaded the %d stored runs from %s.\n', numRunsTotal, runsFile);
	else
		fprintf(1, 'The stored runs in %s were made with other settings: simulating them again.\n', runsFile);
	end
	clear storedRuns
end
if ~flagRunsLoaded
fprintf(1, 'Simulating %d closed-loop dt7dof runs through the work zone (a few minutes; a count every 20 runs)...\n', numRunsTotal);
runCount = 0;
runTimer = tic;

% Steps 3 and 4: every taper, both drivers, paved and gravel shoulders
for ith_taper = 1:numTapers
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=zone.Tapers(ith_taper), FigNum=-1);
	for ith_driver = 1:2
		zone.Sweep{ith_taper, ith_driver, 1} = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadPaved, ith_driver, [], vehicleParameters, speedController);
		zone.Sweep{ith_taper, ith_driver, 2} = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadGravel, ith_driver, [], vehicleParameters, speedController);
		runCount = fcn_INTERNAL_count(runCount, 2, numRunsTotal, runTimer);
	end
end

% Steps 7 and 8: one gravel patch moved along a paved road, on the
% shortest taper. Each place of the patch is a new run.
for ith_driver = 1:2
	for ith_patch = 1:numel(patchStarts)
		% Stations along the road are X + 50 (the road starts at X = -50)
		roadPatch = fcn_VD_fillStandardRoadSurface('icePatch', HighFriction=highFriction, LowFriction=gravelFriction, ...
			PatchStart=patchStarts(ith_patch) + 50, PatchLength=patchLength, LaneWidth=laneWidth, ReferencePath=roadReference);
		zone.PatchRuns{ith_driver}{ith_patch} = fcn_INTERNAL_simulate(zone, shortPath, shortInfo, roadPatch, ith_driver, [], vehicleParameters, speedController);
		runCount = fcn_INTERNAL_count(runCount, 1, numRunsTotal, runTimer);
	end
end

% Step 9: softer tires. So far gravel lowered only the grip (the peak
% force). Real tires on gravel are also softer: here their cornering
% stiffness drops in proportion to the friction under them (dt7dof option
% StiffnessReferenceFriction: the stiffness is as measured at mu 0.75,
% scaled by mu/0.75).
for ith_taper = 1:numTapers
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=zone.Tapers(ith_taper), FigNum=-1);
	for ith_driver = 1:2
		zone.SweepSoft{ith_taper, ith_driver} = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadGravel, ith_driver, highFriction, vehicleParameters, speedController);
		runCount = fcn_INTERNAL_count(runCount, 1, numRunsTotal, runTimer);
	end
end
fprintf(1, 'All %d runs done in %.0f s.\n', numRunsTotal, toc(runTimer));
% Stored for next time (the shortest tapers' paths are rebuilt below, so
% only the runs are kept)
storedSweep = zone.Sweep; storedSweepSoft = zone.SweepSoft; storedPatchRuns = zone.PatchRuns;
save(runsFile, 'runSettings', 'storedSweep', 'storedSweepSoft', 'storedPatchRuns');
clear storedSweep storedSweepSoft storedPatchRuns
fprintf(1, 'Stored the runs in %s, for next time.\n', runsFile);
end % Ends the simulation of the runs, when they were not stored

%% The work, part 3: each step's claim, from the runs
% The claims are computed, so changing a setting can never leave a false
% claim on the figure. Each headline is {the claim; its details}.
mu = char(956); arrow = char(8594);   % the Greek mu and a right arrow, for the narration
e = @(taper, driver, road) zone.Sweep{taper, driver, road}.PeakError;
peakUse = @(taper, driver, road) zone.Sweep{taper, driver, road}.PeakUtilization;

headline1 = {'Cones shift the right lane onto the shoulder.', ...
	sprintf('%.0f mph. The cones move the lane %.2f m over an %.1f m taper, the MUTCD minimum; one cone every 20 ft.', ...
	workZoneSpeed/0.44704, laneWidth, zone.Tapers(mutcd))};
headline2 = {'now the shoulder is gravel, and two drivers will drive it.', ...
	sprintf(['Gravel %s %.2f (paved %.2f). Both drivers were tuned on a paved shoulder and are never retuned: ' ...
	'the tuned one steers by a point %.0f m ahead, the gentle one by a point %.0f m ahead.'], mu, gravelFriction, highFriction, zone.LookAhead(1), zone.LookAhead(2))};
headline3 = {fcn_INTERNAL_pick(max(e(mutcd,1,2), e(mutcd,2,2)) < m/2, 'on the standard taper, both drivers stay close to their path on gravel.', ...
	'on the standard taper, gravel already pushes the drivers toward the lane edge.'), ...
	sprintf('%.1f m taper, gravel shoulder. Farthest from the path: tuned %.2f m, gentle %.2f m. A tire leaves the lane at %.2f m.', ...
	zone.Tapers(mutcd), e(mutcd,1,2), e(mutcd,2,2), m)};
headline4 = {fcn_INTERNAL_pick(e(shortest,1,2) > m && e(shortest,1,1) < m, 'on shorter tapers, gravel pushes the tuned driver out of its lane.', ...
	'on shorter tapers, gravel pushes the tuned driver farther from its path.'), ...
	sprintf(['Tuned driver, %.1f m taper: %.2f m from its path with a paved shoulder, %.2f m with gravel, ' ...
	'where it needs more grip than there is (friction use %.2f).'], zone.Tapers(shortest), e(shortest,1,1), e(shortest,1,2), peakUse(shortest,1,2))};
headline5 = {fcn_INTERNAL_pick(e(shortest,2,2) < m && e(shortest,1,2) > m, 'on the same gravel, the gentle driver stays in its lane.', ...
	'on the same gravel, the gentle driver stays closer to its path.'), ...
	sprintf(['%.1f m taper, gravel shoulder (circled): tuned %.2f m, gentle %.2f m from its path. The gentle driver looks farther ahead and turns earlier. ' ...
	'The next steps all use this taper.'], zone.Tapers(shortest), e(shortest,1,2), e(shortest,2,2))};

% Step 6: the tuned car's worst moment, where it is farthest from its path
tunedWorst = zone.Sweep{shortest, 1, 2};
[~, zone.TunedPeakRow] = max(abs(tunedWorst.Error));
cornerNames = {'start of the first taper', 'end of the first taper', 'start of the second taper', 'end of the second taper'};
passedCorner = max(1, find(shortInfo.Corners(:,1) <= tunedWorst.X(zone.TunedPeakRow), 1, 'last'));
sideOfWorst = fcn_INTERNAL_pick(tunedWorst.Error(zone.TunedPeakRow) < 0, 'toward the shoulder edge', 'toward the cones');
headline6 = {fcn_INTERNAL_pick(e(shortest,1,2) > m, ...
	fcn_INTERNAL_pick(tunedWorst.Error(zone.TunedPeakRow) < 0, 'driven: the tuned car runs off the edge of the shoulder; the gentle car stays on it.', ...
	'driven: the tuned car swings out of its lane toward the cones; the gentle car stays in.'), ...
	'driven: the tuned car swings wide; the gentle car stays closer.'), ...
	sprintf(['Just past the %s the tuned car reaches its grip limit and swings %.2f m wide of its path %s (circled); ' ...
	'the gentle car stays within %.2f m and below its limit.'], cornerNames{passedCorner}, e(shortest,1,2), sideOfWorst, e(shortest,2,2))};

% Step 7, from the tuned driver's patch runs
tunedLefts = cellfun(@(run) run.MaxLeft, zone.PatchRuns{1});
tunedRights = cellfun(@(run) run.MaxRight, zone.PatchRuns{1});
patchErrors = cellfun(@(run) run.PeakError, zone.PatchRuns{1});
flagBothSides = any(tunedLefts > m) && any(tunedRights < -m);
% Where the cone-side crossings peak: beside the cones, or past the last one?
conePeakX = cellfun(@(run) run.MaxLeftX, zone.PatchRuns{1}(tunedLefts > m));
flagPastLastCone = ~isempty(conePeakX) && all(conePeakX > max(shortInfo.Cones(:,1)));
headline7 = {fcn_INTERNAL_pick(flagBothSides, 'one short gravel patch at the end of a taper pushes the tuned driver over the lane line on both sides.', ...
	fcn_INTERNAL_pick(any(patchErrors > m), 'one short gravel patch is enough to push the tuned driver out of its lane.', ...
	'one short gravel patch moves the tuned driver, but it stays in its lane.')), ...
	sprintf(['Paved shoulder, %.1f m taper, one %.0f m gravel patch moved %.0f m at a time, each place a new run. With no patch: %.2f m. ' ...
	'With it: up to %.2f m toward the shoulder and %.2f m toward the cones%s.'], zone.Tapers(shortest), patchLength, patchStarts(2) - patchStarts(1), ...
	e(shortest,1,1), -min(tunedRights), max(tunedLefts), fcn_INTERNAL_pick(flagPastLastCone, ' (just past the last cone, into the open lane)', ''))};

% Step 8, the gentle driver over the same patch
gentlePatchErrors = cellfun(@(run) run.PeakError, zone.PatchRuns{2});
gentlePatchUses = cellfun(@(run) run.PeakUtilization, zone.PatchRuns{2});
headline8 = {fcn_INTERNAL_pick(max(gentlePatchErrors) < m, 'the gentle driver crosses the same patch and stays in its lane.', ...
	'the gentle driver also leaves its lane on the patch.'), ...
	sprintf(['Gentle driver, same taper and patch: %.2f m from its path with no patch, at most %.2f m with it. ' ...
	'The patch takes grip it had to spare (friction use %.2f %s up to %.2f).'], e(shortest,2,1), max(gentlePatchErrors), ...
	peakUse(shortest,2,1), arrow, max(gentlePatchUses))};

% Step 9, softer tires
softRun = zone.SweepSoft{shortest, 2};
headline9 = {fcn_INTERNAL_pick(softRun.PeakError > m, ...
	sprintf('if gravel also softens the tires, even the gentle driver leaves its lane %s on the shortest taper.', ...
	fcn_INTERNAL_pick(softRun.MaxLeft >= -softRun.MaxRight, 'toward the cones', 'toward the shoulder')), ...
	'if gravel also softens the tires, the gentle driver drifts farther from its path.'), ...
	sprintf(['Gravel lowers the grip; here it also lowers the tires'' cornering stiffness (x %.2f, as %s %.2f/%.2f). ' ...
	'Gentle driver, %.1f m taper: %.2f m %s %.2f m from its path.'], gravelFriction/highFriction, mu, gravelFriction, highFriction, ...
	zone.Tapers(shortest), e(shortest,2,2), arrow, softRun.PeakError)};

% Step 10, what it means: the shortest taper at and above which every case
% simulated stays in its lane
everyCase = zeros(numTapers, 1);
for ith_taper = 1:numTapers
	everyCase(ith_taper) = max([e(ith_taper,1,1) e(ith_taper,1,2) e(ith_taper,2,1) e(ith_taper,2,2) ...
		zone.SweepSoft{ith_taper,1}.PeakError zone.SweepSoft{ith_taper,2}.PeakError]);
end
firstDeparture = find(everyCase >= m, 1);
zone.SafeIndex = fcn_INTERNAL_pick(isempty(firstDeparture), numTapers, max(1, firstDeparture - 1));
% Does any taper case cross the cone-side line?
allSweeps = [reshape(zone.Sweep, [], 1); reshape(zone.SweepSoft, [], 1)];
flagConeSide = any(cellfun(@(run) run.MaxLeft, allSweeps) > m);
% The gravel patch of step 7 is the exception: does it push the tuned driver over that line?
patchException = fcn_INTERNAL_pick(any(tunedLefts > m), ' (one gravel patch can: panel 9)', '');
headline10 = {fcn_INTERNAL_pick(zone.SafeIndex < numTapers, ...
	fcn_INTERNAL_pick(~flagConeSide, ['on standard tapers both drivers handle gravel; very short tapers push them out toward the shoulder edge, never toward the cones' patchException '.'], ...
	'on standard tapers both drivers handle gravel; only very short tapers push them out of their lane.'), ...
	'on every taper simulated, both drivers handle gravel.'), ...
	sprintf(['Every case simulated stays in its lane at %.0f m and longer (MUTCD: %.1f m; shaded: shorter). At %.1f m: tuned %.2f m, ' ...
	'gentle %.2f m, gentle with softer tires %.2f m from its path.'], ...
	zone.Tapers(zone.SafeIndex), zone.Tapers(mutcd), zone.Tapers(shortest), e(shortest,1,2), e(shortest,2,2), softRun.PeakError)};
headline = headline10;   % the last step's claim, kept in the workspace as before

%% The work, part 4: what each panel draws
% Each still panel draws one "state" (fcn_INTERNAL_stateForStep): its
% layout, the lines it compares (bold), and lines from earlier steps that
% still help (faint grey).
showing = @(text) ['Showing: ' text];
state1 = fcn_INTERNAL_stateForStep(1, zone, headline1, showing('the road and its cones (no cars yet)'));
state2 = fcn_INTERNAL_stateForStep(2, zone, headline2, showing('the two drivers just before the first corner, with the point each steers by (gravel shoulder)'));
state3 = fcn_INTERNAL_stateForStep(3, zone, headline3, showing(sprintf('tuned (red) and gentle (blue)  |  %.1f m tapers  |  gravel shoulder  |  charts: along the road', zone.Tapers(mutcd))));
% Step 4 steps through the shorter tapers, one at a time; its last step is
% the shortest taper with every earlier one faded
states4 = cell(numTapers-1, 1);
for ith_taper = 2:numTapers
	thisState = fcn_INTERNAL_stateForStep(4, zone, headline4, ...
		showing(sprintf('tuned driver only  |  %.1f m tapers (earlier ones faded)  |  gravel shoulder  |  charts: by taper length, paved vs gravel shoulder', zone.Tapers(ith_taper))));
	thisState.Taper = zone.Tapers(ith_taper); thisState.TraceTaper = ith_taper;
	thisState.FadedTapers = 1:ith_taper-1; thisState.ChartTapers = 1:ith_taper;
	states4{ith_taper-1} = thisState;
end
state5 = fcn_INTERNAL_stateForStep(5, zone, headline5, showing(sprintf('tuned (red) and gentle (blue)  |  %.1f m tapers  |  gravel shoulder  |  charts: by taper length', zone.Tapers(shortest))));
state6 = fcn_INTERNAL_stateForStep(6, zone, headline6, showing(sprintf('tuned (red) and gentle (blue)  |  %.1f m tapers  |  gravel shoulder  |  charts: along the road', zone.Tapers(shortest))));
% Steps 7 and 8 step through the patch's places (every other one), then
% end on the place that pushed that driver farthest
patchPlacesShown = unique([1:2:numel(patchStarts) numel(patchStarts)]);
states7 = cell(numel(patchPlacesShown)+1, 1);
states8 = cell(numel(patchPlacesShown)+1, 1);
for ith_shown = 1:numel(patchPlacesShown)
	ith_patch = patchPlacesShown(ith_shown);
	patchText = sprintf('%.1f m tapers  |  paved shoulder, one %.0f m gravel patch at X %.0f m to %.0f m (a new run)  |  charts: one dot per run, at the patch''s place', ...
		zone.Tapers(shortest), patchLength, patchStarts(ith_patch) + [0 patchLength]);
	thisState = fcn_INTERNAL_stateForStep(7, zone, headline7, showing(['tuned driver only  |  ' patchText]));
	thisState.PatchIndex = ith_patch; thisState.PatchShownUpTo = [ith_patch 0];
	states7{ith_shown} = thisState;
	thisState = fcn_INTERNAL_stateForStep(8, zone, headline8, showing(['gentle driver only  |  ' patchText]));
	thisState.PatchIndex = ith_patch; thisState.PatchShownUpTo(2) = ith_patch;
	states8{ith_shown} = thisState;
end
states7{end} = fcn_INTERNAL_stateForStep(7, zone, headline7, showing(sprintf(['tuned driver only  |  %.1f m tapers  |  paved shoulder, one %.0f m gravel patch ' ...
	'(worst place)  |  charts: one dot per run, at the patch''s place'], zone.Tapers(shortest), patchLength)));
states8{end} = fcn_INTERNAL_stateForStep(8, zone, headline8, showing(sprintf(['gentle driver only  |  %.1f m tapers  |  paved shoulder, one %.0f m gravel patch ' ...
	'(worst place for it)  |  charts: one dot per run, at the patch''s place'], zone.Tapers(shortest), patchLength)));
state9 = fcn_INTERNAL_stateForStep(9, zone, headline9, showing(sprintf(['gentle driver only  |  %.1f m tapers  |  gravel shoulder: grip-only tires (blue), ' ...
	'softer tires (purple)  |  charts: along the road'], zone.Tapers(shortest))));
state10 = fcn_INTERNAL_stateForStep(10, zone, headline10, showing(sprintf(['tuned on gravel (red), gentle on gravel with softer tires (purple)  |  ' ...
	'%.1f m tapers  |  charts: by taper length'], zone.Tapers(shortest))));

% The two drives (steps 3 and 6): frames every 0.25 s of driving, with
% marks where the cars pass the taper corners, and (step 6) at the tuned
% car's worst moment
drive3 = fcn_INTERNAL_driveFrames(zone, mutcd, [60 460], []);
drive6 = fcn_INTERNAL_driveFrames(zone, shortest, [60 400], tunedWorst.X(zone.TunedPeakRow));
realTimeFactor = 0.25/secondsPerFrame;

%% The panels: one per step of the story
% Each panel's drawing function draws its scene from scratch, so any
% panel can be shown again.
drawState = @(thisState) @(demoAxes, stepIndex) fcn_INTERNAL_render(demoAxes, zone, thisState);
drawStates = @(theseStates) @(demoAxes, stepIndex) fcn_INTERNAL_render(demoAxes, zone, theseStates{stepIndex});
drawDrive = @(drive, text) @(demoAxes, stepIndex) fcn_INTERNAL_drawDriveFrame(demoAxes, zone, drive, stepIndex, text);
% A claim's lines, the first one starting with its panel's number
numbered = @(panelNumber, claim) [{sprintf('Panel %d: %s', panelNumber, claim{1})}; reshape(claim(2:end), [], 1)];
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1 (goal): ' zone.Goal]; [headline1{1} ' ' headline1{2}]}, ...
	1, secondsPerStep, drawState(state1)); ...
	fcn_INTERNAL_makePanel(numbered(2, headline2), 1, secondsPerStep, drawState(state2)); ...
	fcn_INTERNAL_makePanel([numbered(3, headline3(1)); {sprintf(['Driven at true scale, a camera following, %.1fx real time. Blue ticks on the bar: ' ...
	'the taper corners. The charts come in the next panel.'], realTimeFactor)}], ...
	drive3.NumFrames, secondsPerFrame, drawDrive(drive3, sprintf('tuned (red) and gentle (blue)  |  %.1f m tapers  |  gravel shoulder  |  true scale, camera following', zone.Tapers(mutcd))), ...
	drive3.Marks); ...
	fcn_INTERNAL_makePanel(numbered(4, headline3), 1, secondsPerStep, drawState(state3)); ...
	fcn_INTERNAL_makePanel(numbered(5, headline4), numTapers-1, secondsPerSweepStep*[ones(1,numTapers-2) secondsPerStep/secondsPerSweepStep], drawStates(states4)); ...
	fcn_INTERNAL_makePanel(numbered(6, headline5), 1, secondsPerStep, drawState(state5)); ...
	fcn_INTERNAL_makePanel([numbered(7, headline6(1)); {sprintf(['Driven at true scale, a camera following, %.1fx real time. Blue ticks on the bar: ' ...
	'the taper corners and (last) the tuned car''s worst moment. The charts come in the next panel.'], realTimeFactor)}], ...
	drive6.NumFrames, secondsPerFrame, drawDrive(drive6, sprintf('tuned (red) and gentle (blue)  |  %.1f m tapers  |  gravel shoulder  |  true scale, camera following', zone.Tapers(shortest))), ...
	drive6.Marks); ...
	fcn_INTERNAL_makePanel(numbered(8, headline6), 1, secondsPerStep, drawState(state6)); ...
	fcn_INTERNAL_makePanel(numbered(9, headline7), numel(states7), secondsPerSweepStep*[ones(1,numel(states7)-1) secondsPerStep/secondsPerSweepStep], drawStates(states7)); ...
	fcn_INTERNAL_makePanel(numbered(10, headline8), numel(states8), secondsPerSweepStep*[ones(1,numel(states8)-1) secondsPerStep/secondsPerSweepStep], drawStates(states8)); ...
	fcn_INTERNAL_makePanel(numbered(11, headline9), 1, secondsPerStep, drawState(state9)); ...
	fcn_INTERNAL_makePanel(numbered(12, headline10), 1, secondsPerStep, drawState(state10)); ...
	fcn_INTERNAL_makePanel({['Panel 13 (summary): ' headline10{1}]; ...
	'Notice: a driver tuned on pavement is fine on gravel (panel 4) until the road asks for more grip than gravel has (panel 5); then the driver that kept a margin (the gentle one) copes (panel 6).'}, 1, secondsPerStep, drawState(state10))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_workZoneGravel', StartPanel=startPanel);

%% Make it yours
% * Change the EDIT HERE values: the speed, the tapers, the frictions, the
%   two drivers' look-ahead times and gains, the patch's length and places.
% * Draw the work zone on its own:
%   fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=20.6, FigNum=2)
% * Every run is kept in zone.Sweep{taper, driver, road} (road 1 paved, 2
%   gravel), zone.SweepSoft{taper, driver} and zone.PatchRuns{driver}{place}:
%   each has X, Y, Yaw, T, Error (the lateral offset, README C2: + to the left, toward the cones),
%   Utilization (friction use) and their peaks.
% * Try a third driver between the two: look-ahead 0.5 s, gain 0.1.
% * Try 55 mph: the MUTCD taper gets longer (WorkZoneSpeed=55*0.44704).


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
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction, markSteps)
% One panel, with the fields fcn_VD_demoPanels reads; markSteps (optional)
% are the steps worth jumping to, shown as blue ticks on the progress bar
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
if nargin < 5
	markSteps = [];
end
panel.Marks = markSteps;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_count
function runCount = fcn_INTERNAL_count(runCount, numNew, numRunsTotal, runTimer)
% Counts runs done, and prints the count every 20 runs
runsBefore = runCount;
runCount = runCount + numNew;
if floor(runCount/20) > floor(runsBefore/20)
	fprintf(1, '   %d of %d runs (%.0f s)\n', runCount, numRunsTotal, toc(runTimer));
end
end % Ends fcn_INTERNAL_count

%% fcn_INTERNAL_simulate
function run = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadSurface, driver, stiffnessReference, vehicleParameters, speedController)
% One closed-loop dt7dof run through the work zone, from X = 0 at 45 mph to
% 100 m past the second taper. Keeps every 5th sample (every 0.05 s) for
% drawing, and the peaks from every sample.
controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
	struct('LookAheadDistance', zone.LookAhead(driver), 'ProportionalGain', zone.Gains(driver), 'MaxSteeringAngle', 30*pi/180));
endTime = (pathInfo.Corners(4,1) + 100)/zone.Speed + 0.5;
[states, timeHistory, inputsUsed, results] = fcn_VD_dt7dofRK4([zone.Speed 0 0 0 0 0], 0.01, [0 endTime], ...
	[0 0 0; endTime 0 0], vehicleParameters, SteeringController=controller, TorqueController=speedController, ...
	RoadSurface=roadSurface, StiffnessReferenceFriction=stiffnessReference, FigNum=-1);
numPoints = min([size(states,1), numel(timeHistory), size(results.FrictionAtWheels,1), size(results.Acceleration,1)]);
states = states(1:numPoints,:);
vehicle = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);   % the states by name
% The lateral offset from the path (README C2): + to the LEFT, toward the
% cones; the negative of the tracking error r - y
cgOffsets = -fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath, FigNum=-1);
cgOffsets = cgOffsets(1:numPoints);
% Friction use: how much of the grip under the car its acceleration needs (1 = all of it)
utilization = sqrt(sum(results.Acceleration(1:numPoints,:).^2, 2))./(9.81*mean(results.FrictionAtWheels(1:numPoints,:), 2));
[maxLeft, leftRow] = max(cgOffsets);
run.PeakError = max(abs(cgOffsets));
run.MaxLeft = maxLeft;
run.MaxLeftX = vehicle.X(leftRow);
run.MaxRight = min(cgOffsets);
run.PeakUtilization = max(utilization);
keep = 1:5:numPoints;
run.X = vehicle.X(keep); run.Y = vehicle.Y(keep); run.Yaw = vehicle.Phi(keep); run.T = timeHistory(keep);
run.Error = cgOffsets(keep); run.Utilization = utilization(keep);
run.Steering = inputsUsed(keep, 1);   % road-wheel angle, rad, for the stick figure's front wheels
end % Ends fcn_INTERNAL_simulate

%% fcn_INTERNAL_stateForStep
function state = fcn_INTERNAL_stateForStep(step, zone, headline, showingText)
% What the figure shows at the end of a step: its layout, the two lines it
% compares (bold), and lines from earlier steps that still help (faint grey)
numTapers = numel(zone.Tapers); shortest = numTapers;
layoutByStep = {'road', 'road', 'route', 'taper', 'taper', 'route', 'patch', 'patch', 'route', 'taper'};
boldByStep = {{}, {}, {'tunedGravel','gentleGravel'}, {'tunedPaved','tunedGravel'}, {'tunedGravel','gentleGravel'}, ...
	{'tunedGravel','gentleGravel'}, {'tunedNoPatch','tunedPatch'}, {'tunedPatch','gentlePatch'}, {'gentleGravel','gentleSoft'}, {'tunedGravel','gentleSoft'}};
faintByStep = {{}, {}, {}, {}, {'tunedPaved'}, {}, {}, {'tunedNoPatch'}, {'tunedGravel'}, {'tunedPaved','gentleGravel'}};
state = struct('Headline', {headline}, 'Showing', showingText, 'Layout', layoutByStep{step}, ...
	'Bold', {boldByStep{step}}, 'Faint', {faintByStep{step}}, 'Surface', 'gravel', 'Taper', zone.Tapers(shortest), ...
	'TraceTaper', shortest, 'RoadKeys', {{'tunedGravel','gentleGravel'}}, 'FadedTapers', [], 'ChartTapers', 1:numTapers, ...
	'CircleTaper', [], 'MarkRow', [], 'ShadeShort', false, 'PatchIndex', [], 'PatchDriver', 1, 'PatchShownUpTo', [0 0], ...
	'ShowTextBox', step >= 2, 'Drivers', [1 2], 'IntroCarsX', []);
switch step
	case 1
		state.Surface = 'paved'; state.Taper = zone.Tapers(1); state.TraceTaper = []; state.RoadKeys = {};
	case 2
		state.Taper = zone.Tapers(1); state.TraceTaper = []; state.RoadKeys = {}; state.IntroCarsX = 92;
	case 3
		state.Taper = zone.Tapers(1); state.TraceTaper = 1; state.ChartTapers = 1;
	case 4
		state.RoadKeys = {'tunedGravel'}; state.Drivers = 1; state.FadedTapers = 1:shortest-1;
	case 5
		state.CircleTaper = shortest;
	case 6
		state.MarkRow = zone.TunedPeakRow;
	case {7, 8}
		% The same taper, one driver (7 tuned, 8 gentle), the shoulder paved,
		% one patch at its worst place for that driver
		state.PatchDriver = step - 6; state.Drivers = state.PatchDriver;
		state.Surface = 'patch'; state.TraceTaper = []; state.RoadKeys = {};
		patchRuns = zone.PatchRuns{state.PatchDriver};
		done = find(~cellfun(@isempty, patchRuns));
		if ~isempty(done)
			[~, worst] = max(cellfun(@(run) run.PeakError, patchRuns(done)));
			state.PatchIndex = done(worst);
		end
		state.PatchShownUpTo(1) = nnz(~cellfun(@isempty, zone.PatchRuns{1}));
		if step == 8, state.PatchShownUpTo(2) = nnz(~cellfun(@isempty, zone.PatchRuns{2})); end
	case 9
		state.RoadKeys = {'gentleGravel','gentleSoft'}; state.Drivers = 2;
	case 10
		state.RoadKeys = {'tunedGravel','gentleSoft'}; state.ShadeShort = true;
end
end % Ends fcn_INTERNAL_stateForStep

%% fcn_INTERNAL_lineSpec
function spec = fcn_INTERNAL_lineSpec(zone, key)
% One compared line, by name: its runs, color, marker and labels
switch key
	case 'tunedPaved'
		spec = struct('Driver', 1, 'Kind', 'sweep', 'Road', 1, 'Color', zone.PavedColor, 'Marker', 'o', 'Face', 'w', ...
			'Label', 'tuned, paved shoulder', 'RoadLabel', 'tuned driver, paved shoulder');
	case 'tunedGravel'
		spec = struct('Driver', 1, 'Kind', 'sweep', 'Road', 2, 'Color', zone.Colors{1}, 'Marker', 's', 'Face', zone.Colors{1}, ...
			'Label', 'tuned, gravel shoulder', 'RoadLabel', 'tuned driver');
	case 'gentleGravel'
		spec = struct('Driver', 2, 'Kind', 'sweep', 'Road', 2, 'Color', zone.Colors{2}, 'Marker', 's', 'Face', zone.Colors{2}, ...
			'Label', 'gentle, gravel shoulder', 'RoadLabel', 'gentle driver');
	case 'gentleSoft'
		spec = struct('Driver', 2, 'Kind', 'soft', 'Road', 2, 'Color', zone.SoftColor, 'Marker', '^', 'Face', zone.SoftColor, ...
			'Label', 'gentle, gravel, softer tires', 'RoadLabel', 'gentle driver, softer tires');
end
end % Ends fcn_INTERNAL_lineSpec

%% fcn_INTERNAL_lineRun
function run = fcn_INTERNAL_lineRun(zone, spec, taperIndex)
% The run behind a line, at one taper
if strcmp(spec.Kind, 'soft')
	run = zone.SweepSoft{taperIndex, spec.Driver};
else
	run = zone.Sweep{taperIndex, spec.Driver, spec.Road};
end
end % Ends fcn_INTERNAL_lineRun

%% fcn_INTERNAL_render
function stepLines = fcn_INTERNAL_render(demoAxes, zone, state)
% Draws one state into the navigator's plot area: the road map, and under
% it (except in the 'road' layout) how far each car is from its path and
% how much of its grip it uses, stacked with the same left edge and width,
% so the charts' X lines up with the map's. They are tiles (axes tagged
% 'demoPanels_tile', which the navigator deletes before the next step);
% each legend sits to the right of its tile.
stepLines = {};
[roadAxes, errorAxes, useAxes, positions] = fcn_INTERNAL_makeTiles(demoAxes, ~strcmp(state.Layout, 'road'));
fcn_INTERNAL_drawRoadPanel(roadAxes, zone, state);
fcn_INTERNAL_placeLegend(roadAxes, positions{1});
if ~strcmp(state.Layout, 'road')
	switch state.Layout
		case 'route'
			fcn_INTERNAL_drawRouteCharts(errorAxes, useAxes, zone, state);
		case 'taper'
			fcn_INTERNAL_drawTaperCharts(errorAxes, useAxes, zone, state);
		case 'patch'
			fcn_INTERNAL_drawPatchCharts(errorAxes, useAxes, zone, state);
	end
	% Room is short: the charts' titles go (their y labels say what they
	% show), and only the lowest chart labels its X axis
	title(errorAxes, ''); title(useAxes, '');
	xlabel(errorAxes, ''); set(errorAxes, 'XTickLabel', {});
	fcn_INTERNAL_placeLegend(errorAxes, positions{2});
	fcn_INTERNAL_placeLegend(useAxes, positions{3});
end
end % Ends fcn_INTERNAL_render

%% fcn_INTERNAL_makeTiles
function [roadAxes, errorAxes, useAxes, positions] = fcn_INTERNAL_makeTiles(demoAxes, flagCharts)
% The tiles, laid out in pixels between the narration at the top and the
% navigator's control strip at the bottom (170 pixels), with room at the
% right for the legends. The navigator's own axes are hidden while tiles
% are shown.
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Visible', 'off');
figurePixels = getpixelposition(demoFigure);
figureWidth = figurePixels(3); figureHeight = figurePixels(4);
leftPixels = 70;
widthPixels = 0.66*figureWidth - leftPixels;
topPixels = 0.78*figureHeight - 16;           % under the narration, room for the map's title
bottomPixels = 170 + 2 + 34;                   % above the strip, room for the lowest X labels
availablePixels = topPixels - bottomPixels;
if flagCharts
	chartPixels = 0.23*availablePixels;
	roadGapPixels = 34;                        % the map's own X labels
	chartGapPixels = 8;
	roadPixels = availablePixels - 2*chartPixels - roadGapPixels - chartGapPixels;
	positionsPixels = {[leftPixels, bottomPixels + 2*chartPixels + chartGapPixels + roadGapPixels, widthPixels, roadPixels], ...
		[leftPixels, bottomPixels + chartPixels + chartGapPixels, widthPixels, chartPixels], ...
		[leftPixels, bottomPixels, widthPixels, chartPixels]};
else
	positionsPixels = {[leftPixels, bottomPixels + 60, widthPixels, availablePixels - 60]};
end
toNormalized = @(p) p./[figureWidth figureHeight figureWidth figureHeight];
positions = cellfun(toNormalized, positionsPixels, 'UniformOutput', false);
tiles = gobjects(1,3);
for ith_tile = 1:numel(positions)
	tiles(ith_tile) = axes(demoFigure, 'Units', 'normalized', 'Position', positions{ith_tile}, 'Tag', 'demoPanels_tile', 'FontSize', 8);
	hold(tiles(ith_tile), 'on');
end
roadAxes = tiles(1); errorAxes = tiles(2); useAxes = tiles(3);
end % Ends fcn_INTERNAL_makeTiles

%% fcn_INTERNAL_placeLegend
function fcn_INTERNAL_placeLegend(thisAxes, position)
% The legend to the right of its axes, top-aligned, without shrinking the
% axes, so it never covers the data (W093)
legendHandle = legend(thisAxes, 'FontSize', 7, 'Location', 'none');
legendHandle.Units = 'normalized';
legendSize = legendHandle.Position(3:4);
legendHandle.Position = [position(1) + position(3) + 0.012, position(2) + position(4) - legendSize(2), legendSize];
set(thisAxes, 'Position', position);
end % Ends fcn_INTERNAL_placeLegend

%% fcn_INTERNAL_layout
function [referencePath, corners, cones] = fcn_INTERNAL_layout(taperLength)
% The work-zone path for one taper; corners as [start; the four taper
% corners; end], so corners(2:5,:) are the tapers' ends
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=taperLength, FigNum=-1);
corners = [referencePath(1,:); pathInfo.Corners; referencePath(end,:)];
cones = pathInfo.Cones;
end % Ends fcn_INTERNAL_layout

%% fcn_INTERNAL_drawRoadPanel
function fcn_INTERNAL_drawRoadPanel(roadAxes, zone, state)
% The road map, its cones, path, traces and the text box naming the drivers
[referencePath, ~, cones] = fcn_INTERNAL_layout(state.Taper);
patchBox = [];
if ~isempty(state.PatchIndex)
	patchBox = zone.PatchStarts(state.PatchIndex) + [0 zone.PatchLength];
end
fcn_INTERNAL_drawRoad(roadAxes, zone, state.Surface, patchBox);
plot(roadAxes, referencePath(:,1), referencePath(:,2), 'k-', 'LineWidth', 1, 'DisplayName', 'path to follow (center of the coned lane)');
plot(roadAxes, cones(:,1), cones(:,2), 's', 'MarkerSize', 4, 'MarkerFaceColor', [1 0.5 0], 'MarkerEdgeColor', 'k', ...
	'DisplayName', 'cones, every 20 ft');
for ith_taper = state.FadedTapers
	for k = 1:numel(state.RoadKeys)
		spec = fcn_INTERNAL_lineSpec(zone, state.RoadKeys{k});
		run = fcn_INTERNAL_lineRun(zone, spec, ith_taper);
		plot(roadAxes, run.X, run.Y, '-', 'Color', 0.25*spec.Color + 0.75, 'LineWidth', 1, 'HandleVisibility', 'off');
	end
end
if ~isempty(state.TraceTaper)
	for k = 1:numel(state.RoadKeys)
		spec = fcn_INTERNAL_lineSpec(zone, state.RoadKeys{k});
		run = fcn_INTERNAL_lineRun(zone, spec, state.TraceTaper);
		plot(roadAxes, run.X, run.Y, '-', 'Color', spec.Color, 'LineWidth', 2, 'DisplayName', spec.RoadLabel);
	end
end
if ~isempty(state.MarkRow)
	% The tuned car's worst moment (step 6), circled here and in both charts
	run = zone.Sweep{state.TraceTaper, 1, 2};
	plot(roadAxes, run.X(state.MarkRow), run.Y(state.MarkRow), 'ko', 'MarkerSize', 12, 'LineWidth', 2, 'DisplayName', 'tuned car''s worst moment');
end
if ~isempty(state.PatchIndex)
	d = state.PatchDriver;
	noPatch = zone.Sweep{numel(zone.Tapers), d, 1};
	plot(roadAxes, noPatch.X, noPatch.Y, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.5, 'DisplayName', sprintf('%s driver, no patch', zone.Names{d}));
	run = zone.PatchRuns{d}{state.PatchIndex};
	plot(roadAxes, run.X, run.Y, '-', 'Color', zone.Colors{d}, 'LineWidth', 2, 'DisplayName', sprintf('%s driver, with this patch', zone.Names{d}));
end
if ~isempty(state.IntroCarsX)
	fcn_INTERNAL_drawIntroCars(roadAxes, zone, state.IntroCarsX, referencePath);
end
set(roadAxes, 'XLim', zone.XLimits, 'YLim', zone.YLimits, 'Layer', 'top');
xlabel(roadAxes, 'X along the road [m]'); ylabel(roadAxes, 'Y [m] (stretched)');
% What the map shows, left-aligned over it (a centered title is wider than
% the map and runs off the figure's left edge)
text(roadAxes, 0, 1.01, state.Showing, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
	'VerticalAlignment', 'bottom', 'FontSize', 7);
if state.ShowTextBox
	% Only the drivers this step shows, each in the color of its line: the
	% gentle driver's is purple when only its softer-tire run is drawn
	gentleColor = zone.Colors{2};
	if any(strcmp(state.RoadKeys, 'gentleSoft')) && ~any(strcmp(state.RoadKeys, 'gentleGravel'))
		gentleColor = zone.SoftColor;
	end
	driverLines = {sprintf('\\color[rgb]{%g %g %g}tuned: looks %.1f m ahead, gain %.2f rad/m (the best of 54 settings on the paved shoulder)', zone.Colors{1}, zone.LookAhead(1), zone.Gains(1)), ...
		sprintf('\\color[rgb]{%g %g %g}gentle: looks %.1f m ahead, gain %.3f rad/m', gentleColor, zone.LookAhead(2), zone.Gains(2))};
	text(roadAxes, 0.005, 0.97, driverLines(state.Drivers), 'Units', 'normalized', 'VerticalAlignment', 'top', ...
		'FontSize', 7, 'BackgroundColor', [1 1 1]*0.97, 'EdgeColor', [0.6 0.6 0.6], 'Interpreter', 'tex');
end
end % Ends fcn_INTERNAL_drawRoadPanel

%% fcn_INTERNAL_drawRouteCharts
function fcn_INTERNAL_drawRouteCharts(errorAxes, useAxes, zone, state)
% Error and friction use along the road, one run per line, lined up with the map
[~, corners] = fcn_INTERNAL_layout(state.Taper);
for thisAxes = [errorAxes useAxes]
	hold(thisAxes, 'on'); grid(thisAxes, 'on');
	xline(thisAxes, corners(2:5,1), '-', 'Color', [0 0.60 0.60], 'LineWidth', 0.8, 'HandleVisibility', 'off');
	xlabel(thisAxes, 'X along the road [m]  (lined up with the map above; teal lines: taper corners)');
end
for k = 1:numel(state.Faint)
	spec = fcn_INTERNAL_lineSpec(zone, state.Faint{k});
	run = fcn_INTERNAL_lineRun(zone, spec, state.TraceTaper);
	faintLabel = ['earlier: ' spec.Label];   % gray, and named so in the legend
	plot(errorAxes, run.X, run.Error, '-', 'Color', zone.FaintColor, 'LineWidth', 1.2, 'DisplayName', faintLabel);
	plot(useAxes, run.X, run.Utilization, '-', 'Color', zone.FaintColor, 'LineWidth', 1.2, 'DisplayName', faintLabel);
end
for k = 1:numel(state.Bold)
	spec = fcn_INTERNAL_lineSpec(zone, state.Bold{k});
	run = fcn_INTERNAL_lineRun(zone, spec, state.TraceTaper);
	plot(errorAxes, run.X, run.Error, '-', 'Color', spec.Color, 'LineWidth', 2, 'DisplayName', spec.Label);
	plot(useAxes, run.X, run.Utilization, '-', 'Color', spec.Color, 'LineWidth', 2, 'DisplayName', spec.Label);
end
if ~isempty(state.MarkRow)
	run = zone.Sweep{state.TraceTaper, 1, 2};
	plot(errorAxes, run.X(state.MarkRow), run.Error(state.MarkRow), 'ko', 'MarkerSize', 12, 'LineWidth', 2, 'HandleVisibility', 'off');
	[~, useRow] = max(run.Utilization);
	plot(useAxes, run.X(useRow), run.Utilization(useRow), 'ko', 'MarkerSize', 12, 'LineWidth', 2, 'HandleVisibility', 'off');
end
fcn_INTERNAL_laneLines(errorAxes, zone, 'right');
yline(useAxes, 1, 'k-', 'friction limit', 'LabelHorizontalAlignment', 'right', 'FontSize', 7, 'HandleVisibility', 'off');
set(errorAxes, 'XLim', zone.XLimits, 'YLim', [-1.5 1.5]); set(useAxes, 'XLim', zone.XLimits, 'YLim', [0 1.2]);
ylabel(errorAxes, 'From path [m]'); ylabel(useAxes, 'Friction use');
end % Ends fcn_INTERNAL_drawRouteCharts

%% fcn_INTERNAL_drawTaperCharts
function fcn_INTERNAL_drawTaperCharts(errorAxes, useAxes, zone, state)
% Farthest from the path each way, and the most grip used, against taper
% length: one run per point (two points per run in the error chart)
for thisAxes = [errorAxes useAxes]
	hold(thisAxes, 'on'); grid(thisAxes, 'on');
	set(thisAxes, 'XDir', 'reverse', 'XLim', [min(zone.Tapers) - 3.6, max(zone.Tapers) + 3.7]);
	xlabel(thisAxes, 'Shift taper length [m]  (MUTCD at the left, shorter to the right)');
end
if state.ShadeShort && zone.SafeIndex < numel(zone.Tapers)
	% Tapers shorter than the shortest one where every case stays in its lane
	edgeX = mean(zone.Tapers(zone.SafeIndex + [0 1]));
	lowX = min(zone.Tapers) - 3.6;
	for thisAxes = [errorAxes useAxes]
		fill(thisAxes, [lowX edgeX edgeX lowX], [-2 -2 2 2], [1 0.88 0.88], 'EdgeColor', 'none', 'HandleVisibility', 'off');
	end
	text(errorAxes, edgeX + 0.5, 1.42, 'shaded: a driver leaves its lane', 'Color', [0.7 0 0], 'FontSize', 7, ...
		'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
end
taperIndex = state.ChartTapers;
for k = 1:numel(state.Faint)
	% Gray, with the line's own marker (circle or square), so the legend
	% tells the gray lines apart
	spec = fcn_INTERNAL_lineSpec(zone, state.Faint{k});
	runs = arrayfun(@(t) fcn_INTERNAL_lineRun(zone, spec, t), taperIndex, 'UniformOutput', false);
	faintLabel = ['earlier: ' spec.Label];
	plot(errorAxes, zone.Tapers(taperIndex), cellfun(@(run) run.MaxLeft, runs), ['-' spec.Marker], 'Color', zone.FaintColor, 'MarkerSize', 4, 'LineWidth', 1.2, 'DisplayName', faintLabel);
	plot(errorAxes, zone.Tapers(taperIndex), cellfun(@(run) run.MaxRight, runs), ['-' spec.Marker], 'Color', zone.FaintColor, 'MarkerSize', 4, 'LineWidth', 1.2, 'HandleVisibility', 'off');
	plot(useAxes, zone.Tapers(taperIndex), cellfun(@(run) run.PeakUtilization, runs), ['-' spec.Marker], 'Color', zone.FaintColor, 'MarkerSize', 4, 'LineWidth', 1.2, 'DisplayName', faintLabel);
end
for k = 1:numel(state.Bold)
	spec = fcn_INTERNAL_lineSpec(zone, state.Bold{k});
	runs = arrayfun(@(t) fcn_INTERNAL_lineRun(zone, spec, t), taperIndex, 'UniformOutput', false);
	plot(errorAxes, zone.Tapers(taperIndex), cellfun(@(run) run.MaxLeft, runs), ['-' spec.Marker], 'Color', spec.Color, 'MarkerFaceColor', spec.Face, ...
		'MarkerSize', 5, 'LineWidth', 2, 'DisplayName', spec.Label);
	plot(errorAxes, zone.Tapers(taperIndex), cellfun(@(run) run.MaxRight, runs), ['-' spec.Marker], 'Color', spec.Color, 'MarkerFaceColor', spec.Face, ...
		'MarkerSize', 5, 'LineWidth', 2, 'HandleVisibility', 'off');
	plot(useAxes, zone.Tapers(taperIndex), cellfun(@(run) run.PeakUtilization, runs), ['-' spec.Marker], 'Color', spec.Color, 'MarkerFaceColor', spec.Face, ...
		'MarkerSize', 5, 'LineWidth', 2, 'DisplayName', spec.Label);
	if ~isempty(state.CircleTaper)
		run = fcn_INTERNAL_lineRun(zone, spec, state.CircleTaper);
		% Circle the side it goes farthest
		worstSigned = fcn_INTERNAL_pick(run.MaxLeft >= -run.MaxRight, run.MaxLeft, run.MaxRight);
		plot(errorAxes, zone.Tapers(state.CircleTaper), worstSigned, 'ko', 'MarkerSize', 13, 'LineWidth', 2, 'HandleVisibility', 'off');
		plot(useAxes, zone.Tapers(state.CircleTaper), run.PeakUtilization, 'ko', 'MarkerSize', 13, 'LineWidth', 2, 'HandleVisibility', 'off');
	end
end
% Labels at the MUTCD end, away from the short-taper points and their circles
fcn_INTERNAL_laneLines(errorAxes, zone, 'left');
yline(useAxes, 1, 'k-', 'friction limit', 'LabelHorizontalAlignment', 'left', 'FontSize', 7, 'HandleVisibility', 'off');
set(errorAxes, 'YLim', [-1.5 1.5]); set(useAxes, 'YLim', [0 1.2]);
ylabel(errorAxes, 'Farthest [m]'); ylabel(useAxes, 'Peak use');
end % Ends fcn_INTERNAL_drawTaperCharts

%% fcn_INTERNAL_drawPatchCharts
function fcn_INTERNAL_drawPatchCharts(errorAxes, useAxes, zone, state)
% Farthest from the path each way, and the most grip used, against where
% the patch is: one run per place (dots only)
[~, corners] = fcn_INTERNAL_layout(zone.Tapers(end));
centers = zone.PatchStarts + zone.PatchLength/2;
for thisAxes = [errorAxes useAxes]
	hold(thisAxes, 'on'); grid(thisAxes, 'on');
	xline(thisAxes, corners(2:5,1), '-', 'Color', [0 0.60 0.60], 'LineWidth', 0.8, 'HandleVisibility', 'off');
	xlabel(thisAxes, 'Where the gravel patch is (its center), X along the road [m]  (one dot per run)');
end
keys = [state.Faint, state.Bold];
isBold = [false(1, numel(state.Faint)), true(1, numel(state.Bold))];
for k = 1:numel(keys)
	d = 1 + startsWith(keys{k}, 'gentle');
	color = zone.Colors{d}; labelStart = '';
	if ~isBold(k), color = zone.FaintColor; labelStart = 'earlier: '; end   % gray, and named so in the legend
	if endsWith(keys{k}, 'NoPatch')
		% The run with no patch: step 4's paved run on this taper
		noPatch = zone.Sweep{numel(zone.Tapers), d, 1};
		yline(errorAxes, noPatch.MaxLeft, '-', 'Color', color, 'LineWidth', 2, ...
			'DisplayName', sprintf('%s%s driver, no patch', labelStart, zone.Names{d}));
		yline(errorAxes, noPatch.MaxRight, '-', 'Color', color, 'LineWidth', 2, 'HandleVisibility', 'off');
		yline(useAxes, noPatch.PeakUtilization, '-', 'Color', color, 'LineWidth', 2, ...
			'DisplayName', sprintf('%s%s driver, no patch', labelStart, zone.Names{d}));
	elseif state.PatchShownUpTo(d) > 0
		shown = 1:state.PatchShownUpTo(d);
		lefts = cellfun(@(run) run.MaxLeft, zone.PatchRuns{d}(shown));
		rights = cellfun(@(run) run.MaxRight, zone.PatchRuns{d}(shown));
		uses = cellfun(@(run) run.PeakUtilization, zone.PatchRuns{d}(shown));
		label = sprintf('%s%s driver, with the patch', labelStart, zone.Names{d});
		plot(errorAxes, centers(shown), lefts, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 4, ...
			'DisplayName', label);
		plot(errorAxes, centers(shown), rights, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 4, 'HandleVisibility', 'off');
		plot(useAxes, centers(shown), uses, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 4, ...
			'DisplayName', label);
	end
end
fcn_INTERNAL_laneLines(errorAxes, zone, 'right');
yline(useAxes, 1, 'k-', 'friction limit', 'LabelHorizontalAlignment', 'right', 'FontSize', 7, 'HandleVisibility', 'off');
set(errorAxes, 'XLim', zone.XLimits, 'YLim', [-1.5 1.5]); set(useAxes, 'XLim', zone.XLimits, 'YLim', [0 1.2]);
ylabel(errorAxes, 'Farthest [m]'); ylabel(useAxes, 'Peak use');
end % Ends fcn_INTERNAL_drawPatchCharts

%% fcn_INTERNAL_laneLines
function fcn_INTERNAL_laneLines(errorAxes, zone, alignment)
% Where a tire leaves the lane, each way. Up (+) is toward the cones, as on
% the map: a cone that is hit flies into the work zone. Down (-) is toward
% the shoulder's edge: usually more forgiving.
coneColor = [0.85 0.40 0.00];
yline(errorAxes, zone.LaneMargin, '-', sprintf('+%.2f m: a tire crosses toward the cones', zone.LaneMargin), 'Color', coneColor, 'LineWidth', 1.5, ...
	'LabelHorizontalAlignment', alignment, 'LabelVerticalAlignment', 'top', 'FontSize', 7, 'HandleVisibility', 'off');
yline(errorAxes, -zone.LaneMargin, 'k-', sprintf('-%.2f m: a tire leaves toward the shoulder edge', zone.LaneMargin), 'LineWidth', 1.5, ...
	'LabelHorizontalAlignment', alignment, 'LabelVerticalAlignment', 'bottom', 'FontSize', 7, 'HandleVisibility', 'off');
yline(errorAxes, 0, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_laneLines

%% fcn_INTERNAL_driveFrames
function drive = fcn_INTERNAL_driveFrames(zone, taperIndex, xRange, markX)
% The frames of a drive: the two cars on gravel, every 0.25 s of driving
% (every 5th kept sample) while the tuned car is within xRange; marks at
% the frames where it passes each taper corner, and at markX (if given)
drive.Runs = {zone.Sweep{taperIndex, 1, 2}, zone.Sweep{taperIndex, 2, 2}};
rows = find(drive.Runs{1}.X >= xRange(1) & drive.Runs{1}.X <= xRange(2));
rows = rows(rows <= numel(drive.Runs{2}.X));
drive.Rows = rows(1:5:end);
drive.NumFrames = numel(drive.Rows);
[drive.ReferencePath, corners, drive.Cones] = fcn_INTERNAL_layout(zone.Tapers(taperIndex));
frameX = drive.Runs{1}.X(drive.Rows);
markXs = [corners(2:5,1); markX(:)];
marks = zeros(1, numel(markXs));
for ith_mark = 1:numel(markXs)
	[~, marks(ith_mark)] = min(abs(frameX - markXs(ith_mark)));
end
drive.Marks = unique(marks);
drive.DensePath = fcn_INTERNAL_densePath(drive.ReferencePath);
end % Ends fcn_INTERNAL_driveFrames

%% fcn_INTERNAL_drawDriveFrame
function stepLines = fcn_INTERNAL_drawDriveFrame(demoAxes, zone, drive, frameIndex, showingText)
% One frame of a drive, at true scale, a camera following the cars, in the
% navigator's own axes. No legend (it costs more than the rest of a frame;
% Templates' rule 10): the colors are named in the narration and the title.
stepLines = {};
row = drive.Rows(frameIndex);
runs = drive.Runs;
fcn_INTERNAL_drawRoad(demoAxes, zone, 'gravel', []);
plot(demoAxes, drive.ReferencePath(:,1), drive.ReferencePath(:,2), 'k-', 'LineWidth', 1);
plot(demoAxes, drive.Cones(:,1), drive.Cones(:,2), 's', 'MarkerSize', 6, 'MarkerFaceColor', [1 0.5 0], 'MarkerEdgeColor', 'k');
for c = 1:2
	plot(demoAxes, runs{c}.X(1:row), runs{c}.Y(1:row), '-', 'Color', zone.Colors{c}, 'LineWidth', 2);
end
fcn_INTERNAL_drawCars(demoAxes, zone, runs, row, drive.DensePath);
centerX = mean([runs{1}.X(row) runs{2}.X(row)]);
% (40 m wide: at true scale a wider view leaves the road a thin strip)
set(demoAxes, 'XLim', centerX + [-15 25], 'YLim', zone.YLimits, 'DataAspectRatio', [1 1 1], 'Layer', 'top');
xlabel(demoAxes, 'X [m]'); ylabel(demoAxes, 'Y [m] (true scale)');
% (A text over the axes, not a title: the navigator clears its axes' title
% after each step is drawn)
text(demoAxes, 0.5, 1.01, showingText, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
	'VerticalAlignment', 'bottom', 'FontSize', 8);
text(demoAxes, 0.01, 0.06, sprintf('t = %.1f s', runs{1}.T(row)), 'Units', 'normalized', 'FontSize', 9, 'BackgroundColor', 'w');
end % Ends fcn_INTERNAL_drawDriveFrame

%% fcn_INTERNAL_drawCars
function fcn_INTERNAL_drawCars(roadAxes, zone, runs, row, densePath)
% Each car as the library's stick figure (W093: double track, as the dt7dof
% it drives, front wheels at their true angle, in its driver's color), its
% look-ahead point, and that point's offset from the path
for c = 1:2
	run = runs{c};
	position = [run.X(row) run.Y(row)];
	heading = run.Yaw(row);
	carStates = struct('X', position(1), 'Y', position(2), 'Phi', heading, 'SteeringAngles', [run.Steering(row) 0]);
	carDetails = struct('BodyType', "doubleTrack", 'Color', zone.Colors{c}, 'AxesHandle', roadAxes, 'BodyHeading', heading);
	stickHandles = fcn_VD_plotVehicleStickFigure(zone.VehicleParameters, carStates, PlotDetails=carDetails);
	set(struct2array(rmfield(stickHandles, 'Axes')), 'HandleVisibility', 'off');
	fcn_INTERNAL_drawAim(roadAxes, zone, c, position, heading, densePath, c==1);
end
end % Ends fcn_INTERNAL_drawCars

%% fcn_INTERNAL_drawIntroCars
function fcn_INTERNAL_drawIntroCars(roadAxes, zone, carX, referencePath)
% Step 2: both drivers at one place, as dots, with their look-ahead points
densePath = fcn_INTERNAL_densePath(referencePath);
for c = 1:2
	position = [carX 0];
	plot(roadAxes, position(1), position(2), 'o', 'MarkerSize', 8, 'MarkerFaceColor', zone.Colors{c}, 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
	fcn_INTERNAL_drawAim(roadAxes, zone, c, position, 0, densePath, c==1);
	text(roadAxes, carX + zone.LookAhead(c), -0.9 - 0.9*(c-1), sprintf('%s: %.0f m ahead', zone.Names{c}, zone.LookAhead(c)), ...
		'Color', zone.Colors{c}, 'FontSize', 7, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');
end
end % Ends fcn_INTERNAL_drawIntroCars

%% fcn_INTERNAL_drawAim
function fcn_INTERNAL_drawAim(roadAxes, zone, c, position, heading, densePath, showInLegend)
% The look-ahead point: the lookAheadP driver steers by its offset from the path
aimPoint = position + zone.LookAhead(c)*[cos(heading) sin(heading)];
[~, nearest] = min(sum((densePath - aimPoint).^2, 2));
visibility = fcn_INTERNAL_pick(showInLegend, 'on', 'off');
plot(roadAxes, [position(1) aimPoint(1)], [position(2) aimPoint(2)], '-', 'Color', zone.Colors{c}, 'LineWidth', 1, 'HandleVisibility', 'off');
plot(roadAxes, aimPoint(1), aimPoint(2), 'o', 'MarkerSize', 6, 'MarkerFaceColor', zone.Colors{c}, 'MarkerEdgeColor', 'w', ...
	'DisplayName', 'look-ahead point', 'HandleVisibility', visibility);
plot(roadAxes, [densePath(nearest,1) aimPoint(1)], [densePath(nearest,2) aimPoint(2)], '-', 'Color', [0.95 0.65 0], 'LineWidth', 3, ...
	'DisplayName', 'its offset from the path (what it steers by)', 'HandleVisibility', visibility);
end % Ends fcn_INTERNAL_drawAim

%% fcn_INTERNAL_densePath
function densePath = fcn_INTERNAL_densePath(referencePath)
% The path every 0.1 m, to find the point nearest a look-ahead point
stations = [0; cumsum(sqrt(sum(diff(referencePath).^2, 2)))];
densePath = interp1(stations, referencePath, (0:0.1:stations(end))');
end % Ends fcn_INTERNAL_densePath

%% fcn_INTERNAL_drawRoad
function fcn_INTERNAL_drawRoad(roadAxes, zone, surface, patchBox)
% Pavement, the shoulder (paved, gravel, or paved with a patch), lane lines
hold(roadAxes, 'on');
pavement = [0.80 0.80 0.80]; gravel = [0.86 0.76 0.56];
xRange = [-100 700];
LW = zone.LW;
fill(roadAxes, xRange([1 2 2 1]), [-1.5*LW-3 -1.5*LW-3 -1.5*LW -1.5*LW], [0.72 0.82 0.62], 'EdgeColor', 'none', 'DisplayName', 'off the road');
fill(roadAxes, xRange([1 2 2 1]), [-0.5 -0.5 1.5 1.5]*LW, pavement, 'EdgeColor', 'none', 'DisplayName', sprintf('pavement, \\mu %.2f', zone.HighFriction));
if strcmp(surface, 'gravel')
	fill(roadAxes, xRange([1 2 2 1]), [-1.5 -1.5 -0.5 -0.5]*LW, gravel, 'EdgeColor', 'none', 'DisplayName', sprintf('gravel shoulder, \\mu %.2f', zone.GravelFriction));
else
	fill(roadAxes, xRange([1 2 2 1]), [-1.5 -1.5 -0.5 -0.5]*LW, pavement, 'EdgeColor', 'none', 'DisplayName', sprintf('paved shoulder, \\mu %.2f', zone.HighFriction));
end
if ~isempty(patchBox)
	fill(roadAxes, patchBox([1 2 2 1]), [-1.5 -1.5 1.5 1.5]*LW, gravel, 'EdgeColor', 'none', 'DisplayName', sprintf('gravel patch, \\mu %.2f', zone.GravelFriction));
end
% (the painted strips between the lanes, US: 10 ft painted, 30 ft gap)
stripStarts = xRange(1):(40*0.3048):xRange(2);
stripX = reshape([stripStarts; stripStarts + 10*0.3048; nan(size(stripStarts))], 1, []);
plot(roadAxes, stripX, 0.5*LW*ones(size(stripX)), '-', 'Color', 'w', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(roadAxes, xRange, -[0.5 0.5]*LW, '-', 'Color', 'w', 'LineWidth', 2, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawRoad

%% fcn_INTERNAL_pick
function out = fcn_INTERNAL_pick(condition, ifTrue, ifFalse)
% ifTrue when the condition holds, else ifFalse (for wording chosen by the results)
if condition, out = ifTrue; else, out = ifFalse; end
end % Ends fcn_INTERNAL_pick
