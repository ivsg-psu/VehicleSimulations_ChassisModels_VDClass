% script_demo_VD_workZoneGravel.m
% Does a steering controller tuned on pavement struggle when a work zone
% moves traffic onto a gravel shoulder? A 45 mph work zone whose cones
% shift the right lane onto the shoulder, driven by dt7dof (brush tires)
% with two look-ahead steering controllers ("drivers") that were tuned on a
% paved shoulder and are never retuned: the TUNED one (the best of 54
% settings on pavement) and a GENTLE one.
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
% Everything is simulated live (about 170 runs) and told on ONE figure:
% each step's headline is its claim, and the charts under the road map are
% the evidence (assertion-evidence style). Lateral error is signed: up (+)
% is toward the cones, as on the map, down (-) toward the shoulder's edge.
% Leaving the lane onto the shoulder is usually forgiving; a car that hits
% a cone sends it into the work zone, where people work.
%
% What each step shows, and why it is built that way:
% Documents/Documentation_VDClass_DemoWorkZoneGravel.md
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path. The whole
% demo takes about 5 minutes (about 4 of them simulating).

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

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - Which tire model is closer to real gravel (step 9) needs tire data.

%% Settings (EDIT HERE)
% Seconds to wait between steps, so each can be read (0: no waiting, and
% the animations show only a few frames). Set it before running this
% script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end
playbackSpeed = 4;                             % the animations run this many times faster than real time
workZoneSpeed = 45*0.44704;                    % m/s (45 mph)
shorterTapers = [70 60 50 41.1 35 30 25 20.6]; % m, after the MUTCD taper (the last one is used from step 5 on)
highFriction = 0.75;                           % pavement
gravelFriction = 0.40;                         % gravel
driverNames = {'tuned', 'gentle'};
lookAheadTimes = [0.25 0.75];                  % s: the look-ahead distance is this times the speed
proportionalGains = [10^-0.25 10^-1.5];        % rad/m: 0.56 and 0.032
patchLength = 20;                              % m, the gravel patch of steps 7 and 8
patchStarts = 60:5:340;                        % m, where the patch starts, one run each

%% Set up: the car, the roads, the drivers, the figure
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
zone.Goal = sprintf(['Does a steering controller tuned on pavement struggle when a work zone moves traffic ' ...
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

figWorkZone = fcn_VD_demoFigure("Work zone onto a gravel shoulder", WindowSize=[1500 1000]);   % smaller on a small screen
fprintf(1, '\n%s\n', zone.Goal);

%% 1. The work zone: cones shift the right lane onto the shoulder
headline = {'1. Cones shift the right lane onto the shoulder.', ...
	sprintf('%.0f mph. The cones move the lane %.2f m over an %.1f m taper, the MUTCD minimum; one cone every 20 ft.', ...
	workZoneSpeed/0.44704, laneWidth, zone.Tapers(mutcd))};
state = fcn_INTERNAL_stateForStep(1, zone, headline, 'Showing: the road and its cones (no cars yet)');
fcn_INTERNAL_render(figWorkZone, zone, state);
fcn_INTERNAL_tell(headline, demoPauseSeconds);

%% 2. Two drivers, tuned on a paved shoulder, never retuned
% Each driver steers by how far a point ahead of the car (its look-ahead
% point) is from the path: the tuned one looks 5 m ahead, the gentle one 15 m.
headline = {'2. Now the shoulder is gravel, and two drivers will drive it.', ...
	sprintf(['Gravel \\mu %.2f (paved %.2f). Both drivers were tuned on a paved shoulder and are never retuned: ' ...
	'the tuned one steers by a point %.0f m ahead, the gentle one by a point %.0f m ahead.'], gravelFriction, highFriction, zone.LookAhead(1), zone.LookAhead(2))};
state = fcn_INTERNAL_stateForStep(2, zone, headline, 'Showing: the two drivers just before the first corner, with the point each steers by (gravel shoulder)');
fcn_INTERNAL_render(figWorkZone, zone, state);
fcn_INTERNAL_tell(headline, demoPauseSeconds);

%% 3. The standard taper, driven: both drivers, paved and gravel shoulders
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=zone.Tapers(mutcd), FigNum=-1);
for ith_driver = 1:2
	zone.Sweep{mutcd, ith_driver, 1} = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadPaved, ith_driver, [], vehicleParameters, speedController);
	zone.Sweep{mutcd, ith_driver, 2} = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadGravel, ith_driver, [], vehicleParameters, speedController);
end
e = @(taper, driver, road) zone.Sweep{taper, driver, road}.PeakError;
headline = {fcn_INTERNAL_pick(max(e(mutcd,1,2), e(mutcd,2,2)) < m/2, '3. On the standard taper, both drivers stay close to their path on gravel.', ...
	'3. On the standard taper, gravel already pushes the drivers toward the lane edge.'), ...
	sprintf('%.1f m taper, gravel shoulder. Farthest from the path: tuned %.2f m, gentle %.2f m. A tire leaves the lane at %.2f m.', ...
	zone.Tapers(mutcd), e(mutcd,1,2), e(mutcd,2,2), m)};
showing = sprintf('Showing: tuned (red) and gentle (blue)  |  %.1f m tapers  |  gravel shoulder', zone.Tapers(mutcd));
fcn_INTERNAL_playCamera(figWorkZone, zone, mutcd, [60 460], headline, [showing '  |  true scale, camera following'], playbackSpeed, demoPauseSeconds);
state = fcn_INTERNAL_stateForStep(3, zone, headline, [showing '  |  charts: along the road, lined up with the map']);
fcn_INTERNAL_render(figWorkZone, zone, state);
fcn_INTERNAL_tell(headline, demoPauseSeconds);

%% 4. Shorter tapers: the tuned driver, paved vs gravel shoulder
% Each shorter taper is a new layout; both drivers are run on both
% shoulders (the gentle driver's runs are shown in step 5).
for ith_taper = 2:numTapers
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=zone.Tapers(ith_taper), FigNum=-1);
	for ith_driver = 1:2
		zone.Sweep{ith_taper, ith_driver, 1} = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadPaved, ith_driver, [], vehicleParameters, speedController);
		zone.Sweep{ith_taper, ith_driver, 2} = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadGravel, ith_driver, [], vehicleParameters, speedController);
	end
	frameHeadline = {'4. Shorter tapers ...', sprintf('Simulating taper %d of %d: %.1f m, both shoulders.', ith_taper, numTapers, zone.Tapers(ith_taper))};
	state = fcn_INTERNAL_stateForStep(4, zone, frameHeadline, ...
		sprintf('Showing: tuned driver only  |  %.1f m tapers (earlier ones faded)  |  gravel shoulder  |  charts: by taper length, paved vs gravel shoulder', zone.Tapers(ith_taper)));
	state.Taper = zone.Tapers(ith_taper); state.TraceTaper = ith_taper;
	state.FadedTapers = 1:ith_taper-1; state.ChartTapers = 1:ith_taper;
	fcn_INTERNAL_render(figWorkZone, zone, state);
end
% (Made again now: a function handle keeps the runs as they were when it was made)
e = @(taper, driver, road) zone.Sweep{taper, driver, road}.PeakError;
peakUse = @(taper, driver, road) zone.Sweep{taper, driver, road}.PeakUtilization;
headline = {fcn_INTERNAL_pick(e(shortest,1,2) > m && e(shortest,1,1) < m, '4. On shorter tapers, gravel pushes the tuned driver out of its lane.', ...
	'4. On shorter tapers, gravel pushes the tuned driver farther from its path.'), ...
	sprintf(['Tuned driver, %.1f m taper: %.2f m from its path with a paved shoulder, %.2f m with gravel, ' ...
	'where it needs more grip than there is (friction use %.2f).'], zone.Tapers(shortest), e(shortest,1,1), e(shortest,1,2), peakUse(shortest,1,2))};
state = fcn_INTERNAL_stateForStep(4, zone, headline, ...
	sprintf('Showing: tuned driver only  |  %.1f m tapers (earlier ones faded)  |  gravel shoulder  |  charts: by taper length, paved vs gravel shoulder', zone.Tapers(shortest)));
fcn_INTERNAL_render(figWorkZone, zone, state);
fcn_INTERNAL_tell(headline, demoPauseSeconds);

%% 5. The worst case: tuned vs gentle on gravel; the shortest taper from here on
headline = {fcn_INTERNAL_pick(e(shortest,2,2) < m && e(shortest,1,2) > m, '5. On the same gravel, the gentle driver stays in its lane.', ...
	'5. On the same gravel, the gentle driver stays closer to its path.'), ...
	sprintf(['%.1f m taper, gravel shoulder (circled): tuned %.2f m, gentle %.2f m from its path. The gentle driver looks farther ahead and turns earlier. ' ...
	'The next steps all use this taper.'], zone.Tapers(shortest), e(shortest,1,2), e(shortest,2,2))};
state = fcn_INTERNAL_stateForStep(5, zone, headline, sprintf('Showing: tuned (red) and gentle (blue)  |  %.1f m tapers  |  gravel shoulder  |  charts: by taper length', zone.Tapers(shortest)));
fcn_INTERNAL_render(figWorkZone, zone, state);
fcn_INTERNAL_tell(headline, demoPauseSeconds);

%% 6. The worst case, driven
% The tuned car's worst moment: where it is farthest from its path
[shortPath, shortInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=zone.Tapers(shortest), FigNum=-1);
tunedWorst = zone.Sweep{shortest, 1, 2};
[~, zone.TunedPeakRow] = max(abs(tunedWorst.Error));
cornerNames = {'start of the first taper', 'end of the first taper', 'start of the second taper', 'end of the second taper'};
passedCorner = max(1, find(shortInfo.Corners(:,1) <= tunedWorst.X(zone.TunedPeakRow), 1, 'last'));
sideOfWorst = fcn_INTERNAL_pick(tunedWorst.Error(zone.TunedPeakRow) < 0, 'toward the shoulder edge', 'toward the cones');
headline = {fcn_INTERNAL_pick(e(shortest,1,2) > m, ...
	fcn_INTERNAL_pick(tunedWorst.Error(zone.TunedPeakRow) < 0, '6. Driven: the tuned car runs off the edge of the shoulder; the gentle car stays on it.', ...
	'6. Driven: the tuned car swings out of its lane toward the cones; the gentle car stays in.'), ...
	'6. Driven: the tuned car swings wide; the gentle car stays closer.'), ...
	sprintf(['Just past the %s the tuned car reaches its grip limit and swings %.2f m wide of its path %s (circled); ' ...
	'the gentle car stays within %.2f m and below its limit.'], cornerNames{passedCorner}, e(shortest,1,2), sideOfWorst, e(shortest,2,2))};
showing = sprintf('Showing: tuned (red) and gentle (blue)  |  %.1f m tapers  |  gravel shoulder', zone.Tapers(shortest));
fcn_INTERNAL_playCamera(figWorkZone, zone, shortest, [60 400], headline, [showing '  |  true scale, camera following'], playbackSpeed, demoPauseSeconds);
state = fcn_INTERNAL_stateForStep(6, zone, headline, [showing '  |  charts: along the road, lined up with the map']);
fcn_INTERNAL_render(figWorkZone, zone, state);
fcn_INTERNAL_tell(headline, demoPauseSeconds);

%% 7. Where the gravel is: one patch moved along the road, tuned driver
% The shoulder is paved again; only one 20 m patch of gravel lies across
% the road. Each place of the patch is a new run. With no patch, the run is
% step 4's paved run on this taper.
for ith_driver = 1:2
	for ith_patch = 1:numel(patchStarts)
		% Stations along the road are X + 50 (the road starts at X = -50)
		roadPatch = fcn_VD_fillStandardRoadSurface('icePatch', HighFriction=highFriction, LowFriction=gravelFriction, ...
			PatchStart=patchStarts(ith_patch) + 50, PatchLength=patchLength, LaneWidth=laneWidth, ReferencePath=roadReference);
		zone.PatchRuns{ith_driver}{ith_patch} = fcn_INTERNAL_simulate(zone, shortPath, shortInfo, roadPatch, ith_driver, [], vehicleParameters, speedController);
		% Show every other run (every tenth with no waiting), and the last
		frameStride = fcn_INTERNAL_pick(demoPauseSeconds > 0, 2, 10);
		if mod(ith_patch, frameStride)==1 || ith_patch==numel(patchStarts)
			stepNumber = 6 + ith_driver;
			frameHeadline = {sprintf('%d. A gravel patch, %s driver ...', stepNumber, driverNames{ith_driver}), ...
				sprintf('Run %d of %d: the patch at X %.0f-%.0f m.', ith_patch, numel(patchStarts), patchStarts(ith_patch) + [0 patchLength])};
			state = fcn_INTERNAL_stateForStep(stepNumber, zone, frameHeadline, ...
				sprintf('Showing: %s driver only  |  %.1f m tapers  |  paved shoulder, one %.0f m gravel patch at X %.0f-%.0f m (a new run)  |  charts: one dot per run, at the patch''s place', ...
				driverNames{ith_driver}, zone.Tapers(shortest), patchLength, patchStarts(ith_patch) + [0 patchLength]));
			state.PatchIndex = ith_patch;
			state.PatchShownUpTo(ith_driver) = ith_patch;
			fcn_INTERNAL_render(figWorkZone, zone, state);
		end
	end
	if ith_driver==1
		% The claim for step 7, from the tuned driver's runs
		tunedLefts = cellfun(@(run) run.MaxLeft, zone.PatchRuns{1});
		tunedRights = cellfun(@(run) run.MaxRight, zone.PatchRuns{1});
		patchErrors = cellfun(@(run) run.PeakError, zone.PatchRuns{1});
		flagBothSides = any(tunedLefts > m) && any(tunedRights < -m);
		% Where the cone-side crossings peak: beside the cones, or past the last one?
		conePeakX = cellfun(@(run) run.MaxLeftX, zone.PatchRuns{1}(tunedLefts > m));
		flagPastLastCone = ~isempty(conePeakX) && all(conePeakX > max(shortInfo.Cones(:,1)));
		headline = {fcn_INTERNAL_pick(flagBothSides, '7. One short gravel patch at the end of a taper pushes the tuned driver over the lane line on both sides.', ...
			fcn_INTERNAL_pick(any(patchErrors > m), '7. One short gravel patch is enough to push the tuned driver out of its lane.', ...
			'7. One short gravel patch moves the tuned driver, but it stays in its lane.')), ...
			sprintf(['Paved shoulder, %.1f m taper, one %.0f m gravel patch moved %.0f m at a time, each place a new run. With no patch: %.2f m. ' ...
			'With it: up to %.2f m toward the shoulder and %.2f m toward the cones%s.'], zone.Tapers(shortest), patchLength, patchStarts(2) - patchStarts(1), ...
			e(shortest,1,1), -min(tunedRights), max(tunedLefts), fcn_INTERNAL_pick(flagPastLastCone, ' (just past the last cone, into the open lane)', ''))};
		state = fcn_INTERNAL_stateForStep(7, zone, headline, '');
		state.Showing = sprintf('Showing: tuned driver only  |  %.1f m tapers  |  paved shoulder, one %.0f m gravel patch (worst place)  |  charts: one dot per run, at the patch''s place', ...
			zone.Tapers(shortest), patchLength);
		fcn_INTERNAL_render(figWorkZone, zone, state);
		fcn_INTERNAL_tell(headline, demoPauseSeconds);
	end
end

%% 8. The gentle driver over the same patch
gentlePatchErrors = cellfun(@(run) run.PeakError, zone.PatchRuns{2});
gentlePatchUses = cellfun(@(run) run.PeakUtilization, zone.PatchRuns{2});
headline = {fcn_INTERNAL_pick(max(gentlePatchErrors) < m, '8. The gentle driver crosses the same patch and stays in its lane.', ...
	'8. The gentle driver also leaves its lane on the patch.'), ...
	sprintf(['Gentle driver, same taper and patch: %.2f m from its path with no patch, at most %.2f m with it. ' ...
	'The patch takes grip it had to spare (friction use %.2f \\rightarrow up to %.2f).'], e(shortest,2,1), max(gentlePatchErrors), ...
	peakUse(shortest,2,1), max(gentlePatchUses))};
state = fcn_INTERNAL_stateForStep(8, zone, headline, sprintf(['Showing: gentle driver only  |  %.1f m tapers  |  paved shoulder, one %.0f m gravel patch ' ...
	'(worst place for it)  |  charts: one dot per run, at the patch''s place'], zone.Tapers(shortest), patchLength));
fcn_INTERNAL_render(figWorkZone, zone, state);
fcn_INTERNAL_tell(headline, demoPauseSeconds);

%% 9. Softer tires: gravel also lowers the cornering stiffness
% So far gravel lowered only the grip (the peak force). Real tires on gravel
% are also softer: here their cornering stiffness drops in proportion to the
% friction under them (dt7dof option StiffnessReferenceFriction: the
% stiffness is as measured at mu 0.75, scaled by mu/0.75).
for ith_taper = 1:numTapers
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=zone.Tapers(ith_taper), FigNum=-1);
	for ith_driver = 1:2
		zone.SweepSoft{ith_taper, ith_driver} = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadGravel, ith_driver, highFriction, vehicleParameters, speedController);
	end
end
softRun = zone.SweepSoft{shortest, 2};
headline = {fcn_INTERNAL_pick(softRun.PeakError > m, ...
	sprintf('9. If gravel also softens the tires, even the gentle driver leaves its lane %s on the shortest taper.', ...
	fcn_INTERNAL_pick(softRun.MaxLeft >= -softRun.MaxRight, 'toward the cones', 'toward the shoulder')), ...
	'9. If gravel also softens the tires, the gentle driver drifts farther from its path.'), ...
	sprintf(['Gravel lowers the grip; here it also lowers the tires'' cornering stiffness (x %.2f, as \\mu %.2f/%.2f). ' ...
	'Gentle driver, %.1f m taper: %.2f m \\rightarrow %.2f m from its path.'], gravelFriction/highFriction, gravelFriction, highFriction, ...
	zone.Tapers(shortest), e(shortest,2,2), softRun.PeakError)};
state = fcn_INTERNAL_stateForStep(9, zone, headline, sprintf(['Showing: gentle driver only  |  %.1f m tapers  |  gravel shoulder: grip-only tires (blue), ' ...
	'softer tires (purple)  |  charts: along the road'], zone.Tapers(shortest)));
fcn_INTERNAL_render(figWorkZone, zone, state);
fcn_INTERNAL_tell(headline, demoPauseSeconds);

%% 10. What it means (the figure that stays)
% The shortest taper at and above which every case simulated stays in its lane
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
headline = {fcn_INTERNAL_pick(zone.SafeIndex < numTapers, ...
	fcn_INTERNAL_pick(~flagConeSide, '10. On standard tapers both drivers handle gravel; very short tapers push them out toward the shoulder edge, never toward the cones.', ...
	'10. On standard tapers both drivers handle gravel; only very short tapers push them out of their lane.'), ...
	'10. On every taper simulated, both drivers handle gravel.'), ...
	sprintf(['Every case simulated stays in its lane at %.0f m and longer (MUTCD: %.1f m; shaded: shorter). At %.1f m: tuned %.2f m, ' ...
	'gentle %.2f m, gentle with softer tires %.2f m from its path. Which tire model is closer to real gravel needs tire data.'], ...
	zone.Tapers(zone.SafeIndex), zone.Tapers(mutcd), zone.Tapers(shortest), e(shortest,1,2), e(shortest,2,2), softRun.PeakError)};
state = fcn_INTERNAL_stateForStep(10, zone, headline, sprintf(['Showing: tuned on gravel (red), gentle on gravel with softer tires (purple)  |  ' ...
	'%.1f m tapers  |  charts: by taper length'], zone.Tapers(shortest)));
fcn_INTERNAL_render(figWorkZone, zone, state);
fcn_INTERNAL_tell(headline, 0);

%% 11. Make it yours
% * Change the EDIT HERE values: the speed, the tapers, the frictions, the
%   two drivers' look-ahead times and gains, the patch's length and places.
% * Draw the work zone on its own:
%   fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=20.6, FigNum=2)
% * Every run is kept in zone.Sweep{taper, driver, road} (road 1 paved, 2
%   gravel), zone.SweepSoft{taper, driver} and zone.PatchRuns{driver}{place}:
%   each has X, Y, Yaw, T, Error (signed, + toward the cones),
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

%% fcn_INTERNAL_simulate
function run = fcn_INTERNAL_simulate(zone, referencePath, pathInfo, roadSurface, driver, stiffnessReference, vehicleParameters, speedController)
% One closed-loop dt7dof run through the work zone, from X = 0 at 45 mph to
% 100 m past the second taper. Keeps every 5th sample (every 0.05 s) for
% drawing, and the peaks from every sample.
controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
	struct('LookAheadDistance', zone.LookAhead(driver), 'ProportionalGain', zone.Gains(driver), 'MaxSteeringAngle', 30*pi/180));
endTime = (pathInfo.Corners(4,1) + 100)/zone.Speed + 0.5;
[states, timeHistory, ~, results] = fcn_VD_dt7dofRK4([zone.Speed 0 0 0 0 0], 0.01, [0 endTime], ...
	[0 0 0; endTime 0 0], vehicleParameters, SteeringController=controller, TorqueController=speedController, ...
	RoadSurface=roadSurface, StiffnessReferenceFriction=stiffnessReference, FigNum=-1);
numPoints = min([size(states,1), numel(timeHistory), size(results.FrictionAtWheels,1), size(results.Acceleration,1)]);
states = states(1:numPoints,:);
vehicle = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);   % the states by name
% Signed distance from the path: + to the left (toward the cones)
cgErrors = fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath, FigNum=-1);
cgErrors = cgErrors(1:numPoints);
% Friction use: how much of the grip under the car its acceleration needs (1 = all of it)
utilization = sqrt(sum(results.Acceleration(1:numPoints,:).^2, 2))./(9.81*mean(results.FrictionAtWheels(1:numPoints,:), 2));
[maxLeft, leftRow] = max(cgErrors);
run.PeakError = max(abs(cgErrors));
run.MaxLeft = maxLeft;
run.MaxLeftX = vehicle.X(leftRow);
run.MaxRight = min(cgErrors);
run.PeakUtilization = max(utilization);
keep = 1:5:numPoints;
run.X = vehicle.X(keep); run.Y = vehicle.Y(keep); run.Yaw = vehicle.Phi(keep); run.T = timeHistory(keep);
run.Error = cgErrors(keep); run.Utilization = utilization(keep);
end % Ends fcn_INTERNAL_simulate

%% fcn_INTERNAL_tell
function fcn_INTERNAL_tell(headline, pauseSeconds)
% Prints the step's claim and its details, then waits so it can be read
% (The figure's TeX symbols in plain words for the Command Window)
details = strrep(strrep(strrep(headline{2}, '\mu', 'mu'), '\rightarrow', '->'), '\pm', '+/-');
fprintf(1, '%s\n   %s\n', headline{1}, details);
if pauseSeconds > 0
	pause(pauseSeconds);
end
end % Ends fcn_INTERNAL_tell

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
function fcn_INTERNAL_render(fh, zone, state)
% Redraws the whole figure for one state: the headline on top, then the
% road map, the error and the friction use, stacked with the same left
% edge and width, so the charts' X lines up with the map's
clf(fh);
positions = {[0.06 0.585 0.72 0.275], [0.06 0.325 0.72 0.19], [0.06 0.065 0.72 0.19]};
roadAxes = axes(fh, 'Position', positions{1});
fcn_INTERNAL_drawRoadPanel(roadAxes, zone, state);
fcn_INTERNAL_placeLegend(roadAxes, positions{1}, 8);
if ~strcmp(state.Layout, 'road')
	errorAxes = axes(fh, 'Position', positions{2});
	useAxes = axes(fh, 'Position', positions{3});
	switch state.Layout
		case 'route'
			fcn_INTERNAL_drawRouteCharts(errorAxes, useAxes, zone, state);
		case 'taper'
			fcn_INTERNAL_drawTaperCharts(errorAxes, useAxes, zone, state);
		case 'patch'
			fcn_INTERNAL_drawPatchCharts(errorAxes, useAxes, zone, state);
	end
	fcn_INTERNAL_placeLegend(errorAxes, positions{2}, 8);
	fcn_INTERNAL_placeLegend(useAxes, positions{3}, 8);
end
annotation(fh, 'textbox', [0.02 0.89 0.96 0.11], 'String', fcn_INTERNAL_headline(zone.Goal, state.Headline), 'Interpreter', 'tex', ...
	'EdgeColor', 'none', 'HorizontalAlignment', 'center');
drawnow;
end % Ends fcn_INTERNAL_render

%% fcn_INTERNAL_placeLegend
function fcn_INTERNAL_placeLegend(thisAxes, position, fontSize)
% The legend to the right of its axes, top-aligned, without shrinking the axes
legendHandle = legend(thisAxes, 'FontSize', fontSize);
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
plot(roadAxes, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1, 'DisplayName', 'path to follow (center of the coned lane)');
plot(roadAxes, cones(:,1), cones(:,2), 's', 'MarkerSize', 5, 'MarkerFaceColor', [1 0.5 0], 'MarkerEdgeColor', 'k', ...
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
	plot(roadAxes, run.X(state.MarkRow), run.Y(state.MarkRow), 'ko', 'MarkerSize', 14, 'LineWidth', 2.5, 'DisplayName', 'tuned car''s worst moment');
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
title(roadAxes, state.Showing, 'FontWeight', 'normal');
if state.ShowTextBox
	% Only the drivers this step shows
	driverLines = {sprintf('\\color[rgb]{0.85 0.1 0.1}tuned: looks %.1f m ahead, gain %.2f rad/m (the best of 54 settings on the paved shoulder)', zone.LookAhead(1), zone.Gains(1)), ...
		sprintf('\\color[rgb]{0 0.35 0.8}gentle: looks %.1f m ahead, gain %.3f rad/m', zone.LookAhead(2), zone.Gains(2))};
	text(roadAxes, 0.005, 0.97, driverLines(state.Drivers), 'Units', 'normalized', 'VerticalAlignment', 'top', ...
		'FontSize', 8, 'BackgroundColor', [1 1 1]*0.97, 'EdgeColor', [0.6 0.6 0.6], 'Interpreter', 'tex');
end
end % Ends fcn_INTERNAL_drawRoadPanel

%% fcn_INTERNAL_drawRouteCharts
function fcn_INTERNAL_drawRouteCharts(errorAxes, useAxes, zone, state)
% Error and friction use along the road, one run per line, lined up with the map
[~, corners] = fcn_INTERNAL_layout(state.Taper);
for thisAxes = [errorAxes useAxes]
	hold(thisAxes, 'on'); grid(thisAxes, 'on');
	xline(thisAxes, corners(2:5,1), ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
	xlabel(thisAxes, 'X along the road [m]  (lined up with the map above; dotted: taper corners)');
end
for k = 1:numel(state.Faint)
	run = fcn_INTERNAL_lineRun(zone, fcn_INTERNAL_lineSpec(zone, state.Faint{k}), state.TraceTaper);
	plot(errorAxes, run.X, run.Error, '-', 'Color', zone.FaintColor, 'LineWidth', 1.2, 'HandleVisibility', 'off');
	plot(useAxes, run.X, run.Utilization, '-', 'Color', zone.FaintColor, 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
for k = 1:numel(state.Bold)
	spec = fcn_INTERNAL_lineSpec(zone, state.Bold{k});
	run = fcn_INTERNAL_lineRun(zone, spec, state.TraceTaper);
	plot(errorAxes, run.X, run.Error, '-', 'Color', spec.Color, 'LineWidth', 2, 'DisplayName', spec.Label);
	plot(useAxes, run.X, run.Utilization, '-', 'Color', spec.Color, 'LineWidth', 2, 'DisplayName', spec.Label);
end
if ~isempty(state.MarkRow)
	run = zone.Sweep{state.TraceTaper, 1, 2};
	plot(errorAxes, run.X(state.MarkRow), run.Error(state.MarkRow), 'ko', 'MarkerSize', 14, 'LineWidth', 2.5, 'HandleVisibility', 'off');
	[~, useRow] = max(run.Utilization);
	plot(useAxes, run.X(useRow), run.Utilization(useRow), 'ko', 'MarkerSize', 14, 'LineWidth', 2.5, 'HandleVisibility', 'off');
end
fcn_INTERNAL_laneLines(errorAxes, zone, 'right');
yline(useAxes, 1, 'k--', 'friction limit', 'LabelHorizontalAlignment', 'right', 'HandleVisibility', 'off');
set(errorAxes, 'XLim', zone.XLimits, 'YLim', [-1.5 1.5]); set(useAxes, 'XLim', zone.XLimits, 'YLim', [0 1.2]);
ylabel(errorAxes, {'From the path [m]', '+ cone side, - shoulder side'}); ylabel(useAxes, 'Friction use  |a| / (\mu g)');
title(errorAxes, 'How far each car is from its path, along the road (up: toward the cones, as on the map)', 'FontWeight', 'normal');
title(useAxes, 'How much of the grip it uses, along the road', 'FontWeight', 'normal');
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
	text(errorAxes, edgeX + 0.5, 1.42, 'shaded: a driver leaves its lane', 'Color', [0.7 0 0], 'FontSize', 9, ...
		'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
end
taperIndex = state.ChartTapers;
for k = 1:numel(state.Faint)
	runs = arrayfun(@(t) fcn_INTERNAL_lineRun(zone, fcn_INTERNAL_lineSpec(zone, state.Faint{k}), t), taperIndex, 'UniformOutput', false);
	plot(errorAxes, zone.Tapers(taperIndex), cellfun(@(run) run.MaxLeft, runs), '-o', 'Color', zone.FaintColor, 'MarkerSize', 4, 'LineWidth', 1.2, 'HandleVisibility', 'off');
	plot(errorAxes, zone.Tapers(taperIndex), cellfun(@(run) run.MaxRight, runs), '-o', 'Color', zone.FaintColor, 'MarkerSize', 4, 'LineWidth', 1.2, 'HandleVisibility', 'off');
	plot(useAxes, zone.Tapers(taperIndex), cellfun(@(run) run.PeakUtilization, runs), '-o', 'Color', zone.FaintColor, 'MarkerSize', 4, 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
for k = 1:numel(state.Bold)
	spec = fcn_INTERNAL_lineSpec(zone, state.Bold{k});
	runs = arrayfun(@(t) fcn_INTERNAL_lineRun(zone, spec, t), taperIndex, 'UniformOutput', false);
	plot(errorAxes, zone.Tapers(taperIndex), cellfun(@(run) run.MaxLeft, runs), ['-' spec.Marker], 'Color', spec.Color, 'MarkerFaceColor', spec.Face, ...
		'MarkerSize', 7, 'LineWidth', 2, 'DisplayName', spec.Label);
	plot(errorAxes, zone.Tapers(taperIndex), cellfun(@(run) run.MaxRight, runs), ['-' spec.Marker], 'Color', spec.Color, 'MarkerFaceColor', spec.Face, ...
		'MarkerSize', 7, 'LineWidth', 2, 'HandleVisibility', 'off');
	plot(useAxes, zone.Tapers(taperIndex), cellfun(@(run) run.PeakUtilization, runs), ['-' spec.Marker], 'Color', spec.Color, 'MarkerFaceColor', spec.Face, ...
		'MarkerSize', 7, 'LineWidth', 2, 'DisplayName', spec.Label);
	if ~isempty(state.CircleTaper)
		run = fcn_INTERNAL_lineRun(zone, spec, state.CircleTaper);
		% Circle the side it goes farthest
		worstSigned = fcn_INTERNAL_pick(run.MaxLeft >= -run.MaxRight, run.MaxLeft, run.MaxRight);
		plot(errorAxes, zone.Tapers(state.CircleTaper), worstSigned, 'ko', 'MarkerSize', 16, 'LineWidth', 2.5, 'HandleVisibility', 'off');
		plot(useAxes, zone.Tapers(state.CircleTaper), run.PeakUtilization, 'ko', 'MarkerSize', 16, 'LineWidth', 2.5, 'HandleVisibility', 'off');
	end
end
% Labels at the MUTCD end, away from the short-taper points and their circles
fcn_INTERNAL_laneLines(errorAxes, zone, 'left');
yline(useAxes, 1, 'k--', 'friction limit', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
set(errorAxes, 'YLim', [-1.5 1.5]); set(useAxes, 'YLim', [0 1.2]);
ylabel(errorAxes, {'Farthest from the path [m]', '+ cone side, - shoulder side'}); ylabel(useAxes, 'Peak friction use  |a| / (\mu g)');
title(errorAxes, 'Farthest from the path each way, by taper length (one run per pair of points)', 'FontWeight', 'normal');
title(useAxes, 'Most grip used, by taper length', 'FontWeight', 'normal');
end % Ends fcn_INTERNAL_drawTaperCharts

%% fcn_INTERNAL_drawPatchCharts
function fcn_INTERNAL_drawPatchCharts(errorAxes, useAxes, zone, state)
% Farthest from the path each way, and the most grip used, against where
% the patch is: one run per place (dots only)
[~, corners] = fcn_INTERNAL_layout(zone.Tapers(end));
centers = zone.PatchStarts + zone.PatchLength/2;
for thisAxes = [errorAxes useAxes]
	hold(thisAxes, 'on'); grid(thisAxes, 'on');
	xline(thisAxes, corners(2:5,1), ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
	xlabel(thisAxes, 'Where the gravel patch is (its center), X along the road [m]  (one dot per run; dotted: taper corners)');
end
keys = [state.Faint, state.Bold];
isBold = [false(1, numel(state.Faint)), true(1, numel(state.Bold))];
for k = 1:numel(keys)
	d = 1 + startsWith(keys{k}, 'gentle');
	color = zone.Colors{d}; visibility = 'on';
	if ~isBold(k), color = zone.FaintColor; visibility = 'off'; end
	if endsWith(keys{k}, 'NoPatch')
		% The run with no patch: step 4's paved run on this taper
		noPatch = zone.Sweep{numel(zone.Tapers), d, 1};
		yline(errorAxes, noPatch.MaxLeft, '--', 'Color', color, 'LineWidth', 2, ...
			'DisplayName', sprintf('%s driver, no patch', zone.Names{d}), 'HandleVisibility', visibility);
		yline(errorAxes, noPatch.MaxRight, '--', 'Color', color, 'LineWidth', 2, 'HandleVisibility', 'off');
		yline(useAxes, noPatch.PeakUtilization, '--', 'Color', color, 'LineWidth', 2, ...
			'DisplayName', sprintf('%s driver, no patch', zone.Names{d}), 'HandleVisibility', visibility);
	elseif state.PatchShownUpTo(d) > 0
		shown = 1:state.PatchShownUpTo(d);
		lefts = cellfun(@(run) run.MaxLeft, zone.PatchRuns{d}(shown));
		rights = cellfun(@(run) run.MaxRight, zone.PatchRuns{d}(shown));
		uses = cellfun(@(run) run.PeakUtilization, zone.PatchRuns{d}(shown));
		label = sprintf('%s driver, with the patch', zone.Names{d});
		plot(errorAxes, centers(shown), lefts, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 5, ...
			'DisplayName', label, 'HandleVisibility', visibility);
		plot(errorAxes, centers(shown), rights, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 5, 'HandleVisibility', 'off');
		plot(useAxes, centers(shown), uses, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 5, ...
			'DisplayName', label, 'HandleVisibility', visibility);
	end
end
fcn_INTERNAL_laneLines(errorAxes, zone, 'right');
yline(useAxes, 1, 'k--', 'friction limit', 'LabelHorizontalAlignment', 'right', 'HandleVisibility', 'off');
set(errorAxes, 'XLim', zone.XLimits, 'YLim', [-1.5 1.5]); set(useAxes, 'XLim', zone.XLimits, 'YLim', [0 1.2]);
ylabel(errorAxes, {'Farthest from the path [m]', '+ cone side, - shoulder side'}); ylabel(useAxes, 'Peak friction use  |a| / (\mu g)');
title(errorAxes, 'Farthest from the path each way, by where the patch is (two dots per run)', 'FontWeight', 'normal');
title(useAxes, 'Most grip used, by where the patch is', 'FontWeight', 'normal');
end % Ends fcn_INTERNAL_drawPatchCharts

%% fcn_INTERNAL_laneLines
function fcn_INTERNAL_laneLines(errorAxes, zone, alignment)
% Where a tire leaves the lane, each way. Up (+) is toward the cones, as on
% the map: a cone that is hit flies into the work zone. Down (-) is toward
% the shoulder's edge: usually more forgiving.
coneColor = [0.85 0.40 0.00];
yline(errorAxes, zone.LaneMargin, '--', sprintf('+%.2f m: a tire crosses toward the cones', zone.LaneMargin), 'Color', coneColor, 'LineWidth', 1.5, ...
	'LabelHorizontalAlignment', alignment, 'LabelVerticalAlignment', 'top', 'HandleVisibility', 'off');
yline(errorAxes, -zone.LaneMargin, 'k--', sprintf('-%.2f m: a tire leaves toward the shoulder edge', zone.LaneMargin), 'LineWidth', 1.5, ...
	'LabelHorizontalAlignment', alignment, 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
yline(errorAxes, 0, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_laneLines

%% fcn_INTERNAL_playCamera
function fcn_INTERNAL_playCamera(fh, zone, taperIndex, xRange, headline, showingText, playbackSpeed, pauseSeconds)
% The two cars on gravel at true scale, a camera following them: every
% 0.25 s of driving, shown playbackSpeed times faster (only 3 frames when
% not waiting)
runs = {zone.Sweep{taperIndex, 1, 2}, zone.Sweep{taperIndex, 2, 2}};
rows = find(runs{1}.X >= xRange(1) & runs{1}.X <= xRange(2));
rows = rows(rows <= numel(runs{2}.X));
if pauseSeconds > 0
	rows = rows(1:5:end);
else
	rows = rows(round(linspace(1, numel(rows), 3)));
end
[referencePath, ~, cones] = fcn_INTERNAL_layout(zone.Tapers(taperIndex));
for ith_frame = 1:numel(rows)
	frameStart = tic;
	row = rows(ith_frame);
	clf(fh);
	roadAxes = axes(fh, 'Position', [0.05 0.30 0.78 0.50]);
	fcn_INTERNAL_drawRoad(roadAxes, zone, 'gravel', []);
	plot(roadAxes, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1, 'DisplayName', 'path to follow');
	plot(roadAxes, cones(:,1), cones(:,2), 's', 'MarkerSize', 7, 'MarkerFaceColor', [1 0.5 0], 'MarkerEdgeColor', 'k', 'DisplayName', 'cones');
	for c = 1:2
		plot(roadAxes, runs{c}.X(1:row), runs{c}.Y(1:row), '-', 'Color', zone.Colors{c}, 'LineWidth', 2, 'DisplayName', sprintf('%s driver', zone.Names{c}));
	end
	fcn_INTERNAL_drawCars(roadAxes, zone, runs, row, referencePath);
	centerX = mean([runs{1}.X(row) runs{2}.X(row)]);
	set(roadAxes, 'XLim', centerX + [-25 40], 'YLim', zone.YLimits, 'DataAspectRatio', [1 1 1], 'Layer', 'top');
	xlabel(roadAxes, 'X [m]'); ylabel(roadAxes, 'Y [m] (true scale)');
	title(roadAxes, showingText, 'FontWeight', 'normal');
	legend(roadAxes, 'Location', 'eastoutside', 'FontSize', 9);
	text(roadAxes, 0.01, 0.05, sprintf('t = %.1f s, shown %gx real time', runs{1}.T(row), playbackSpeed), 'Units', 'normalized', 'FontSize', 9, 'BackgroundColor', 'w');
	annotation(fh, 'textbox', [0.02 0.84 0.96 0.15], 'String', fcn_INTERNAL_headline(zone.Goal, headline), 'Interpreter', 'tex', ...
		'EdgeColor', 'none', 'HorizontalAlignment', 'center');
	drawnow;
	if pauseSeconds > 0
		% 0.25 s of driving per frame
		pause(max(0, 0.25/playbackSpeed - toc(frameStart)));
	end
end
end % Ends fcn_INTERNAL_playCamera

%% fcn_INTERNAL_drawCars
function fcn_INTERNAL_drawCars(roadAxes, zone, runs, row, referencePath)
% Each car's body, its look-ahead point, and that point's offset from the path
densePath = fcn_INTERNAL_densePath(referencePath);
for c = 1:2
	run = runs{c};
	position = [run.X(row) run.Y(row)];
	heading = run.Yaw(row);
	corner = [zone.Body.Front zone.Body.Width/2; -zone.Body.Rear zone.Body.Width/2; -zone.Body.Rear -zone.Body.Width/2; zone.Body.Front -zone.Body.Width/2];
	rotation = [cos(heading) -sin(heading); sin(heading) cos(heading)];
	corner = (rotation*corner')' + position;
	patch(roadAxes, corner(:,1), corner(:,2), zone.Colors{c}, 'FaceAlpha', 0.45, 'EdgeColor', zone.Colors{c}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
	fcn_INTERNAL_drawAim(roadAxes, zone, c, position, heading, densePath, c==1);
end
end % Ends fcn_INTERNAL_drawCars

%% fcn_INTERNAL_drawIntroCars
function fcn_INTERNAL_drawIntroCars(roadAxes, zone, carX, referencePath)
% Step 2: both drivers at one place, as dots, with their look-ahead points
densePath = fcn_INTERNAL_densePath(referencePath);
for c = 1:2
	position = [carX 0];
	plot(roadAxes, position(1), position(2), 'o', 'MarkerSize', 9, 'MarkerFaceColor', zone.Colors{c}, 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
	fcn_INTERNAL_drawAim(roadAxes, zone, c, position, 0, densePath, c==1);
	text(roadAxes, carX + zone.LookAhead(c), -0.9 - 0.9*(c-1), sprintf('%s: %.0f m ahead', zone.Names{c}, zone.LookAhead(c)), ...
		'Color', zone.Colors{c}, 'FontSize', 8, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');
end
end % Ends fcn_INTERNAL_drawIntroCars

%% fcn_INTERNAL_drawAim
function fcn_INTERNAL_drawAim(roadAxes, zone, c, position, heading, densePath, showInLegend)
% The look-ahead point: the lookAheadP driver steers by its offset from the path
aimPoint = position + zone.LookAhead(c)*[cos(heading) sin(heading)];
[~, nearest] = min(sum((densePath - aimPoint).^2, 2));
visibility = fcn_INTERNAL_pick(showInLegend, 'on', 'off');
plot(roadAxes, [position(1) aimPoint(1)], [position(2) aimPoint(2)], ':', 'Color', zone.Colors{c}, 'LineWidth', 1.2, 'HandleVisibility', 'off');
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
plot(roadAxes, xRange, [0.5 0.5]*LW, '--', 'Color', 'w', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(roadAxes, xRange, -[0.5 0.5]*LW, '-', 'Color', 'w', 'LineWidth', 2, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawRoad

%% fcn_INTERNAL_headline
function headlineText = fcn_INTERNAL_headline(goal, headline)
% The goal (small, grey), the claim (bold), the details (grey)
claimLines = fcn_INTERNAL_wrap(headline{1}, 105);
detailLines = fcn_INTERNAL_wrap(headline{2}, 150);
headlineText = sprintf('{\\fontsize{10}\\color[rgb]{0.45 0.45 0.45}%s}', goal);
for ith = 1:numel(claimLines)
	headlineText = sprintf('%s\n{\\fontsize{14}\\bf%s}', headlineText, claimLines{ith});
end
for ith = 1:numel(detailLines)
	headlineText = sprintf('%s\n{\\fontsize{10}\\color[rgb]{0.25 0.25 0.25}%s}', headlineText, detailLines{ith});
end
end % Ends fcn_INTERNAL_headline

%% fcn_INTERNAL_wrap
function lines = fcn_INTERNAL_wrap(sentence, maxCharacters)
% Splits a sentence at spaces into lines of at most maxCharacters
words = strsplit(sentence, ' ');
lines = words(1);
for ith = 2:numel(words)
	if numel(lines{end}) + 1 + numel(words{ith}) > maxCharacters
		lines{end+1} = words{ith}; %#ok<AGROW>
	else
		lines{end} = [lines{end} ' ' words{ith}];
	end
end
end % Ends fcn_INTERNAL_wrap

%% fcn_INTERNAL_pick
function out = fcn_INTERNAL_pick(condition, ifTrue, ifFalse)
% ifTrue when the condition holds, else ifFalse (for wording chosen by the results)
if condition, out = ifTrue; else, out = ifFalse; end
end % Ends fcn_INTERNAL_pick
