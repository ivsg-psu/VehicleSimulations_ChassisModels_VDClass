%% script_demo_VD_tuneLookAhead
% Demo: Workflow 3b, tune a look-ahead steering controller. The run of
% Workflow 3a (script_demo_VD_trackOneSetting: a sharp lane change, 45 m
% long at 25 m/s, dt7dof with brush tires, mu 0.75, no ABS, drive torque
% holding the speed) is repeated for every setting of the controller's two
% knobs, look-ahead time and gain. Each run is one dot on the trade-off
% plane (peak lateral error against peak steering rate); the limits are
% shaded zones; the Pareto front is the set of best settings.
%
% Told in assertion-evidence style, titles in Sean's words (D078); the
% look: D076, D077, D080, D081. The search runs first (65 settings, two
% runs each to hold the speed: about 40 s), printing its progress; then
% the panels play.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_tuneLookAhead
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 6; script_demo_VD_tuneLookAhead
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, times in s, steering rates in rad/s
% with deg/s beside them.
%
% This script was written on 2026_12_07 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_07 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tuneLookAhead
%   % * First write (W055), from the scratch prototype claudeRun_W055_story
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tuneLookAhead
%   % * The planned drive torque now comes from the library,
%   %   fcn_VD_controllerDriverSpeedPlannedTorque (W058); same numbers
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tuneLookAhead
%   % * States read by name (vehicle.X, vehicle.U), not by column number
%   %   (W006)
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tuneLookAhead
%   % * The window stays where the user put it when the demo is run again
%   %   (fcn_VD_demoFigure, W106, D137)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the search runs first
%   % (its progress printed, rule 8), then the story plays as panels by
%   % fcn_VD_demoPanels (goal, limits, one trace, all traces, a best
%   % point and its box, the front growing as one animated panel with a
%   % mark at each new look-ahead time, conclusions); each step redraws
%   % from scratch, so the reader can step back and forward; the
%   % navigator owns the figure, so fcn_VD_demoFigure is no longer
%   % called; the legend sits under the plane (W093); the counts are told
%   % in the last panel, not printed.
% - The search's results are stored in Data/demoData_tuneLookAhead.mat the
%   % first time and loaded after that, with the settings they were made
%   % with; any change of setting or car searches again (W128, MF27)

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, and the summary names the panels that show its points

% TO-DO:
%
% 2026_12_07 by Sean Brennan, sbrennan@psu.edu
% - Parked (D078): animate the point-origin box along the front


%% Settings for this demo (EDIT HERE)
speed = 25;                                   % m/s
laneChangeLength = 45;                        % m: one period of the steering sine
lookAheadTimes = [0.25 0.5 0.75 1 1.5];       % s (0.10 s left out: none of it passes, D078)
proportionalGains = logspace(-2, 1, 13);      % rad of steering per m of look-ahead error
maxErrorLimit = 1;                            % m: lane departure
maxRateLimit = 30;                            % deg/s: steering actuator
deltaT = 0.01;                                % s
endTime = 8;                                  % s: the lane change and about 100 m after it
secondsPerStep = 4;                           % how long each still panel shows while playing
secondsPerFrame = 0.12;                       % how long each frame of the growing front shows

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
goalText = sprintf('%s: Steering controller example 4, tuning a look-ahead controller', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The search: every setting, in order (look-ahead time by time, gain rising)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;
referencePath = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=laneChangeLength, FigNum=-1);
referencePath = [referencePath; referencePath(end,:) + 120*[1 0]];   % straight road after it
[gainGrid, timeGrid] = meshgrid(proportionalGains, lookAheadTimes);
searchTimes = reshape(timeGrid', [], 1);   % time by time, gain rising within each
searchGains = reshape(gainGrid', [], 1);
numSettings = numel(searchTimes);
% The search's results are stored in Data/demoData_tuneLookAhead.mat the
% first time and loaded after that (MF27, Sean 2026-12-17 2:12 PM: "Demo 6
% is still taking a very long time to load ... can we pre-generate the
% data file for this", as demo 16 does). The file keeps the settings its
% results were made with; if any setting, the car, or searchVersion
% differs, the search runs again and the file is rewritten. Change
% searchVersion when the search below changes what it measures.
searchVersion = 1;
runsFile = fullfile('Data', 'demoData_tuneLookAhead.mat');
searchSettings = struct('SearchVersion', searchVersion, 'Speed', speed, 'LaneChangeLength', laneChangeLength, ...
	'LookAheadTimes', lookAheadTimes, 'ProportionalGains', proportionalGains, 'DeltaT', deltaT, 'EndTime', endTime, ...
	'VehicleParameters', vehicleParameters);
flagSearchLoaded = false;
if isfile(runsFile)
	storedSearch = load(runsFile, 'searchSettings', 'peakErrors', 'peakRates', 'flagFinished', 'searchSeconds');
	if isfield(storedSearch, 'searchSettings') && isequaln(storedSearch.searchSettings, searchSettings)
		peakErrors = storedSearch.peakErrors;
		peakRates = storedSearch.peakRates;
		flagFinished = storedSearch.flagFinished;
		searchSeconds = storedSearch.searchSeconds;
		flagSearchLoaded = true;
		fprintf(1, 'Loaded the stored search of %d settings from %s.\n', numSettings, runsFile);
	else
		fprintf(1, 'The stored search in %s was made with other settings: searching again.\n', runsFile);
	end
	clear storedSearch
end
if ~flagSearchLoaded
peakErrors = nan(numSettings, 1);
peakRates = nan(numSettings, 1);
flagFinished = false(numSettings, 1);
fprintf(1, 'Searching %d controller settings, two dt7dof runs each (about 40 s)...\n', numSettings);
searchTimer = tic;
for ith_setting = 1:numSettings
	controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
		struct('LookAheadDistance', speed*searchTimes(ith_setting), 'ProportionalGain', searchGains(ith_setting), ...
		'MaxSteeringAngle', 30*pi/180));
	[states, timeHistory, steering, runResults] = fcn_INTERNAL_holdSpeed(speed, deltaT, endTime, controller, vehicleParameters);
	flagFinished(ith_setting) = runResults.EndReason == "end of time";
	vehicle = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);   % the states by name
	lateralErrors = fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath, FigNum=-1);
	numPoints = min([numel(timeHistory), numel(steering), numel(lateralErrors)]);
	peakErrors(ith_setting) = max(abs(lateralErrors(1:numPoints)));
	peakRates(ith_setting) = max(abs(diff(steering(1:numPoints))./diff(timeHistory(1:numPoints))))*180/pi;
	if 0 == mod(ith_setting, numel(proportionalGains))
		fprintf(1, '  %d of %d settings done (%.0f s)\n', ith_setting, numSettings, toc(searchTimer));
	end
end
searchSeconds = toc(searchTimer);
save(runsFile, 'searchSettings', 'peakErrors', 'peakRates', 'flagFinished', 'searchSeconds');
fprintf(1, 'Stored the search in %s, for next time.\n', runsFile);
end % Ends the search, when it was not stored
% Only runs that finished (no spin-out) are drawn
shownSettings = find(flagFinished);

% The Pareto front of every finished run, and one best point on it: the
% front point nearest the middle (in log units) of the part that passes
[frontErrors, frontRates] = fcn_INTERNAL_paretoFront(peakErrors(shownSettings), peakRates(shownSettings));
passingFront = find(frontErrors <= maxErrorLimit & frontRates <= maxRateLimit);
frontLog = log10([frontErrors(passingFront)' frontRates(passingFront)']);
[~, nearestToMiddle] = min(sum((frontLog - mean(frontLog, 1)).^2, 2));
pickError = frontErrors(passingFront(nearestToMiddle));
pickRate = frontRates(passingFront(nearestToMiddle));
numPassing = sum(flagFinished & peakErrors <= maxErrorLimit & peakRates <= maxRateLimit);

% The growing front's frames, one per finished run, with a mark at the
% first run of each look-ahead time
frameMarks = zeros(1, 0);
for ith_time = 1:numel(lookAheadTimes)
	firstOfTime = find(searchTimes(shownSettings) == lookAheadTimes(ith_time), 1, 'first');
	frameMarks = [frameMarks firstOfTime]; %#ok<AGROW>
end

% What the drawing function needs, in one structure
sceneData.Speed = speed;
sceneData.LookAheadTimes = lookAheadTimes;
sceneData.SearchTimes = searchTimes;
sceneData.PeakErrors = peakErrors;
% The rates are searched and stored in deg/s (the limit is set in deg/s, a
% test robot's unit); the plane draws them in rad/s, with deg/s on the
% right (card #44, D187)
sceneData.PeakRates = peakRates*pi/180;      % rad/s
sceneData.ShownSettings = shownSettings;
sceneData.PickError = pickError;
sceneData.PickRate = pickRate*pi/180;        % rad/s
sceneData.MaxErrorLimit = maxErrorLimit;
sceneData.MaxRateLimit = maxRateLimit*pi/180;   % rad/s
% Look and feel (D077)
sceneData.PlaneXLimits = [0.1 3];      % m: 3 m puts the car out of its lane
sceneData.PlaneYLimits = [1 100]*pi/180;   % rad/s (1 to 100 deg/s): the best a test steering robot can do
sceneData.ErrorColor = [0.9 0.15 0.15];
sceneData.RateColor = [0.15 0.35 0.95];
sceneData.FrontColor = [0 0.6 0.3];
sceneData.ZoneAlpha = 0.25;            % 75 percent see-through
traceColors = [0.85 0.65 0.15; 0.65 0.45 0.85; 0.30 0.75 0.85; 0.90 0.50 0.70; 0.60 0.45 0.30];
sceneData.TraceColors = 0.55*traceColors + 0.45;   % lighten toward white

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
sinePeriod = laneChangeLength/speed;
setupLine = sprintf(['Lane change at %g m/s, %.1f second period, dt7dof with no ABS, mu 0.75 (dry road). ', ...
	'Instabilities and off-plot results not shown.'], speed, sinePeriod);
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1 (goal): the previous demo''s simulation is used here to tune the look-ahead distance and ' ...
	'gain to use.']; sprintf(['We assess each setting by peak lateral error and peak steering usage: %d settings ' ...
	'(%d look-ahead times x %d gains), searched in %.0f s.'], numSettings, numel(lookAheadTimes), ...
	numel(proportionalGains), searchSeconds)}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2 (setup): limits seek to avoid lane departure (%g m of error, red) and steering actuator damage ' ...
	'(%g deg/s, blue).'], maxErrorLimit, maxRateLimit); setupLine}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: each look-ahead distance is simulated at different gains; each sim result produces a ' ...
	'point. Here look-ahead %.2f s, gain rising along the line.'], lookAheadTimes(1)); setupLine}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: after plotting all traces, one can see that look-ahead distance sets the achievable minimum error.'; ...
	setupLine}, 1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({['Panel 5: any point that has no better results within its point-origin box is Pareto optimal, ' ...
	'i.e. one of the best.']; setupLine}, 1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({['Panel 6: the Pareto optimal points draw the Pareto front, the set of all best points (the runs ' ...
	'redrawn one by one, the front growing; the blue marks jump to each new look-ahead time).']}, ...
	numel(shownSettings), secondsPerFrame, drawStage(6), frameMarks); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7 (summary): the results show that certain settings give the best trade-offs (panel 6), but the exact ' ...
	'setting to use depends on preference. %d settings searched; %d finished, %d pass both limits; the front has %d ' ...
	'points, %d of them passing.'], numSettings, numel(shownSettings), numPassing, numel(frontErrors), numel(passingFront)); ...
	'Notice: tuning is not finding THE answer; it is finding the front, then choosing on it.'}, ...
	1, secondsPerStep, drawStage(7))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_tuneLookAhead', StartPanel=startPanel);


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

%% fcn_INTERNAL_holdSpeed
function [states, timeHistory, steering, runResults] = fcn_INTERNAL_holdSpeed(speed, deltaT, endTime, controller, vehicleParameters)
% The speed is held by a planned drive torque: a first run coasts and
% shows how the car slows; the torque that cancels that slowing
% (fcn_VD_controllerDriverSpeedPlannedTorque, a driver speed controller)
% drives the second run. The same in script_demo_VD_trackOneSetting, so
% both demos give the same numbers.
timeGrid = (0:deltaT:endTime)';
torqueSchedule = zeros(size(timeGrid));
for ith_pass = 1:2
	[states, timeHistory, inputsUsed, runResults] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], deltaT, [0 endTime], ...
		[timeGrid zeros(size(timeGrid)) torqueSchedule], vehicleParameters, 'SteeringController', controller, 'FigNum', -1);
	if ith_pass == 1 && runResults.EndReason == "end of time"
		coastingRun = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
		plannedTorque = fcn_VD_controllerDriverSpeedPlannedTorque(timeHistory, coastingRun.U, runResults.Vehicle, ...
			OutputTimes=timeGrid, FigNum=-1);
		torqueSchedule = plannedTorque(:,2);
	elseif ith_pass == 1
		break;   % it spun out while coasting: keep that run
	end
end
steering = inputsUsed(:,1);
end % Ends fcn_INTERNAL_holdSpeed

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the trade-off plane up to a stage, into cleared axes: 1 the empty
% plane; 2 the limits; 3 one look-ahead trace; 4 every trace; 5 a best
% point and its point-origin box; 6 the runs redrawn one by one (stepIndex
% of them) with the front of those so far; 7 everything, with the front.
stepLines = {};
xLimits = sceneData.PlaneXLimits;
yLimits = sceneData.PlaneYLimits;
set(demoAxes, 'XScale', 'log', 'YScale', 'log', 'XLim', xLimits, 'YLim', yLimits, ...
	'Layer', 'top', 'XTick', [0.1 0.2 0.3 0.5 1 2 3], 'YTick', [0.02 0.05 0.1 0.2 0.5 1]);
set(demoAxes, 'XTickLabel', compose('%g', get(demoAxes, 'XTick')), 'YTickLabel', compose('%g', get(demoAxes, 'YTick')));
grid(demoAxes, 'on'); box(demoAxes, 'on');
xlabel(demoAxes, 'Peak |lateral error| at CG [m]');
ylabel(demoAxes, 'Peak |steering rate| [rad/s]');
legendItems = gobjects(1, 0);

% Stage 2: the limits, as shaded zones
if stage >= 2
	legendItems(end+1) = patch(demoAxes, [sceneData.MaxErrorLimit xLimits(2) xLimits(2) sceneData.MaxErrorLimit], ...
		yLimits([1 1 2 2]), sceneData.ErrorColor, 'FaceAlpha', sceneData.ZoneAlpha, 'EdgeColor', 'none', ...
		'DisplayName', sprintf('error over %g m', sceneData.MaxErrorLimit));
	legendItems(end+1) = patch(demoAxes, xLimits([1 2 2 1]), [sceneData.MaxRateLimit sceneData.MaxRateLimit yLimits(2) yLimits(2)], ...
		sceneData.RateColor, 'FaceAlpha', sceneData.ZoneAlpha, 'EdgeColor', 'none', ...
		'DisplayName', sprintf('rate over %.2f rad/s (%g deg/s)', sceneData.MaxRateLimit, sceneData.MaxRateLimit*180/pi));
end

% Which runs are drawn: one look-ahead time, all of them, or (at stage 6)
% the first stepIndex of them
shown = sceneData.ShownSettings;
if 3 == stage
	shown = shown(sceneData.SearchTimes(shown) == sceneData.LookAheadTimes(1));
elseif 6 == stage
	shown = shown(1:stepIndex);
end
if stage >= 3
	% Each look-ahead time's trace, gain rising along it, then the dots
	traceHandles = gobjects(1, 0);
	for ith_time = 1:numel(sceneData.LookAheadTimes)
		these = shown(sceneData.SearchTimes(shown) == sceneData.LookAheadTimes(ith_time));
		if ~isempty(these)
			traceHandles(end+1) = plot(demoAxes, sceneData.PeakErrors(these), sceneData.PeakRates(these), '-', ...
				'Color', sceneData.TraceColors(ith_time,:), 'LineWidth', 3, 'DisplayName', ...
				sprintf('%.2f s (%.1f m)', sceneData.LookAheadTimes(ith_time), ...
				sceneData.Speed*sceneData.LookAheadTimes(ith_time))); %#ok<AGROW>
		end
	end
	dotHandle = plot(demoAxes, sceneData.PeakErrors(shown), sceneData.PeakRates(shown), 'ko', 'MarkerFaceColor', 'k', ...
		'MarkerSize', 4, 'DisplayName', 'one run; lines: look-ahead');
	legendItems = [legendItems dotHandle traceHandles];
end

% Stage 5: one best point and its point-origin box
if 5 == stage
	legendItems(end+1) = plot(demoAxes, sceneData.PickError, sceneData.PickRate, 'o', 'Color', sceneData.FrontColor, ...
		'LineWidth', 2.5, 'MarkerSize', 14, 'DisplayName', 'a best point');
	legendItems(end+1) = patch(demoAxes, [xLimits(1) sceneData.PickError sceneData.PickError xLimits(1)], ...
		[yLimits(1) yLimits(1) sceneData.PickRate sceneData.PickRate], sceneData.FrontColor, 'FaceAlpha', 0.2, ...
		'EdgeColor', sceneData.FrontColor, 'LineStyle', '-', 'LineWidth', 1.5, 'DisplayName', 'its box: none better');
end

% Stages 6 and 7: the Pareto front of the runs drawn
if stage >= 6
	[frontErrors, frontRates] = fcn_INTERNAL_paretoFront(sceneData.PeakErrors(shown), sceneData.PeakRates(shown));
	legendItems(end+1) = plot(demoAxes, [frontErrors(1), reshape([frontErrors; [frontErrors(2:end), xLimits(2)]], 1, [])], ...
		[yLimits(2), reshape([frontRates; frontRates], 1, [])], '-', 'Color', sceneData.FrontColor, 'LineWidth', 3, ...
		'DisplayName', 'Pareto front');
	if 6 == stage
		lastSetting = shown(end);
		stepLines = {sprintf('Run %d of %d: look-ahead %.2f s; the front has %d points so far', stepIndex, ...
			numel(sceneData.ShownSettings), sceneData.SearchTimes(lastSetting), numel(frontErrors))};
	end
end

% The legend, under the plane (fcn_VD_demoPanels places it), listing what
% is showing in the order the story brings it in; none in the growing
% front's frames (slow to build: the panels around them give it)
if ~isempty(legendItems) && 6 ~= stage
	legend(demoAxes, legendItems, 'AutoUpdate', 'off');
end
% deg/s on the right, with the ticks the plane had in deg/s (card #44)
degreeAxes = fcn_VD_plotAddDegreeAxis(demoAxes, FigNum=-1);
set(degreeAxes, 'YTick', [1 2 3 5 10 20 30 50 100]);
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_paretoFront
function [frontErrors, frontRates] = fcn_INTERNAL_paretoFront(errors, rates)
% The non-dominated points (smaller is better on both axes), by error:
% a point is on the front if no other point is better in both
sortedPoints = sortrows([errors(:) rates(:)]);
keep = false(size(sortedPoints, 1), 1);
bestRate = Inf;
for ith_point = 1:size(sortedPoints, 1)
	if sortedPoints(ith_point, 2) < bestRate
		keep(ith_point) = true;
		bestRate = sortedPoints(ith_point, 2);
	end
end
frontErrors = sortedPoints(keep, 1)';
frontRates = sortedPoints(keep, 2)';
end % Ends fcn_INTERNAL_paretoFront
