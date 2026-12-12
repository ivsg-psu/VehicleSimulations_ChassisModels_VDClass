% script_demo_VD_tuneLookAhead.m
% Workflow 3b: tune a look-ahead steering controller. The run of Workflow
% 3a (script_demo_VD_trackOneSetting: a sharp lane change, 45 m long at
% 25 m/s, dt7dof with brush tires, mu 0.75, no ABS, drive torque holding
% the speed) is repeated for every setting of the controller's two knobs,
% look-ahead time and gain. Each run is one dot on the trade-off plane
% (peak lateral error against peak steering rate); the limits are shaded
% zones; the Pareto front is the set of best settings.
%
% Told in assertion-evidence style, seven steps, titles in Sean's words
% (D078); the look: D076, D077, D080, D081. The search runs live (65
% settings, two runs each to hold the speed: about 30 s).
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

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

% TO-DO:
%
% 2026_12_07 by Sean Brennan, sbrennan@psu.edu
% - Parked (D078): animate the point-origin box along the front

%% Settings (EDIT HERE)
speed = 25;                                   % m/s
laneChangeLength = 45;                        % m: one period of the steering sine
lookAheadTimes = [0.25 0.5 0.75 1 1.5];       % s (0.10 s left out: none of it passes, D078)
proportionalGains = logspace(-2, 1, 13);      % rad of steering per m of look-ahead error
maxErrorLimit = 1;                            % m: lane departure
maxRateLimit = 30;                            % deg/s: steering actuator
deltaT = 0.01;                                % s
endTime = 8;                                  % s: the lane change and about 100 m after it
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 4;
end

%% Look and feel (D077)
planeXLimits = [0.1 3];      % m: 3 m puts the car out of its lane
planeYLimits = [1 100];      % deg/s: the best a test steering robot can do
errorColor = [0.9 0.15 0.15];
rateColor = [0.15 0.35 0.95];
frontColor = [0 0.6 0.3];
zoneAlpha = 0.25;            % 75 percent see-through
traceColors = [0.85 0.65 0.15; 0.65 0.45 0.85; 0.30 0.75 0.85; 0.90 0.50 0.70; 0.60 0.45 0.30];
traceColors = 0.55*traceColors + 0.45;   % lighten toward white
goalText = 'Tuning a look-ahead controller: ';
sinePeriod = laneChangeLength/speed;
setupText = sprintf(['Lane change at %g m/s, %.1f second period, dt7dof with no ABS, mu 0.75 (dry road). ', ...
	'Instabilities and off-plot results not shown.'], speed, sinePeriod);
introSubtitle = 'We assess each setting by peak lateral error and peak steering usage';

%% The one figure: the trade-off plane, every object made now, hidden
figDemo = fcn_VD_demoFigure("Workflow 3b: tune a look-ahead controller", WindowSize=[1400 900]);   % the titles are sized for this
planeAxes = axes(figDemo, 'Position', [0.07 0.08 0.9 0.77]);   % fixed, so the title never moves the plane
hold(planeAxes, 'on'); grid(planeAxes, 'on'); box(planeAxes, 'on');
set(planeAxes, 'XScale', 'log', 'YScale', 'log', 'XLim', planeXLimits, 'YLim', planeYLimits, 'FontSize', 12, ...
	'Layer', 'top', 'XTick', [0.1 0.2 0.3 0.5 1 2 3], 'YTick', [1 2 3 5 10 20 30 50 100]);
set(planeAxes, 'XTickLabel', compose('%g', get(planeAxes, 'XTick')), 'YTickLabel', compose('%g', get(planeAxes, 'YTick')));
xlabel(planeAxes, 'Peak |lateral error| at CG [m]', 'FontSize', 14);
ylabel(planeAxes, 'Peak |steering rate| [deg/s]', 'FontSize', 14);
errorZone = patch(planeAxes, [maxErrorLimit planeXLimits(2) planeXLimits(2) maxErrorLimit], planeYLimits([1 1 2 2]), ...
	errorColor, 'FaceAlpha', zoneAlpha, 'EdgeColor', 'none', 'Visible', 'off', ...
	'DisplayName', sprintf('fails: error over %g m', maxErrorLimit));
rateZone = patch(planeAxes, planeXLimits([1 2 2 1]), [maxRateLimit maxRateLimit planeYLimits(2) planeYLimits(2)], ...
	rateColor, 'FaceAlpha', zoneAlpha, 'EdgeColor', 'none', 'Visible', 'off', ...
	'DisplayName', sprintf('fails: rate over %g deg/s', maxRateLimit));
boxPatch = patch(planeAxes, NaN, NaN, frontColor, 'FaceAlpha', 0.2, 'EdgeColor', frontColor, 'LineStyle', '--', ...
	'Visible', 'off', 'DisplayName', 'its point-origin box: nothing better inside');
traceHandles = gobjects(1, numel(lookAheadTimes));
for ith_time = 1:numel(lookAheadTimes)
	traceHandles(ith_time) = plot(planeAxes, NaN, NaN, '-', 'Color', traceColors(ith_time,:), 'LineWidth', 3, ...
		'DisplayName', sprintf('look-ahead %.2f s (%.1f m)', lookAheadTimes(ith_time), speed*lookAheadTimes(ith_time)));
end
dotHandle = plot(planeAxes, NaN, NaN, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5, 'DisplayName', 'one run (one setting)');
frontHandle = plot(planeAxes, NaN, NaN, '-', 'Color', frontColor, 'LineWidth', 3, 'Visible', 'off', ...
	'DisplayName', 'Pareto front (best so far)');
pickHandle = plot(planeAxes, NaN, NaN, 'o', 'Color', frontColor, 'LineWidth', 2.5, 'MarkerSize', 16, 'Visible', 'off', ...
	'DisplayName', 'a Pareto optimal point');
% The legend lists what is showing, in the order the story brings it in
legendOrder = [errorZone, rateZone, dotHandle, traceHandles, pickHandle, boxPatch, frontHandle];

%% Step 1: introduction, while the search runs
fcn_INTERNAL_showLegend(planeAxes, legendOrder);
introTitle = [goalText 'the previous demo simulations are used here to tune look-ahead distance and gain to use.'];
fcn_INTERNAL_narrate(planeAxes, introTitle, introSubtitle, 0);

% The search: every setting, in order (look-ahead time by time, gain rising)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;
referencePath = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=laneChangeLength, FigNum=-1);
referencePath = [referencePath; referencePath(end,:) + 120*[1 0]];   % straight road after it
[gainGrid, timeGrid] = meshgrid(proportionalGains, lookAheadTimes);
searchTimes = reshape(timeGrid', [], 1);   % time by time, gain rising within each
searchGains = reshape(gainGrid', [], 1);
numSettings = numel(searchTimes);
peakErrors = nan(numSettings, 1);
peakRates = nan(numSettings, 1);
flagFinished = false(numSettings, 1);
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
	fcn_INTERNAL_narrate(planeAxes, introTitle, sprintf('%s (simulating setting %d of %d)', introSubtitle, ...
		ith_setting, numSettings), 0);
end
searchSeconds = toc(searchTimer);
fcn_INTERNAL_narrate(planeAxes, introTitle, introSubtitle, demoPauseSeconds);
% Only runs that finished (no spin-out) are drawn
shownSettings = find(flagFinished);

%% Step 2: what are our constraints?
set([errorZone rateZone], 'Visible', 'on');
fcn_INTERNAL_showLegend(planeAxes, legendOrder);
fcn_INTERNAL_narrate(planeAxes, [goalText 'limits seek to avoid lane departure (1m of error) and steering actuator ' ...
	'damage (30 deg/sec)'], setupText, demoPauseSeconds);

%% Step 3: what does each trace mean? (one look-ahead time)
fcn_INTERNAL_drawRuns(shownSettings(searchTimes(shownSettings) == lookAheadTimes(1)), peakErrors, peakRates, ...
	searchTimes, lookAheadTimes, traceHandles, dotHandle);
fcn_INTERNAL_showLegend(planeAxes, legendOrder);
fcn_INTERNAL_narrate(planeAxes, [goalText 'each look-ahead distance is simulated at different gains, each sim ' ...
	'result produces a point'], setupText, demoPauseSeconds);

%% Step 4: what is the trend? (all look-ahead times)
fcn_INTERNAL_drawRuns(shownSettings, peakErrors, peakRates, searchTimes, lookAheadTimes, traceHandles, dotHandle);
fcn_INTERNAL_showLegend(planeAxes, legendOrder);
fcn_INTERNAL_narrate(planeAxes, [goalText 'after plotting all traces, one can see that look-ahead distance sets ' ...
	'achievable minimum error'], setupText, demoPauseSeconds);

%% Step 5: what is a best setting? (one front point and its box)
[frontErrors, frontRates] = fcn_INTERNAL_paretoFront(peakErrors(shownSettings), peakRates(shownSettings));
passingFront = find(frontErrors <= maxErrorLimit & frontRates <= maxRateLimit);
% The front point nearest the middle (in log units) of the part that passes
frontLog = log10([frontErrors(passingFront)' frontRates(passingFront)']);
[~, nearestToMiddle] = min(sum((frontLog - mean(frontLog, 1)).^2, 2));
pickError = frontErrors(passingFront(nearestToMiddle));
pickRate = frontRates(passingFront(nearestToMiddle));
set(pickHandle, 'XData', pickError, 'YData', pickRate, 'Visible', 'on');
set(boxPatch, 'XData', [planeXLimits(1) pickError pickError planeXLimits(1)], ...
	'YData', [planeYLimits(1) planeYLimits(1) pickRate pickRate], 'Visible', 'on');
fcn_INTERNAL_showLegend(planeAxes, legendOrder);
fcn_INTERNAL_narrate(planeAxes, [goalText 'any point that has no better results within their point-origin box are ' ...
	'the Pareto optimal, e.g. the best'], setupText, demoPauseSeconds);

%% Step 6: what is the Pareto front? (the runs redrawn quickly, the front growing)
set([pickHandle boxPatch], 'Visible', 'off');
set(frontHandle, 'Visible', 'on');
fcn_INTERNAL_narrate(planeAxes, [goalText 'the Pareto optimal points draw the Pareto front, the set of all best points'], ...
	setupText, 0);
for ith_shown = 1:numel(shownSettings)
	soFar = shownSettings(1:ith_shown);
	fcn_INTERNAL_drawRuns(soFar, peakErrors, peakRates, searchTimes, lookAheadTimes, traceHandles, dotHandle);
	[frontErrors, frontRates] = fcn_INTERNAL_paretoFront(peakErrors(soFar), peakRates(soFar));
	set(frontHandle, 'XData', [frontErrors(1), reshape([frontErrors; [frontErrors(2:end), planeXLimits(2)]], 1, [])], ...
		'YData', [planeYLimits(2), reshape([frontRates; frontRates], 1, [])]);
	fcn_INTERNAL_showLegend(planeAxes, legendOrder);
	drawnow;
	if demoPauseSeconds > 0
		pause(0.05);
	end
end
fcn_INTERNAL_narrate(planeAxes, [goalText 'the Pareto optimal points draw the Pareto front, the set of all best points'], ...
	setupText, demoPauseSeconds);

%% Step 7: conclusions
fcn_INTERNAL_narrate(planeAxes, [goalText 'the results show that certain settings give the best trade-offs but exact ' ...
	'setting to use depends on preference'], setupText, 0);
numPassing = sum(flagFinished & peakErrors <= maxErrorLimit & peakRates <= maxRateLimit);
fprintf(1, ['%d settings searched in %.0f s; %d finished, %d pass both limits; the Pareto front has %d points, ' ...
	'%d of them passing.\n'], numSettings, searchSeconds, numel(shownSettings), numPassing, numel(frontErrors), ...
	numel(passingFront));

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

%% fcn_INTERNAL_drawRuns
function fcn_INTERNAL_drawRuns(shown, peakErrors, peakRates, searchTimes, lookAheadTimes, traceHandles, dotHandle)
% Fills each look-ahead trace (gain rising along it) and the dots with
% the settings listed in shown
for ith_time = 1:numel(lookAheadTimes)
	these = shown(searchTimes(shown) == lookAheadTimes(ith_time));
	if isempty(these)
		set(traceHandles(ith_time), 'XData', NaN, 'YData', NaN);
	else
		set(traceHandles(ith_time), 'XData', peakErrors(these), 'YData', peakRates(these));
	end
end
set(dotHandle, 'XData', peakErrors(shown), 'YData', peakRates(shown));
end % Ends fcn_INTERNAL_drawRuns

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

%% fcn_INTERNAL_showLegend
function fcn_INTERNAL_showLegend(planeAxes, legendOrder)
% The legend lists only what is showing, in story order, always in the
% top-right corner (D081)
showing = arrayfun(@(item) strcmp(item.Visible, 'on') && any(~isnan(item.XData(:))), legendOrder);
if any(showing)
	legend(planeAxes, legendOrder(showing), 'Location', 'northeast', 'FontSize', 12, 'AutoUpdate', 'off');
else
	legend(planeAxes, 'off');
end
end % Ends fcn_INTERNAL_showLegend

%% fcn_INTERNAL_narrate
function fcn_INTERNAL_narrate(planeAxes, assertionText, subtitleText, pauseSeconds)
% The step's assertion as the title (wrapped to lines), the setup below
% it; then a pause
[titleHandle, subtitleHandle] = title(planeAxes, fcn_INTERNAL_wrap(assertionText, 95), subtitleText, ...
	'Interpreter', 'none');
set(titleHandle, 'FontSize', 18);
set(subtitleHandle, 'FontSize', 13);
drawnow;
if pauseSeconds > 0
	fprintf(1, '%s\n', assertionText);
	pause(pauseSeconds);
end
end % Ends fcn_INTERNAL_narrate

%% fcn_INTERNAL_wrap
function lines = fcn_INTERNAL_wrap(text, maxCharacters)
% Splits text into lines of at most maxCharacters, at spaces
words = strsplit(text, ' ');
lines = words(1);
for ith_word = 2:numel(words)
	candidate = [lines{end} ' ' words{ith_word}];
	if numel(candidate) <= maxCharacters
		lines{end} = candidate;
	else
		lines{end+1} = words{ith_word}; %#ok<AGROW>
	end
end
end % Ends fcn_INTERNAL_wrap
