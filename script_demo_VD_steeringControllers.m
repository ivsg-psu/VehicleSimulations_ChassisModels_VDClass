% script_demo_VD_steeringControllers.m
% How to tune a steering controller, and how to choose between
% controllers, with the VDClass tools. The steps follow the top-level
% signal flow in the README ("How a simulation works"):
%
%   1. Maneuvers   the reference paths and speeds the vehicle must follow
%   2. Driver      the steering controllers, and the knobs each one has
%   3. Chassis     the st2dof vehicle driven by an untuned controller
%   4. Assessment  is that run good enough? Tracking error AND steering
%   5. Tuning      a grid search over each controller's knobs (the dashed
%                  "tuning" arrow from Assessment back to the Driver)
%   6. Selection   the tuned controllers side by side: which one to use?
%   6b.            the same search without steering limits: why the
%                  limits decide the answer
%   7. Make it yours
%
% Everything is told on ONE figure that fills in as the demo goes, and
% ends on the tuned controllers against the untuned one (L010).
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.
%
% Step 5 takes several minutes when it really searches, so by default it
% LOADS saved search results from Data/steeringControllerTuning_st2dof.mat.
% Set flag_recomputeTuning = true (step 5, EDIT HERE, or before running
% this script) to search again (about 4 minutes). The saved results are
% used only if they were made with exactly the settings in this script;
% otherwise it warns, says which settings differ, and searches again.

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringControllers
%   % * First write (W019, D014): P, PD, PID and state feedback on the
%   %   standard lane change, one closed-loop call each.
%   % * Steps 6 and 7 (W029): grade a setting on several maneuvers with
%   %   fcn_VD_evaluateSteeringController, and search gains with
%   %   fcn_VD_tuneSteeringController. Maneuvers kept under 0.7 g (D023).
%   % * stateTrajectory renamed stateHistory (README C8, D018, W027).
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringControllers
%   % * Rewritten as the steering-controller tuning and selection demo
%   %   (W033, D031, D036): steps follow the README's signal-flow diagram;
%   %   assessment includes steering angle and rate limits; every
%   %   controller type is tuned on at most two knobs; a selection table
%   %   and plot compare the tuned controllers.
%   % * Tuning results are loaded from
%   %   Data/steeringControllerTuning_st2dof.mat, made by this same script
%   %   (flag_recomputeTuning, flag_saveTuning), and searched again when
%   %   the script's settings no longer match the saved ones.
%   % * The corner scenario is 'intersectionCornerEased' (D037).
%   % * Step 6 explains why every tuned controller ends as plain P; new
%   %   step 6b shows the search without steering tests (D038). The data
%   %   file now also holds tuningResultsNoLimits.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringControllers
%   % * flag_recomputeTuning and flag_saveTuning can be set before the
%   %   script runs (the demo menu's "compute" option), and are cleared
%   %   after use (W033 round 2).
%   % * A stale saved file now warns and names the settings that differ
%   %   (it had been searching again quietly, for minutes, since a vehicle
%   %   field changed); the saved file was made again with today's vehicle.
%   % * The menu entry for this demo is in place (TO-DO done).
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringControllers
%   % * One story figure instead of three (W050, L010): a story strip on
%   %   top, the maneuvers, the untuned run, then the tuned controllers
%   %   against the untuned one on the hardest scenario. Same settings
%   %   (the saved tuning file still matches), calculations and printed
%   %   tables as before.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_steeringControllers
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% Settings (EDIT HERE)
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The one figure: a story strip, two small panels, then the money plot
figControllers = figure(1); clf(figControllers);
set(figControllers, 'Name', 'Steering controllers', 'NumberTitle', 'off');
tilesControllers = tiledlayout(figControllers, 13, 4, 'TileSpacing', 'compact');
storyAxes = nexttile(tilesControllers, [3 4]);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 8, 'Interpreter', 'none');
pathAxes = nexttile(tilesControllers, [3 2]);
untunedAxes = nexttile(tilesControllers, [3 2]);
errorAxes = nexttile(tilesControllers, [4 4]);
steeringAxes = nexttile(tilesControllers, [3 4]);
for thisAxes = [pathAxes untunedAxes errorAxes steeringAxes]
	hold(thisAxes, 'on'); grid(thisAxes, 'on');
end

%% 1. Maneuvers: where the vehicle must go, and how fast
% Each scenario is a standard reference path driven at a constant speed,
% kept under 0.7 g of sideways acceleration so a real car could drive it
% (D023). The same scenarios are used for grading (step 4) and tuning
% (step 5). Signal: reference paths -> Driver.
% EDIT HERE: the scenarios (path names: fcn_VD_fillStandardReferencePath)
structScenarios = struct('PathName', {'laneChange', 'laneChange', 'intersectionCornerEased'}, 'Speed', {20, 30, 6});

axis(pathAxes, 'equal');
uniquePathNames = unique({structScenarios.PathName}, 'stable');
for ith_path = 1:numel(uniquePathNames)
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(uniquePathNames{ith_path}, FigNum=-1);
	speedsOnThisPath = [structScenarios(strcmp({structScenarios.PathName}, uniquePathNames{ith_path})).Speed];
	plot(pathAxes, referencePath(:,1), referencePath(:,2), 'LineWidth', 1.5, 'DisplayName', ...
		sprintf('%s at %s m/s', uniquePathNames{ith_path}, strjoin(string(speedsOnThisPath), ' and ')));
end
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]');
title(pathAxes, '1. The maneuvers (reference paths)');
legend(pathAxes, 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 7);
scenarioTexts = arrayfun(@(scenario) sprintf('%s at %g m/s', scenario.PathName, scenario.Speed), structScenarios, ...
	'UniformOutput', false);
storyLines = {sprintf('1. Maneuvers: %s.', strjoin(scenarioTexts, '; '))};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. Driver: which controllers are there, and what knobs does each have?
allControllers = fcn_VD_controllerDriverPath('list');
fprintf(1, '\nStep 2: the steering controllers\n');
for ith_controller = 1:numel(allControllers)
	controllerInfo = fcn_VD_controllerDriverPath(allControllers{ith_controller});
	fprintf(1, '   %-14s %d state(s); parameters: %s\n', controllerInfo.Type, controllerInfo.NumStates, ...
		strjoin(controllerInfo.ParameterNames, ', '));
end
storyLines{end+1} = sprintf('2. Drivers: %d steering controllers, from fcn_VD_controllerDriverPath(''list'').', ...
	numel(allControllers));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 3. Chassis: drive the st2dof vehicle with an untuned controller
% The vehicle is the standard Prius. The controller is look-ahead P with
% a guessed gain: it runs, but is it any good?
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
maxSteering = 30*pi/180;              % rad, the steering wheel's travel limit at the road wheels
untunedType = 'lookAheadP';
untunedParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.05, 'MaxSteeringAngle', maxSteering);

%% 4. Assessment: is it good enough?
% A setting passes when, on every scenario:
%   - it stays within 1 m of the path and settles to within 1 cm by the
%     end of the run (each path gets 5 s of straight road after it), and
%   - its steering stays within what a driver or actuator can do: at most
%     30 deg of road-wheel angle and 30 deg/s of steering rate.
% Without the steering tests, the largest gain tried nearly always "wins"
% a search, because the model has no steering lag (W019).
% EDIT HERE: the steering limits used in grading
steeringTests = struct( ...
	'AssessmentStartTime', {-inf, -inf}, ...
	'AssessmentEndTime',   {inf, inf}, ...
	'AssessmentThreshold', {30*pi/180, 30*pi/180}, ...
	'AssessmentSignal',    {'steeringAngle', 'steeringRate'});

[flagPassUntuned, worstErrorUntuned, untunedResults] = fcn_VD_controllerDriverPathEvaluate(untunedType, untunedParameters, ...
	vehicleParameters, structScenarios, AdditionalTests=steeringTests, FigNum=-1);
fprintf(1, '\nSteps 3-4: untuned %s (look-ahead %g m, Kp %g): %s, worst-case error %.3f m\n', untunedType, ...
	untunedParameters.LookAheadDistance, untunedParameters.ProportionalGain, fcn_INTERNAL_passText(flagPassUntuned), worstErrorUntuned);
for ith_scenario = 1:numel(untunedResults)
	fprintf(1, '   %-20s %4.1f m/s: %s, worst %.3f m\n', untunedResults(ith_scenario).PathName, ...
		untunedResults(ith_scenario).Speed, fcn_INTERNAL_passText(untunedResults(ith_scenario).FlagPass), ...
		untunedResults(ith_scenario).MaxAbsLateralError);
	plot(untunedAxes, untunedResults(ith_scenario).Stations, untunedResults(ith_scenario).LateralErrors, 'LineWidth', 1.5, ...
		'DisplayName', sprintf('%s', scenarioTexts{ith_scenario}));
end
yline(untunedAxes, [-1 1], 'r--', 'HandleVisibility', 'off');
errorLimits = 1.2*max(1, worstErrorUntuned)*[-1 1];   % room to see the limit and the worst error
ylim(untunedAxes, errorLimits);
xlabel(untunedAxes, 'Station along the path [m]'); ylabel(untunedAxes, 'Lateral error [m]');
title(untunedAxes, sprintf('3-4. Untuned %s: %s (red: 1 m limit)', untunedType, fcn_INTERNAL_passText(flagPassUntuned)), ...
	'Interpreter', 'none');
legend(untunedAxes, 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 7);
failedScenarios = find(~[untunedResults.FlagPass]);
storyLines{end+1} = sprintf('3-4. Untuned %s on st2dof (look-ahead %g m, gain %g): %s, worst %.2f m%s.', ...
	untunedType, untunedParameters.LookAheadDistance, untunedParameters.ProportionalGain, ...
	fcn_INTERNAL_passText(flagPassUntuned), worstErrorUntuned, ...
	fcn_INTERNAL_failedText(scenarioTexts(failedScenarios)));
fcn_INTERNAL_tellStory(storyText, storyLines, 0);
% The 1 m and 1 cm are fcn_VD_controllerDriverPathEvaluate's defaults; the
% steering limits come from steeringTests above
storyLines{end+1} = sprintf('   Graded: within 1 m, settled to 1 cm, steering at most %g deg and %g deg/s.', ...
	steeringTests(1).AssessmentThreshold*180/pi, ...
	steeringTests(2).AssessmentThreshold*180/pi);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 5. Tuning: search each controller's knobs
% Each controller type gets at most two knobs, each tried on a short list
% of values; every combination is graded as in step 4, and the passing one
% with the smallest worst-case error is kept (fcn_VD_controllerDriverPathTune).
% A look-ahead given as a TIME (s) becomes a distance of speed x time.
% The corner is the EASED one (D037): on the plain corner the bend starts
% all at once, and every controller that tracks well has to turn the
% wheel faster than 30 deg/s there, so it fails the steering-rate test.
% Only P searches its look-ahead; the others keep 0.25 s so that each
% searches two knobs. PID follows the usual tuning order: it keeps the
% P gain found for lookAheadP (Kp 1) and searches only Ki and Kd.
%
% EDIT HERE: what to tune. Each row: controller type, fixed parameters,
% knob names, values tried for each knob. To widen a search, add values;
% the time grows with the number of combinations.
tuningPlan = { ...
	'lookAheadP',    struct('LookAheadTime', 0.25, 'ProportionalGain', 1, 'MaxSteeringAngle', maxSteering), ...
	                 {'LookAheadTime', 'ProportionalGain'}, {[0.25 0.5 1 2], logspace(-1, 1, 9)}; ...
	'lookAheadPD',   struct('LookAheadTime', 0.25, 'ProportionalGain', 1, 'DerivativeGain', 0.1, 'MaxSteeringAngle', maxSteering), ...
	                 {'ProportionalGain', 'DerivativeGain'}, {logspace(-1, 1, 9), [0 0.03 0.1 0.3 1]}; ...
	'lookAheadPID',  struct('LookAheadTime', 0.25, 'ProportionalGain', 1, 'IntegralGain', 0, 'DerivativeGain', 0, 'MaxSteeringAngle', maxSteering), ...
	                 {'IntegralGain', 'DerivativeGain'}, {[0 0.03 0.1 0.3 1], [0 0.01 0.03 0.1 0.3 1]}; ...
	'stateFeedback', struct('LookAheadTime', 0.25, 'ProportionalGain', 1, 'HeadingGain', 0.1, 'MaxSteeringAngle', maxSteering), ...
	                 {'ProportionalGain', 'HeadingGain'}, {logspace(-1, 1, 9), [0.01 0.03 0.1 0.3 1 3]}};
% EDIT HERE: true = search again even if saved results match; true = also
% overwrite the saved file (for the repo owner, after changing the plan).
% Either can also be set BEFORE running this script, as the demo menu
% does (flag_recomputeTuning = true; script_demo_VD_steeringControllers);
% the setting is used once and then cleared.
if ~exist('flag_recomputeTuning', 'var')
	flag_recomputeTuning = false;
end
if ~exist('flag_saveTuning', 'var')
	flag_saveTuning = false;
end
flag_recomputeThisRun = flag_recomputeTuning;
flag_saveThisRun = flag_saveTuning;
clear flag_recomputeTuning flag_saveTuning

% Everything the saved results depend on; they are used only if this matches
tuningSettings = struct('Scenarios', structScenarios, 'VehicleParameters', vehicleParameters, ...
	'SteeringTests', steeringTests, 'TuningPlan', {tuningPlan});
repoRoot = fileparts(which('script_demo_VD'));
tuningFile = fullfile(repoRoot, 'Data', 'steeringControllerTuning_st2dof.mat');

flag_haveSaved = false;
if ~flag_recomputeThisRun && isfile(tuningFile)
	savedTuning = load(tuningFile);
	if isfield(savedTuning, 'tuningResultsNoLimits') && isequaln(savedTuning.tuningSettings, tuningSettings)
		tuningResults = savedTuning.tuningResults;
		tuningResultsNoLimits = savedTuning.tuningResultsNoLimits;
		flag_haveSaved = true;
		fprintf(1, '\nStep 5: loaded saved tuning results (%s)\n', tuningFile);
	else
		% Say which settings differ: a quiet search takes minutes (W033,
		% 2026-12-05: a changed vehicle field made every run search again)
		settingNames = fieldnames(tuningSettings);
		differentNames = settingNames(~cellfun(@(name) isfield(savedTuning.tuningSettings, name) && ...
			isequaln(savedTuning.tuningSettings.(name), tuningSettings.(name)), settingNames));
		warning('script_demo_VD_steeringControllers:savedTuningStale', ...
			['The saved tuning results were made with other settings (%s); searching again, which takes ' ...
			'several minutes. To refresh the saved file: flag_recomputeTuning = true; flag_saveTuning = true; ' ...
			'then run this script.'], strjoin(differentNames, ', '));
	end
end
if ~flag_haveSaved
	numCombinations = sum(cellfun(@(values) prod(cellfun(@numel, values)), tuningPlan(:,4)));
	fprintf(1, '\nStep 5: searching %d gain combinations over %d scenarios, twice (with and without\n', ...
		numCombinations, numel(structScenarios));
	fprintf(1, '   the steering tests; the second search is for step 6b). This takes several minutes.\n');
	searchTimer = tic;
	tuningResults = struct('ControllerType', {}, 'BestParameters', {}, 'BestWorstError', {}, 'Search', {});
	tuningResultsNoLimits = tuningResults;
	for ith_type = 1:size(tuningPlan, 1)
		% With the steering tests (the real search)
		[bestParameters, bestWorstError, structSearch] = fcn_VD_controllerDriverPathTune(tuningPlan{ith_type,1}, ...
			tuningPlan{ith_type,2}, tuningPlan{ith_type,3}, tuningPlan{ith_type,4}, vehicleParameters, structScenarios, ...
			AdditionalTests=steeringTests, FigNum=-1);
		tuningResults(ith_type) = struct('ControllerType', tuningPlan{ith_type,1}, 'BestParameters', bestParameters, ...
			'BestWorstError', bestWorstError, 'Search', structSearch);
		% Without them (tracking error and settling only), for step 6b
		[bestParameters, bestWorstError, structSearch] = fcn_VD_controllerDriverPathTune(tuningPlan{ith_type,1}, ...
			tuningPlan{ith_type,2}, tuningPlan{ith_type,3}, tuningPlan{ith_type,4}, vehicleParameters, structScenarios, ...
			FigNum=-1);
		tuningResultsNoLimits(ith_type) = struct('ControllerType', tuningPlan{ith_type,1}, 'BestParameters', bestParameters, ...
			'BestWorstError', bestWorstError, 'Search', structSearch);
		fprintf(1, '   %-14s done (%.0f s so far)\n', tuningPlan{ith_type,1}, toc(searchTimer));
	end
	if flag_saveThisRun
		save(tuningFile, 'tuningSettings', 'tuningResults', 'tuningResultsNoLimits');
		fprintf(1, '   Saved to %s\n', tuningFile);
	end
end
numCombinationsPlan = sum(cellfun(@(values) prod(cellfun(@numel, values)), tuningPlan(:,4)));
if flag_haveSaved
	searchText = 'Loaded from Data/steeringControllerTuning_st2dof.mat (flag_recomputeTuning = true searches again)';
else
	searchText = 'Searched just now';
end
storyLines{end+1} = sprintf('5. Tuning (fcn_VD_controllerDriverPathTune): %d knob settings over %d controllers, graded as in step 4.', ...
	numCombinationsPlan, size(tuningPlan, 1));
fcn_INTERNAL_tellStory(storyText, storyLines, 0);
storyLines{end+1} = sprintf('   %s.', searchText);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 6. Selection: the tuned controllers side by side
% Each tuned setting is run once more to collect its steering. The best
% controller here is the one with the smallest worst-case error that
% passes every test; a close second with gentler steering may be the
% better choice on a real car.
%
% What to expect: every controller's best setting is plain look-ahead P
% (the extra terms come out zero, or nearly). Why is still being worked
% out (W033, 2026-12-04): see step 6b.
fprintf(1, '\nStep 6: tuned controllers (worst case over all scenarios)\n');
fprintf(1, '   %-14s %-6s %10s %10s %12s   %s\n', 'controller', 'pass', 'error [m]', 'steer [deg]', 'rate [deg/s]', 'tuned knobs');
tunedRuns = cell(numel(tuningResults), 1);
flagPassTunedAll = false(1, numel(tuningResults));
for ith_type = 1:numel(tuningResults)
	thisType = tuningResults(ith_type).ControllerType;
	thisBest = tuningResults(ith_type).BestParameters;
	if isempty(thisBest)
		fprintf(1, '   %-14s none of the settings tried passed\n', thisType);
		continue
	end
	[flagPassTuned, worstErrorTuned, tunedRuns{ith_type}] = fcn_VD_controllerDriverPathEvaluate(thisType, thisBest, ...
		vehicleParameters, structScenarios, AdditionalTests=steeringTests, FigNum=-1);
	flagPassTunedAll(ith_type) = flagPassTuned;
	[peakSteering, peakRate] = fcn_INTERNAL_peakSteering(tunedRuns{ith_type});
	knobNames = tuningResults(ith_type).Search.GainNames;
	knobText = strjoin(cellfun(@(name) sprintf('%s %.3g', name, thisBest.(name)), knobNames, 'UniformOutput', false), ', ');
	fprintf(1, '   %-14s %-6s %10.3f %10.1f %12.1f   %s\n', thisType, fcn_INTERNAL_passText(flagPassTuned), ...
		worstErrorTuned, peakSteering*180/pi, peakRate*180/pi, knobText);
end

% The best one
bestErrors = [tuningResults.BestWorstError];
bestErrors(isnan(bestErrors)) = inf;
[~, bestTypeIndex] = min(bestErrors);
if ~isinf(bestErrors(bestTypeIndex))
	fprintf(1, '   Smallest worst-case error: %s (%.3f m)\n', tuningResults(bestTypeIndex).ControllerType, bestErrors(bestTypeIndex));
end

% Plot every tuned controller on the scenario the UNTUNED controller did
% worst on, where tuning shows most
[~, hardestScenario] = max([untunedResults.MaxAbsLateralError]);
% The untuned run on the same scenario, for comparison
untunedHere = untunedResults(hardestScenario);
plot(errorAxes, untunedHere.Stations, untunedHere.LateralErrors, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
	'DisplayName', sprintf('untuned %s (worst %.3f m)', untunedType, untunedHere.MaxAbsLateralError));
plot(steeringAxes, untunedHere.Time, untunedHere.SteeringAngle*180/pi, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
	'DisplayName', sprintf('untuned %s', untunedType));
for ith_type = 1:numel(tunedRuns)
	if isempty(tunedRuns{ith_type})
		continue
	end
	thisRun = tunedRuns{ith_type}(hardestScenario);
	plot(errorAxes, thisRun.Stations, thisRun.LateralErrors, 'LineWidth', 1.5, 'DisplayName', ...
		sprintf('%s (worst %.3f m)', tuningResults(ith_type).ControllerType, thisRun.MaxAbsLateralError));
	plot(steeringAxes, thisRun.Time, thisRun.SteeringAngle*180/pi, 'LineWidth', 1.5, 'DisplayName', tuningResults(ith_type).ControllerType);
end
xlabel(errorAxes, 'Station along the path [m]'); ylabel(errorAxes, 'Lateral error [m] (+ = left)');
ylim(errorAxes, errorLimits);
title(errorAxes, sprintf('6. Tuned against untuned, where the untuned one did worst: %s', ...
	scenarioTexts{hardestScenario}), 'Interpreter', 'none');
legend(errorAxes, 'Location', 'eastoutside', 'Interpreter', 'none', 'FontSize', 8);
xlabel(steeringAxes, 'Time [s]'); ylabel(steeringAxes, 'Road-wheel steering [deg]');
legend(steeringAxes, 'Location', 'eastoutside', 'Interpreter', 'none', 'FontSize', 8);
tunedWorst = [tuningResults.BestWorstError];
storyLines{end+1} = sprintf('6. Tuned: %d of %d controllers pass; worst-case errors %.3f to %.3f m (untuned: %.2f m). Below: %s.', ...
	sum(flagPassTunedAll), numel(flagPassTunedAll), min(tunedWorst), max(tunedWorst), worstErrorUntuned, ...
	scenarioTexts{hardestScenario});
fcn_INTERNAL_tellStory(storyText, storyLines, 0);

%% 6b. The same search WITHOUT the steering tests: why limits matter
% Graded on tracking error and settling only. Each best setting is run
% once more and checked against the steering limits of step 4.
% DRAFT (W033, 2026-12-04): on the current scenarios and grids this gives
% the same answer as step 6, so it does not yet show what it was meant to
% show (that the steering limits decide the answer, D038).
fprintf(1, '\nStep 6b: the same search without the steering tests\n');
fprintf(1, '   %-14s %10s %10s %12s %-15s   %s\n', 'controller', 'error [m]', 'steer [deg]', 'rate [deg/s]', 'steering tests', 'knobs');
for ith_type = 1:numel(tuningResultsNoLimits)
	thisType = tuningResultsNoLimits(ith_type).ControllerType;
	thisBest = tuningResultsNoLimits(ith_type).BestParameters;
	if isempty(thisBest)
		fprintf(1, '   %-14s none of the settings tried passed\n', thisType);
		continue
	end
	[flagPassWithLimits, worstErrorNoLimits, runsNoLimits] = fcn_VD_controllerDriverPathEvaluate(thisType, thisBest, ...
		vehicleParameters, structScenarios, AdditionalTests=steeringTests, FigNum=-1);
	[peakSteering, peakRate] = fcn_INTERNAL_peakSteering(runsNoLimits);
	knobNames = tuningResultsNoLimits(ith_type).Search.GainNames;
	knobText = strjoin(cellfun(@(name) sprintf('%s %.3g', name, thisBest.(name)), knobNames, 'UniformOutput', false), ', ');
	fprintf(1, '   %-14s %10.3f %10.1f %12.1f %-15s   %s\n', thisType, worstErrorNoLimits, peakSteering*180/pi, ...
		peakRate*180/pi, fcn_INTERNAL_passText(flagPassWithLimits), knobText);
end
% How many controllers got the same best setting with and without the
% steering tests (today all of them: the step's DRAFT note above)
numberSame = sum(arrayfun(@(ith) isequaln(tuningResults(ith).BestParameters, tuningResultsNoLimits(ith).BestParameters), ...
	1:numel(tuningResults)));
storyLines{end+1} = sprintf('   Without the steering tests, the search picks the same setting for %d of %d (step 6b, a draft).', ...
	numberSame, numel(tuningResults));
fcn_INTERNAL_tellStory(storyText, storyLines, 0);

%% 7. Make it yours
% - Another vehicle: replace vehicleParameters in step 3 (for example with
%   fcn_VD_getStudentVehicle). The saved results no longer match, so step 5
%   searches again.
% - Other maneuvers or speeds: edit structScenarios in step 1.
% - Stricter or looser grading: edit steeringTests in step 4, or the
%   options of fcn_VD_controllerDriverPathEvaluate (MaxLateralError,
%   SettleTolerance, ...).
% - A wider search: add values in tuningPlan, step 5.
% - Your own controller: open fcn_VD_controllerDriverPath, add one row to its
%   EDIT HERE list (name, state names, initial states, parameter names) and
%   one "case" with its steering law; then add a row for it to tuningPlan.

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

%% fcn_INTERNAL_failedText
function textOut = fcn_INTERNAL_failedText(failedNames)
% ' (fails: a; b)' for the scenarios that failed, nothing if none did
if isempty(failedNames)
	textOut = '';
else
	textOut = sprintf(' (fails: %s)', strjoin(failedNames, '; '));
end
end % Ends fcn_INTERNAL_failedText

%% fcn_INTERNAL_passText
function textOut = fcn_INTERNAL_passText(flagPass)
% 'PASS' or 'FAIL'
if flagPass
	textOut = 'PASS';
else
	textOut = 'FAIL';
end
end % Ends fcn_INTERNAL_passText

%% fcn_INTERNAL_peakSteering
function [peakSteering, peakRate] = fcn_INTERNAL_peakSteering(structScenarioResults)
% The largest |steering angle| and |steering rate| over all scenarios, rad and rad/s
peakSteering = 0;
peakRate = 0;
for ith_scenario = 1:numel(structScenarioResults)
	steering = structScenarioResults(ith_scenario).SteeringAngle(:);
	time = structScenarioResults(ith_scenario).Time(:);
	numPoints = min(numel(steering), numel(time));
	steering = steering(1:numPoints);
	time = time(1:numPoints);
	peakSteering = max(peakSteering, max(abs(steering)));
	if numPoints > 1
		peakRate = max(peakRate, max(abs(diff(steering)./diff(time))));
	end
end
end % Ends fcn_INTERNAL_peakSteering
