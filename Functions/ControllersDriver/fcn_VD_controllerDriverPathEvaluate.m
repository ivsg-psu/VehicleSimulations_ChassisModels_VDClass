function [flagPass, worstError, structScenarioResults] = fcn_VD_controllerDriverPathEvaluate(controllerType, controllerParameters, vehicleParameters, structScenarios, options)
%% fcn_VD_controllerDriverPathEvaluate
% How good is one steering-controller setting? Drives the st2dof vehicle
% through each scenario (a standard reference path at a constant speed)
% under the controller, then grades every run with
% fcn_VD_driverAssessment. This is the check a student runs on their own
% gains, and the check a self-grading assignment runs on them.
%
% Each path gets SettleTime seconds of straight road after its end, so a
% setting that keeps oscillating after the maneuver is caught. With the
% default tests, a run passes when:
%   test 1: |lateral error| <= MaxLateralError (1 m) for the whole run
%           (the run also stops early once it is past this), and
%   test 2: |lateral error| <= SettleTolerance (1 cm) in the last
%           SettleWindow (1 s) of the run: it has settled.
% Other tests can be given with AssessmentTests (same structure as
% fcn_VD_driverAssessment; their times are seconds from the start of each
% run, and the same tests are used on every scenario).
%
% FORMAT:
%
%      [flagPass, worstError, structScenarioResults] = ...
%          fcn_VD_controllerDriverPathEvaluate(controllerType, ...
%          controllerParameters, vehicleParameters, structScenarios, ...
%          (DeltaT=..., SettleTime=..., SettleTolerance=..., SettleWindow=..., ...
%          MaxLateralError=..., AssessmentTests=..., SteeringSubsystem=..., ...
%          TireRelaxationLength=..., FigNum=...))
%
% INPUTS:
%
%      controllerType: the controller's name, as listed by
%      fcn_VD_controllerDriverPath('list'), e.g. 'lookAheadP'.
%
%      controllerParameters: the structure the controller needs (see
%      fcn_VD_controllerDriverPath). It may give LookAheadTime (s) instead
%      of LookAheadDistance (m); then the distance is Speed * LookAheadTime
%      in each scenario.
%
%      vehicleParameters: the VDClass vehicle structure (as from
%      fcn_VD_getStudentVehicle or fcn_VD_fillStandardTestCase).
%
%      structScenarios: Kx1 structure array, one scenario per element,
%      with fields
%          PathName  a path name for fcn_VD_fillStandardReferencePath,
%                    e.g. 'laneChange' or 'intersectionCorner'
%          Speed     the constant forward speed U, in m/s
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      DeltaT: time step, s. Default 0.01.
%      SettleTime: straight road added after each path, in s of driving.
%      Default 5.
%      SettleTolerance: test 2's limit, m. Default 0.01.
%      SettleWindow: test 2's window at the end of the run, s. Default 1.
%      MaxLateralError: test 1's limit, and where a run stops early, m.
%      Default 1.
%      AssessmentTests: tests to use instead of tests 1 and 2 (see above).
%      Default [] (tests 1 and 2).
%      AdditionalTests: tests to use as well as the others, for example a
%      steering-rate limit: struct('AssessmentStartTime', -inf,
%      'AssessmentEndTime', inf, 'AssessmentThreshold', deg2rad(30),
%      'AssessmentSignal', 'steeringRate'). Default [] (none).
%      MaxLateralAccelerationG: warn when a scenario's sharpest bend at its
%      speed (Speed^2 * largest path curvature) needs more than this many
%      g's. Default 0.7 (D023). Standard paths: the lane change allows up
%      to about 32.8 m/s, the intersection corner (7 m radius) about
%      6.9 m/s.
%      SteeringSubsystem: a steering actuator between the controller and
%      the tires, as in fcn_VD_st2dofClosedLoopControllerRK4. The steering
%      graded (and in SteeringAngle) is then the actuator's. Default []
%      (none).
%      TireRelaxationLength: "rollingRadius" or a length in m: the tires'
%      forces build up over that rolling distance, as in
%      fcn_VD_st2dofClosedLoopControllerRK4. Default [] (none).
%      FigNum: a figure with the lateral error of every scenario. -1 skips
%      input checks (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      flagPass: true if every test passed on every scenario.
%
%      worstError: the largest |lateral error| over all scenarios, in m
%      (the score: smaller is better).
%
%      structScenarioResults: Kx1 structure array with, for each scenario,
%      PathName, Speed, FlagPass, FlagFinished (false if the run stopped
%      early), MaxAbsLateralError, TestResults (from
%      fcn_VD_driverAssessment), Time, States ([V r X Y Phi]),
%      SteeringAngle, Stations, LateralErrors (r - y, + = vehicle right of
%      the path, README C2), ReferencePath.
%
% DEPENDENCIES:
%
%      fcn_VD_fillStandardReferencePath, fcn_VD_st2dofClosedLoopControllerRK4,
%      fcn_VD_pathTrackingError, fcn_VD_driverAssessment
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_controllerDriverPathEvaluate
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_evaluateSteeringController
%   % * First write (VDClass W029, D021): the run-and-grade step of
%   %   Claude's W019 gain sweep, made public for students and for
%   %   self-grading.
%   % * AdditionalTests: extra tests (e.g. steering rate) kept alongside
%   %   the default settling tests, whose window depends on each run's end.
%   % * Warns when a scenario needs more than 0.7 g (D023).
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathEvaluate
%   % * Renamed from fcn_VD_evaluateSteeringController and moved from Functions/Controllers to Functions/ControllersDriver (W064, D087, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathEvaluate
%   % * Reads X and Y by name, not by column number (W006)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathEvaluate
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathEvaluate
%   % * The lateral error plotted is r - y (README C2: + when the vehicle
%   %   is RIGHT of the path; W130)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathEvaluate
%   % * New option SteeringSubsystem: the driver is graded with a steering
%   %   actuator in the loop (SUB-Q001). Off by default.
%   % * New option TireRelaxationLength, the same (W149)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - st2dof only. Other models once their closed loops exist (W020, W022).
% - An "evaluation model" with steering limits by default (Someday W028).

arguments
	controllerType (1,:) char
	controllerParameters (1,1) struct
	vehicleParameters (1,1) struct
	structScenarios struct
	options.DeltaT (1,1) double = 0.01
	options.SettleTime (1,1) double = 5
	options.SettleTolerance (1,1) double = 0.01
	options.SettleWindow (1,1) double = 1
	options.MaxLateralError (1,1) double = 1
	options.AssessmentTests struct = struct([])
	options.AdditionalTests struct = struct([])
	options.MaxLateralAccelerationG (1,1) double = 0.7
	options.SteeringSubsystem = []
	options.TireRelaxationLength = []
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if ~flag_max_speed
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
else
	flag_check_inputs = 0;
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_check_inputs
	if isempty(structScenarios) || ~all(isfield(structScenarios, {'PathName', 'Speed'}))
		error('fcn_VD_controllerDriverPathEvaluate:badScenarios', 'structScenarios needs at least one element, with fields PathName and Speed.');
	end
	if any(~arrayfun(@(s) isnumeric(s.Speed) && isscalar(s.Speed) && s.Speed > 0, structScenarios))
		error('fcn_VD_controllerDriverPathEvaluate:badSpeed', 'Each scenario''s Speed must be a number > 0, in m/s.');
	end
	if ~isfield(controllerParameters, 'LookAheadDistance') && ~isfield(controllerParameters, 'LookAheadTime')
		error('fcn_VD_controllerDriverPathEvaluate:noLookAhead', 'controllerParameters needs LookAheadDistance (m) or LookAheadTime (s).');
	end
	if options.DeltaT <= 0 || options.SettleTime < 0 || options.SettleWindow <= 0 || options.MaxLateralError <= 0
		error('fcn_VD_controllerDriverPathEvaluate:badOption', 'DeltaT, SettleWindow and MaxLateralError must be > 0; SettleTime >= 0.');
	end
end

flag_do_plots = ~isempty(options.FigNum) && ~flag_max_speed;

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_max_speed
	subFigNum = -1;
else
	subFigNum = [];
end
deltaT = options.DeltaT;
numScenarios = numel(structScenarios);
structScenarioResults = struct('PathName', {}, 'Speed', {}, 'FlagPass', {}, 'FlagFinished', {}, 'MaxAbsLateralError', {}, ...
	'TestResults', {}, 'Time', {}, 'States', {}, 'SteeringAngle', {}, 'Stations', {}, 'LateralErrors', {}, 'ReferencePath', {});

for ith_scenario = 1:numScenarios
	pathName = char(structScenarios(ith_scenario).PathName);
	speed = structScenarios(ith_scenario).Speed;

	% The controller's settings for this speed
	thisParameters = controllerParameters;
	if isfield(thisParameters, 'LookAheadTime')
		thisParameters.LookAheadDistance = speed * thisParameters.LookAheadTime;
		thisParameters = rmfield(thisParameters, 'LookAheadTime');
	end

	% The path, with straight road after its end for settling
	referencePath = fcn_VD_fillStandardReferencePath(pathName, FigNum=-1);

	% Realistic? Keep the path's sharpest bend under MaxLateralAccelerationG
	% (Sean, 2026-12-03, D023: under 0.7 g, so real tires could do it; the
	% linear tire model would not complain)
	lateralAccelerationG = speed^2 * fcn_INTERNAL_maxCurvature(referencePath) / 9.81;
	if lateralAccelerationG > options.MaxLateralAccelerationG
		warning('fcn_VD_controllerDriverPathEvaluate:unrealisticScenario', ...
			'%s at %g m/s needs %.2f g of lateral acceleration (limit %.2f g): real tires could not do this. Lower the speed.', ...
			pathName, speed, lateralAccelerationG, options.MaxLateralAccelerationG);
	end
	referencePath = fcn_INTERNAL_addStraightEnd(referencePath, options.SettleTime*speed + 10);
	pathLength = sum(sqrt(sum(diff(referencePath).^2, 2)));

	% Stop before the end, so the look-ahead point stays on the path
	endMargin = max(12, thisParameters.LookAheadDistance + 2);
	endTime = floor((pathLength - endMargin)/speed/deltaT)*deltaT;

	% Drive it
	[states, ~, runTime, steeringAngle] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], deltaT, [0 endTime], ...
		controllerType, referencePath, thisParameters, vehicleParameters, speed, ...
		MaxLateralError=options.MaxLateralError, SteeringSubsystem=options.SteeringSubsystem, ...
		TireRelaxationLength=options.TireRelaxationLength, FigNum=subFigNum);
	flagFinished = abs(runTime(end) - endTime) < deltaT/2;
	vehicle = fcn_VD_statesToStruct(states, 'st2dof', FigNum=-1);   % the states by name
	[lateralErrors, stations, errorSummary] = fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath, FigNum=-1);

	% Grade it
	if isempty(options.AssessmentTests)
		assessmentTests = struct( ...
			'AssessmentStartTime', {-inf, endTime - options.SettleWindow}, ...
			'AssessmentEndTime', {inf, inf}, ...
			'AssessmentThreshold', {options.MaxLateralError, options.SettleTolerance}, ...
			'AssessmentSignal', {'lateralError', 'lateralError'})';
	else
		assessmentTests = fcn_INTERNAL_standardizeTests(options.AssessmentTests);
	end
	if ~isempty(options.AdditionalTests)
		assessmentTests = [assessmentTests(:); fcn_INTERNAL_standardizeTests(options.AdditionalTests)];
	end
	if flagFinished
		testResults = fcn_VD_driverAssessment(referencePath, [runTime vehicle.X vehicle.Y], assessmentTests, ...
			SteeringHistory=[runTime steeringAngle], FigNum=subFigNum);
		flagPassScenario = all([testResults.FlagPass]);
	else
		% Stopped early (past MaxLateralError): failed; the tests are not run,
		% since their windows may lie after the stop
		testResults = struct('FlagPass', {}, 'TimeOfFirstFail', {}, 'MaxAbsValue', {}, 'Signal', {});
		flagPassScenario = false;
	end

	structScenarioResults(ith_scenario,1) = struct('PathName', pathName, 'Speed', speed, 'FlagPass', flagPassScenario, ...
		'FlagFinished', flagFinished, 'MaxAbsLateralError', errorSummary.MaxAbs, 'TestResults', testResults, ...
		'Time', runTime, 'States', states, 'SteeringAngle', steeringAngle, 'Stations', stations, ...
		'LateralErrors', lateralErrors, 'ReferencePath', referencePath);
end

flagPass = all([structScenarioResults.FlagPass]);
worstError = max([structScenarioResults.MaxAbsLateralError]);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, numScenarios, 1);
	for ith_scenario = 1:numScenarios
		thisResult = structScenarioResults(ith_scenario);
		axesHandle = nexttile(tiles);
		hold(axesHandle, 'on');
		grid(axesHandle, 'on');
		plot(axesHandle, thisResult.Time, thisResult.LateralErrors, 'b-', 'LineWidth', 1.5);
		xlabel(axesHandle, 'Time [s]');
		ylabel(axesHandle, 'Lateral error r - y [m] (+ = right)');
		if thisResult.FlagPass
			resultText = 'PASS';
		elseif ~thisResult.FlagFinished
			resultText = sprintf('FAIL (past %.2g m, stopped)', options.MaxLateralError);
		else
			resultText = 'FAIL';
		end
		title(axesHandle, sprintf('%s at %g m/s: %s, largest |error| %.3f m', thisResult.PathName, thisResult.Speed, ...
			resultText, thisResult.MaxAbsLateralError), 'Interpreter', 'none');
	end
	title(tiles, sprintf('%s: worst case %.3f m', controllerType, worstError));
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function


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

%% fcn_INTERNAL_addStraightEnd
function referencePath = fcn_INTERNAL_addStraightEnd(referencePath, extraLength)
% Adds straight road after the path's end, along its last segment, one
% point per meter
lastDirection = referencePath(end,:) - referencePath(end-1,:);
lastDirection = lastDirection/norm(lastDirection);
extraStations = (1:ceil(extraLength))';
referencePath = [referencePath; referencePath(end,:) + extraStations*lastDirection];
end % Ends fcn_INTERNAL_addStraightEnd

%% fcn_INTERNAL_maxCurvature
function kappaMax = fcn_INTERNAL_maxCurvature(referencePath)
% Largest curvature (1/radius) of a path: for each three neighboring
% points, the circle through them
p1 = referencePath(1:end-2,:);
p2 = referencePath(2:end-1,:);
p3 = referencePath(3:end,:);
sideA = sqrt(sum((p2-p1).^2, 2));
sideB = sqrt(sum((p3-p2).^2, 2));
sideC = sqrt(sum((p3-p1).^2, 2));
twiceArea = abs((p2(:,1)-p1(:,1)).*(p3(:,2)-p1(:,2)) - (p2(:,2)-p1(:,2)).*(p3(:,1)-p1(:,1)));
kappa = 2*twiceArea ./ (sideA.*sideB.*sideC);
kappaMax = max([0; kappa(isfinite(kappa))]);
end % Ends fcn_INTERNAL_maxCurvature

%% fcn_INTERNAL_standardizeTests
function tests = fcn_INTERNAL_standardizeTests(userTests)
% Copies tests into one fixed set of fields (AssessmentSignal defaults to
% 'lateralError'), so test lists from different places can be joined
numTests = numel(userTests);
tests = repmat(struct('AssessmentStartTime', [], 'AssessmentEndTime', [], 'AssessmentThreshold', [], ...
	'AssessmentSignal', 'lateralError'), numTests, 1);
for ith_test = 1:numTests
	tests(ith_test).AssessmentStartTime = userTests(ith_test).AssessmentStartTime;
	tests(ith_test).AssessmentEndTime = userTests(ith_test).AssessmentEndTime;
	tests(ith_test).AssessmentThreshold = userTests(ith_test).AssessmentThreshold;
	if isfield(userTests, 'AssessmentSignal') && ~isempty(userTests(ith_test).AssessmentSignal)
		tests(ith_test).AssessmentSignal = char(userTests(ith_test).AssessmentSignal);
	end
end
end % Ends fcn_INTERNAL_standardizeTests
