function structOutputsEachTest = fcn_VD_driverAssessment(reference, measuredTrajectory, structFlagsDriverAssessment, options)
%% fcn_VD_driverAssessment
% Did a driver (person or controller) do well enough on one run? The user
% writes the rules for passing as a list of tests, one per element of a
% structure array, so the scoring is in plain view. Each test is judged on
% its own, and the result of each is returned.
%
% Each test (one element of structFlagsDriverAssessment) has the fields
%   AssessmentStartTime   start of the window to judge, in s (-inf: from
%                         the start of the run)
%   AssessmentEndTime     end of the window, in s (inf: to the end)
%   AssessmentThreshold   the largest allowed |value| (units below)
%   AssessmentSignal      (optional, default 'lateralError') what to judge:
%       'lateralError'      sideways distance from the reference path, m
%       'arrivalTimeError'  measured minus expected time at each station,
%                           s; needs a reference trajectory
%       'steeringAngle'     road-wheel steering angle, rad
%       'steeringRate'      its rate of change, rad/s
%   The first two are output (error) tests, done by
%   fcn_VD_errorAssessment; the last two are input (steering) tests, done
%   by fcn_VD_inputAssessment and need SteeringHistory.
%
% Example: test 1, settled within 5 cm between 7.2 s and 9 s; test 2,
% within 20 cm for the whole run:
%   structFlagsDriverAssessment(1).AssessmentStartTime = 7.2;  % s
%   structFlagsDriverAssessment(1).AssessmentEndTime   = 9;    % s
%   structFlagsDriverAssessment(1).AssessmentThreshold = 0.05; % m
%   structFlagsDriverAssessment(2).AssessmentStartTime = -inf;
%   structFlagsDriverAssessment(2).AssessmentEndTime   = inf;
%   structFlagsDriverAssessment(2).AssessmentThreshold = 0.20;
% (Each new test uses the next index, (1), (2), ...; reusing an index
% overwrites the earlier test.)
%
% FORMAT:
%
%      structOutputsEachTest = fcn_VD_driverAssessment(reference, ...
%          measuredTrajectory, structFlagsDriverAssessment, ...
%          (FlagReferenceIsTrajectory=..., SteeringHistory=..., FigNum=...))
%
% INPUTS:
%
%      reference: the reference path, Nx2 [X Y] in m (default), or, with
%      FlagReferenceIsTrajectory=true, the reference trajectory, Nx3
%      [t X Y] (README guideline C8).
%
%      measuredTrajectory: Mx3 [t X Y] of the vehicle (normally its CG).
%
%      structFlagsDriverAssessment: Kx1 structure array of tests (above).
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      FlagReferenceIsTrajectory: true when reference is [t X Y].
%      Default: false.
%
%      SteeringHistory: Px2 [t steeringAngle] in s and rad, needed by the
%      steering tests. Default: [] (none).
%
%      FigNum: a figure with one plot per test. -1 skips input checks
%      (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      structOutputsEachTest: Kx1 structure array, one element per test,
%      with fields
%          FlagPass         true if the test passed
%          TimeOfFirstFail  time of the first failure, in s (NaN if passed)
%          MaxAbsValue      the largest judged |value| in the window
%          Signal           which signal was judged
%      All passed: all([structOutputsEachTest.FlagPass]).
%
% DEPENDENCIES:
%
%      fcn_VD_errorAssessment, fcn_VD_inputAssessment, fcn_VD_assessSignal
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_driverAssessment
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_driverAssessment
%   % * First write (VDClass W026; Sean's design, D017, D019, D020).
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_driverAssessment
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	reference (:,:) double
	measuredTrajectory (:,3) double
	structFlagsDriverAssessment struct
	options.FlagReferenceIsTrajectory (1,1) logical = false
	options.SteeringHistory double = []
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
	requiredFields = {'AssessmentStartTime', 'AssessmentEndTime', 'AssessmentThreshold'};
	missingFields = requiredFields(~isfield(structFlagsDriverAssessment, requiredFields));
	if ~isempty(missingFields)
		error('fcn_VD_driverAssessment:missingField', 'Each test needs the field(s): %s.', strjoin(missingFields, ', '));
	end
	if isempty(structFlagsDriverAssessment)
		error('fcn_VD_driverAssessment:noTests', 'structFlagsDriverAssessment has no tests.');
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

% Sub-functions check their own inputs unless this call is in fast mode
if flag_max_speed
	subFigNum = -1;
else
	subFigNum = [];
end

numTests = numel(structFlagsDriverAssessment);
structOutputsEachTest = repmat(struct('FlagPass', false, 'TimeOfFirstFail', NaN, 'MaxAbsValue', NaN, 'Signal', ''), numTests, 1);
plotData = cell(numTests, 1);

for ith_test = 1:numTests
	thisTest = structFlagsDriverAssessment(ith_test);
	signalName = 'lateralError';
	if isfield(thisTest, 'AssessmentSignal') && ~isempty(thisTest.AssessmentSignal)
		signalName = char(thisTest.AssessmentSignal);
	end

	switch signalName
		case {'lateralError', 'arrivalTimeError'}
			[flagPass, timeOfFirstFail, maxAbsValue, signalTime, signalValues] = fcn_VD_errorAssessment( ...
				reference, measuredTrajectory, thisTest.AssessmentStartTime, thisTest.AssessmentEndTime, ...
				thisTest.AssessmentThreshold, FlagReferenceIsTrajectory=options.FlagReferenceIsTrajectory, ...
				Signal=signalName, FigNum=subFigNum);
		case {'steeringAngle', 'steeringRate'}
			if isempty(options.SteeringHistory)
				error('fcn_VD_driverAssessment:needsSteering', ...
					'Test %d (%s) needs SteeringHistory=[t steeringAngle].', ith_test, signalName);
			end
			[flagPass, timeOfFirstFail, maxAbsValue, signalTime, signalValues] = fcn_VD_inputAssessment( ...
				options.SteeringHistory, thisTest.AssessmentStartTime, thisTest.AssessmentEndTime, ...
				thisTest.AssessmentThreshold, Signal=signalName, FigNum=subFigNum);
		otherwise
			error('fcn_VD_driverAssessment:badSignal', ...
				'Test %d: AssessmentSignal ''%s'' is not one of lateralError, arrivalTimeError, steeringAngle, steeringRate.', ...
				ith_test, signalName);
	end

	structOutputsEachTest(ith_test).FlagPass = flagPass;
	structOutputsEachTest(ith_test).TimeOfFirstFail = timeOfFirstFail;
	structOutputsEachTest(ith_test).MaxAbsValue = maxAbsValue;
	structOutputsEachTest(ith_test).Signal = signalName;
	plotData{ith_test} = {signalTime, signalValues};
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, numTests, 1);
	for ith_test = 1:numTests
		thisTest = structFlagsDriverAssessment(ith_test);
		[plotName, plotUnits] = fcn_INTERNAL_signalLabel(structOutputsEachTest(ith_test).Signal);
		axesHandle = nexttile(tiles);
		fcn_VD_assessSignal(plotData{ith_test}{1}, plotData{ith_test}{2}, ...
			thisTest.AssessmentStartTime, thisTest.AssessmentEndTime, thisTest.AssessmentThreshold, ...
			SignalName=sprintf('Test %d: %s', ith_test, plotName), SignalUnits=plotUnits, AxesHandle=axesHandle);
	end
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

%% fcn_INTERNAL_signalLabel
function [plotName, plotUnits] = fcn_INTERNAL_signalLabel(signalName)
% Plot labels for each signal name
switch signalName
	case 'lateralError'
		plotName = 'Lateral error';      plotUnits = 'm';
	case 'arrivalTimeError'
		plotName = 'Arrival-time error'; plotUnits = 's';
	case 'steeringAngle'
		plotName = 'Steering angle';     plotUnits = 'rad';
	otherwise
		plotName = 'Steering rate';      plotUnits = 'rad/s';
end
end % Ends fcn_INTERNAL_signalLabel
