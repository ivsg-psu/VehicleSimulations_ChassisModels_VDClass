function [flagPass, timeOfFirstFail, maxAbsValue] = fcn_VD_assessSignal(signalTime, signalValues, startTime, endTime, threshold, options)
%% fcn_VD_assessSignal
% One pass/fail test on one signal: between startTime and endTime, does
% the size of the signal, |signalValues|, stay at or below threshold?
% This is the shared core of every driver assessment: the error tests
% (fcn_VD_errorAssessment) and the steering-input tests
% (fcn_VD_inputAssessment) make their signal, then call this function to
% judge it, so every test uses the same window and threshold rules.
%
% Rules:
%   - A sample is judged when startTime <= t <= endTime and its value is
%     not NaN (NaN marks a sample the caller does not want judged, for
%     example a point past the end of the reference path).
%   - The test fails at the first judged sample with |value| > threshold.
%   - A window with no judged samples FAILS, with a warning, so a typing
%     mistake in the times cannot pass silently.
%
% FORMAT:
%
%      [flagPass, timeOfFirstFail, maxAbsValue] = fcn_VD_assessSignal( ...
%          signalTime, signalValues, startTime, endTime, threshold, ...
%          (SignalName=..., SignalUnits=..., AxesHandle=..., FigNum=...))
%
% INPUTS:
%
%      signalTime: Mx1 times, in s, strictly increasing.
%
%      signalValues: Mx1 values of the signal at those times (NaN = not
%      judged).
%
%      startTime, endTime: the window, in s. -inf and inf mean the whole
%      run.
%
%      threshold: the largest allowed |value|, in the signal's units.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      SignalName: text for the plot's labels. Default: 'Signal'.
%
%      SignalUnits: text for the plot's labels, such as 'm'. Default: ''.
%
%      AxesHandle: axes to draw the plot into (used by
%      fcn_VD_driverAssessment to put several tests in one figure). When
%      given, it is used instead of FigNum. Default: [] (none).
%
%      FigNum: a figure number for a plot of the signal, the window, the
%      threshold and the first failure. -1 skips input checks (fast mode).
%      Default: [] (no plot).
%
% OUTPUTS:
%
%      flagPass: true if every judged sample is within the threshold.
%
%      timeOfFirstFail: time of the first judged sample over the
%      threshold, in s; NaN if the test passed or nothing was judged.
%
%      maxAbsValue: the largest judged |value|; NaN if nothing was judged.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_assessSignal
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_assessSignal
%   % * First write (VDClass W026, D017, D020): window, threshold and first
%   %   failure, shared by fcn_VD_errorAssessment and fcn_VD_inputAssessment.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_assessSignal
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	signalTime (:,1) double
	signalValues (:,1) double
	startTime (1,1) double
	endTime (1,1) double
	threshold (1,1) double
	options.SignalName (1,:) char = 'Signal'
	options.SignalUnits (1,:) char = ''
	options.AxesHandle = []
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
	if numel(signalTime) ~= numel(signalValues)
		error('fcn_VD_assessSignal:sizeMismatch', 'signalTime and signalValues must have the same length.');
	end
	if any(~isfinite(signalTime)) || any(diff(signalTime) <= 0)
		error('fcn_VD_assessSignal:badTime', 'signalTime must be finite and strictly increasing.');
	end
	if isnan(startTime) || isnan(endTime) || endTime < startTime
		error('fcn_VD_assessSignal:badWindow', 'The window needs startTime <= endTime.');
	end
	if ~isfinite(threshold) || threshold < 0
		error('fcn_VD_assessSignal:badThreshold', 'threshold must be a finite number >= 0.');
	end
end

flag_do_plots = ~isempty(options.AxesHandle) || (~isempty(options.FigNum) && ~flag_max_speed);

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

% Which samples are judged: inside the window, and not marked NaN
isJudged = signalTime >= startTime & signalTime <= endTime & ~isnan(signalValues);

if ~any(isJudged)
	warning('fcn_VD_assessSignal:emptyWindow', ...
		'No samples to judge between %.3g s and %.3g s: the test counts as FAILED.', startTime, endTime);
	flagPass = false;
	timeOfFirstFail = NaN;
	maxAbsValue = NaN;
else
	isOver = isJudged & abs(signalValues) > threshold;
	flagPass = ~any(isOver);
	if flagPass
		timeOfFirstFail = NaN;
	else
		timeOfFirstFail = signalTime(find(isOver, 1, 'first'));
	end
	maxAbsValue = max(abs(signalValues(isJudged)));
end

%% Plot the results (for debugging)?
if flag_do_plots
	if ~isempty(options.AxesHandle)
		axesHandle = options.AxesHandle;
	else
		figHandle = figure(options.FigNum);
		clf(figHandle);
		axesHandle = axes(figHandle);
	end
	fcn_INTERNAL_plotTest(axesHandle, signalTime, signalValues, startTime, endTime, threshold, ...
		isJudged, flagPass, timeOfFirstFail, maxAbsValue, options.SignalName, options.SignalUnits);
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

%% fcn_INTERNAL_plotTest
function fcn_INTERNAL_plotTest(axesHandle, signalTime, signalValues, startTime, endTime, threshold, ...
	isJudged, flagPass, timeOfFirstFail, maxAbsValue, signalName, signalUnits)
% Draws the signal, the window (shaded), the +/- threshold inside the
% window, and a red circle at the first failure.
hold(axesHandle, 'on');
grid(axesHandle, 'on');

% The window, clipped to the signal's time span so -inf/inf can be drawn
windowStart = max(startTime, signalTime(1));
windowEnd = min(endTime, signalTime(end));
valueSpan = max([threshold; abs(signalValues(~isnan(signalValues))); eps]) * 1.2;
if windowEnd >= windowStart
	patch(axesHandle, [windowStart windowEnd windowEnd windowStart], [-1 -1 1 1]*valueSpan, ...
		[0.9 0.95 1], 'EdgeColor', 'none', 'DisplayName', 'Window');
	plot(axesHandle, [windowStart windowEnd], [1 1]*threshold, 'k--', 'DisplayName', 'Threshold');
	plot(axesHandle, [windowStart windowEnd], -[1 1]*threshold, 'k--', 'HandleVisibility', 'off');
end
plot(axesHandle, signalTime, signalValues, 'b-', 'LineWidth', 1.5, 'DisplayName', signalName);
plot(axesHandle, signalTime(isJudged), signalValues(isJudged), 'b.', 'HandleVisibility', 'off');
if ~isnan(timeOfFirstFail)
	plot(axesHandle, timeOfFirstFail, signalValues(signalTime==timeOfFirstFail), 'ro', ...
		'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'First failure');
end

if isempty(signalUnits)
	unitsText = '';
else
	unitsText = sprintf(' [%s]', signalUnits);
end
xlabel(axesHandle, 'Time [s]');
ylabel(axesHandle, [signalName unitsText]);
if flagPass
	resultText = 'PASS';
else
	resultText = sprintf('FAIL at %.2f s', timeOfFirstFail);
end
title(axesHandle, sprintf('%s: %s (largest %.3g, threshold %.3g)', signalName, resultText, maxAbsValue, threshold));
legend(axesHandle, 'Location', 'best');
end % Ends fcn_INTERNAL_plotTest
