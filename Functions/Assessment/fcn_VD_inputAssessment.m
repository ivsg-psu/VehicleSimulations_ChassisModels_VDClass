function [flagPass, timeOfFirstFail, maxAbsValue, signalTime, signalValues] = fcn_VD_inputAssessment(steeringHistory, startTime, endTime, threshold, options)
%% fcn_VD_inputAssessment
% One pass/fail test of how hard a driver (person or controller) worked
% the steering: does the steering angle, or its rate of change, stay
% within a limit? Error tests (fcn_VD_errorAssessment) judge the OUTPUT
% of the closed loop; this judges its INPUT. A controller can track a path
% very well by steering harder and faster than any real steering system
% can, and this test catches that.
%
%   'steeringAngle' (default): road-wheel steering angle, in rad.
%   'steeringRate': its rate of change, in rad/s, by backward difference
%   (each sample minus the one before, over the time step). The first
%   sample's rate is 0, as for the controllers' derivative (D016).
%
% Suggested limits (Sean, 2026-12-03, D020): 30 deg road-wheel angle and
% 30 deg/s road-wheel rate (deg2rad(30) for both).
%
% Note: controllers that act on an error steer hard the moment the
% reference jumps, so a rate test over the whole run often fails for that
% reason alone. Choose the window with that in mind.
%
% FORMAT:
%
%      [flagPass, timeOfFirstFail, maxAbsValue, signalTime, signalValues] = ...
%          fcn_VD_inputAssessment(steeringHistory, startTime, endTime, threshold, ...
%          (Signal=..., FigNum=...))
%
% INPUTS:
%
%      steeringHistory: Mx2 [t steeringAngle], t in s strictly increasing,
%      road-wheel steering angle in rad (+ = left).
%
%      startTime, endTime: the window to judge, in s. -inf and inf mean the
%      whole run.
%
%      threshold: the largest allowed |value|: rad for 'steeringAngle',
%      rad/s for 'steeringRate'.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      Signal: 'steeringAngle' or 'steeringRate'. Default: 'steeringAngle'.
%
%      FigNum: a figure number for a plot of the signal, the window and the
%      threshold. -1 skips input checks (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      flagPass: true if the test passed.
%
%      timeOfFirstFail: time of the first failure, in s; NaN if passed.
%
%      maxAbsValue: the largest judged |value|.
%
%      signalTime, signalValues: Mx1 the times and the judged signal.
%
% DEPENDENCIES:
%
%      fcn_VD_assessSignal
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_inputAssessment
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_inputAssessment
%   % * First write (VDClass W026, D020): steering angle and steering
%   %   rate tests.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_inputAssessment
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - Steering torque, once a model has it (Someday W028).

arguments
	steeringHistory (:,2) double
	startTime (1,1) double
	endTime (1,1) double
	threshold (1,1) double
	options.Signal (1,:) char = 'steeringAngle'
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
	if ~any(strcmp(options.Signal, {'steeringAngle', 'steeringRate'}))
		error('fcn_VD_inputAssessment:badSignal', 'Signal must be ''steeringAngle'' or ''steeringRate''.');
	end
	if isempty(steeringHistory) || any(~isfinite(steeringHistory(:)))
		error('fcn_VD_inputAssessment:badValues', 'steeringHistory must be finite, with at least 1 row.');
	end
	if any(diff(steeringHistory(:,1)) <= 0)
		error('fcn_VD_inputAssessment:badTime', 'steeringHistory''s time (column 1) must be strictly increasing.');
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

signalTime = steeringHistory(:,1);
switch options.Signal
	case 'steeringAngle'
		signalValues = steeringHistory(:,2);
		signalName = 'Steering angle';
		signalUnits = 'rad';
	case 'steeringRate'
		% Backward difference; the first sample has no sample before it
		signalValues = [0; diff(steeringHistory(:,2)) ./ diff(signalTime)];
		signalName = 'Steering rate';
		signalUnits = 'rad/s';
end

if flag_max_speed
	judgeFigNum = -1;
else
	judgeFigNum = [];
end
[flagPass, timeOfFirstFail, maxAbsValue] = fcn_VD_assessSignal(signalTime, signalValues, startTime, endTime, threshold, ...
	FigNum=judgeFigNum);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	fcn_VD_assessSignal(signalTime, signalValues, startTime, endTime, threshold, ...
		SignalName=signalName, SignalUnits=signalUnits, AxesHandle=axesHandle);
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
