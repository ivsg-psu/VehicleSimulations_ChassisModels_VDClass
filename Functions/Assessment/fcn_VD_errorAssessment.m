function [flagPass, timeOfFirstFail, maxAbsError, errorTime, errorValues] = fcn_VD_errorAssessment(reference, measuredTrajectory, startTime, endTime, threshold, options)
%% fcn_VD_errorAssessment
% One pass/fail test of how well a vehicle followed its reference. Two
% kinds of error can be tested (README guideline C8 defines paths and
% trajectories):
%
%   'lateralError' (default): WHERE the vehicle was. The signed sideways
%   distance of each measured point from the reference path, in m: the
%   error r - y of README C2, + when the vehicle is RIGHT of the path.
%   The reference may be a path or a trajectory.
%
%   'arrivalTimeError': WHEN the vehicle got there. Needs a reference
%   TRAJECTORY. Each measured point is projected onto the reference path,
%   which gives its station (distance along the path). The reference
%   trajectory says when the vehicle should have been at that station. The
%   error is measured time minus expected time, in s (+ = late). A
%   vehicle that tracks the path perfectly but hesitates (the closing-gate
%   example in the README) passes a lateral test and fails this one. A
%   vehicle that stops short of a station keeps getting later, so it fails
%   once it is "threshold" seconds behind.
%
% The test passes if |error| <= threshold at every judged sample between
% startTime and endTime (rules in fcn_VD_assessSignal). Measured points
% that project past the END of the reference path are not judged: their
% distance to the end point is not a sideways error, and the reference
% says nothing about when to be there.
%
% FORMAT:
%
%      [flagPass, timeOfFirstFail, maxAbsError, errorTime, errorValues] = ...
%          fcn_VD_errorAssessment(reference, measuredTrajectory, ...
%          startTime, endTime, threshold, ...
%          (FlagReferenceIsTrajectory=..., Signal=..., FigNum=...))
%
% INPUTS:
%
%      reference: the reference path, Nx2 [X Y] in m (default), or, with
%      FlagReferenceIsTrajectory=true, the reference trajectory, Nx3
%      [t X Y] with t in s strictly increasing.
%
%      measuredTrajectory: Mx3 [t X Y] of the vehicle (normally its CG),
%      t in s strictly increasing, X and Y in m.
%
%      startTime, endTime: the window to judge, in s (measured time). -inf
%      and inf mean the whole run.
%
%      threshold: the largest allowed |error|: m for 'lateralError', s for
%      'arrivalTimeError'.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      FlagReferenceIsTrajectory: true when reference is [t X Y].
%      Default: false.
%
%      Signal: 'lateralError' or 'arrivalTimeError'. Default:
%      'lateralError'.
%
%      FigNum: a figure number for a plot of the error, the window and the
%      threshold. -1 skips input checks (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      flagPass: true if the test passed.
%
%      timeOfFirstFail: time of the first failure, in s; NaN if passed.
%
%      maxAbsError: the largest judged |error|.
%
%      errorTime: Mx1 the measured times, in s.
%
%      errorValues: Mx1 the error at each measured time (NaN where not
%      judged: past the path's end).
%
% DEPENDENCIES:
%
%      fcn_VD_pathTrackingError, fcn_VD_assessSignal
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_errorAssessment
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_errorAssessment
%   % * First write (VDClass W026, D017, D019): lateral error against a
%   %   path or trajectory; arrival-time error against a trajectory.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_errorAssessment
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_errorAssessment
%   % * The lateral error follows README C2 (r - y, + when RIGHT of the
%   %   path; W130); pass and fail are unchanged (they judge its size)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - A reference trajectory that stops (station not increasing) is refused
%   for now; waiting at a station needs a rule for which time to expect.
% - Each call projects every point again; fcn_VD_driverAssessment could
%   project once and share it if runs get long.

arguments
	reference (:,:) double
	measuredTrajectory (:,3) double
	startTime (1,1) double
	endTime (1,1) double
	threshold (1,1) double
	options.FlagReferenceIsTrajectory (1,1) logical = false
	options.Signal (1,:) char = 'lateralError'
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
	if ~any(strcmp(options.Signal, {'lateralError', 'arrivalTimeError'}))
		error('fcn_VD_errorAssessment:badSignal', 'Signal must be ''lateralError'' or ''arrivalTimeError''.');
	end
	if options.FlagReferenceIsTrajectory
		if size(reference,2) ~= 3
			error('fcn_VD_errorAssessment:badReference', 'A reference trajectory must be Nx3 [t X Y].');
		end
		if any(diff(reference(:,1)) <= 0)
			error('fcn_VD_errorAssessment:badReferenceTime', 'The reference trajectory''s time (column 1) must be strictly increasing.');
		end
	else
		if size(reference,2) ~= 2
			error('fcn_VD_errorAssessment:badReference', ...
				'A reference path must be Nx2 [X Y]. For [t X Y], set FlagReferenceIsTrajectory=true.');
		end
		if strcmp(options.Signal, 'arrivalTimeError')
			error('fcn_VD_errorAssessment:needsTrajectory', ...
				'arrivalTimeError needs a reference trajectory [t X Y] and FlagReferenceIsTrajectory=true.');
		end
	end
	if size(reference,1) < 2 || any(~isfinite(reference(:))) || any(~isfinite(measuredTrajectory(:)))
		error('fcn_VD_errorAssessment:badValues', 'Inputs must be finite, with at least 2 reference points.');
	end
	if isempty(measuredTrajectory) || any(diff(measuredTrajectory(:,1)) <= 0)
		error('fcn_VD_errorAssessment:badMeasuredTime', 'The measured trajectory''s time (column 1) must be strictly increasing.');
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

% The reference path: the X, Y columns (the last two) of the reference
referencePath = reference(:, end-1:end);
errorTime = measuredTrajectory(:,1);

% For timing, each station along the reference must have one time: the
% reference may not stop or repeat a point (checked before projecting,
% since a repeated point is also a zero-length path segment)
if strcmp(options.Signal, 'arrivalTimeError')
	referenceStations = [0; cumsum(sqrt(sum(diff(referencePath).^2, 2)))];
	if any(diff(referenceStations) <= 0)
		error('fcn_VD_errorAssessment:referenceStops', ...
			'The reference trajectory stops or repeats a point, so a station has no single expected time.');
	end
end

% Sideways error and station of every measured point (same projection the
% controllers use)
[lateralErrors, stations, errorSummary] = fcn_VD_pathTrackingError(measuredTrajectory(:,2:3), referencePath, FigNum=-1);
isPastPathEnd = stations >= errorSummary.PathLength - 1E-9;

switch options.Signal
	case 'lateralError'
		errorValues = lateralErrors;
		signalName = 'Lateral error';
		signalUnits = 'm';
	case 'arrivalTimeError'
		% The time the reference was at each measured point's station
		expectedTimes = interp1(referenceStations, reference(:,1), stations, 'linear');
		errorValues = errorTime - expectedTimes;
		signalName = 'Arrival-time error';
		signalUnits = 's';
end
errorValues(isPastPathEnd) = NaN;

% Judge the window (fast mode: the inputs were checked above, if at all)
if flag_max_speed
	judgeFigNum = -1;
else
	judgeFigNum = [];
end
[flagPass, timeOfFirstFail, maxAbsError] = fcn_VD_assessSignal(errorTime, errorValues, startTime, endTime, threshold, ...
	FigNum=judgeFigNum);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	fcn_VD_assessSignal(errorTime, errorValues, startTime, endTime, threshold, ...
		SignalName=signalName, SignalUnits=signalUnits, AxesHandle=axesHandle);
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
