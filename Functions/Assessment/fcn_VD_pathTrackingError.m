function [lateralErrors, stations, errorSummary] = fcn_VD_pathTrackingError(drivenPathXY, referencePath, options)
%% fcn_VD_pathTrackingError
% How well did a vehicle follow its reference path? For every point of
% the path the vehicle drove (normally its CG), this finds the signed
% sideways distance to the path, and where along the path that point is
% (its "station"). It then sums them up as the largest (worst-case) and
% root-mean-square (RMS) errors. Tracking is judged by the WORST case,
% MaxAbs (Sean, 2026-12-03, D012); RMS suits runs with random noise or
% many small disturbances.
%
% Every point is projected onto the path with fcn_VD_pathLateralOffset,
% the same projection the steering controllers use, so the error a
% controller sees and the error it is graded on are measured the same way
% (README C2: the error is e = r - y, positive when the vehicle is RIGHT of
% the path, the negative of the lateral offset; projections
% use the CG).
%
% FORMAT:
%
%      [lateralErrors, stations, errorSummary] = ...
%          fcn_VD_pathTrackingError(drivenPathXY, referencePath, (FigNum=...))
%
% INPUTS:
%
%      drivenPathXY: an Mx2 matrix of [X Y] points the vehicle drove, in m
%      (for a closed-loop simulation, stateHistory's X and Y columns). It
%      has no time column, so it is a path, not a trajectory (README C8).
%
%      referencePath: an Nx2 matrix of [X Y] path points, in m, in the
%      order to be driven (N >= 2), as from
%      fcn_VD_fillStandardReferencePath.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      FigNum: a figure number for two plots: the driven path over the path,
%      and the lateral error versus station. -1 skips input checks (fast
%      mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      lateralErrors: Mx1 signed error of each driven point, e = r - y
%      (README C2), in m: positive when the point is RIGHT of the path
%      (the negative of fcn_VD_pathLateralOffset's offset).
%
%      stations: Mx1 distance along the path, in m, from the path's start
%      to where each point projects onto it.
%
%      errorSummary: a structure with fields
%          RMS         : root-mean-square lateral error, in m
%          MaxAbs      : largest lateral error (either side), in m
%          MaxLeft     : largest error to the left (>= 0), in m
%          MaxRight    : largest error to the right (>= 0), in m
%          NumPoints   : how many points were counted
%          PathLength  : the path's length, in m
%      Only points that project onto the path itself are counted: a point
%      past the path's end (station at the very end) is left out, since
%      its distance to the end point is not a sideways error.
%
% DEPENDENCIES:
%
%      fcn_VD_pathLateralOffset
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_pathTrackingError
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_pathTrackingError
%   % * First write (W019, D008): lateral error and station of every
%   %   trajectory point, RMS and largest errors, and the plots used to
%   %   check closed-loop runs.
%   % * Plot title leads with the worst case (D012).
%   % * Input trajectoryXY renamed drivenPathXY: it has no time, so it is a
%   %   path (README C8, VDClass D018, W027). Callers pass it by position,
%   %   so none change.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_pathTrackingError
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_pathTrackingError
%   % * lateralErrors is the error r - y of README C2, positive when the
%   %   vehicle is RIGHT of the path (D184, Q214 B, W130); MaxLeft and
%   %   MaxRight still say how far left and right (both >= 0)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	drivenPathXY (:,2) double
	referencePath (:,2) double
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
	if size(referencePath,1) < 2
		error('fcn_VD_pathTrackingError:shortPath', 'referencePath needs at least 2 points.');
	end
	if isempty(drivenPathXY)
		error('fcn_VD_pathTrackingError:noPoints', 'drivenPathXY needs at least 1 point.');
	end
	if any(~isfinite(referencePath(:))) || any(~isfinite(drivenPathXY(:)))
		error('fcn_VD_pathTrackingError:notFinite', 'Inputs must be finite numbers.');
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

% Distance along the path to the start of each segment
segmentLengths = sqrt(sum(diff(referencePath).^2, 2));
stationAtSegmentStart = [0; cumsum(segmentLengths)];
pathLength = stationAtSegmentStart(end);

numPoints = size(drivenPathXY,1);
lateralErrors = zeros(numPoints,1);
stations = zeros(numPoints,1);
for ith_point = 1:numPoints
	[lateralOffset, closestPoint, ~, segmentIndex] = ...
		fcn_VD_pathLateralOffset(drivenPathXY(ith_point,:), referencePath, FigNum=-1);
	% The error is the path minus the vehicle (README C2, e = r - y): the
	% negative of the offset, which is positive when the point is LEFT
	lateralErrors(ith_point) = -lateralOffset;
	stations(ith_point) = stationAtSegmentStart(segmentIndex) ...
		+ norm(closestPoint - referencePath(segmentIndex,:));
end

% Count only points that land on the path, not past its end
isCounted = stations < pathLength - 1E-9;
countedErrors = lateralErrors(isCounted);
if isempty(countedErrors)
	countedErrors = NaN;
end

errorSummary = struct( ...
	'RMS', sqrt(mean(countedErrors.^2)), ...
	'MaxAbs', max(abs(countedErrors)), ...
	'MaxLeft', max([0; -countedErrors]), ...
	'MaxRight', max([0; countedErrors]), ...
	'NumPoints', sum(isCounted), ...
	'PathLength', pathLength);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, 2, 1);

	% Top: where the vehicle went, over the path
	axesHandle = nexttile(tiles);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	axis(axesHandle, 'equal');
	plot(axesHandle, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1, 'DisplayName', 'Reference path');
	plot(axesHandle, drivenPathXY(:,1), drivenPathXY(:,2), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Vehicle (CG)');
	xlabel(axesHandle, 'X [m]');
	ylabel(axesHandle, 'Y [m]');
	legend(axesHandle, 'Location', 'best');
	title(axesHandle, 'Driven path over the reference path');

	% Bottom: the sideways error along the path
	axesHandle = nexttile(tiles);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	plot(axesHandle, stations, lateralErrors, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Lateral error');
	plot(axesHandle, stations(~isCounted), lateralErrors(~isCounted), 'r.', 'DisplayName', 'Past the path end (not counted)');
	xlabel(axesHandle, 'Station along the path [m]');
	ylabel(axesHandle, 'Lateral error r - y [m] (+ = vehicle right of path)');
	title(axesHandle, sprintf('Worst case %.3f m (left %.3f, right %.3f), RMS %.3f m', ...
		errorSummary.MaxAbs, errorSummary.MaxLeft, errorSummary.MaxRight, errorSummary.RMS));
	legend(axesHandle, 'Location', 'best');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
