function [lateralOffset, closestPoint, pathHeading, segmentIndex] = fcn_VD_pathLateralOffset(queryPoint, referencePath, options)
%% fcn_VD_pathLateralOffset
% Finds how far a point is to the side of a reference path. The point is
% projected onto the nearest segment of the path (a polyline), and the
% signed distance from the path to the point is measured at right angles
% to that segment.
%
% Sign convention (README C2, ISO, z up): the offset is that of the POINT
% relative to the PATH. It is POSITIVE when the point lies to the LEFT of
% the path, looking along the path's direction of travel. A vehicle whose
% look-ahead point is to the left of the path therefore sees a positive
% offset and should steer right (negative steering angle).
%
% FORMAT:
%
%      [lateralOffset, closestPoint, pathHeading, segmentIndex] = ...
%          fcn_VD_pathLateralOffset(queryPoint, referencePath, (FigNum=...))
%
% INPUTS:
%
%      queryPoint: a 1x2 vector [X Y] of the point to measure from, in
%      meters (for a steering controller, the look-ahead point).
%
%      referencePath: an Nx2 matrix of [X Y] points along the path, in
%      meters, in the order the vehicle should drive them. N >= 2.
%      Repeated points (zero-length segments) are allowed and skipped.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      FigNum: a figure number to plot the point, the path, and the
%      closest point. -1 skips input checks (fast mode). Default: [] (no
%      plot).
%
% OUTPUTS:
%
%      lateralOffset: signed distance of queryPoint from the path, in
%      meters, positive when the point is left of the path (see above).
%
%      closestPoint: the 1x2 [X Y] point on the path nearest queryPoint.
%
%      pathHeading: the heading of the nearest segment, in radians,
%      measured from the X axis toward the Y axis.
%
%      segmentIndex: which segment was nearest (segment k joins path rows
%      k and k+1). If two segments are equally near, the first is used.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_pathLateralOffset
%     for a full test suite.
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_pathLateralOffset
%   % * First write (W019). Replaces the path snapping inside the old
%   %   dt7dof code (fcn_VD_snapLookAheadPoseOnToTraversal), with no
%   %   dependence on the old "traversal" structures.
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_pathLateralOffset
%   % * Sign flipped to README C2 (Sean, 2026-12-02 10:15): the offset is
%   %   the point's, relative to the path, positive when the point is left
%   %   of the path (it was the path's, relative to the point). (W059)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_pathLateralOffset
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_pathLateralOffset
%   % * Moved from Functions/Controllers to Functions/ControllersDriver, name unchanged (W064, D087, D102)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_pathLateralOffset
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - The Path library's fcn_Path_snapPointToPathViaVectors does the same
%   projection (and more: station, points beyond the ends). It is not used
%   inside this function, which runs at every simulation step; the test
%   script checks that both give the same distance (W059).

arguments
	queryPoint (1,2) double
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
		error('fcn_VD_pathLateralOffset:shortPath', 'referencePath needs at least 2 points.');
	end
	if any(~isfinite(referencePath(:))) || any(~isfinite(queryPoint))
		error('fcn_VD_pathLateralOffset:notFinite', 'Inputs must be finite numbers.');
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

% Each segment k runs from startPoints(k,:) to startPoints(k,:)+segmentVectors(k,:)
startPoints = referencePath(1:end-1,:);
segmentVectors = diff(referencePath,1,1);
segmentLengthsSquared = sum(segmentVectors.^2, 2);

% Skip zero-length segments (repeated points); they have no direction
isRealSegment = segmentLengthsSquared > 0;
if ~any(isRealSegment)
	error('fcn_VD_pathLateralOffset:noLength', 'referencePath has no segment of nonzero length.');
end

% Fraction along each segment of the point nearest queryPoint, kept within
% the segment (0 = its start, 1 = its end)
fractionAlong = zeros(size(segmentLengthsSquared));
fractionAlong(isRealSegment) = sum((queryPoint - startPoints(isRealSegment,:)) .* segmentVectors(isRealSegment,:), 2) ...
	./ segmentLengthsSquared(isRealSegment);
fractionAlong = min(max(fractionAlong, 0), 1);

% Distance from queryPoint to each segment's nearest point
nearestPoints = startPoints + fractionAlong .* segmentVectors;
distancesSquared = sum((queryPoint - nearestPoints).^2, 2);
distancesSquared(~isRealSegment) = inf;

% The nearest segment (the first one, if there is a tie)
[~, segmentIndex] = min(distancesSquared);
closestPoint = nearestPoints(segmentIndex,:);
unitDirection = segmentVectors(segmentIndex,:) / sqrt(segmentLengthsSquared(segmentIndex));
pathHeading = atan2(unitDirection(2), unitDirection(1));

% Signed offset: the point-minus-path vector, measured along the path's
% LEFT normal [-uy, ux]. Positive means the point is left of the path.
pointMinusPath = queryPoint - closestPoint;
leftNormal = [-unitDirection(2), unitDirection(1)];
lateralOffset = sum(pointMinusPath .* leftNormal);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	axesHandle = gca(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	axis(axesHandle, 'equal');
	plot(axesHandle, referencePath(:,1), referencePath(:,2), 'k.-', 'DisplayName', 'Reference path');
	plot(axesHandle, queryPoint(1), queryPoint(2), 'bo', 'DisplayName', 'Query point');
	plot(axesHandle, closestPoint(1), closestPoint(2), 'r*', 'DisplayName', 'Closest point');
	plot(axesHandle, [queryPoint(1) closestPoint(1)], [queryPoint(2) closestPoint(2)], 'r-', ...
		'DisplayName', sprintf('Offset %.3f m', lateralOffset));
	xlabel(axesHandle, 'X [m]');
	ylabel(axesHandle, 'Y [m]');
	legend(axesHandle, 'Location', 'best');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
