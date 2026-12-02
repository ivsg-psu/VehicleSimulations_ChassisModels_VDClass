function [lateralOffset, closestPoint, pathHeading, segmentIndex] = fcn_VD_pathLateralOffset(queryPoint, referencePath, options)
%% fcn_VD_pathLateralOffset
% Finds how far a reference path is to the side of a point. The point is
% projected onto the nearest segment of the path (a polyline), and the
% signed distance from the point to the path is measured at right angles
% to that segment.
%
% Sign convention (ISO, z up): the offset is POSITIVE when the path lies to
% the LEFT of the point, looking along the path's direction of travel. A
% vehicle whose look-ahead point is to the right of the path therefore sees
% a positive offset and should steer left (positive steering angle).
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
%      lateralOffset: signed distance from queryPoint to the path, in
%      meters, positive when the path is to the left (see above).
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

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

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

if flag_check_inputs
	if size(referencePath,1) < 2
		error('fcn_VD_pathLateralOffset:shortPath', 'referencePath needs at least 2 points.');
	end
	if any(~isfinite(referencePath(:))) || any(~isfinite(queryPoint))
		error('fcn_VD_pathLateralOffset:notFinite', 'Inputs must be finite numbers.');
	end
end

flag_do_plots = ~isempty(options.FigNum) && ~flag_max_speed;

%% Main code starts here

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

% Signed offset: the path-minus-point vector, measured along the path's
% LEFT normal [-uy, ux]. Positive means the path is to the left.
pathMinusPoint = closestPoint - queryPoint;
leftNormal = [-unitDirection(2), unitDirection(1)];
lateralOffset = sum(pathMinusPoint .* leftNormal);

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
