function [heights, slopes, isOffGrid] = fcn_VD_roadSurfaceGridHeights(roadSurface, stPoints, options)
%% fcn_VD_roadSurfaceGridHeights
% The road's height at each point, and its slopes, from the road's grid of
% heights and nothing else. This is the part of fcn_VD_roadSurface that a
% simulation asks for thousands of times a second: no friction, no surface
% normals, no conversion from X and Y.
%
% Between grid lines the height is interpolated in both directions
% (bilinear), from the four corners of the grid cell the point is in. The
% slopes are those of the same surface, so height and slope never disagree.
%
% FORMAT:
%
%      [heights, slopes, isOffGrid] = fcn_VD_roadSurfaceGridHeights(roadSurface, stPoints, (FigNum=...))
%
% INPUTS:
%
%      roadSurface: a road structure of Type 'stGrid', see fcn_VD_roadSurface.
%      Used here: Stations (1 x S), Transverse (1 x T) and Heights (T x S).
%
%      stPoints: N x 2, [station transverse] in m.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: this function has no plot (see fcn_VD_plotRoadSurface); -1 is
%      fast mode, which skips the input checks. Default [].
%
% OUTPUTS:
%
%      heights: N x 1, m.
%
%      slopes: N x 2, the height's change per meter along the road and to its
%      left. On a grid line, the slope is that of the cell after it.
%
%      isOffGrid: N x 1, true for a point outside the grid. It gets the height
%      of the nearest edge, which no longer changes past that edge (slope 0).
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % The height in the middle of a road's right lane, 100 points
%      road = fcn_VD_fillStandardRoadSurface('washboard');
%      stPoints = [linspace(0,50,100)', -5.4*ones(100,1)];
%      heights = fcn_VD_roadSurfaceGridHeights(road, stPoints);
%
%     See the script: script_test_fcn_VD_roadSurfaceGridHeights
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadSurfaceGridHeights
%   % * First write (W190, Q422), from fcn_INTERNAL_heightInGrid of
%   %   fcn_VD_roadSurface, so that the suspension can call it directly

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	roadSurface
	stPoints
	options.FigNum = []
end

%% Debugging and Input checks
figNum = options.FigNum;
flag_max_speed = isequal(figNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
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
	if ~isstruct(roadSurface) || ~isscalar(roadSurface) || ~all(isfield(roadSurface, {'Stations','Transverse','Heights'}))
		error('fcn_VD_roadSurfaceGridHeights:roadSurface', 'roadSurface must be one structure with Stations, Transverse and Heights (Type ''stGrid'', see fcn_VD_roadSurface).');
	end
	isLines = @(lines) isnumeric(lines) && isvector(lines) && numel(lines) >= 2 && all(isfinite(lines(:))) && all(diff(lines(:)) > 0);
	if ~isLines(roadSurface.Stations) || ~isLines(roadSurface.Transverse) || ...
			~isequal(size(roadSurface.Heights), [numel(roadSurface.Transverse) numel(roadSurface.Stations)])
		error('fcn_VD_roadSurfaceGridHeights:grid', 'Stations and Transverse must each strictly increase, and Heights must have one row per transverse position and one column per station.');
	end
	if ~isnumeric(stPoints) || size(stPoints,2) ~= 2 || ~all(isfinite(stPoints(:)))
		error('fcn_VD_roadSurfaceGridHeights:stPoints', 'stPoints must be N x 2, [station transverse] in m, finite.');
	end
end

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
stationLines = roadSurface.Stations(:);
transverseLines = roadSurface.Transverse(:);
% A point off the grid is moved to the edge; past it the height no longer changes
stations = min(max(stPoints(:,1), stationLines(1)), stationLines(end));
transverse = min(max(stPoints(:,2), transverseLines(1)), transverseLines(end));
isOffStations = stations ~= stPoints(:,1);
isOffTransverse = transverse ~= stPoints(:,2);
isOffGrid = isOffStations | isOffTransverse;

% The cell, and how far across it the point is (0 to 1). A point on a line
% belongs to the cell after it
stationCell = fcn_INTERNAL_findCells(stations, stationLines);
transverseCell = fcn_INTERNAL_findCells(transverse, transverseLines);
cellLength = stationLines(stationCell + 1) - stationLines(stationCell);
cellWidth = transverseLines(transverseCell + 1) - transverseLines(transverseCell);
along = (stations - stationLines(stationCell))./cellLength;
across = (transverse - transverseLines(transverseCell))./cellWidth;

numTransverse = numel(transverseLines);
cornerIndex = transverseCell + (stationCell - 1)*numTransverse;
rightNear = reshape(roadSurface.Heights(cornerIndex), [], 1);                      % right: the smaller t
rightFar  = reshape(roadSurface.Heights(cornerIndex + numTransverse), [], 1);      % far: the larger station
leftNear  = reshape(roadSurface.Heights(cornerIndex + 1), [], 1);
leftFar   = reshape(roadSurface.Heights(cornerIndex + numTransverse + 1), [], 1);

heights = (1-along).*(1-across).*rightNear + along.*(1-across).*rightFar + (1-along).*across.*leftNear + along.*across.*leftFar;
slopes = [((1-across).*(rightFar - rightNear) + across.*(leftFar - leftNear))./cellLength, ...
	((1-along).*(leftNear - rightNear) + along.*(leftFar - rightFar))./cellWidth];
slopes(isOffStations,1) = 0;
slopes(isOffTransverse,2) = 0;

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (nothing to plot)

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

%% fcn_INTERNAL_findCells
function cells = fcn_INTERNAL_findCells(values, gridLines)
% The number of the last grid line at or before each value; the last line
% itself belongs to the last cell. MATLAB's discretize reads all the lines
% each time, which is slow for a few points on a long road, so for those the
% range is cut in half again and again until one cell is left
numValues = numel(values);
if numValues > 8
	cells = discretize(values, gridLines);
	return
end
cells = ones(numValues, 1);
for ith_value = 1:numValues
	first = 1;
	last = numel(gridLines);
	while last - first > 1
		middle = floor((first + last)/2);
		if gridLines(middle) <= values(ith_value)
			first = middle;
		else
			last = middle;
		end
	end
	cells(ith_value) = first;
end
end % Ends fcn_INTERNAL_findCells
