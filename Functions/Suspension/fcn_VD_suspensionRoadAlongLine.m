function [lineRoad, roadPath] = fcn_VD_suspensionRoadAlongLine(road, transversePosition, options)
%% fcn_VD_suspensionRoadAlongLine
% The road along one line of travel, for a model whose tires all drive on that
% line: a quarter-car, or the front and rear wheel of one side of a car. Or along
% several lines, one per wheel, for a car that is seen from the rear.
%
% It takes that line out of a road with many lines across, so that smoothing
% the road for a tire (TireRadius) takes a fraction of the time. A list of the
% road's corners works too. Before the first corner and after the last, the
% road goes on level for 1000 m.
%
% FORMAT:
%
%      [lineRoad, roadPath] = fcn_VD_suspensionRoadAlongLine(road, transversePosition, (TireRadius=...), (FigNum=...))
%
% INPUTS:
%
%      road: N x 2, [station height] in m: the road's corners, joined by
%      straight lines, stations strictly increasing. Or a road structure, as
%      fcn_VD_roadSurface reads it. For M lines, the list may be N x (1 + M),
%      with a height for each line.
%
%      transversePosition: where the tires drive across the road, m to the
%      left of its reference centerline: one number, or 1 x M, one per line. For
%      a list, the numbers only say which line is where.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      TireRadius: [] (default) keeps the road as it is. A number, in m,
%      smooths it: a circle of that radius rolls over it once
%      (fcn_VD_roadSurfaceTireEnvelope).
%
%      FigNum: this function has no plot; -1 is fast mode, which skips the
%      input checks. Default [].
%
% OUTPUTS:
%
%      lineRoad: a road structure of Type 'stGrid', for
%      fcn_VD_suspensionRoadMotion. For one line, with two transverse lines, 1 m
%      to each side of transversePosition, with the same heights; for several,
%      with those lines.
%
%      roadPath: K x 2, [station height] in m: the road along the line, not
%      smoothed. For M lines K x (1 + M), in the order of transversePosition.
%
% DEPENDENCIES:
%
%      fcn_VD_roadSurface
%      fcn_VD_roadSurfaceTireEnvelope
%
% EXAMPLES:
%
%      % The line of the right wheels through the pothole road, smoothed for a tire
%      road = fcn_VD_fillStandardRoadSurface('pothole');
%      lineRoad = fcn_VD_suspensionRoadAlongLine(road, -6.3, TireRadius=0.3);
%
%      % A left and a right wheel; only the right one meets a bump
%      lineRoad = fcn_VD_suspensionRoadAlongLine([0 0 0; 3 0 0; 3.5 0 0.05; 4 0 0], [0.76 -0.76]);
%
%     See the script: script_test_fcn_VD_suspensionRoadAlongLine
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionRoadAlongLine
%   % * First write (W187), from fcn_VD_suspensionQuarterCarFlexibleTire, so
%   %   that the half-car can use it too
%   % * Several lines at once, for a left and a right wheel (W191)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	road
	transversePosition
	options.TireRadius = []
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
	if isstruct(road)
		fcn_VD_roadSurface(road, [0 0], InputCoordinates="ST", FigNum=[]);          % the road checks itself
	elseif ~isnumeric(road) || size(road,1) < 2 || ~any(size(road,2) == [2, 1 + numel(transversePosition)]) || ~all(isfinite(road(:))) || any(diff(road(:,1)) <= 0)
		error('fcn_VD_suspensionRoadAlongLine:road', 'road must be N x 2, [station height] in m (or N x (1 + M), with a height for each of M lines), with two or more rows and strictly increasing stations; or a road structure (see fcn_VD_roadSurface).');
	end
	if ~isnumeric(transversePosition) || ~isrow(transversePosition) || ~all(isfinite(transversePosition)) || numel(unique(transversePosition)) < numel(transversePosition)
		error('fcn_VD_suspensionRoadAlongLine:transversePosition', 'transversePosition must be one finite number of meters, or a row of them, all different.');
	end
	if ~isempty(options.TireRadius) && (~isnumeric(options.TireRadius) || ~isscalar(options.TireRadius) || ~isfinite(options.TireRadius) || options.TireRadius <= 0)
		error('fcn_VD_suspensionRoadAlongLine:tireRadius', 'TireRadius must be empty, or one number of meters, more than 0.');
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
levelLength = 1000;                                          % m, before the first corner and after the last
numLines = numel(transversePosition);
if isstruct(road)
	stations = 0;                                            % flat ground has no stations of its own
	if isfield(road, 'Stations')
		stations = road.Stations(:);
	end
	stations = [stations(1) - levelLength; stations; stations(end) + levelLength];
	roadPath = [stations zeros(numel(stations), numLines)];
	for ith_line = 1:numLines
		roadPath(:,1 + ith_line) = fcn_VD_roadSurface(road, [stations, transversePosition(ith_line)*ones(numel(stations),1)], ...
			InputCoordinates="ST", FindFriction=false, FigNum=-1);
	end
else
	if size(road,2) == 2
		road = road(:, [1 2*ones(1,numLines)]);              % the same height on every line
	end
	roadPath = [road(1,1) - levelLength, road(1,2:end); road; road(end,1) + levelLength, road(end,2:end)];
end

if numLines == 1
	gridLines = transversePosition + [-1 1];
	gridHeights = repmat(roadPath(:,2)', 2, 1);
else
	[gridLines, lineOrder] = sort(transversePosition);       % a grid's lines go from right to left
	gridHeights = roadPath(:, 1 + lineOrder)';
end
lineRoad = struct('Type', 'stGrid', 'Stations', roadPath(:,1)', 'Transverse', gridLines, 'Heights', gridHeights);
if ~isempty(options.TireRadius)
	lineRoad = fcn_VD_roadSurfaceTireEnvelope(lineRoad, options.TireRadius, FigNum=-1);
end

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
