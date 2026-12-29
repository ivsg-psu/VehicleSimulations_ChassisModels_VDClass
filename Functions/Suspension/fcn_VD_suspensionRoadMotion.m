function [roadHeights, roadHeightRates, roadSlopes] = fcn_VD_suspensionRoadMotion(roadSurface, tirePositions, tireVelocities, options)
%% fcn_VD_suspensionRoadMotion
% The road's height under each tire, and how fast that height changes because
% the tire moves along the road: its slope times the tire's speed.
%
% The road is a separate item: a structure read by fcn_VD_roadSurface, for
% example a grid of heights along and across the road. To drive the same car
% over other ground, only that structure changes.
%
% FORMAT:
%
%      [roadHeights, roadHeightRates, roadSlopes] = fcn_VD_suspensionRoadMotion(...
%          roadSurface, tirePositions, tireVelocities, (InputCoordinates=...), (FigNum=...))
%
% INPUTS:
%
%      roadSurface: the road, see fcn_VD_roadSurface.
%
%      tirePositions: N x 2, where each tire touches the ground: [station
%      transverse] in m, or [X Y] with InputCoordinates="XY". One row per
%      wheel; a list of moments of one wheel works too.
%
%      tireVelocities: N x 2, or 1 x 2 for all: how fast these change, m/s,
%      in the same coordinates.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      InputCoordinates: "ST" (default) or "XY". "XY" takes longer, since each
%      position is first converted to station and transverse.
%
%      FigNum: this function has no plot (see fcn_VD_plotRoadSurface); -1 is
%      fast mode, which skips the input checks. Default [].
%
% OUTPUTS:
%
%      roadHeights: N x 1, m.
%
%      roadHeightRates: N x 1, m/s.
%
%      roadSlopes: N x 2, the height's change per meter along the road and to
%      its left.
%
% DEPENDENCIES:
%
%      fcn_VD_roadSurface
%      fcn_VD_roadSurfaceGridHeights
%
% EXAMPLES:
%
%      % Left and right wheel over a pothole that only the right one meets
%      road = fcn_VD_fillStandardRoadSurface('pothole');
%      [heights, rates] = fcn_VD_suspensionRoadMotion(road, [20 0.8; 20 -0.8], [15 0]);
%
%     See the script: script_test_fcn_VD_suspensionRoadMotion
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionRoadMotion
%   % * First write (W190, D332, D336)
%   % * Faster in fast mode: it reads a grid of heights directly (Q422)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	roadSurface
	tirePositions
	tireVelocities
	options.InputCoordinates = 'ST'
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
	if ~isnumeric(tirePositions) || size(tirePositions,2) ~= 2 || isempty(tirePositions) || ~all(isfinite(tirePositions(:)))
		error('fcn_VD_suspensionRoadMotion:tirePositions', 'tirePositions must be N x 2, [station transverse] or [X Y] in m, finite.');
	end
	if ~isnumeric(tireVelocities) || size(tireVelocities,2) ~= 2 || ~any(size(tireVelocities,1) == [1 size(tirePositions,1)]) || ~all(isfinite(tireVelocities(:)))
		error('fcn_VD_suspensionRoadMotion:tireVelocities', 'tireVelocities must be N x 2 or 1 x 2, in m/s, finite.');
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
% In fast mode the road is read in fast mode too; otherwise it checks itself
roadFigNum = [];
if flag_max_speed, roadFigNum = -1; end

inputIsST = strcmpi(options.InputCoordinates, 'ST');
if inputIsST && flag_max_speed && strcmpi(roadSurface.Type, 'stGrid')
	% The quick way, for a simulation: straight to the grid of heights
	[roadHeights, roadSlopes] = fcn_VD_roadSurfaceGridHeights(roadSurface, tirePositions, FigNum=-1);
	slopesHere = roadSlopes;
elseif inputIsST
	[roadHeights, ~, ~, roadSlopes] = fcn_VD_roadSurface(roadSurface, tirePositions, InputCoordinates="ST", FindFriction=false, FigNum=roadFigNum);
	slopesHere = roadSlopes;
else
	% The slopes to the east and to the north, from the surface's normal
	[roadHeights, surfaceNormals, ~, roadSlopes] = fcn_VD_roadSurface(roadSurface, tirePositions, InputCoordinates=options.InputCoordinates, FindFriction=false, FigNum=roadFigNum);
	slopesHere = -surfaceNormals(:,1:2)./surfaceNormals(:,3);
end
roadHeightRates = slopesHere(:,1).*tireVelocities(:,1) + slopesHere(:,2).*tireVelocities(:,2);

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
