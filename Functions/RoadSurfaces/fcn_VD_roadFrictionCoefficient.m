function [frictionCoefficient, frictionRange, surfaceTable] = fcn_VD_roadFrictionCoefficient(surfaceName, options)
%% fcn_VD_roadFrictionCoefficient
% Gives a typical tire-road friction coefficient (mu) for a named road
% surface, and the range it usually falls in. It is a guide for choosing
% the friction input of a simulation: the road is an input to a
% simulation, not part of the vehicle (D052).
%
% The values are Sean Brennan's typical values (D052, 2026-12-04):
%   dry pavement about 0.75, wet about 0.45, snow 0.2 to 0.3, ice 0.05 to
%   0.1.
% Real values change a lot with the pavement (asphalt or concrete), on
% bridge decks, and with added surface texture; none of these is modeled
% yet (see Documents/Documentation_VDClass_RoadSurface.md and README
% "Vehicle and road parameters" D).
%
% FORMAT:
%
%      [frictionCoefficient, frictionRange, surfaceTable] = ...
%          fcn_VD_roadFrictionCoefficient(surfaceName, (FigNum=...))
%
% INPUTS:
%
%      surfaceName: one of 'dry', 'wet', 'snow', 'ice' (case ignored), or
%      'list' to print the table and return [] for the first two outputs.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to draw the ranges as bars. If -1, skips
%      input checks and plotting (fast mode). Default [] (no plot).
%
% OUTPUTS:
%
%      frictionCoefficient: the typical mu for that surface.
%
%      frictionRange: 1 x 2, [lowest highest] typical mu.
%
%      surfaceTable: a table of every surface (Surface, Typical, Low,
%      High, Note).
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      mu = fcn_VD_roadFrictionCoefficient('wet');     % 0.45
%      fcn_VD_roadFrictionCoefficient('list');         % prints the table
%
%     See the script: script_test_fcn_VD_roadFrictionCoefficient
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadFrictionCoefficient
%   % * First write (W036, D052)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadFrictionCoefficient
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Add pavement type (asphalt, concrete), bridge decks and texture, with
%   sources, when the road-surface structure exists (W030).

arguments
	surfaceName
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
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
	if ~(ischar(surfaceName) || isstring(surfaceName))
		error('fcn_VD_roadFrictionCoefficient:badName', ...
			'surfaceName must be text: dry, wet, snow, ice, or list.');
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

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
% ---- EDIT HERE: the one list of surfaces and their friction (D052) ----
surfaceTable = table( ...
	["dry"; "wet"; "snow"; "ice"], ...
	[0.75; 0.45; 0.25; 0.075], ...
	[0.75; 0.45; 0.20; 0.05], ...
	[0.75; 0.45; 0.30; 0.10], ...
	["Dry pavement (asphalt or concrete); Sean, D052"; ...
	 "Wet pavement; Sean, D052"; ...
	 "Snow-covered pavement, 0.2 to 0.3; Sean, D052"; ...
	 "Icy pavement, 0.05 to 0.1; Sean, D052"], ...
	'VariableNames', {'Surface','Typical','Low','High','Note'});
% ---- end of EDIT HERE ----

thisName = lower(string(surfaceName));
if thisName == "list"
	frictionCoefficient = [];
	frictionRange = [];
	if ~flag_max_speed
		disp(surfaceTable);
		fprintf(1,'Values change with pavement type, bridge decks and surface texture (not modeled yet).\n');
	end
else
	rowIndex = find(surfaceTable.Surface == thisName, 1);
	if isempty(rowIndex)
		error('fcn_VD_roadFrictionCoefficient:unknownSurface', ...
			'Unknown surface ''%s''. Known: %s.', thisName, strjoin(surfaceTable.Surface', ', '));
	end
	frictionCoefficient = surfaceTable.Typical(rowIndex);
	frictionRange = [surfaceTable.Low(rowIndex) surfaceTable.High(rowIndex)];
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	nSurfaces = height(surfaceTable);
	for ith_surface = 1:nSurfaces
		plot(axesHandle, [surfaceTable.Low(ith_surface) surfaceTable.High(ith_surface)], [ith_surface ith_surface], '-', 'LineWidth', 8, 'Color', [0.6 0.75 0.95]);
		plot(axesHandle, surfaceTable.Typical(ith_surface), ith_surface, 'ko', 'MarkerFaceColor', 'k');
	end
	set(axesHandle, 'YTick', 1:nSurfaces, 'YTickLabel', surfaceTable.Surface, 'YLim', [0.5 nSurfaces+0.5], 'XLim', [0 1]);
	xlabel(axesHandle,'Tire-road friction coefficient \mu (unitless)');
	ylabel(axesHandle,'Road surface');
	title(axesHandle,'Typical friction coefficients (dot: typical value; bar: usual range)');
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
