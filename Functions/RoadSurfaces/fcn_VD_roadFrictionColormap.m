function [colorMap, colorsAtValues, anchorTable] = fcn_VD_roadFrictionColormap(options)
%% fcn_VD_roadFrictionColormap
% A colormap for road friction whose colors look like the road: dry
% pavement is dark grey, wet pavement is a dark wet blue-grey, snow is
% white mixed with blue, and ice is almost white with a hint of blue (not
% pure white, so it still shows on a white page and in a legend). Sean's
% ASIDE, 2026-12-05 14:03.
%
% The colors are pinned to the typical friction of each surface in the
% project's one table of frictions, fcn_VD_roadFrictionCoefficient (D052),
% so if that table changes, the colors follow. Between surfaces the color
% changes smoothly (straight-line blending of red, green and blue).
%
% FORMAT:
%
%      [colorMap, colorsAtValues, anchorTable] = ...
%          fcn_VD_roadFrictionColormap((Name=Value...))
%
% INPUTS:
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      NumberOfColors: rows in the colormap, default 256.
%
%      FrictionLimits: [lowest highest] mu the colormap spans, default
%      [0 1]. Use the same numbers in clim, so each color means the mu it
%      was made for.
%
%      FrictionValues: mu values to color directly (any size), for example
%      the mu of each friction box, to fill it in its own color. Default []
%      (none).
%
%      FigNum: a figure number to draw the colormap with each surface
%      marked. If -1, skips input checks and plotting (fast mode). Default
%      [] (no plot).
%
% OUTPUTS:
%
%      colorMap: NumberOfColors x 3 RGB colors (0 to 1), from the lowest to
%      the highest mu; give it to colormap(axesHandle, colorMap).
%
%      colorsAtValues: numel(FrictionValues) x 3 RGB colors, one row per
%      value (in the order of FrictionValues(:)); values outside
%      FrictionLimits get the end colors.
%
%      anchorTable: a table of the pinned colors (Surface, Mu, Red, Green,
%      Blue), handy for a colorbar's tick labels.
%
% DEPENDENCIES:
%
%      fcn_VD_roadFrictionCoefficient (the typical mu of each surface)
%
% EXAMPLES:
%
%      colormap(axesHandle, fcn_VD_roadFrictionColormap); clim(axesHandle, [0 1]);
%      [~, boxColor] = fcn_VD_roadFrictionColormap(FrictionValues=0.3);
%
%     See the script: script_test_fcn_VD_roadFrictionColormap
%     for a full test suite.
%
% This function was written on 2026_12_05 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadFrictionColormap
%   % * First write (W048; Sean's ASIDE 2026-12-05 14:03)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadFrictionColormap
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (none)

arguments
	options.NumberOfColors (1,1) double {mustBeInteger, mustBePositive} = 256
	options.FrictionLimits (1,2) double = [0 1]
	options.FrictionValues double = []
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
	if ~(options.FrictionLimits(2) > options.FrictionLimits(1))
		error('fcn_VD_roadFrictionColormap:badLimits', ...
			'FrictionLimits must be [lowest highest] with highest > lowest.');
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
% ---- EDIT HERE: the pinned colors (RGB, 0 to 1), one per surface ----
% The mu of each surface comes from fcn_VD_roadFrictionCoefficient; only
% the colors live here. The ends (mu 0 and mu 1) carry the colors on past
% ice and past dry pavement.
anchorSurfaces = ["none (mu 0)"; "ice"; "snow"; "wet"; "dry"; "very grippy (mu 1)"];
anchorColors = [ ...
	0.95 0.98 1.00;   % mu 0: almost white, the faintest blue
	0.89 0.94 1.00;   % ice: almost white, barely blue
	0.68 0.83 0.96;   % snow: white mixed with blue
	0.30 0.45 0.62;   % wet: dark, wet blue-grey
	0.40 0.40 0.42;   % dry pavement: grey
	0.20 0.20 0.21];  % mu 1: dark grey
% ---- end of EDIT HERE ----
anchorMu = [0; ...
	fcn_VD_roadFrictionCoefficient('ice', FigNum=-1); ...
	fcn_VD_roadFrictionCoefficient('snow', FigNum=-1); ...
	fcn_VD_roadFrictionCoefficient('wet', FigNum=-1); ...
	fcn_VD_roadFrictionCoefficient('dry', FigNum=-1); ...
	1];
anchorTable = table(anchorSurfaces, anchorMu, anchorColors(:,1), anchorColors(:,2), anchorColors(:,3), ...
	'VariableNames', {'Surface','Mu','Red','Green','Blue'});

% Colormap rows: evenly spaced mu across FrictionLimits, colors blended
% between the pinned colors; beyond the ends, the end colors
muRows = linspace(options.FrictionLimits(1), options.FrictionLimits(2), options.NumberOfColors)';
colorMap = fcn_INTERNAL_colorsAt(muRows, anchorMu, anchorColors);

% Colors for the values asked for, clipped to the limits
colorsAtValues = zeros(0,3);
if ~isempty(options.FrictionValues)
	clippedValues = min(max(options.FrictionValues(:), options.FrictionLimits(1)), options.FrictionLimits(2));
	colorsAtValues = fcn_INTERNAL_colorsAt(clippedValues, anchorMu, anchorColors);
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	image(axesHandle, muRows, [0 1], repmat(reshape(colorMap, 1, [], 3), 2, 1, 1));
	set(axesHandle, 'YDir', 'normal', 'YTick', [], 'XLim', options.FrictionLimits, 'YLim', [-0.6 1.5]);
	for ith_anchor = 2:numel(anchorMu)-1
		plot(axesHandle, anchorMu(ith_anchor)*[1 1], [-0.1 1.1], 'k-', 'LineWidth', 1);
		text(axesHandle, anchorMu(ith_anchor), -0.3, sprintf('%s %.3g', anchorSurfaces(ith_anchor), anchorMu(ith_anchor)), ...
			'HorizontalAlignment', 'center');
	end
	xlabel(axesHandle, 'Tire-road friction coefficient \mu');
	title(axesHandle, 'Road friction colors: ice almost white, snow white-blue, wet blue-grey, dry grey');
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

%% fcn_INTERNAL_colorsAt
function colors = fcn_INTERNAL_colorsAt(muValues, anchorMu, anchorColors)
% Straight-line blend between the pinned colors; the end colors beyond them
colors = interp1(anchorMu, anchorColors, muValues, 'linear');
colors(muValues < anchorMu(1), :) = repmat(anchorColors(1,:), sum(muValues < anchorMu(1)), 1);
colors(muValues > anchorMu(end), :) = repmat(anchorColors(end,:), sum(muValues > anchorMu(end)), 1);
end % Ends fcn_INTERNAL_colorsAt
