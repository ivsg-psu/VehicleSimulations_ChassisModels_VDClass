function degreeAxes = fcn_VD_plotAddDegreeAxis(axesHandle, options)
%% fcn_VD_plotAddDegreeAxis
% Adds a second axis that shows an angle plot's radians in degrees: the
% plot is drawn and labeled in radians (the repo's standard), and the same
% span appears in degrees on the right (for a y axis) or on top (for an x
% axis), so a reader who thinks in degrees reads them off directly (card
% #44, W126; Sean, 2026-12-17, D173: "The standard is to use radians";
% D187, Q220 C: every angle gets degrees beside it).
%
% How: a see-through axes laid exactly over axesHandle, showing only the
% one axis, whose limits are the radian limits times 180/pi. It follows
% the plot when its limits, scale or position change (zoom included). It
% takes no clicks, so the plot below stays interactive. It is tagged
% 'demoPanels_tile', so the demo navigator (fcn_VD_demoPanels) deletes it
% with a step's other tiles before the next step is drawn.
%
% FORMAT:
%
%      degreeAxes = fcn_VD_plotAddDegreeAxis(axesHandle, (Axis=...), ...
%          (Label=...), (FigNum=...))
%
% INPUTS:
%
%      axesHandle: the axes of the angle plot, drawn in radians.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Axis: 'y' (default) for a degree axis on the right, or 'x' for one
%      on top (the plot's title then moves above it).
%
%      Label: the degree axis's label. Default: the radian axis's label
%      with "rad" changed to "deg" (e.g. 'Steering [rad]' gives
%      'Steering [deg]'), or 'deg' if it has none.
%
%      FigNum: -1 skips the input checks (fast mode). Default [].
%
% OUTPUTS:
%
%      degreeAxes: the handle of the degree axes.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      plot(axesHandle, timeHistory, steeringRadians);
%      ylabel(axesHandle, 'Steering [rad]');
%      fcn_VD_plotAddDegreeAxis(axesHandle);
%
%     See the script: script_test_fcn_VD_plotAddDegreeAxis
%     for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotAddDegreeAxis
%   % * First write (card #44, W126, D187)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotAddDegreeAxis
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	axesHandle
	options.Axis = 'y'
	options.Label = []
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
	if ~isscalar(axesHandle) || ~isgraphics(axesHandle, 'axes')
		error('fcn_VD_plotAddDegreeAxis:badAxes', 'axesHandle must be the handle of one axes.');
	end
	if ~any(strcmpi(options.Axis, {'x','y'}))
		error('fcn_VD_plotAddDegreeAxis:badAxis', 'Axis must be ''x'' or ''y''.');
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
flagYAxis = strcmpi(options.Axis, 'y');
if flagYAxis
	radianLabelHandle = get(axesHandle, 'YLabel');
else
	radianLabelHandle = get(axesHandle, 'XLabel');
end
radianLabel = get(radianLabelHandle, 'String');
if isempty(options.Label)
	if isempty(radianLabel)
		degreeLabel = 'deg';
	else
		degreeLabel = regexprep(char(radianLabel), 'rad', 'deg');
	end
else
	degreeLabel = options.Label;
end
labelLook = {'Interpreter', get(radianLabelHandle, 'Interpreter'), 'FontSize', get(radianLabelHandle, 'FontSize')};

% A plot that already has its degree axis (a plotting function called
% again into the same axes, to overlay more lines) keeps that one: only
% its label and limits are brought up to date
appdataName = ['degreeAxes_' lower(options.Axis)];
if isappdata(axesHandle, appdataName) && isvalid(getappdata(axesHandle, appdataName))
	degreeAxes = getappdata(axesHandle, appdataName);
	if flagYAxis
		ylabel(degreeAxes, degreeLabel, labelLook{:});
	else
		xlabel(degreeAxes, degreeLabel, labelLook{:});
	end
	fcn_INTERNAL_follow(axesHandle, degreeAxes, flagYAxis);
	return
end

% The see-through axes, laid over the plot, taking no clicks
degreeAxes = axes(get(axesHandle, 'Parent'), 'Units', get(axesHandle, 'Units'), ...
	'Color', 'none', 'HitTest', 'off', 'PickableParts', 'none', 'Box', 'off', ...
	'Tag', 'demoPanels_tile', 'HandleVisibility', 'off', 'FontSize', get(axesHandle, 'FontSize'));
set(degreeAxes, 'InnerPosition', get(axesHandle, 'InnerPosition'));
if flagYAxis
	set(degreeAxes, 'YAxisLocation', 'right', 'XTick', [], 'XColor', 'none');
	ylabel(degreeAxes, degreeLabel, labelLook{:});
else
	set(degreeAxes, 'XAxisLocation', 'top', 'YTick', [], 'YColor', 'none');
	xlabel(degreeAxes, degreeLabel, labelLook{:});
	% The plot's title would sit on the top axis's numbers: it moves up,
	% above the degree axis
	plotTitle = get(axesHandle, 'Title');
	if ~isempty(get(plotTitle, 'String'))
		title(degreeAxes, get(plotTitle, 'String'), 'Interpreter', get(plotTitle, 'Interpreter'), ...
			'FontSize', get(plotTitle, 'FontSize'), 'FontWeight', get(plotTitle, 'FontWeight'));
		title(axesHandle, '');
	end
end
setappdata(axesHandle, appdataName, degreeAxes);
fcn_INTERNAL_follow(axesHandle, degreeAxes, flagYAxis);

% Follow the plot: its limits, scale and place. The listeners go with the
% degree axes when it is deleted.
listeners = [ ...
	addlistener(axesHandle, 'XLim', 'PostSet', @(~,~) fcn_INTERNAL_follow(axesHandle, degreeAxes, flagYAxis)); ...
	addlistener(axesHandle, 'YLim', 'PostSet', @(~,~) fcn_INTERNAL_follow(axesHandle, degreeAxes, flagYAxis)); ...
	addlistener(axesHandle, 'XScale', 'PostSet', @(~,~) fcn_INTERNAL_follow(axesHandle, degreeAxes, flagYAxis)); ...
	addlistener(axesHandle, 'YScale', 'PostSet', @(~,~) fcn_INTERNAL_follow(axesHandle, degreeAxes, flagYAxis)); ...
	addlistener(axesHandle, 'InnerPosition', 'PostSet', @(~,~) fcn_INTERNAL_follow(axesHandle, degreeAxes, flagYAxis)); ...
	addlistener(axesHandle, 'Visible', 'PostSet', @(~,~) fcn_INTERNAL_follow(axesHandle, degreeAxes, flagYAxis))];
set(degreeAxes, 'DeleteFcn', @(~,~) delete(listeners));
% The plot's own axes stays the current one, so later plotting lands there
parentFigure = ancestor(axesHandle, 'figure');
if ~isempty(parentFigure)
	set(parentFigure, 'CurrentAxes', axesHandle);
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

%% fcn_INTERNAL_follow
function fcn_INTERNAL_follow(axesHandle, degreeAxes, flagYAxis)
% Copies the plot's limits (times 180/pi), scale, place and visibility to
% the degree axes
if ~isvalid(degreeAxes) || ~isvalid(axesHandle)
	return
end
set(degreeAxes, 'Units', get(axesHandle, 'Units'));
set(degreeAxes, 'InnerPosition', get(axesHandle, 'InnerPosition'), 'Visible', get(axesHandle, 'Visible'));
if flagYAxis
	set(degreeAxes, 'YScale', get(axesHandle, 'YScale'), 'YLim', get(axesHandle, 'YLim')*180/pi, ...
		'XLim', get(axesHandle, 'XLim'), 'XScale', get(axesHandle, 'XScale'));
else
	set(degreeAxes, 'XScale', get(axesHandle, 'XScale'), 'XLim', get(axesHandle, 'XLim')*180/pi, ...
		'YLim', get(axesHandle, 'YLim'), 'YScale', get(axesHandle, 'YScale'));
end
end % Ends fcn_INTERNAL_follow
