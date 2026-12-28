function damperShapes = fcn_VD_plotDamperPoints(damperElongation, options)
%% fcn_VD_plotDamperPoints
% The points to plot to draw a damper (a "shock") beside or inside a spring,
% seen from the side. A damper is a rod sliding inside a tube: the rod
% stands on the tire's center, the tube hangs from the car's body. As the
% suspension moves, neither changes its length; one slides in the other.
%
%       DrawStyle="patch"            DrawStyle="line"
%           _______                      _______
%          |       |  tube, fixed       |       |  box open at the bottom,
%          |       |  to the body       |  ___  |  fixed to the body
%          |_______|                    |   |   |
%            |   |                          |      piston: a T,
%            |___|    rod, fixed            |      fixed to the tire
%                     to the tire
%
%       two filled rectangles,       two open lines
%       the tube in front
%
% The damper goes to one of three places next to the spring:
%
%       Position="inside"   along the spring's axis (default)
%       Position="right"    the spring stays above the tire's center, and the
%                           damper stands to the right of it
%       Position="split"    spring left, damper right, the pair together
%                           centered above the tire's center
%
% This function only makes the points. The caller chooses the colors and the
% place: add [x z] of the tire's center to every row, and SpringOffset to the
% x of the points from fcn_VD_plotSpringPoints. The number of points never
% changes with the elongation.
%
% FORMAT:
%
%      damperShapes = fcn_VD_plotDamperPoints(damperElongation, ...
%          (DrawStyle=...), (Position=...), (NominalHeight=...), ...
%          (CoilWidth=...), (DamperWidth=...), (FigNum=...))
%
% INPUTS:
%
%      damperElongation: one number, how much longer the damper is than its
%      nominal height, in m: the same number as the spring's elongation.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      DrawStyle: "patch" (default) or "line", see above.
%
%      Position: "inside" (default), "right" or "split", see above. The
%      two defaults are Sean's choice (Q413, Q414): compact, still clear,
%      and how most cars are built.
%
%      NominalHeight: the height from end to end at zero elongation, in m.
%      Default 0.3, as in fcn_VD_plotSpringPoints; use the spring's value.
%
%      CoilWidth: the width of the spring beside it, in m, which sets how far
%      apart the two stand. Default: half of NominalHeight, as in
%      fcn_VD_plotSpringPoints; use the spring's value.
%
%      DamperWidth: the tube's width, in m. Default: 40% of CoilWidth, so it
%      fits inside the coils.
%
%      FigNum: [] (default) plots nothing. A number plots the damper in that
%      figure's current axes, without clearing them. -1 is fast mode: input
%      checks are skipped and nothing is plotted.
%
% OUTPUTS:
%
%      damperShapes: a structure with fields
%          LowerPoints    : 4 x 2, [across up] in m: the rod's corners, or
%                           the piston's line
%          UpperPoints    : 4 x 2, [across up] in m: the tube's corners, or
%                           the open box's line. Draw it after LowerPoints,
%                           so the rod disappears into the tube
%          SpringOffset   : how far to move the spring to the right, in m
%          DamperOffset   : how far the damper stands to the right, in m;
%                           already in the points
%          IsWithinStroke : true while the drawing is right. false when the
%                           damper is so short that the rod sticks out of
%                           the tube's top, or so long that they come apart
%                           (at -32% and +36% of NominalHeight)
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      damperShapes = fcn_VD_plotDamperPoints(-0.05);    % compressed 5 cm
%      patch(damperShapes.LowerPoints(:,1), damperShapes.LowerPoints(:,2), [0.3 0.45 0.1]);
%      patch(damperShapes.UpperPoints(:,1), damperShapes.UpperPoints(:,2), [0.5 0.7 0.2]);
%
%     See the script: script_test_fcn_VD_plotDamperPoints
%     for a full test suite.
%
% This function was written on 2026_12_28 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotDamperPoints
%   % * First write (W181, D321), for the suspension animations

% TO-DO:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	damperElongation
	options.DrawStyle = "patch"
	options.Position = "inside"
	options.NominalHeight = 0.3
	options.CoilWidth = []      % [] is half of NominalHeight
	options.DamperWidth = []    % [] is 40% of CoilWidth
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
nominalHeight = options.NominalHeight;
coilWidth = options.CoilWidth;
damperWidth = options.DamperWidth;

if flag_check_inputs
	isFiniteScalar = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
	isOneOf = @(value, names) (ischar(value) || (isstring(value) && isscalar(value))) && any(strcmp(value, names));
	if ~isFiniteScalar(nominalHeight) || nominalHeight <= 0
		error('fcn_VD_plotDamperPoints:nominalHeight', 'NominalHeight must be one number of meters, more than 0.');
	end
	if ~isempty(coilWidth) && (~isFiniteScalar(coilWidth) || coilWidth <= 0)
		error('fcn_VD_plotDamperPoints:coilWidth', 'CoilWidth must be one number of meters, more than 0.');
	end
	if ~isempty(damperWidth) && (~isFiniteScalar(damperWidth) || damperWidth <= 0)
		error('fcn_VD_plotDamperPoints:damperWidth', 'DamperWidth must be one number of meters, more than 0.');
	end
	if ~isOneOf(options.DrawStyle, ["patch" "line"])
		error('fcn_VD_plotDamperPoints:drawStyle', 'DrawStyle must be "patch" or "line".');
	end
	if ~isOneOf(options.Position, ["inside" "right" "split"])
		error('fcn_VD_plotDamperPoints:position', 'Position must be "inside", "right" or "split".');
	end
	if ~isFiniteScalar(damperElongation) || damperElongation <= -nominalHeight
		error('fcn_VD_plotDamperPoints:damperElongation', ...
			'damperElongation must be one finite number of meters (the damper at ONE moment), more than -NominalHeight.');
	end
	if ~isempty(figNum) && ~(isFiniteScalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
		error('fcn_VD_plotDamperPoints:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
	end
end

if isempty(coilWidth)
	coilWidth = nominalHeight/2;
end
if isempty(damperWidth)
	damperWidth = 0.4*coilWidth;
end

% Does user want to show the plots?
flag_do_plots = ~flag_max_speed && ~isempty(figNum);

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
% Where the spring and the damper stand
gapWidth = 0.25*coilWidth;                       % between the two, when side by side
switch options.Position
	case "inside"
		springOffset = 0;
		damperOffset = 0;
	case "right"
		springOffset = 0;
		damperOffset = coilWidth/2 + gapWidth + damperWidth/2;
	otherwise                                    % "split": the pair's outer edges are equally far from the center
		pairWidth = coilWidth + gapWidth + damperWidth;
		springOffset = -pairWidth/2 + coilWidth/2;
		damperOffset = pairWidth/2 - damperWidth/2;
end

% The two parts keep their lengths. At rest they overlap by a good third of
% the height, which leaves about as much room to shorten as to lengthen
partLength = 0.68*nominalHeight;
topHeight = nominalHeight + damperElongation;    % where the body is
tubeBottom = topHeight - partLength;
isWithinStroke = topHeight >= partLength && tubeBottom <= partLength;

halfWidth = damperWidth/2;
upperPoints = [-halfWidth tubeBottom; -halfWidth topHeight; halfWidth topHeight; halfWidth tubeBottom];
if strcmp(options.DrawStyle, "patch")
	rodHalfWidth = 0.55*halfWidth;
	lowerPoints = [-rodHalfWidth 0; -rodHalfWidth partLength; rodHalfWidth partLength; rodHalfWidth 0];
else
	pistonHalfWidth = 0.7*halfWidth;             % a little narrower than the box, so it is seen to slide
	lowerPoints = [0 0; 0 partLength; -pistonHalfWidth partLength; pistonHalfWidth partLength];
end

damperShapes.LowerPoints = lowerPoints + [damperOffset 0];
damperShapes.UpperPoints = upperPoints + [damperOffset 0];
damperShapes.SpringOffset = springOffset;
damperShapes.DamperOffset = damperOffset;
damperShapes.IsWithinStroke = isWithinStroke;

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
if flag_do_plots
	figHandle = figure(figNum);
	axesHandle = get(figHandle, 'CurrentAxes');
	if isempty(axesHandle)
		axesHandle = axes(figHandle);
		set(axesHandle, 'DataAspectRatio', [1 1 1]);   % equal scale, so the damper keeps its shape
		grid(axesHandle, 'on');
		box(axesHandle, 'on');
		xlabel(axesHandle, 'Across [m]');
		ylabel(axesHandle, 'Up [m]');
	end
	holdWasOn = ishold(axesHandle);
	hold(axesHandle, 'on');
	rodColor = [0.27 0.42 0.08];
	tubeColor = [0.47 0.67 0.19];
	if strcmp(options.DrawStyle, "patch")
		patch(axesHandle, damperShapes.LowerPoints(:,1), damperShapes.LowerPoints(:,2), rodColor);
		patch(axesHandle, damperShapes.UpperPoints(:,1), damperShapes.UpperPoints(:,2), tubeColor);
	else
		plot(axesHandle, damperShapes.LowerPoints(:,1), damperShapes.LowerPoints(:,2), '-', 'LineWidth', 2, 'Color', rodColor);
		plot(axesHandle, damperShapes.UpperPoints(:,1), damperShapes.UpperPoints(:,2), '-', 'LineWidth', 2, 'Color', tubeColor);
	end
	if ~holdWasOn
		hold(axesHandle, 'off');
	end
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

% (none)
