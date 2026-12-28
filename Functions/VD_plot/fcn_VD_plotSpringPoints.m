function springPoints = fcn_VD_plotSpringPoints(springElongation, options)
%% fcn_VD_plotSpringPoints
% The points to plot, in order, to draw a coil spring seen from the side,
% as a zigzag. The spring stands upright: its bottom end is at (0,0) and its
% top end is straight above, at the nominal height plus the elongation:
%
%          |        top end, (0, NominalHeight + springElongation)
%          |        straight lead
%         __\
%        /          the coils: each one goes once to the right
%        \__        and once to the left
%           \
%         __/
%        /
%          |        straight lead
%          |        bottom end, (0,0)
%
% The coils take up all of the elongation. The two straight leads keep
% their length (each 10% of the nominal height) and the coils keep their
% width, as a real spring's nearly do.
%
% This function only makes the points. The caller chooses the color, the
% line width and the place: add [x z] of the bottom end to every row. The
% number of points depends only on NumCoils, so an animation can keep one
% line object and update its XData and YData.
%
% FORMAT:
%
%      springPoints = fcn_VD_plotSpringPoints(springElongation, ...
%          (NominalHeight=...), (CoilWidth=...), (NumCoils=...), (FigNum=...))
%
% INPUTS:
%
%      springElongation: one number, how much longer the spring is than its
%      nominal height, in m. Positive is stretched, negative is compressed,
%      0 is nominal. It must be more than -80% of NominalHeight: there the
%      coils are flat, with only the two leads left.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      NominalHeight: the height from end to end at zero elongation, in m.
%      Default 0.3 (a drawing choice, about one tire radius; not measured
%      from a vehicle).
%
%      CoilWidth: the coils' width, side to side, in m. Default: half of
%      NominalHeight.
%
%      NumCoils: how many coils to draw, a whole number, 1 or more.
%      Default 3. (These two defaults are Sean's choice, Q408: the coils
%      stay apart in a small panel, even when compressed by a third.)
%
%      FigNum: [] (default) plots nothing. A number plots the spring in
%      that figure's current axes, without clearing them. -1 is fast mode:
%      input checks are skipped and nothing is plotted.
%
% OUTPUTS:
%
%      springPoints: (2*NumCoils + 4) x 2, [across up] in m, from the
%      bottom end to the top end.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      springPoints = fcn_VD_plotSpringPoints(-0.05);    % compressed 5 cm
%      plot(springPoints(:,1), springPoints(:,2), 'LineWidth', 2);
%
%     See the script: script_test_fcn_VD_plotSpringPoints
%     for a full test suite.
%
% This function was written on 2026_12_27 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotSpringPoints
%   % * First write (W178), for the suspension animations

% TO-DO:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	springElongation
	options.NominalHeight = 0.3
	options.CoilWidth = []      % [] is half of NominalHeight
	options.NumCoils = 3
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

% Each straight lead's length, as a fraction of the nominal height
leadFraction = 0.1;

nominalHeight = options.NominalHeight;
numCoils = options.NumCoils;
coilWidth = options.CoilWidth;

if flag_check_inputs
	isFiniteScalar = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
	if ~isFiniteScalar(nominalHeight) || nominalHeight <= 0
		error('fcn_VD_plotSpringPoints:nominalHeight', 'NominalHeight must be one number of meters, more than 0.');
	end
	if ~isempty(coilWidth) && (~isFiniteScalar(coilWidth) || coilWidth <= 0)
		error('fcn_VD_plotSpringPoints:coilWidth', 'CoilWidth must be one number of meters, more than 0.');
	end
	if ~isFiniteScalar(numCoils) || numCoils < 1 || mod(numCoils,1) ~= 0
		error('fcn_VD_plotSpringPoints:numCoils', 'NumCoils must be a whole number, 1 or more.');
	end
	if ~isFiniteScalar(springElongation)
		error('fcn_VD_plotSpringPoints:springElongation', ...
			'springElongation must be one finite number of meters (the spring at ONE moment).');
	end
	if springElongation <= -(1 - 2*leadFraction)*nominalHeight
		error('fcn_VD_plotSpringPoints:tooShort', ...
			'The spring cannot be drawn this short: springElongation is %g m, and must be more than %g m (coils flat).', ...
			springElongation, -(1 - 2*leadFraction)*nominalHeight);
	end
	if ~isempty(figNum) && ~(isFiniteScalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
		error('fcn_VD_plotSpringPoints:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
	end
end

if isempty(coilWidth)
	coilWidth = nominalHeight/2;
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
springHeight = nominalHeight + springElongation;
leadLength = leadFraction*nominalHeight;
coilsHeight = springHeight - 2*leadLength;   % the part that stretches

% The zigzag's corners: two per coil, right then left, evenly spaced up the
% coils. The first and last sit half a step in from the leads, so the wire
% crosses the center line at the coils' two ends.
numCorners = 2*numCoils;
cornerNumbers = (1:numCorners)';
cornerSides = -(-1).^cornerNumbers;          % +1, -1, +1, ...: right, left, right, ...
cornersAcross = coilWidth/2*cornerSides;
cornersUp = leadLength + coilsHeight*(cornerNumbers - 0.5)/numCorners;

springPoints = [ ...
	0 0; ...                                 % bottom end
	0 leadLength; ...                        % top of the bottom lead
	cornersAcross cornersUp; ...
	0 springHeight - leadLength; ...         % bottom of the top lead
	0 springHeight];                         % top end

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
		set(axesHandle, 'DataAspectRatio', [1 1 1]);   % equal scale, so the spring keeps its shape
		grid(axesHandle, 'on');
		box(axesHandle, 'on');
		xlabel(axesHandle, 'Across [m]');
		ylabel(axesHandle, 'Up [m]');
	end
	holdWasOn = ishold(axesHandle);
	hold(axesHandle, 'on');
	plot(axesHandle, springPoints(:,1), springPoints(:,2), '-', 'LineWidth', 2, ...
		'DisplayName', sprintf('elongation %+.3g m', springElongation));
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
