function wheelAccelerations = fcn_VD_suspensionWheelAccelerations(suspensionForces, tireForces, corners, options)
%% fcn_VD_suspensionWheelAccelerations
% How fast each wheel speeds up or slows down on its way up: the road pushes
% it up, the suspension and its weight push it down:
%
%      mt*ztDotDot = tire force - suspension force - mt*g
%
% The wheel moves straight up and down here. It is the same in every model,
% whatever the body does.
%
% FORMAT:
%
%      wheelAccelerations = fcn_VD_suspensionWheelAccelerations(suspensionForces, tireForces, corners, (FigNum=...))
%
% INPUTS:
%
%      suspensionForces: N x 1, N, from fcn_VD_suspensionForces.
%
%      tireForces: N x 1, N, from fcn_VD_suspensionTireForces.
%
%      corners: the structure from fcn_VD_fillSuspensionCorners, with one row
%      per wheel (or one row for all). Every wheel needs a mass above 0.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: this function has no plot; -1 is fast mode, which skips the
%      input checks. Default [].
%
% OUTPUTS:
%
%      wheelAccelerations: N x 1, m/s^2, up.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % A wheel in the air, its spring at rest length
%      corner = fcn_VD_fillSuspensionCorners(306);
%      acceleration = fcn_VD_suspensionWheelAccelerations(306*9.81, 0, corner);
%
%     See the script: script_test_fcn_VD_suspensionWheelAccelerations
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionWheelAccelerations
%   % * First write (W190, D336)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	suspensionForces
	tireForces
	corners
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
	isFiniteColumn = @(value) isnumeric(value) && iscolumn(value) && ~isempty(value) && all(isfinite(value));
	if ~isFiniteColumn(suspensionForces) || ~isFiniteColumn(tireForces) || numel(suspensionForces) ~= numel(tireForces)
		error('fcn_VD_suspensionWheelAccelerations:forces', 'suspensionForces and tireForces must be columns of finite numbers, in N, equally long.');
	end
	if ~isstruct(corners) || ~isscalar(corners) || ~isfield(corners, 'WheelMasses') || ~any(numel(corners.WheelMasses) == [1 numel(tireForces)]) || any(corners.WheelMasses <= 0)
		error('fcn_VD_suspensionWheelAccelerations:corners', 'corners must be the structure from fcn_VD_fillSuspensionCorners, with one row for all wheels or one per wheel, and WheelMasses above 0.');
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
wheelAccelerations = (tireForces - suspensionForces)./corners.WheelMasses - corners.Gravity;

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
