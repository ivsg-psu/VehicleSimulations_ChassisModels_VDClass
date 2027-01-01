function slipAngles = fcn_VD_wheelsSlipAngles(U, V, r, steeringAngles, vehicle, options)
%% fcn_VD_wheelsSlipAngles
% Each tire's slip angle: the direction its wheel moves over the ground,
% minus the direction it points.
%
% Wheels: 2 rows [front; rear] for a single-track car, 4 rows [FL; RL; RR;
% FR] for a double-track car (README C5).
%
% FORMAT:
%
%      slipAngles = fcn_VD_wheelsSlipAngles( ...
%          U, V, r, steeringAngles, vehicle, (FigNum=...))
%
% INPUTS:
%
%      U, V, r: the car's forward and leftward speed [m/s], and its yaw
%      rate [rad/s], at the CG.
%
%      steeringAngles: N x 1, each wheel's steering angle [rad], positive
%      to the left. Its number of rows sets the number of wheels.
%
%      vehicle: a structure with a, b and, for 4 wheels, d [m].
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips the input checks (fast mode). Nothing is plotted.
%      Default [].
%
% OUTPUTS:
%
%      slipAngles: N x 1 [rad].
%
% DEPENDENCIES:
%
%      fcn_VD_wheelsVelocities
%
% EXAMPLES:
%
%      slipAngles = fcn_VD_wheelsSlipAngles(20, 0.3, 0.2, [0.05; 0], struct('a', 1.2, 'b', 1.4));
%
%     See the script: script_test_fcn_VD_wheelsSlipAngles
%     for a full test suite.
%
% The formulas were written by Satya Prasad (2021).
% This function was written on 2026_12_23 by
% S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsSlipAngles
%   % * First write (W172, Q391 B): one function in place of the twins
%   %   fcn_VD_st5dofSlipAngles and fcn_VD_dt7dofSlipAngles.
%   %   The formulas are theirs, unchanged
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsSlipAngles
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	U
	V
	r
	steeringAngles
	vehicle
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if flag_max_speed
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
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
	validateattributes(U, {'numeric'}, {'scalar','nonnegative','nonnan'}, mfilename, 'U');
	validateattributes(V, {'numeric'}, {'scalar','nonnan'}, mfilename, 'V');
	validateattributes(r, {'numeric'}, {'scalar','nonnan'}, mfilename, 'r');
	validateattributes(steeringAngles, {'numeric'}, {'column','nonnan'}, mfilename, 'steeringAngles');
	fcn_VD_wheelsLayout(numel(steeringAngles), vehicle);   % stops if either is wrong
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
wheelVelocities = fcn_VD_wheelsVelocities(U, V, r, numel(steeringAngles), vehicle, FigNum=-1);
slipAngles = atan(wheelVelocities(:,2)./wheelVelocities(:,1)) - steeringAngles;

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
% Nothing more is plotted here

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
