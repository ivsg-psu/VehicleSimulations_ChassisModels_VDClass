function slipRatios = fcn_VD_wheelsSlipRatios(U, V, r, wheelSpeeds, steeringAngles, vehicle, options)
%% fcn_VD_wheelsSlipRatios
% Each tire's slip ratio, (R omega - Vw)/Vw, with Vw the wheel's speed
% along its own heading: 0 rolling freely, negative braking, -1 locked.
% It is held between -1 and 1, and is 0 for a wheel moving backward.
%
% Wheels: 2 rows [front; rear] for a single-track car, 4 rows [FL; RL; RR;
% FR] for a double-track car (README C5).
%
% FORMAT:
%
%      slipRatios = fcn_VD_wheelsSlipRatios( ...
%          U, V, r, wheelSpeeds, steeringAngles, vehicle, (FigNum=...))
%
% INPUTS:
%
%      U, V, r: the car's forward and leftward speed [m/s], and its yaw
%      rate [rad/s], at the CG.
%
%      wheelSpeeds: N x 1, each wheel's spin speed [rad/s].
%
%      steeringAngles: N x 1, each wheel's steering angle [rad], positive
%      to the left. Its number of rows sets the number of wheels.
%
%      vehicle: a structure with a, b, Re (the rolling radius [m], one or
%      one per wheel) and, for 4 wheels, d [m].
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips the input checks (fast mode). Nothing is plotted.
%      Default [].
%
% OUTPUTS:
%
%      slipRatios: N x 1 [-].
%
% DEPENDENCIES:
%
%      fcn_VD_wheelsVelocities
%
% EXAMPLES:
%
%      slipRatios = fcn_VD_wheelsSlipRatios(20, 0, 0, [60; 66], [0; 0], struct('a', 1.2, 'b', 1.4, 'Re', 0.3));
%
%     See the script: script_test_fcn_VD_wheelsSlipRatios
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
% - In fcn_VD_wheelsSlipRatios
%   % * First write (W172, Q391 B): one function in place of the twins
%   %   fcn_VD_st5dofWheelSlips and fcn_VD_dt7dofWheelSlips.
%   %   The formulas are theirs, unchanged
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsSlipRatios
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	U
	V
	r
	wheelSpeeds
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
	validateattributes(wheelSpeeds, {'numeric'}, {'column','nonnan','numel',numel(steeringAngles)}, mfilename, 'wheelSpeeds');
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
numberOfWheels = numel(steeringAngles);
wheelVelocities = fcn_VD_wheelsVelocities(U, V, r, numberOfWheels, vehicle, FigNum=-1);
speedAlongWheel = wheelVelocities(:,1).*cos(steeringAngles) + wheelVelocities(:,2).*sin(steeringAngles);
speedAlongWheel(0==speedAlongWheel) = eps;   % to avoid division by zero

rollingRadii = vehicle.Re(:).*ones(numberOfWheels, 1);
slipRatios = zeros(numberOfWheels, 1);
forward = speedAlongWheel > 0;
slipRatios(forward) = (rollingRadii(forward).*wheelSpeeds(forward) - speedAlongWheel(forward))./speedAlongWheel(forward);
slipRatios = min(max(slipRatios, -1), 1);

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
