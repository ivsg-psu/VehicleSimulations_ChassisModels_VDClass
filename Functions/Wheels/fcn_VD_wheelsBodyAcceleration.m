function acceleration = fcn_VD_wheelsBodyAcceleration(wheelForces, wheelTorques, steeringAngles, vehicle, roadProperties, options)
%% fcn_VD_wheelsBodyAcceleration
% The accelerations that the tires' forces, the road's grade and bank, and
% the wheel torques give the car and its wheels (Newton's and Euler's
% equations; no drag).
%
% Wheels: 2 rows [front; rear] for a single-track car, 4 rows [FL; RL; RR;
% FR] for a double-track car (README C5).
%
% FORMAT:
%
%      acceleration = fcn_VD_wheelsBodyAcceleration( ...
%          wheelForces, wheelTorques, steeringAngles, vehicle, roadProperties, (FigNum=...))
%
% INPUTS:
%
%      wheelForces: N x 2, each tire's force [along the wheel, to its left]
%      [N].
%
%      wheelTorques: N x 1 [N-m], positive drives.
%
%      steeringAngles: N x 1, each wheel's steering angle [rad], positive
%      to the left. Its number of rows sets the number of wheels.
%
%      vehicle: a structure with m, Izz, a, b, Re, Iw (the last two one or
%      one per wheel) and, for 4 wheels, d.
%
%      roadProperties: a structure with grade and bank_angle [rad].
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips the input checks (fast mode). Nothing is plotted.
%      Default [].
%
% OUTPUTS:
%
%      acceleration: (3 + N) x 1, [forward [m/s^2]; leftward [m/s^2]; yaw
%      [rad/s^2]; each wheel's spin [rad/s^2]].
%
% DEPENDENCIES:
%
%      fcn_VD_wheelsForcesToBody
%      fcn_VD_wheelsLayout
%
% EXAMPLES:
%
%      acceleration = fcn_VD_wheelsBodyAcceleration([200 3000; 100 2500], [100; 20], [0.05; 0], ...
%          struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2), struct('grade', 0, 'bank_angle', 0));
%
%     See the script: script_test_fcn_VD_wheelsBodyAcceleration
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
% - In fcn_VD_wheelsBodyAcceleration
%   % * First write (W172, Q391 B): one function in place of the twins
%   %   fcn_VD_st5dofForceEquation and fcn_VD_dt7dofForceEquation.
%   %   The formulas are theirs, unchanged
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsBodyAcceleration
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	wheelForces
	wheelTorques
	steeringAngles
	vehicle
	roadProperties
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
	validateattributes(steeringAngles, {'numeric'}, {'column','nonnan'}, mfilename, 'steeringAngles');
	validateattributes(wheelForces, {'numeric'}, {'2d','nonnan','size',[numel(steeringAngles) 2]}, mfilename, 'wheelForces');
	validateattributes(wheelTorques, {'numeric'}, {'column','nonnan','numel',numel(steeringAngles)}, mfilename, 'wheelTorques');
	fcn_VD_wheelsLayout(numel(steeringAngles), vehicle);   % stops if either is wrong
	if ~isstruct(roadProperties) || ~all(isfield(roadProperties, {'grade','bank_angle'}))
		error('fcn_VD_wheelsBodyAcceleration:road', 'roadProperties must be a structure with the fields grade and bank_angle [rad].');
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
g = 9.81; % [m/s^2]
wheelLayout = fcn_VD_wheelsLayout(numel(steeringAngles), vehicle, FigNum=-1);
isFront = wheelLayout.IsFront;
bodyForces = fcn_VD_wheelsForcesToBody(wheelForces, steeringAngles, FigNum=-1);

ax = sum(bodyForces(:,1))/vehicle.m - g*cos(roadProperties.bank_angle)*sin(roadProperties.grade);
ay = sum(bodyForces(:,2))/vehicle.m + g*sin(roadProperties.bank_angle);
% The yaw moment: the right wheels' forward forces less the left ones', at
% half the track width; the front axle's sideways force ahead of the CG; the
% rear one's behind it
halfTrack = max(wheelLayout.Y);
yawAcceleration = (halfTrack*sum(-wheelLayout.Side.*bodyForces(:,1)) + vehicle.a*sum(bodyForces(isFront,2)) ...
	- vehicle.b*sum(bodyForces(~isFront,2)))/vehicle.Izz;
spinAccelerations = (wheelTorques - vehicle.Re(:).*wheelForces(:,1))./vehicle.Iw(:);
acceleration = [ax; ay; yawAcceleration; spinAccelerations];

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
