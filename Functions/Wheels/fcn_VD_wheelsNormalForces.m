function normalForces = fcn_VD_wheelsNormalForces(acceleration, vehicle, roadProperties, loadTransfer, options)
%% fcn_VD_wheelsNormalForces
% The load on each wheel: its share of the weight on this grade and bank,
% plus the load that the car's accelerations move between the wheels
% (quasi-static: no suspension motion).
%
% Wheels: 2 rows [front; rear] for a single-track car, 4 rows [FL; RL; RR;
% FR] for a double-track car (README C5).
%
% An unknown name for the load transfer stops with an error, and so does
% "both" for a single-track car, which has no left and right (B021). The
% old functions gave the loads without any transfer, and said nothing.
%
% FORMAT:
%
%      normalForces = fcn_VD_wheelsNormalForces( ...
%          acceleration, vehicle, roadProperties, loadTransfer, (FigNum=...))
%
% INPUTS:
%
%      acceleration: 2 x 1, [forward; leftward] [m/s^2].
%
%      vehicle: a structure with m [kg], a, b, L, h_cg [m] and, for 4
%      wheels, d [m].
%
%      roadProperties: a structure with grade and bank_angle [rad].
%
%      loadTransfer: "both" (front to rear and side to side, 4 wheels
%      only), "longitudinal" (front to rear), or "none" ("default" is an
%      older name for it). Upper or lower case.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      NumberOfWheels: 2 or 4. Default []: from vehicle.Model ("st5dof"
%      or "dt7dof", as fcn_VD_brushModelParameters writes it), or, without
%      that field, the number of values in vehicle.Ca.
%
%      FigNum: -1 skips the input checks (fast mode). Nothing is plotted.
%      Default [].
%
% OUTPUTS:
%
%      normalForces: N x 1 [N]. A wheel's load can come out below zero: the
%      wheel would have lifted. The callers decide what to do about it.
%
% DEPENDENCIES:
%
%      fcn_VD_wheelsLayout
%
% EXAMPLES:
%
%      car = struct('m', 1500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5);
%      normalForces = fcn_VD_wheelsNormalForces([-5; 0], car, ...
%          struct('grade', 0, 'bank_angle', 0), "longitudinal", NumberOfWheels=4);
%
%     See the script: script_test_fcn_VD_wheelsNormalForces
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
% - In fcn_VD_wheelsNormalForces
%   % * First write (W172, Q391 B): one function in place of the twins
%   %   fcn_VD_st5dofNormalForces and fcn_VD_dt7dofNormalForces.
%   %   The formulas are theirs, unchanged
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsNormalForces
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	acceleration
	vehicle
	roadProperties
	loadTransfer
	options.NumberOfWheels = []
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
	validateattributes(acceleration, {'numeric'}, {'column','nonnan','numel',2}, mfilename, 'acceleration');
	if ~isstruct(vehicle) || ~all(isfield(vehicle, {'m','a','b','L','h_cg'}))
		error('fcn_VD_wheelsNormalForces:vehicle', 'vehicle must be a structure with the fields m, a, b, L and h_cg.');
	end
	if ~isstruct(roadProperties) || ~all(isfield(roadProperties, {'grade','bank_angle'}))
		error('fcn_VD_wheelsNormalForces:road', 'roadProperties must be a structure with the fields grade and bank_angle [rad].');
	end
	if ~ischar(loadTransfer) && ~isstring(loadTransfer)
		error('fcn_VD_wheelsNormalForces:loadTransfer', 'loadTransfer must be text.');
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
numberOfWheels = options.NumberOfWheels;
if isempty(numberOfWheels)
	if isfield(vehicle, 'Model') && any(strcmpi(vehicle.Model, {'st5dof','dt7dof'}))
		numberOfWheels = 2 + 2*strcmpi(vehicle.Model, 'dt7dof');
	elseif isfield(vehicle, 'Ca') && any(numel(vehicle.Ca)==[2 4])
		numberOfWheels = numel(vehicle.Ca);
	else
		error('fcn_VD_wheelsNormalForces:numberOfWheels', 'The vehicle does not say how many wheels it has: give NumberOfWheels, 2 or 4.');
	end
end
wheelLayout = fcn_VD_wheelsLayout(numberOfWheels, vehicle);
isFront = wheelLayout.IsFront;
side = wheelLayout.Side;
loadShare = wheelLayout.LoadShare;

% Always checked, also in fast mode: a wrong name would give wrong loads
% without a word (B021)
movesFrontToRear = any(strcmpi(loadTransfer, {'both','longitudinal'}));
movesSideToSide = strcmpi(loadTransfer, 'both');
if ~movesFrontToRear && ~any(strcmpi(loadTransfer, {'none','default'}))
	error('fcn_VD_wheelsNormalForces:loadTransfer', 'loadTransfer "%s" is not known: use "both", "longitudinal" or "none".', loadTransfer);
end
if movesSideToSide && numberOfWheels==2
	error('fcn_VD_wheelsNormalForces:loadTransfer', 'A single-track car has no left and right, so loadTransfer cannot be "both": use "longitudinal" or "none".');
end

% The weight's part into the road, on this grade and bank
g = 9.81; % [m/s^2]
weightIntoRoad = vehicle.m*g*cos(roadProperties.bank_angle)*cos(roadProperties.grade);
normalForces = loadShare.*(weightIntoRoad*(isFront*(vehicle.b - vehicle.h_cg*tan(roadProperties.grade)) ...
	+ ~isFront*(vehicle.a + vehicle.h_cg*tan(roadProperties.grade)))/vehicle.L);

% Side to side: each axle takes its share of the roll moment
if numberOfWheels==4
	axleShare = (isFront*vehicle.b + ~isFront*vehicle.a)/vehicle.L;
	normalForces = normalForces + vehicle.m*g*sin(roadProperties.bank_angle)*(vehicle.h_cg/vehicle.d)*side.*axleShare;
end

% The load that the accelerations move
if movesFrontToRear
	normalForces = normalForces + vehicle.m*acceleration(1)*(vehicle.h_cg/vehicle.L)*(loadShare.*(~isFront - isFront));
end
if movesSideToSide
	normalForces = normalForces - vehicle.m*acceleration(2)*(vehicle.h_cg/vehicle.d)*side.*axleShare;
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
