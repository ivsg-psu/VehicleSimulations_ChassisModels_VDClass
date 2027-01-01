function [dydt, acceleration] = fcn_VD_dt7dofModelForController(t,y,steering_angle,wheel_torque,...
    vehicle,road_properties,friction_coefficient,type_of_transfer,previous_acceleration)
%% fcn_VD_dt7dofModelForController
%   This function sets-up a 7-DoF Double-Track vehicle model using Brush
%   tire model.
%
% FORMAT:
%
%   [dydt, acceleration] = fcn_VD_dt7dofModelForController(t,y,steering_angle,wheel_torque,...
%   vehicle,road_properties,friction_coefficient,type_of_transfer,(previous_acceleration))
%   dydt ~ [dUdt; dVdt; drdt; domegadt; dXdt; dYdt; dPhidt];
%
% INPUTS:
%
%   t: A number indicating time corresponding to y.
%   y: A 10x1 vector of velocities and pose. [U; V; r; omega; X; Y; Phi]
%   steering_angle: A 4x1 vector of steering angle.
%   wheel_torque: A 4x1 vector of wheel torques.
%   vehicle: MATLAB structure containing vehicle properties.
%   road_properties: MATLAB structure containing road properties.
%   friction_coefficient: A 4x1 vector of friction coefficients.
%   [Front Left; Rear Left; Rear Right; Front Right]
%   type_of_transfer: To decide type of load transfer.
%       'both': both longitudinal and lateral weight transfer
%       'longitudinal': Only longitudinal weight transfer
%       'default': No weight transfer. Any string argument will give this result.
%   previous_acceleration: (OPTIONAL) the longitudinal and lateral
%       accelerations of the time step before, 2x1, m/s^2: they set the
%       load transfer. Use [0; 0] in the first step. Without this input
%       the model takes them from global variables, as it did until
%       2026-12-23, warns once, and can be changed by an earlier run.
%
% OUTPUTS:
%
%   dydt: A 10x1 vector of accelerations and velocities.
%
%   acceleration (second output): the accelerations at time t, 7x1:
%   [longitudinal; lateral (m/s^2); yaw; 4 wheels (rad/s^2)]. Give acceleration(1:2)
%   back as previous_acceleration in the next time step.
%
% DEPENDENCIES:
%
%   fcn_DebugTools_checkInputsToFunctions
%   fcn_VD_body2GlobalCoordinatesDerivatives
%   fcn_VD_tireBrushForces
%   fcn_VD_wheelsBodyAcceleration
%   fcn_VD_wheelsNormalForces
%   fcn_VD_wheelsSlipAngles
%   fcn_VD_wheelsSlipRatios
%   fcn_VD_wheelsStateEquation
%
% EXAMPLES:
%
%   See the script:
%   script_test_fcn_VD_dt7dofModelForController for a full
%   test suite.
%
% This function was written on 2021/07/07 by Satya Prasad
% Questions or comments? szm888@psu.edu
%

% REVISION HISTORY:
%
% 2021_07_07 by Satya Prasad, szm888@psu.edu
% - In fcn_VD_dt7dofModelForController
%   % * First write of function
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofModelForController
%   % * Calls fcn_VD_body2GlobalCoordinatesDerivatives instead of the
%   %   deprecated fcn_VD_Body2GlobalCoordinates, whose input check now
%   %   rejects a column pose; same rotation (W035)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofModelForController
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofModelForController
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofModelForController
%   % * Wheels in README C5's order FL RL RR FR (W018, D223); the code
%   %   works through the part functions, so only the header changed
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofModelForController
%   % * The last step's acceleration goes in as previous_acceleration and
%   %   comes out as a second output (W135): the model keeps no memory, so
%   %   one run cannot change the next. Calls without it work as before,
%   %   and warn once
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofModelForController
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   dt7dof ones (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofModelForController
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

%% Debugging and Input checks
flag_do_debug = 0; % Flag to plot the results for debugging
flag_check_inputs = 1; % Flag to perform input checking
% Input checks and debugging can be switched off from outside, for
% long runs: setenv('MATLABFLAG_VD_FLAG_CHECK_INPUTS','0') and
% setenv('MATLABFLAG_VD_FLAG_DO_DEBUG','0') (IVSG template; Q121)
MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
    flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
    flag_check_inputs  = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
end

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1, 'STARTING function: %s, in file: %s\n', st(1).name, st(1).file);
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
    % Are there the right number of inputs?
    if nargin<8
        error('Incorrect number of input arguments.')
    end

    % Check the inputs
    fcn_DebugTools_checkInputsToFunctions(t, 'positive_1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(y, '1column_of_numbers', 10);
    fcn_DebugTools_checkInputsToFunctions(steering_angle, '1column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(wheel_torque, '1column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(friction_coefficient, '1column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(type_of_transfer, '_of_char_strings');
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
% Implement 7-DoF Vehicle Model
U = y(1); % longitudinal velocity [m/s]
V = y(2); % lateral velocity [m/s]
r = y(3); % yaw rate [rad/s]
omega = y(4:7); % angular velocity of wheels [rad/s]
pose  = y(8:10); % position and orientation of the vehicle

%% Slips
% Slip Angle/Lateral Slip
slip_angle = fcn_VD_wheelsSlipAngles(U,V,r,steering_angle,vehicle);
% Wheel Slip/Longitudinal Slip
wheel_slip = fcn_VD_wheelsSlipRatios(U,V,r,omega,steering_angle,vehicle);

%% Normal Forces
% Load transfer is calculated from the acceleration of the previous time-step
flag_old_way = nargin<=8 || isempty(previous_acceleration);
flag_first_call = false;
if flag_old_way
    [previous_acceleration, flag_first_call] = fcn_INTERNAL_oldWayAcceleration();
end
normal_force = fcn_VD_wheelsNormalForces(previous_acceleration(1:2),vehicle,...
    road_properties,type_of_transfer, NumberOfWheels=4);

%% Tire Forces
tire_force = fcn_VD_tireBrushForces(slip_angle,wheel_slip,normal_force,...
    friction_coefficient,vehicle);

%% Newtonian Dynamics
acceleration = fcn_VD_wheelsBodyAcceleration(tire_force,wheel_torque,...
    steering_angle,vehicle,road_properties);
DvelDt = fcn_VD_wheelsStateEquation(t,y(1:7),acceleration);
if flag_old_way && flag_first_call
    fcn_INTERNAL_oldWaySave(acceleration);
end

%% Body2Global coordinates
% (fcn_VD_Body2GlobalCoordinates is deprecated, and its input check now
% rejects a column pose; its replacement does the same rotation, W035)
DposeDt = fcn_VD_body2GlobalCoordinatesDerivatives(pose, [U; V; r], -1);

%% Write to output
dydt = [DvelDt; DposeDt];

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
    fprintf(1, 'ENDING function: %s, in file: %s\n\n', st(1).name, st(1).file);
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

%% fcn_INTERNAL_oldWayAcceleration
function [previous_acceleration, flag_first_call] = fcn_INTERNAL_oldWayAcceleration()
% The way until 2026-12-23, for callers that do not give
% previous_acceleration: the caller sets the global flag_update to true
% before each Runge-Kutta step, and the acceleration travels in the global
% global_acceleration. The model then remembers the run before: start each
% run with global_acceleration = zeros
global flag_update global_acceleration %#ok<GVMIS>
persistent delayed_acceleration flag_warned
if isempty(flag_warned)
	warning('VDClass:deprecatedCall', ['fcn_VD_dt7dofModelForController was called without previous_acceleration, so it takes the last ' ...
		'step''s acceleration from global variables, and one run can change the next. Give it as the last input: ' ...
		'[dydt, acceleration] = fcn_VD_dt7dofModelForController(..., type_of_transfer, previous_acceleration). To silence: warning(''off'', ''VDClass:deprecatedCall'')']);
	flag_warned = true;
end
flag_first_call = flag_update;
if flag_update
	delayed_acceleration = global_acceleration;
end
previous_acceleration = delayed_acceleration;
end % Ends fcn_INTERNAL_oldWayAcceleration

%% fcn_INTERNAL_oldWaySave
function fcn_INTERNAL_oldWaySave(acceleration)
% Saves this step's acceleration for the next step, on the step's first
% call only
global flag_update global_acceleration %#ok<GVMIS>
global_acceleration = acceleration;
flag_update = false;
end % Ends fcn_INTERNAL_oldWaySave
