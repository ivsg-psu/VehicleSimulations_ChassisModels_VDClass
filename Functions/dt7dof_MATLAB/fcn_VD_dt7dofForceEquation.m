function acceleration = fcn_VD_dt7dofForceEquation(wheel_force,wheel_torque,...
    steering_angle,vehicle,road_properties)
%% fcn_VD_dt7dofForceEquation
%   This function calculates accelerations.
%
% FORMAT:
%
%   acceleration = fcn_VD_dt7dofForceEquation(wheel_force,wheel_torque,...
%                   steering_angle,vehicle,road_properties)
%
% INPUTS:
%
%   wheel_force: A 4x2 matrix of tire forces. Column-1 is X-direction and
%   Column-2 is Y-direction.
%   [Front Left; Rear Left; Rear Right; Front Right]
%   wheel_torque: A 4x1 vector of wheel torque.
%   [Front Left; Rear Left; Rear Right; Front Right]
%   steering_angle: A 4x1 vector of steering angles. [rad]
%   [Front Left; Rear Left; Rear Right; Front Right]
%   vehicle: MATLAB structure containing vehicle properties.
%   road_properties: MATLAB structure containing road properties.
%
% OUTPUTS:
%
%   acceleration: A 7x1 vector of accelerations.
%   [longitudinal acceleration; lateral acceleration; yaw acceleration;
%   wheel angular acceleration[FL; RL; RR; FR]]
%
% This function was written on 2021/05/21 by Satya Prasad
% Questions or comments? szm888@psu.edu
%

% REVISION HISTORY:
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofForceEquation
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofForceEquation
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofForceEquation
%   % * Wheels in README C5's order FL RL RR FR (W018, D223): the yaw
%   %   moment's left/right and front/rear sums follow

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

%% Check input arguments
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
    if 5~=nargin
        error('Incorrect number of input arguments.')
    end

    % Check the inputs
    fcn_DebugTools_checkInputsToFunctions(wheel_force, '2column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(wheel_torque, '1column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(steering_angle, '1column_of_numbers', 4);
end

%% Calculate accelerations
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
g = 9.81; % [m/s^2]
body_force = fcn_VD_dt7dofWheel2BodyCoordinates(wheel_force,steering_angle); % find body forces
% Force and torque balance on the vehicle body
ax = sum(body_force(:,1))/vehicle.m-g*cos(road_properties.bank_angle)*sin(road_properties.grade); % longitudinal acceleration
ay = sum(body_force(:,2))/vehicle.m+g*sin(road_properties.bank_angle); % lateral acceleration
% Rows [FL; RL; RR; FR] (README C5): left 1 and 2, right 3 and 4; front 1 and 4, rear 2 and 3
drdt = (((vehicle.d/2)*(-body_force(1,1)-body_force(2,1)+body_force(3,1)+body_force(4,1)))+...
    (vehicle.a*sum(body_force([1,4],2)))-(vehicle.b*sum(body_force([2,3],2))))/vehicle.Izz; % yaw acceleration
% Torque balance on vehicle's wheels
domegadt = (wheel_torque-vehicle.Re.*wheel_force(:,1))./vehicle.Iw; % angular acceleration of wheel

acceleration = [ax; ay; drdt; domegadt];

%% Any debugging?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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

end