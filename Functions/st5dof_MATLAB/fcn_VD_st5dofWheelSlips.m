function wheel_slip = fcn_VD_st5dofWheelSlips(U,V,r,wheel_angular_velocity,...
                        steering_angle,vehicle)
%% fcn_VD_st5dofWheelSlips
%   This function computes Wheel Slip/Longitudinal Slip for front and rear wheels.
%   It uses single-track/bicycle vehicle model.
%
%   Coordinate System: ISO
%
% FORMAT:
%
%   wheel_slip = fcn_VD_st5dofWheelSlips(U,V,r,wheel_angular_velocity,...
%                   steering_angle,vehicle)
%
% INPUTS:
%
%   U: Longitudinal velocity [m/s]
%   V: Lateral velocity [m/s]
%   r: Yaw rate [rad/s]
%   wheel_angular_velocity: A 2x1 vector of wheel angular velocities [rad/s]
%   [Front; Rear]
%   steering_angle: A 2x1 vector of steering angles [rad]
%   [Front; Rear]
%   vehicle: MATLAB structure containing vehicle properties
%
% OUTPUTS:
%
%   wheel_slip: A 2x1 vector of wheel slip [No Units]
%   [Front; Rear]
%
% This function was written on 2021/08/13 by Satya Prasad
% Questions or comments? szm888@psu.edu

% REVISION HISTORY:
%
% 2021_08_13 by Satya Prasad, szm888@psu.edu
% - In fcn_VD_stWheelSlip
%   % * First write of function
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_stWheelSlip
%   % * Calls fcn_VD_st2dofWheelVelocities (the renamed
%   %   fcn_VD_stWheelVelocity, which no longer exists), so the function
%   %   runs again; same wheel velocities (W035)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofWheelSlips
%   % * Renamed from fcn_VD_stWheelSlip so the name points to its folder (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofWheelSlips
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)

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
    if 6~=nargin
        error('Incorrect number of input arguments.')
    end
    
    % Check the inputs
    fcn_DebugTools_checkInputsToFunctions(U, 'positive_1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(V, '1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(r, '1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(wheel_angular_velocity, '1column_of_numbers', 2);
    fcn_DebugTools_checkInputsToFunctions(steering_angle, '1column_of_numbers', 2);
end

%% Calculate Longitudinal Slip
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
wheel_slip = nan(2,1); % Initialize a variable

% Wheel velocities. fcn_VD_stWheelVelocity was renamed (now
% fcn_VD_st2dofWheelVelocities, which takes the newer parameter names), so
% the old a and b are passed under those names (W035, 2026-12-02)
wheel_velocity = fcn_VD_st2dofWheelVelocities(U,V,r, ...
    struct('DistancesWheelbase', vehicle.a + vehicle.b, 'DistancesCGFromRearAxle', vehicle.b), -1);
wheel_longitudinal_velocity = wheel_velocity(:,1).*cos(steering_angle)+...
                              wheel_velocity(:,2).*sin(steering_angle); % velocity of wheel along the wheel direction
wheel_longitudinal_velocity(0==wheel_longitudinal_velocity) = eps;

% Wheel-Slip calculation
wheel_slip(0>wheel_longitudinal_velocity) = 0;
% wheel slip is calculated only when the tire is moving in the direction it
% is pointed
target_indices = 0<wheel_longitudinal_velocity;
wheel_slip(target_indices) = (vehicle.Re.*wheel_angular_velocity(target_indices)-...
                              wheel_longitudinal_velocity(target_indices))./...
                              wheel_longitudinal_velocity(target_indices);

% Saturation
wheel_slip(1<wheel_slip)  = 1; % maximum wheel slip
wheel_slip(-1>wheel_slip) = -1; % minimum wheel slip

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