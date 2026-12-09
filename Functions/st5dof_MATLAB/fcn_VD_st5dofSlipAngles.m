function slip_angles = fcn_VD_st5dofSlipAngles(U, V, r, steering_angle, vehicle)
%% fcn_VD_st5dofSlipAngles
%
%   This function computes slip-angles for front and rear wheels. It
%   uses a single-track/bicycle model.
%
%   Coordinate System: ISO
%
% FORMAT:
%
%   slip_angles = fcn_VD_st5dofSlipAngles(U, V, r, steering_angle, vehicle)
%
% INPUTS:
%
%   U: Longitudinal velocity [m/s]
%
%   V: Lateral velocity [m/s]
%
%   r: Yaw rate [rad/s]
%
%   steering_angle: A 2x1 vector of steering angles [rad] [Front; Rear]
%   vehicle: MATLAB structure containing vehicle properties
%
% OUTPUTS:
%
%   slip_angles: A 2x1 vector containing slip-angles of front and rear wheels [rad]
%
% This function was written on 2021/08/13 by Satya Prasad
% Questions or comments? szm888@psu.edu

% REVISION HISTORY:
%
% 2021_08_13 by Satya Prasad, szm888@psu.edu
% - In fcn_VD_stSlipAngle
%   % * First write of function
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_stSlipAngle
%   % * Calls fcn_VD_st2dofWheelVelocities (the renamed
%   %   fcn_VD_stWheelVelocity, which no longer exists), so the function
%   %   runs again; same wheel velocities (W035)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofSlipAngles
%   % * Renamed from fcn_VD_stSlipAngle so the name points to its folder (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofSlipAngles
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
    if 5 ~= nargin
        error('Incorrect number of input arguments.')
    end
    
    % Check the inputs
    fcn_DebugTools_checkInputsToFunctions(U, 'positive_1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(V, '1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(r, '1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(steering_angle, '1column_of_numbers', 2);
end

%% Calculate Slip-Angles
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Wheel velocities. fcn_VD_stWheelVelocity was renamed (now
% fcn_VD_st2dofWheelVelocities, which takes the newer parameter names), so
% the old a and b are passed under those names (W035, 2026-12-02)
wheel_velocity = fcn_VD_st2dofWheelVelocities(U,V,r, ...
    struct('DistancesWheelbase', vehicle.a + vehicle.b, 'DistancesCGFromRearAxle', vehicle.b), -1);
slip_angles    = atan(wheel_velocity(:,2)./wheel_velocity(:,1))-steering_angle; % Slip angle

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