function slip_angle = fcn_VD_dt7dofSlipAngles(U,V,r,steering_angle,vehicle)
%% fcn_VD_dt7dofSlipAngles
%   This function computes Slip Angles/Lateral Slip for front left,
%   rear left, rear right and front right wheels (README C5's order).
%   It uses double-track vehicle model.
%
%   Coordinate System: ISO
%
% FORMAT:
%
%   slip_angle = fcn_VD_dt7dofSlipAngles(U,V,r,steering_angle,vehicle)
%
% INPUTS:
%
%   U: Longitudinal velocity [m/s]
%   V: Lateral velocity [m/s]
%   r: Yaw rate [rad/s]
%   steering_angle: A 4x1 vector of steering angles [rad]
%   [Front Left; Rear Left; Rear Right; Front Right]
%   vehicle: MATLAB structure containing vehicle properties
%
% OUTPUTS:
%
%   slip_angle: A 4x1 vector of slip-angles [rad]
%   [Front Left; Rear Left; Rear Right; Front Right]
%
% This function was written on 2021/05/16 by Satya Prasad
% Questions or comments? szm888@psu.edu
%

% REVISION HISTORY:
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSlipAngles
%   % * Renamed from fcn_VD_dtSlipAngle so the name points to its folder (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSlipAngles
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSlipAngles
%   % * Wheels in README C5's order FL RL RR FR (W018, D223), through
%   %   fcn_VD_dt7dofWheelVelocities; only the header changed here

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
    fcn_DebugTools_checkInputsToFunctions(U, 'positive_1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(V, '1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(r, '1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(steering_angle, '1column_of_numbers', 4);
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
wheel_velocity = fcn_VD_dt7dofWheelVelocities(U,V,r,vehicle); % calculate wheel velocities
slip_angle = atan(wheel_velocity(:,2)./wheel_velocity(:,1))-steering_angle; % calculate slip angles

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