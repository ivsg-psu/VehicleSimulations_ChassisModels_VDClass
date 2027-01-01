function wheel_torque = fcn_VD_dt7dofVelocityController(longitudinal_velocity,...
                        target_longitudinal_velocity,controller)
%% fcn_VD_dt7dofVelocityController
%   This function computes wheel torque depending on the current 
%   longitudinal velocity and desired longitudinal velocity of the vehicle.
%
% FORMAT:
%
%   wheel_torque = fcn_VD_dt7dofVelocityController(longitudinal_velocity,...
%                   target_longitudinal_velocity,controller)
%
% INPUTS:
%
%   longitudinal_velocity: Longitudinal velocity of the vehicle [m/s].
%   target_longitudinal_velocity: Desired longitudinal velocity of the vehicle [m/s].
%   controller: MATLAB structure containing controller parameters:
%       velocity_Pgain (N-m per m/s) and, if wanted, MaxDriveTorque and
%       MaxBrakeTorque (N-m, one wheel; defaults 200 and 400).
%
% OUTPUTS:
%
%   wheel_torque: A 4x1 vector of wheel torque [Nm]
%   [Front Left; Rear Left; Rear Right; Front Right]
%
% DEPENDENCIES:
%
%   fcn_VD_dt7dofControllerLimit
%   fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%   See the script:
%   script_test_fcn_VD_dt7dofVelocityController for a full
%   test suite.
%
% This function was written on 2021/08/12 by Satya Prasad
% Questions or comments? szm888@psu.edu
%

% REVISION HISTORY:
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofVelocityController
%   % * Renamed from fcn_VD_velocityController so the name points to its folder (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofVelocityController
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofVelocityController
%   % * Wheels in README C5's order FL RL RR FR (W018, D223): the rear
%   %   (driven) wheels are now slots 2 and 3
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofVelocityController
%   % * The torque limits are controller settings (W135), 200 and 400 N-m
%   %   when not given, as before
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofVelocityController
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
    if 3~=nargin
        error('Incorrect number of input arguments.')
    end
    
    % Check the inputs
    fcn_DebugTools_checkInputsToFunctions(longitudinal_velocity, 'positive_1column_of_numbers', 1);
    fcn_DebugTools_checkInputsToFunctions(target_longitudinal_velocity, 'positive_1column_of_numbers', 1);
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
% Calculate Wheel Torque
Kp = controller.velocity_Pgain; % proportional gain

wheel_torque = Kp*(target_longitudinal_velocity-longitudinal_velocity)*[0; 1; 1; 0];   % rear wheels drive: [FL; RL; RR; FR] (README C5)

% Saturation, each wheel (controller.MaxDriveTorque and MaxBrakeTorque; 200
% and 400 N-m when not given)
max_drive_torque = fcn_VD_dt7dofControllerLimit(controller, "MaxDriveTorque", FigNum=-1);
max_brake_torque = fcn_VD_dt7dofControllerLimit(controller, "MaxBrakeTorque", FigNum=-1);
wheel_torque(max_drive_torque<wheel_torque)  = max_drive_torque;
wheel_torque(-max_brake_torque>wheel_torque) = -max_brake_torque;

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