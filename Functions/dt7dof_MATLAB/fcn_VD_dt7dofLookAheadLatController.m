function steering_angle = fcn_VD_dt7dofLookAheadLatController(pose,...
                            target_lookAhead_pose,controller)
%% fcn_VD_dt7dofLookAheadLatController
%   This function computes steering angle depending on the current pose of
%   the vehicle and desired trajectory to be traversed. It keeps no memory:
%   the same inputs always give the same angle. The dynamics of a steering
%   actuator are added after it, with a function such as
%   fcn_VD_controllerSubsystemSteeringFirstOrder.
%
% FORMAT:
%
%   steering_angle = fcn_VD_dt7dofLookAheadLatController(pose,...
%                       target_lookAhead_pose,controller)
%
% INPUTS:
%
%   pose: A 3x1 vector of current vehicle pose [X; Y; Phi]
%   target_lookAhead_pose: A 3x1 vector of target pose at a look ahead
%   distance defined by controller.
%   controller: MATLAB structure containing controller parameters:
%       look_ahead_distance (m), steering_Pgain (rad/m) and, if wanted,
%       MaxSteeringAngle (rad; default 30 degrees).
%
% OUTPUTS:
%
%   steering_angle: A 4x1 vector of steering angles [rad]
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
%   script_test_fcn_VD_dt7dofLookAheadLatController for a full
%   test suite.
%
% This function was written on 2021/07/12 by Satya Prasad
% Questions or comments? szm888@psu.edu
%
% Note: Decreasing look_ahead_distance will improve better tracking.

% REVISION HISTORY:
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofLookAheadLatController
%   % * Renamed from fcn_VD_lookAheadLatController so the name points to its folder (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofLookAheadLatController
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofLookAheadLatController
%   % * Steering in README C5's wheel order [FL; RL; RR; FR] (W018, D223)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofLookAheadLatController
%   % * The private filter is gone (W146): each call moved the angle halfway
%   %   to the command, kept in a persistent variable, so its time constant
%   %   changed with the time step and one run could change the next.
%   %   Actuator dynamics now come from the shared steering actuator.
%   % * The steering limit is a controller setting (W135), 30 degrees when
%   %   not given, as before
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofLookAheadLatController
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
    fcn_DebugTools_checkInputsToFunctions(pose, '1column_of_numbers', 3);
    fcn_DebugTools_checkInputsToFunctions(target_lookAhead_pose, '1column_of_numbers', 3);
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
% Calculate Steering Angle
Kp = controller.steering_Pgain; % proportional gain

% location of the vehicle if it continues in the same direction
lookAhead_pose = pose+...
    controller.look_ahead_distance*[cos(pose(3)); sin(pose(3)); 0];
% expected lateral offset error
lookAhead_lateral_offset = ...
    (target_lookAhead_pose(2)-lookAhead_pose(2))*cos(target_lookAhead_pose(3))-...
    (target_lookAhead_pose(1)-lookAhead_pose(1))*sin(target_lookAhead_pose(3));

% front steering angle: proportional control
delta_f = Kp*lookAhead_lateral_offset;

steering_angle = [delta_f; 0; 0; delta_f];   % [FL; RL; RR; FR] (README C5)

% Saturation (controller.MaxSteeringAngle, 30 degrees when not given)
max_steering_angle = fcn_VD_dt7dofControllerLimit(controller, "MaxSteeringAngle", FigNum=-1);
steering_angle(max_steering_angle<steering_angle) = max_steering_angle;
steering_angle(-max_steering_angle>steering_angle) = -max_steering_angle;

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