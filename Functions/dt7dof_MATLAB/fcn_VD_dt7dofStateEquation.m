function dydt = fcn_VD_dt7dofStateEquation(~,y,acceleration)
%% fcn_VD_dt7dofStateEquation
%   This function is a differential equation for longitudinal velocity,
%   lateral velocity, yaw rate, and angular velocities of wheels.
%
% FORMAT:
%
%   dydt = fcn_VD_dt7dofStateEquation(~,y,acceleration)
%   dydt ~ [dUdt; dVdt; drdt; domegadt];
%
% INPUTS:
%
%   y: A 7x1 vector of velocities in body coordinates.
%   [longitudinal velocity; lateral velocity; yaw rate; wheel angular
%   velocity[FL; RL; RR; FR]]
%   acceleration: A 7x1 vector of accelerations.
%   [longitudinal acceleration; lateral acceleration; yaw acceleration;
%   wheel angular acceleration[FL; RL; RR; FR]]
%
% OUTPUTS:
%
%   dydt: A 7x1 vector of accelerations.
%   [longitudinal acceleration; lateral acceleration; yaw acceleration;
%   wheel angular acceleration[FL; RL; RR; FR]]
%
% This function was written on 2021/05/21 by Satya Prasad
% Questions or comments? szm888@psu.edu
%

% REVISION HISTORY:
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofStateEquation
%   % * Renamed from fcn_VD_7dofStateEquation so the name points to its folder (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofStateEquation
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofStateEquation
%   % * Wheels in README C5's order FL RL RR FR (W018, D223); the code
%   %   works wheel by wheel, so only the header changed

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
    if 3~=nargin
        error('Incorrect number of input arguments.')
    end

    % Check the inputs
    fcn_DebugTools_checkInputsToFunctions(y, '1column_of_numbers', 7);
    fcn_DebugTools_checkInputsToFunctions(acceleration, '1column_of_numbers', 7);
end

%% Differential equation for 7-DOF model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dUdt = acceleration(1)+y(3)*y(2); % Vxdot
dVdt = acceleration(2)-y(3)*y(1); % Vydot
drdt = acceleration(3); % yaw acceleration

domegadt = acceleration(4:7); % angular acceleration of wheel

dydt = [dUdt; dVdt; drdt; domegadt];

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