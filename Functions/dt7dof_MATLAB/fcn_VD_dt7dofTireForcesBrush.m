function tire_force = fcn_VD_dt7dofTireForcesBrush(slip_angle,wheel_slip,...
    normal_force,friction_coefficient,vehicle)
%% fcn_VD_dt7dofTireForcesBrush
%   This function computes tire forces using Combined-Slip Brush Model.
%   Ref: Tire Modeling and Friction Estimation by Jacob Svendenius,
%   PhD thesis, Lund University, 2007 (the "pg 44, 46" equation numbers
%   below, checked against it 2026-12-23). The same
%   equations are in his 2003 licentiate thesis, "Tire Models for Use in
%   Braking Applications" (ISRN LUTFD2/TFRT--3232--SE), checked
%   2026-12-22 and named below as [2003], with its printed page numbers.
%   Its slips are positive for braking; here wheel_slip is positive for
%   traction, and the forces are ISO.
%   It uses double-track vehicle model and brush tire model.
%
% FORMAT:
%
%   tire_force = fcn_VD_dt7dofTireForcesBrush(slip_angle,wheel_slip,...
%                   normal_force,friction_coefficient,vehicle)
%
% INPUTS:
%
%   slip_angle: A 4x1 vector of slip-angles. [rad]
%   [Front Left; Rear Left; Rear Right; Front Right]
%   wheel_slip: A 4x1 vector of wheel slip.
%   [Front Left; Rear Left; Rear Right; Front Right]
%   normal_force: A 4x1 vector of normal forces. [N]
%   [Front Left; Rear Left; Rear Right; Front Right]
%   friction_coefficient: A 4x1 vector of friction coefficients.
%   [Front Left; Rear Left; Rear Right; Front Right]
%   vehicle: MATLAB structure containing vehicle properties
%
% OUTPUTS:
%
%   tire_force: A 4x2 matrix of tire forces. Column-1 is X-direction and
%   Column-2 is Y-direction.
%   [Front Left; Rear Left; Rear Right; Front Right]
%
% This function was written on 2021/05/19 by Satya Prasad
% Questions or comments? szm888@psu.edu
%

% REVISION HISTORY:
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofTireForcesBrush
%   % * Renamed from fcn_VD_dtTireForceBrush so the name points to its folder (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofTireForcesBrush
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofTireForcesBrush
%   % * Wheels in README C5's order FL RL RR FR (W018, D223); the code
%   %   works wheel by wheel, so only the header changed
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofTireForcesBrush
%   % * The sliding force uses vehicle.friction_ratio (mu_sliding /
%   %   mu_static, Svendenius 2003 p. 73) when the field is there (D247,
%   %   Q317 A); with 1 (every vehicle file) nothing changes
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofTireForcesBrush
%   % * Comments only: each line names its equation and page in
%   %   Svendenius's 2003 thesis (Q321)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofTireForcesBrush
%   % * Comments only: the 2007 equation numbers are checked against the
%   %   thesis itself (Q323, Q365)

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
    fcn_DebugTools_checkInputsToFunctions(slip_angle, '1column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(wheel_slip, '1column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(normal_force, '1column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(friction_coefficient, '1column_of_numbers', 4);
end

%% Calculate Tire Forces using Brush Model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
combined_slip = fcn_VD_dt7dofCombinedSlips(slip_angle,wheel_slip); % [2003] (2.6a), p. 14

sigma_x = combined_slip(:,1);
sigma_y = combined_slip(:,2);
sigma   = sqrt(sigma_x.^2 + sigma_y.^2);
sigma(0==sigma) = eps; % To avoid division by zero

% eq 4.10, 4.13 on pg 44. [2003]: psi, (3.18), p. 29, with the limit
% slips (3.17), p. 29, and C_x = 2 c_px a^2, C_y = 2 c_py a^2 (3.37), p. 36
Psi = sqrt((vehicle.Cx.*sigma_x).^2 + (vehicle.Ca.*sigma_y).^2)./...
    abs(3*friction_coefficient.*normal_force); % use peak-friction here
Psi(1<=Psi) = 1; % account for pure slip

% Adhesion forces:
% eq 4.14 on pg 44. [2003]: (3.20), p. 30
Fax = vehicle.Cx.*sigma_x.*((1-Psi).^2);
Fay = -vehicle.Ca.*sigma_y.*((1-Psi).^2);

% Slide forces:
% eq 4.17 on pg 46. [2003]: the load on the sliding part, (3.23), p. 31
Fsz = normal_force.*(Psi.^2).*(3-2*Psi);
% eq 4.18 on pg 46. [2003]: (3.24), p. 32, along the sliding velocity
% (cos, sin of beta, (2.4), p. 13). The sliding friction is friction_coefficient (the
% static, peak value) times vehicle.friction_ratio = mu_sliding/mu_static
% (Svendenius's m, 2003 p. 73; the field the aligning moment already
% uses). Without the field, or with 1, the two are equal (D247)
if isfield(vehicle, 'friction_ratio')
	slidingFriction = vehicle.friction_ratio.*friction_coefficient;
else
	slidingFriction = friction_coefficient;
end
Fsx = (sigma_x./sigma).*slidingFriction.*Fsz; % use sliding-friction here
Fsy = -(sigma_y./sigma).*slidingFriction.*Fsz; % use sliding-friction here

tire_force = [Fax+Fsx, Fay+Fsy]; % [2003] (3.36), p. 35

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