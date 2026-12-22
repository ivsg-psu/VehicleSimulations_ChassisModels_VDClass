function aligning_moment = fcn_VD_dt7dofAligningMomentsBrush(slip_angle,...
    normal_force,friction_coefficient,vehicle,wheel_slip)
%% fcn_VD_dt7dofAligningMomentsBrush
%   This function calculates aligning moment on all the four wheels.
%   Reference: https://www.tandfonline.com/doi/full/10.1080/00423114.2019.1580377
%   It uses double-track vehicle model and brush tire model.
%
% FORMAT:
%
%   aligning_moment = fcn_VD_dt7dofAligningMomentsBrush(slip_angle,normal_force,...
%   friction_coefficient,vehicle,(wheel_slip))
%
% INPUTS:
%
%   slip_angle: A 4x1 vector of slip-angles.
%   normal_force: A 4x1 vector of normal forces.
%   friction_coefficient: A 4x1 vector of friction coefficients.
%   vehicle: MATLAB structure containing vehicle properties. Fields used:
%   Ca (cornering stiffness, N/rad), friction_ratio, and
%   contact_patch_length: the contact patch's FULL length, m (one value,
%   or one per wheel).
%   (OPTIONAL) wheel_slip: A 4x1 vector of wheel slips, (R omega - V)/V,
%   as the tire-force function takes. Also needs vehicle.Cx (longitudinal
%   stiffness, N). Left out: no braking or driving slip.
%
% OUTPUTS:
%
%   aligning_moment: A 4x1 vector of aligning moment.
%   [Front Left; Rear Left; Rear Right; Front Right]
%
% This function was written on 2021/05/18 by Satya Prasad
% Questions or comments? szm888@psu.edu
%

% REVISION HISTORY:
%
% 2021_05_18 by Satya Prasad, szm888@psu.edu
% - In fcn_VD_dtAligningMomentBrush
%   % * First write of function
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dtAligningMomentBrush
%   % * Fixed B001 (Q013, D055): the moment is now odd in the slip angle,
%   %   computed for |slip angle| and given the slip angle's sign. Before,
%   %   negative slip gave a moment about 3x too large (-178.3 instead of
%   %   -54.9 N-m in the B001 case). Positive slip is unchanged.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofAligningMomentsBrush
%   % * Renamed from fcn_VD_dtAligningMomentBrush so the name points to its folder (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofAligningMomentsBrush
%   % * Fixed B006: contact_patch_length may be one value per wheel (as
%   %   fcn_VD_brushModelParameters makes it), not only one number; it
%   %   used to stop with a matrix-size error. One number works as before.
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofAligningMomentsBrush
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%   % * Fixed B008 (D119): vehicle.contact_patch_length is the patch's
%   %   FULL length; the brush formula's a is half of it. The moment
%   %   halves for every vehicle (it was twice brush theory's).
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofAligningMomentsBrush
%   % * Wheels in README C5's order FL RL RR FR (W018, D223); the code
%   %   works wheel by wheel, so only the header changed
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofAligningMomentsBrush
%   % * New optional input, wheel_slip: the moment with both slips, by
%   %   Svendenius 2003, (3.39) to (3.41), p. 37 (W141). Before, wheel
%   %   slip was ignored, so a braking or driving tire's moment was wrong
%   %   by up to 0.046 x load x patch length. Without it, as before.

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
    if 4~=nargin && 5~=nargin
        error('Incorrect number of input arguments.')
    end

    % Check the inputs
    fcn_DebugTools_checkInputsToFunctions(slip_angle, '1column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(normal_force, '1column_of_numbers', 4);
    fcn_DebugTools_checkInputsToFunctions(friction_coefficient, '1column_of_numbers', 4);
    if 5==nargin
        fcn_DebugTools_checkInputsToFunctions(wheel_slip, '1column_of_numbers', 4);
    end
end

%% Calculate Aligning Moment
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The brush formula below is written for a positive slip angle. The moment
% is odd in the slip angle (a negative slip angle gives the same size of
% moment, opposite sign), so it is computed for |slip angle| and then
% given the slip angle's sign (B001: the squared and 4th-power terms
% dropped the sign, so negative slip gave a moment about 3x too large).
tanAbsSlip = tan(abs(slip_angle));
% equation 13a, 13b on pg 9
% The brush formula is written with a, HALF the contact patch's length
% (the patch runs from -a to +a about its center). The vehicle structure
% holds the patch's full length, as its name says, so it is halved here
% (B008, D119). The trail at zero slip is then a/3, a sixth of the patch.
halfPatchLength = vehicle.contact_patch_length(:)/2;

% The slips' size, as the elastic force they would give with no friction
% limit, and the lateral share of the two parts of the patch. "[2003]" is
% Svendenius's licentiate thesis (full citation: fcn_VD_tireBrush).
if nargin<5
    % The slip angle alone: all of it is lateral
    elastic_force = vehicle.Ca.*tanAbsSlip;
    grip_share    = 1;
    slide_share   = 1;
else
    denominator = wheel_slip+1;
    denominator(0==denominator) = eps; % to avoid division by zero
    sigma_x = wheel_slip./denominator;  % [2003] (2.6a), p. 14
    sigma_y = tanAbsSlip./denominator;
    elastic_force = sqrt((vehicle.Cx.*sigma_x).^2 + (vehicle.Ca.*sigma_y).^2); % 3 mu Fz psi, [2003] (3.18), p. 29
    % Where the rubber grips, the force points along its deflection
    grip_share  = vehicle.Ca.*sigma_y./max(elastic_force, eps);
    % Where it slides, against the sliding velocity, sin(beta), [2003] (2.4), p. 13
    slide_share = sigma_y./max(sqrt(sigma_x.^2 + sigma_y.^2), eps);
end

% equation 13a, 13b on pg 9, each term split into its gripping part and its
% sliding part (the one with friction_ratio). With both shares 1 these are
% the paper's equations; with friction_ratio 1 they are [2003] (3.39) plus
% (3.40), p. 37, multiplied out ((3.40) with a plus sign: it is misprinted,
% see fcn_VD_tireBrush).
Xi1 = grip_share.*halfPatchLength.*elastic_force/3;
Xi2 = (2*grip_share-vehicle.friction_ratio.*slide_share).*halfPatchLength.*(elastic_force.^2)/3;
Xi3 = (grip_share-2*vehicle.friction_ratio.*slide_share/3).*halfPatchLength.*(elastic_force.^3)/3;
Xi4 = (4*grip_share/27-vehicle.friction_ratio.*slide_share/9).*halfPatchLength.*(elastic_force.^4)/3;
% equation 12 on pg 9
friction_force = friction_coefficient.*normal_force;
aligning_moment = sign(slip_angle).*(Xi1-...
                  Xi2./friction_force+...
                  Xi3./(friction_force.^2)-...
                  Xi4./(friction_force.^3));
% check for saturation: the whole patch slides, psi = 1
aligning_moment(elastic_force>=3*friction_force) = 0;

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