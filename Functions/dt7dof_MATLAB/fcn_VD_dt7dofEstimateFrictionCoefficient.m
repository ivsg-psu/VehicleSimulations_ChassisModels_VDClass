function friction_coefficient = fcn_VD_dt7dofEstimateFrictionCoefficient(...
    slip_angle, normal_force, aligning_moment, ...
    vehicle, wheel_slip)
%% fcn_VD_dt7dofEstimateFrictionCoefficient
%   This function calculates friction coefficient at all four wheels.
%   Reference: https://www.tandfonline.com/doi/full/10.1080/00423114.2019.1580377
%
%   Note: Straight line condition gives friction coefficient equals to NaN.
%   Note: give wheel_slip when the wheels brake or drive. Without it the
%   estimate assumes no wheel slip, as the paper does, and is then wrong:
%   with a true friction of 0.9 it reads 1.09 at a 2 degree slip angle and
%   2 percent braking slip (W142).
%
% FORMAT:
%
%   friction_coefficient = fcn_VD_dt7dofEstimateFrictionCoefficient(...
%   slip_angle, normal_force, aligning_moment, vehicle, (wheel_slip))
%
% INPUTS:
%
%   slip_angle: A 4x1 vector of slip-angles.
%   normal_force: A 4x1 vector of normal forces.
%   aligning_moment: A 4x1 vector of aligning moment.
%   vehicle: MATLAB structure containing vehicle properties. Fields used:
%   Ca, friction_ratio, and contact_patch_length: the contact patch's
%   FULL length, m (one value, or one per wheel).
%   (OPTIONAL) wheel_slip: A 4x1 vector of wheel slips, (R omega - V)/V,
%   negative when braking. Also needs vehicle.Cx (longitudinal stiffness,
%   N). The estimate then comes from fcn_VD_tireBrushFrictionFromMoment,
%   whose header says what it cannot read. Left out: no wheel slip.
%
% OUTPUTS:
%
%   friction_coefficient: A 4x1 vector of friction coefficient.
%   [Front Left; Rear Left; Rear Right; Front Right]
%
% This function was written on 2021/05/18 by Satya Prasad
% Questions or comments? szm888@psu.edu
%

% REVISION HISTORY:
%
% 2021_05_18 by Satya Prasad, szm888@psu.edu
% - In fcn_VD_estimateFrictionCoefficient
%   % * First write of function
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_estimateFrictionCoefficient
%   % * B001 (Q013, D055): matches the fixed, odd aligning moment; a
%   %   negative slip angle now reads the same friction as the positive
%   %   one. Positive slip unchanged.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofEstimateFrictionCoefficient
%   % * Renamed from fcn_VD_estimateFrictionCoefficient so the name points to its folder (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofEstimateFrictionCoefficient
%   % * Fixed B006: contact_patch_length may be one value per wheel (as
%   %   fcn_VD_brushModelParameters makes it), not only one number; it
%   %   used to stop with a matrix-size error. One number works as before.
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofEstimateFrictionCoefficient
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%   % * B008 (D119): vehicle.contact_patch_length is the patch's FULL
%   %   length; the formula's a is half of it, as in the moment function
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofEstimateFrictionCoefficient
%   % * Wheels in README C5's order FL RL RR FR (W018, D223); the code
%   %   works wheel by wheel, so only the header changed
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofEstimateFrictionCoefficient
%   % * Header only: says that wheel slip makes the estimate wrong
%   % * New optional input, wheel_slip: right with braking and driving
%   %   slip too (W142, Q325). Without it, as before.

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
    fcn_DebugTools_checkInputsToFunctions(aligning_moment, '1column_of_numbers', 4);
    if 5==nargin
        fcn_DebugTools_checkInputsToFunctions(wheel_slip, '1column_of_numbers', 4);
    end
end

%% Estimate Friction Coefficient
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% With wheel slip, the paper's closed formula below picks the wrong one of
% the cubic's three solutions; the function called here picks the right one
if 5==nargin
    friction_coefficient = fcn_VD_tireBrushFrictionFromMoment(slip_angle, normal_force, ...
        aligning_moment, wheel_slip, vehicle, FigNum=-1);
    return
end

% The brush formulas are written for a positive slip angle, and the
% moment is odd in the slip angle (B001). So turn each case into its
% positive-slip twin: |slip angle|, and the moment times the slip
% angle's sign. Zero slip gives zero moment and NaN friction, as before.
aligning_moment = sign(slip_angle).*aligning_moment;
tanAbsSlip = tan(abs(slip_angle));
% equation 13a, 13b on pg 9
% The brush formula is written with a, HALF the contact patch's length;
% the vehicle structure holds the full length, so it is halved here, as
% in the aligning-moment function (B008, D119)
halfPatchLength = vehicle.contact_patch_length(:)/2;
Xi1 = (halfPatchLength.*vehicle.Ca.*tanAbsSlip)/3;
Xi2 = ((2-vehicle.friction_ratio)*halfPatchLength.*(vehicle.Ca.^2).*(tanAbsSlip.^2))/3;
Xi3 = ((1-2*vehicle.friction_ratio/3)*halfPatchLength.*(vehicle.Ca.^3).*(tanAbsSlip.^3))/3;
Xi4 = ((4/27-vehicle.friction_ratio/9)*halfPatchLength.*(vehicle.Ca.^4).*(tanAbsSlip.^4))/3;

diff_Mz_Xil = aligning_moment-Xi1; % Difference between aligning moment and Xi1
diff_Mz_Xil(0==diff_Mz_Xil) = eps; % To avoid division by zero

% equation 20 on pg 10
p = (-3*(aligning_moment-Xi1).*Xi3 - Xi2.^2)./(3*diff_Mz_Xil.^2);
% equation 21 on pg 10
q = (2*Xi2.^3 + 9*(aligning_moment-Xi1).*Xi2.*Xi3 + 27*((aligning_moment-Xi1).^2).*Xi4)./(27*diff_Mz_Xil.^3);

indices_negative_p = 0>p; % indices/tires with negative 'p'
indices_positive_p = 0<p; % indices/tires with positive 'p'

% p, q, Xi2, difference between Mz & Xi1 values corresponding to indices/tires with -ve p
pNegative   = p(indices_negative_p);
qNegative   = q(indices_negative_p);
Xi2Negative = Xi2(indices_negative_p);
diff_Mz_XilNegative = diff_Mz_Xil(indices_negative_p);

% p, q, Xi2, difference between Mz & Xi1 values corresponding to indices/tires with non -ve p
pPositive   = p(indices_positive_p);
pPositive(0==pPositive) = eps; % To avoid division by zero
qPositive   = q(indices_positive_p);
Xi2Positive = Xi2(indices_positive_p);
diff_Mz_XilPositive = diff_Mz_Xil(indices_positive_p);

friction_force = nan(4,1); % initialize output variable
% write frictional force to the output
if ~isempty(pNegative)
    % equation 19 on pg 10
    friction_force(indices_negative_p) = -2*sign(qNegative).*sqrt(-pNegative/3).*...
        cosh(acosh(-1.5*(abs(qNegative)./pNegative).*sqrt(-3./pNegative))/3) - ...
        Xi2Negative./(3*diff_Mz_XilNegative);
end
if ~isempty(pPositive)
    % equation 19 on pg 10
    friction_force(indices_positive_p) = -2*sqrt(pPositive/3).*...
        sinh(asinh(1.5*(qPositive./pPositive).*sqrt(3./pPositive))/3) - ...
        Xi2Positive./(3*diff_Mz_XilPositive);
end
friction_coefficient = friction_force./normal_force; % calculate friction coefficient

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