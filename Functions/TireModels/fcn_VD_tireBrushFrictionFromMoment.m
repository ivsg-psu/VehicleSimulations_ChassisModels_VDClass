function [friction_coefficient, flag_two_answers] = fcn_VD_tireBrushFrictionFromMoment(slip_angle, normal_force, aligning_moment, wheel_slip, vehicle, options)
%% fcn_VD_tireBrushFrictionFromMoment
% Reads the road's friction coefficient from a tire's aligning moment, with
% braking or driving slip as well as a slip angle. It is the inverse of
% fcn_VD_tireBrushAligningMoments.
%
% How it works. In the brush tire the moment depends on the friction only
% through psi, the share of the contact patch that slides:
%
%      psi = elastic force/(3 friction_coefficient normal_force)
%
% where the elastic force is the one the two slips would give if nothing
% slid. The moment is a cubic in psi, so there are up to three solutions,
% but psi is a share: only a solution between 0 and 1 is possible. The
% closed formula of the paper the estimators come from
% (https://www.tandfonline.com/doi/full/10.1080/00423114.2019.1580377)
% always takes the same one of the three. That is right with no wheel slip
% and often wrong with it (it can even give a negative friction), so here
% all three are found and the possible one is kept.
%
% What it cannot do:
%  * Driving straight (slip angle 0) there is no moment to read: NaN.
%  * When the whole patch slides, the moment is 0 whatever the friction.
%    The answer is then the largest friction that lets it all slide, so
%    the true one is this or less.
%  * A tire stiffer sideways than lengthwise (Cx below Ca), braking or
%    driving hard, can have a small moment of the opposite sign (negative
%    for a positive slip angle). Two frictions then often give the same
%    moment, and they can differ by as much as 0.5. The smaller one is
%    given, and flag_two_answers says so: do not trust those. A moment
%    with the usual sign always has one answer. (Normal tires are the other
%    way round, about twice as stiff lengthwise, so this is a check on odd
%    parameters, not a case to expect; Sean, 2026-12-22.)
%  * A moment larger than any friction could give (a noisy signal): NaN.
%
% FORMAT:
%
%      [friction_coefficient, flag_two_answers] = ...
%          fcn_VD_tireBrushFrictionFromMoment(slip_angle, normal_force, ...
%          aligning_moment, wheel_slip, vehicle, (FigNum=...))
%
% INPUTS:
%
%      slip_angle: an Nx1 vector of slip angles, rad, one per tire.
%
%      normal_force: an Nx1 vector of normal forces, N.
%
%      aligning_moment: an Nx1 vector of aligning moments, N-m.
%
%      wheel_slip: an Nx1 vector of wheel slips, (R omega - V)/V: negative
%      when braking. Or []: the wheel slip is not known, and the paper's
%      closed formula, which takes the tire to roll freely, gives the
%      answer. It is wrong when the wheel does brake or drive.
%
%      vehicle: a structure with Ca (cornering stiffness, N/rad), Cx
%      (longitudinal stiffness, N), contact_patch_length (the patch's full
%      length, m), each one value or Nx1, and friction_ratio.
%
%      (OPTIONAL INPUTS)
%
%      FigNum (Name=Value): a figure number to plot each tire's moment
%      against friction, with the answer marked. -1 skips input checks
%      (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      friction_coefficient: an Nx1 vector of friction coefficients.
%
%      flag_two_answers: an Nx1 vector, true where a second friction gives
%      the same moment (always false when wheel_slip is []).
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_tireBrushFrictionFromMoment
%     for a full test suite.
%
% This function was written on 2026_12_22 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrushFrictionFromMoment
%   % * First write (W142, Q325 A)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrushFrictionFromMoment
%   % * wheel_slip may be []: the closed formula for a freely rolling tire,
%   %   moved here unchanged from fcn_VD_st5dofEstimateFrictionCoefficient
%   %   and fcn_VD_dt7dofEstimateFrictionCoefficient, which are now old
%   %   names for this function (W171, Q391 B)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrushFrictionFromMoment
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	slip_angle (:,1) double
	normal_force (:,1) double
	aligning_moment (:,1) double
	wheel_slip double
	vehicle (1,1) struct
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if ~flag_max_speed
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
else
	flag_check_inputs = 0;
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

numTires = numel(slip_angle);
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
	if numel(normal_force)~=numTires || numel(aligning_moment)~=numTires || (~isempty(wheel_slip) && numel(wheel_slip)~=numTires)
		error('fcn_VD_tireBrushFrictionFromMoment:sizes', 'slip_angle, normal_force, aligning_moment and wheel_slip must have one row per tire.');
	end
	if ~all(isfield(vehicle, {'Ca','contact_patch_length','friction_ratio'})) || (~isempty(wheel_slip) && ~isfield(vehicle, 'Cx'))
		error('fcn_VD_tireBrushFrictionFromMoment:vehicle', 'vehicle needs the fields Ca, Cx (with wheel slip), contact_patch_length and friction_ratio.');
	end
end
flag_do_plots = ~isempty(options.FigNum) && ~flag_max_speed;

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
if isempty(wheel_slip)
	friction_coefficient = fcn_INTERNAL_freelyRolling(slip_angle, normal_force, aligning_moment, vehicle);
	flag_two_answers = false(numTires, 1);
	wheel_slip = zeros(numTires, 1);   % for the plot
	if ~isfield(vehicle, 'Cx')
		vehicle.Cx = vehicle.Ca;       % not used without wheel slip
	end
	flag_closed_formula = true;
else
	wheel_slip = wheel_slip(:);
	flag_closed_formula = false;
end

% The two slips, as in the aligning-moment functions: the elastic force,
% and the lateral share of the gripping and of the sliding rubber
denominator = 1 + wheel_slip;
denominator(0==denominator) = eps;   % a locked wheel: avoid division by zero
sigma_x = wheel_slip./denominator;
sigma_y = tan(abs(slip_angle))./denominator;
elastic_force = sqrt((vehicle.Cx(:).*sigma_x).^2 + (vehicle.Ca(:).*sigma_y).^2);
grip_share = vehicle.Ca(:).*sigma_y./max(elastic_force, eps);
slide_share = vehicle.friction_ratio(:).*sigma_y./max(sqrt(sigma_x.^2 + sigma_y.^2), eps);

% The moment over (half patch length x elastic force/3) is
%   grip - (6 grip - 3 slide) psi + (9 grip - 6 slide) psi^2 - (4 grip - 3 slide) psi^3
momentScale = vehicle.contact_patch_length(:)/2.*elastic_force/3;
scaledMoment = sign(slip_angle).*aligning_moment./max(momentScale, eps);   % positive for grip, either slip angle

if ~flag_closed_formula
	psi = nan(numTires, 1);
	flag_two_answers = false(numTires, 1);
	for ith_tire = 1:numTires
		if 0==slip_angle(ith_tire) || ~isfinite(scaledMoment(ith_tire)) || ~isfinite(elastic_force(ith_tire))
			continue   % nothing to read
		end
		if 0==aligning_moment(ith_tire)
			psi(ith_tire) = 1;   % the whole patch slides
			continue
		end
		thisGrip = grip_share(ith_tire);
		thisSlide = slide_share(ith_tire);
		solutions = roots([-(4*thisGrip - 3*thisSlide), 9*thisGrip - 6*thisSlide, -(6*thisGrip - 3*thisSlide), thisGrip - scaledMoment(ith_tire)]);
		flagPossible = abs(imag(solutions)) < 1E-7 & real(solutions) > 0 & real(solutions) < 1 + 1E-9;
		possible = real(solutions(flagPossible));
		if ~isempty(possible)
			psi(ith_tire) = max(possible);   % the smaller friction, when there are two
			flag_two_answers(ith_tire) = numel(possible) > 1;
		end
	end
	friction_coefficient = elastic_force./(3*psi.*normal_force);
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	tireColors = lines(numTires);
	frictions = linspace(0.02, 1.2, 400)';
	for ith_tire = 1:numTires
		psiPlot = min(elastic_force(ith_tire)./(3*frictions*normal_force(ith_tire)), 1);
		moments = sign(slip_angle(ith_tire))*momentScale(min(ith_tire,end))*(grip_share(ith_tire)*(1 - 6*psiPlot + 9*psiPlot.^2 - 4*psiPlot.^3) ...
			+ slide_share(ith_tire)*(3*psiPlot - 6*psiPlot.^2 + 3*psiPlot.^3));
		plot(axesHandle, frictions, moments, '-', 'Color', tireColors(ith_tire,:), 'LineWidth', 1.5, 'DisplayName', ...
			sprintf('tire %d: slip angle %.3f rad, wheel slip %.3f', ith_tire, slip_angle(ith_tire), wheel_slip(ith_tire)));
		plot(axesHandle, friction_coefficient(ith_tire), aligning_moment(ith_tire), 'o', 'Color', tireColors(ith_tire,:), ...
			'MarkerFaceColor', tireColors(ith_tire,:), 'HandleVisibility', 'off');
	end
	xlabel(axesHandle, 'Friction coefficient [-]');
	ylabel(axesHandle, 'Aligning moment [N-m]');
	title(axesHandle, 'The moment each friction would give; dots: the moment measured');
	legend(axesHandle, 'Location', 'best');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_freelyRolling
function friction_coefficient = fcn_INTERNAL_freelyRolling(slip_angle, normal_force, aligning_moment, vehicle)
% The closed formula of https://www.tandfonline.com/doi/full/10.1080/00423114.2019.1580377,
% for a tire with a slip angle and no wheel slip (coded by Satya Prasad,
% 2021). It solves the cubic for the friction force directly.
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

friction_force = nan(numel(slip_angle),1); % initialize output variable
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
end % Ends fcn_INTERNAL_freelyRolling
