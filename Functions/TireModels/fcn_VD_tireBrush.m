function tireForces = fcn_VD_tireBrush(tireSlips, corneringStiffnesses, longitudinalStiffnesses, ...
	frictionCoefficients, normalForces, options)
%% fcn_VD_tireBrush
% The combined-slip brush tire of Svendenius, one row per tire, in the
% tire models' folder. Every equation is his, from:
%
%      J. Svendenius, "Tire Models for Use in Braking Applications",
%      licentiate thesis ISRN LUTFD2/TFRT--3232--SE, Department of
%      Automatic Control, Lund Institute of Technology, November 2003.
%      (LargeData/References; https://lup.lub.lu.se. In this file, "p."
%      is the page number printed on the page.)
%
% Which equation is where in this code:
%      slips sigma_x, sigma_y ............ (2.5), (2.6a), pp. 13-14
%      sliding velocity and direction .... (2.3), (2.4), pp. 12-13
%      friction falling with sliding ..... (4.14), p. 74, in his case
%                                          mu_s = mu_k(v_s), pp. 72, 75
%      normalized slip psi ............... (3.17), (3.18), p. 29
%      forces, gripping part ............. (3.20), p. 30
%      load on the sliding part .......... (3.23), p. 31
%      forces, sliding part .............. (3.24), p. 32
%      total force ....................... (3.36), p. 35
%      aligning moment ................... (3.39) to (3.41), p. 37
% The force equations run in fcn_VD_st5dofTireForcesBrush, the code of the
% vehicle models, so the numbers are theirs. The vehicle models use ONE
% constant friction (PeakOverSliding = 1 here).
%
% What differs from the thesis, all of it:
%   * Signs. His slips are positive for braking and his forces oppose
%     them (p. 14); this repo's slip ratio kappa is positive for traction
%     (kappa = -lambda) and its forces are ISO.
%   * (4.14) is written for braking alone. With both slips, the size of
%     the whole sliding velocity |v_s| takes the place of v_sx.
%   * (4.14)'s four parameters come from the tire's anchors (below), not
%     from his tire data.
%   * (3.40) is printed with the wrong sign; see fcn_INTERNAL_aligningMoment.
%   * The small moment from the bristles' own sideways deflection, (3.42)
%     to (3.45), is left out.
%
% Signs: ISO (README C1, C2; D105): Fy = -C_alpha alpha and
% Mz = +(a/3) C_alpha alpha near zero; Fx = +C_x kappa.
%
% FORMAT:
%
%      tireForces = fcn_VD_tireBrush(tireSlips, corneringStiffnesses, ...
%          longitudinalStiffnesses, frictionCoefficients, normalForces, ...
%          (PatchLengths=...), (PeakOverSliding=...), (FigNum=...))
%
% INPUTS:
%
%      tireSlips: N x 2, [slipAngle slipRatio] per tire: alpha in rad,
%      each between -pi/2 and pi/2; kappa = (R omega - V)/V, each above -1.
%
%      corneringStiffnesses: C_alpha [N/rad], N x 1 or one number, more
%      than 0.
%
%      longitudinalStiffnesses: C_x [N], N x 1 or one number, more than 0.
%
%      frictionCoefficients: mu, N x 1 or one number, 0 or more.
%
%      normalForces: Fz [N], N x 1. A tire with Fz <= 0 (in the air) gives
%      zero force.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      PatchLengths: the contact patch's full length [m], N x 1 or one
%      number. Default []: no aligning moment (Mz = 0).
%
%      PeakOverSliding: the braking force curve's peak over its sliding
%      force, one number, 1 or more. Default 1: one constant friction, no
%      peak (the curve rises to mu Fz). Above 1, the friction falls with
%      the sliding speed, from mu_s with no sliding toward mu
%      (frictionCoefficients), by the thesis's (4.14), p. 74:
%          mu(v_s) = mu + (mu_s - mu) exp(-(|v_s|/v_st)^epsilon)
%      mu_s is solved so that the peak of pure braking is PeakOverSliding x
%      mu Fz. The other two are fixed in fcn_INTERNAL_frictionLaw (EDIT
%      HERE). The peak in cornering then follows; it is not free: it is
%      lower, since the softer tire reaches it at a larger slip, where the
%      friction has fallen further.
%
%      FigNum: a figure number to plot the forces against the tire
%      number. -1 is fast mode: input checks are skipped and nothing is
%      drawn. Default []: no plot.
%
% OUTPUTS:
%
%      tireForces: N x 3, [Fx Fy Mz] per tire, in the tire's own axes
%      [N, N, N-m].
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_VD_st5dofTireForcesBrush
%
% EXAMPLES:
%
%      tireForces = fcn_VD_tireBrush([0.05 0; 0.05 -0.1; 0.3 0], 41680, 93579, 0.75, 4086, ...
%          PatchLengths=0.18, FigNum=1);
%
%     See the script: script_test_fcn_VD_tireBrush
%     for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrush
%   % * First write (card #2, D205 (c)): the brush tire in the tire
%   %   folder, one row per tire, running the vehicle models' own code
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrush
%   % * Option PeakOverSliding: a static friction for the gripping part
%   %   of the patch, solved from Svendenius's peak force (2003, eq.
%   %   4.11), so the curve peaks above the sliding force (D247, Q317 A)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrush
%   % * PeakOverSliding: the friction falls with the sliding speed, as in
%   %   the thesis's (4.14), in place of a constant static friction, whose
%   %   force falls too steeply past its peak (thesis p. 76; Q321 A)
%   % * The aligning moment is the thesis's combined-slip one, (3.39) to
%   %   (3.41), so wheel slip now lowers it; it was the slip angle's alone
%   % * Every step names its equation and page. The thesis is his 2003
%   %   licentiate thesis; it was cited here by mistake as his 2007 one
%   % * The friction's fall: exponent 2 and speed scale V/2 (Sean, Q324,
%   %   D256), first tried with 1 and V/ln(20)
%   % * The solved static friction is kept and reused for the same
%   %   C_x/(mu Fz) and peak, instead of solved at every call (W143, Q327 A);
%   %   the forces are unchanged

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	tireSlips
	corneringStiffnesses
	longitudinalStiffnesses
	frictionCoefficients
	normalForces
	options.PatchLengths = []
	options.PeakOverSliding = 1
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

if flag_check_inputs
	fcn_DebugTools_checkInputsToFunctions(tireSlips, '2column_of_numbers');
	numberOfTires = size(tireSlips, 1);
	fcn_DebugTools_checkInputsToFunctions(normalForces, '1column_of_numbers', numberOfTires);
	if any(abs(tireSlips(:,1)) >= pi/2) || any(tireSlips(:,2) <= -1)
		error('fcn_VD_tireBrush:badSlips', 'Slip angles must be between -pi/2 and pi/2, slip ratios above -1.');
	end
	inputValues = {corneringStiffnesses, longitudinalStiffnesses, frictionCoefficients, options.PatchLengths};
	inputNames = {'corneringStiffnesses', 'longitudinalStiffnesses', 'frictionCoefficients', 'PatchLengths'};
	for ith_input = 1:numel(inputValues)
		thisValue = inputValues{ith_input};
		if ith_input == 4 && isempty(thisValue)
			continue
		end
		if ~isnumeric(thisValue) || ~(isscalar(thisValue) || numel(thisValue) == numberOfTires) ...
				|| any(~isfinite(thisValue(:))) || any(thisValue(:) < 0) || (ith_input <= 2 && any(thisValue(:) == 0))
			error('fcn_VD_tireBrush:badParameter', '%s must be one number or one per tire, finite and 0 or more (stiffnesses more than 0).', ...
				inputNames{ith_input});
		end
	end
	if ~isnumeric(options.PeakOverSliding) || ~isscalar(options.PeakOverSliding) || ~(options.PeakOverSliding >= 1) ...
			|| options.PeakOverSliding > 2.5
		error('fcn_VD_tireBrush:badPeakOverSliding', 'PeakOverSliding must be one number from 1 to 2.5.');
	end
end

%% Main code starts here
numberOfTires = size(tireSlips, 1);
normalForces = normalForces(:);
corneringStiffnesses = corneringStiffnesses(:) + zeros(numberOfTires, 1);
longitudinalStiffnesses = longitudinalStiffnesses(:) + zeros(numberOfTires, 1);
frictionCoefficients = frictionCoefficients(:) + zeros(numberOfTires, 1);

tireForces = zeros(numberOfTires, 3);
onGround = find(normalForces > 0 & frictionCoefficients > 0);

if ~isempty(onGround)
	slipAngles = tireSlips(onGround,1);
	slipRatios = tireSlips(onGround,2);   % kappa = -lambda of the thesis
	loads = normalForces(onGround);

	% The sliding velocity's size over the wheel's forward velocity,
	% |v_s|/v_x: v_s = (v_x - v_c, v_y), thesis (2.3), p. 12, with
	% (v_x - v_c)/v_x = lambda and v_y/v_x = tan(alpha), (2.5), p. 13
	slidingSpeedRatios = hypot(slipRatios, tan(slipAngles));

	% The friction at that sliding speed, thesis (4.14), p. 74, the same
	% for the gripping and the sliding bristles (mu_s = mu_k(v_s), p. 72)
	frictions = fcn_INTERNAL_frictionLaw(slidingSpeedRatios, frictionCoefficients(onGround), ...
		longitudinalStiffnesses(onGround)./loads, options.PeakOverSliding);

	% Forces: thesis (3.18), (3.20), (3.23), (3.24), (3.36), pp. 29-35, two
	% tires at a time through the st5dof function (a lone last tire goes
	% through with itself)
	groundForces = zeros(numel(onGround), 2);
	for ith_pair = 1:2:numel(onGround)
		rows = min([ith_pair; ith_pair + 1], numel(onGround));
		pairVehicle = struct('Ca', corneringStiffnesses(onGround(rows)), 'Cx', longitudinalStiffnesses(onGround(rows)), 'friction_ratio', 1);
		groundForces(rows,:) = fcn_VD_st5dofTireForcesBrush(slipAngles(rows), slipRatios(rows), loads(rows), ...
			frictions(rows), pairVehicle);   % already ISO: Fy negative for a positive slip angle
	end
	tireForces(onGround, 1:2) = groundForces;

	% Aligning moments: thesis (3.39) to (3.41), p. 37
	if ~isempty(options.PatchLengths)
		patchLengths = options.PatchLengths(:) + zeros(numberOfTires, 1);
		tireForces(onGround, 3) = fcn_INTERNAL_aligningMoment(slipAngles, slipRatios, corneringStiffnesses(onGround), ...
			longitudinalStiffnesses(onGround), frictions, loads, patchLengths(onGround)/2);
	end
end

%% Plot the results
flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	bar(axesHandle, tireForces(:,1:2));
	grid(axesHandle, 'on');
	xlabel(axesHandle, 'Tire');
	ylabel(axesHandle, 'Force [N]');
	legend(axesHandle, {'F_x', 'F_y'}, 'Location', 'best');
	title(axesHandle, 'Brush tire, per tire');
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

%% fcn_INTERNAL_frictionLaw
function frictions = fcn_INTERNAL_frictionLaw(slidingSpeedRatios, slidingFrictions, longitudinalCoefficients, peakOverSliding)
% The friction at each tire's sliding speed: the thesis's (4.14), p. 74,
%      mu_k(v_s) = mu_k + (mu_s - mu_k) exp(-|v_s/v_st|^epsilon)
% (his v sigma_x/(1 + sigma_x) is the sliding speed v_sx, p. 72). With the
% sliding speed given as a ratio to v_x, only v_st/v_x is needed.
if peakOverSliding <= 1
	frictions = slidingFrictions;   % one constant friction
	return
end

% EDIT HERE: the two parameters of (4.14) that the anchors do not set.
% The thesis fixes them too, to fit its truck tire (epsilon = 0.5, v_st =
% 30 m/s, p. 75); that friction is still far above mu_k at a locked wheel,
% where this repo's anchors ask for the sliding force. So (E, estimated):
velocityExponent = 2;                    % epsilon
speedScale = 0.5;                        % v_st/v_x: at a locked wheel (|v_s| = v_x)
                                         % 98 percent of the fall is done, exp(-4) is left
% Of the pairs tried, this one comes close to both the cornering peak and
% the sliding force (D256; the table is in TireAnchors 6.9).

% mu_s, from the peak of the pure braking curve; the same for every tire
% with the same C_x/(mu Fz)
frictions = zeros(size(slidingFrictions));
[stiffnessRatios, ~, groupNumbers] = unique(round(longitudinalCoefficients./slidingFrictions, 9));
for ith_group = 1:numel(stiffnessRatios)
	rows = groupNumbers == ith_group;
	staticRatio = fcn_INTERNAL_staticRatio(stiffnessRatios(ith_group), peakOverSliding, speedScale, velocityExponent);   % mu_s/mu_k
	frictions(rows) = slidingFrictions(rows).*(1 + (staticRatio - 1)*exp(-(slidingSpeedRatios(rows)/speedScale).^velocityExponent));
end
end % Ends fcn_INTERNAL_frictionLaw

%% fcn_INTERNAL_staticRatio
function staticRatio = fcn_INTERNAL_staticRatio(stiffnessRatio, peakOverSliding, speedScale, velocityExponent)
% mu_s/mu_k, solved so that pure braking peaks at peakOverSliding x mu_k Fz.
% The solve takes most of a call's time and its answer depends only on the
% four inputs, so each answer is kept and reused when the same four numbers
% come again. The load enters only through stiffnessRatio, C_x/(mu_k Fz), so
% where C_x grows in proportion to the load (fcn_VD_tireModel) only a new
% friction is solved anew. All four numbers are compared, so a kept answer cannot be
% used for another tire; "clear functions" empties the list.
persistent keptInputs keptRatios
inputsHere = [stiffnessRatio, peakOverSliding, speedScale, velocityExponent];
if ~isempty(keptInputs)
	keptRow = find(all(keptInputs == inputsHere, 2), 1);
	if ~isempty(keptRow)
		staticRatio = keptRatios(keptRow);
		return
	end
end

peakGap = @(ratio) fcn_INTERNAL_brakingPeak(ratio, stiffnessRatio, speedScale, velocityExponent) - peakOverSliding;
if peakGap(4) < 0
	error('fcn_VD_tireBrush:peakOutOfReach', ...
		'This tire is too soft (C_x/(mu Fz) = %.2f) for its braking force to peak at %.2f x sliding.', stiffnessRatio, peakOverSliding);
end
staticRatio = fzero(peakGap, [1 4]);

mostKept = 1000;   % then start over, so a long simulation with changing loads cannot fill the memory
if numel(keptRatios) >= mostKept
	keptInputs = [];
	keptRatios = [];
end
keptInputs = [keptInputs; inputsHere];
keptRatios = [keptRatios; staticRatio];
end % Ends fcn_INTERNAL_staticRatio

%% fcn_INTERNAL_brakingPeak
function largestForce = fcn_INTERNAL_brakingPeak(staticRatio, stiffnessRatio, speedScale, velocityExponent)
% The largest force of the pure braking curve, over mu_k Fz: the thesis's
% (4.14) put into the pure-slip force (3.36), which with one friction is
% C_x sigma (1 - psi)^2 + mu Fz psi^2 (3 - 2 psi), psi = C_x sigma/(3 mu Fz)
friction = @(lambda) 1 + (staticRatio - 1)*exp(-(lambda/speedScale).^velocityExponent);
elastic = @(lambda) stiffnessRatio*lambda./(1 - lambda);        % C_x sigma_x/(mu_k Fz), (2.6a)
psi = @(lambda) min(elastic(lambda)./(3*friction(lambda)), 1);  % (3.18)
force = @(lambda) elastic(lambda).*(1 - psi(lambda)).^2 + friction(lambda).*psi(lambda).^2.*(3 - 2*psi(lambda));
brakingSlips = (0.002:0.002:0.98)';
[~, peakIndex] = max(force(brakingSlips));
[~, smallestNegative] = fminbnd(@(lambda) -force(lambda), brakingSlips(max(peakIndex - 1, 1)), ...
	brakingSlips(min(peakIndex + 1, numel(brakingSlips))), optimset('TolX', 1E-8));
largestForce = -smallestNegative;
end % Ends fcn_INTERNAL_brakingPeak

%% fcn_INTERNAL_aligningMoment
function aligningMoments = fcn_INTERNAL_aligningMoment(slipAngles, slipRatios, Ca, Cx, frictions, loads, halfPatchLengths)
% The aligning moment with both slips, thesis (3.39) to (3.41), p. 37, with
% C_y = 2 c_py a^2 (3.37b), p. 36, and ISO signs (positive for a positive
% slip angle near zero, where it is C_y sigma_y a/3, (3.48), p. 39).
% (3.40) is printed with a minus sign, but the integral on the line above
% it gives a plus: the sliding part is at the rear of the patch, where x is
% mostly negative. The plus sign is used. With it the two parts add up to
% the usual mu Fz a sin(beta) psi (1 - psi)^3, and they agree with a sum
% over the bristles (TEST 20003 of this function's test script).
sigmaX = slipRatios./(1 + slipRatios);         % (2.6a), p. 14
sigmaY = tan(slipAngles)./(1 + slipRatios);
psi = min(hypot(Cx.*sigmaX, Ca.*sigmaY)./(3*frictions.*loads), 1);   % (3.18), p. 29
sinBeta = sigmaY./max(hypot(sigmaX, sigmaY), eps);                   % (2.4), p. 13
grippingMoments = Ca.*sigmaY.*(halfPatchLengths/3).*(1 - psi).^2.*(1 - 4*psi);                  % (3.39)
slidingMoments = 3*frictions.*sinBeta.*halfPatchLengths.*loads.*psi.^2.*(1 - psi).^2;          % (3.40)
aligningMoments = grippingMoments + slidingMoments;                                             % (3.41)
end % Ends fcn_INTERNAL_aligningMoment
