function tireEquations = fcn_VD_tireEquationsAlone(tireModelName, normalForce, frictionCoefficient, tireParameters, options)
%% fcn_VD_tireEquationsAlone
% The Magic Formula's or the brush tire's equations with nothing around
% them: no input checks, no loops over tires, no choice of model. Returns a
% function that takes whole columns of slips, for ONE tire at one load and
% friction, whose parameters are worked out once, beforehand.
%
% Why: to see how much of a call to fcn_VD_tireModel is the tire's
% equations and how much is the MATLAB code around them (the runtime panel
% of script_demo_VD_tires, W143), and to run very many slips quickly.
%
% The equations are those of fcn_VD_tireModel, where each one's source and
% page are named (Svendenius, 2003): this is a second copy, written for
% speed. The test script checks that the two give the same forces; change
% one and it fails until the other follows.
%
% FORMAT:
%
%      tireEquations = fcn_VD_tireEquationsAlone(tireModelName, normalForce, ...
%          frictionCoefficient, tireParameters, (FigNum=...))
%      tireForces = tireEquations(slipAngles, slipRatios)
%
% INPUTS:
%
%      tireModelName: 'magicFormula' or 'brush'.
%
%      normalForce: Fz on the tire [N], one number, more than 0.
%
%      frictionCoefficient: the road's sliding friction, one number, more
%      than 0.
%
%      tireParameters: one tire's structure, as fcn_VD_tireModel takes it
%      (for example vehicleParameters.TireFront).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the lateral force against the slip
%      angle. -1 is fast mode: input checks are skipped and nothing is
%      drawn. Default []: no plot.
%
% OUTPUTS:
%
%      tireEquations: a function of two columns, slip angles [rad] and slip
%      ratios (above -1), N x 1 each. It returns N x 3, [Fx Fy Mz], ISO
%      signs [N, N, N-m].
%
% DEPENDENCIES:
%
%      fcn_VD_tireLoadSensitivity
%      fcn_VD_tireModel
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      brushEquations = fcn_VD_tireEquationsAlone('brush', 4086, 0.75, vehicleParameters.TireFront);
%      tireForces = brushEquations([0.05; 0.10], [0; -0.1]);
%
%     See the script: script_test_fcn_VD_tireEquationsAlone
%     for a full test suite.
%
% This function was written on 2026_12_22 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireEquationsAlone
%   % * First write (W143, Q331 A): for the Tires demo's runtime panel
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireEquationsAlone
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	tireModelName
	normalForce
	frictionCoefficient
	tireParameters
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

tireModelName = char(tireModelName);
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
	if ~ismember(tireModelName, {'magicFormula', 'brush'})
		error('fcn_VD_tireEquationsAlone:badName', 'tireModelName must be ''magicFormula'' or ''brush''.');
	end
	inputValues = {normalForce, frictionCoefficient};
	inputNames = {'normalForce', 'frictionCoefficient'};
	for ith_input = 1:2
		thisValue = inputValues{ith_input};
		if ~isnumeric(thisValue) || ~isscalar(thisValue) || ~isfinite(thisValue) || thisValue <= 0
			error('fcn_VD_tireEquationsAlone:badNumber', '%s must be one number, more than 0.', inputNames{ith_input});
		end
	end
	if ~isstruct(tireParameters) || ~isscalar(tireParameters)
		error('fcn_VD_tireEquationsAlone:badParameters', 'tireParameters must be one structure.');
	end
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
% Everything that does not change with the slips, worked out once
Fz = normalForce;
mu = frictionCoefficient;
corneringCoefficient = fcn_VD_tireLoadSensitivity(tireParameters.CorneringCoefficient, Fz, ...
	tireParameters.LoadSensitivityStart, tireParameters.RatedLoad, tireParameters.RatedLoadFraction, FigNum=-1);
Ca = corneringCoefficient*Fz;                                   % N/rad
Cx = tireParameters.LongitudinalStiffnessCoefficient*Fz;        % N
trail = tireParameters.PneumaticTrail;                          % m

switch tireModelName
	case 'magicFormula'
		% B, C, D, E of the two forces and the moment, as in fcn_VD_tireFromAnchors
		peakSlipAngle = tireParameters.SlipAngleAtPeak;
		peakSlipRatio = tireParameters.SlipRatioAtPeak;
		D = tireParameters.PeakOverSliding*mu*Fz;
		C = 2 - (2/pi)*asin(min(1/tireParameters.PeakOverSliding, 1));
		curvature = @(BX) (BX - tan(pi/(2*C)))/(BX - atan(BX));
		By = Ca/(C*D);
		Ey = curvature(By*peakSlipAngle);
		Bx = Cx/(C*D);
		Ex = curvature(Bx*peakSlipRatio);
		% The moment peaks at a quarter of its zero crossing (anchor 12)
		scaledCrossing = fzero(@(x) atan(0.25*x) - atan(x)/2, [1E-6 1E6]);
		Cm = pi/atan(scaledCrossing);
		Bm = scaledCrossing/tireParameters.MomentZeroCrossing;
		Dm = trail*Ca/(Bm*Cm);
		tireEquations = @(slipAngles, slipRatios) fcn_INTERNAL_magicFormula(slipAngles, slipRatios, ...
			Bx, Ex, By, Ey, C, D, Bm, Cm, Dm, peakSlipRatio, tan(peakSlipAngle));

	case 'brush'
		% The static friction, read back from the library's force at a nearly
		% locked wheel: the whole patch slides there, so Fx = mu(v_s) Fz
		speedScale = 0.5;   % as in fcn_VD_tireBrush, fcn_INTERNAL_frictionLaw; its exponent is 2
		slidingSlip = -0.9;
		slidingForces = fcn_VD_tireModel('brush', [0 slidingSlip], Fz, mu, tireParameters, FigNum=-1);
		extraFriction = (abs(slidingForces(1))/(mu*Fz) - 1)*exp((slidingSlip/speedScale)^2);   % mu_s/mu - 1
		halfPatchLength = 3*trail;
		tireEquations = @(slipAngles, slipRatios) fcn_INTERNAL_brush(slipAngles, slipRatios, ...
			Ca, Cx, mu, extraFriction, speedScale, Fz, halfPatchLength);
end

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
flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	plotAngles = (-0.4:0.002:0.4)';
	plotForces = tireEquations(plotAngles, zeros(size(plotAngles)));
	plot(axesHandle, plotAngles, plotForces(:,2), 'LineWidth', 2);
	grid(axesHandle, 'on');
	xlabel(axesHandle, 'Slip angle [rad]');
	ylabel(axesHandle, 'F_y [N]');
	title(axesHandle, sprintf('%s, its equations alone', tireModelName), 'Interpreter', 'none');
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

%% fcn_INTERNAL_magicFormula
function tireForces = fcn_INTERNAL_magicFormula(slipAngles, slipRatios, Bx, Ex, By, Ey, C, D, Bm, Cm, Dm, peakSlipRatio, sigmaYAtPeak)
% Both slips at once, Bakker's method: the same steps as fcn_VD_tireModel's
sigmaX = slipRatios./(1 + slipRatios);
sigmaY = tan(slipAngles)./(1 + slipRatios);
slipSigns = 1 - 2*(slipRatios < 0);   % braking -1, traction +1
sigmaXAtPeak = peakSlipRatio./(1 + slipSigns*peakSlipRatio);
scaledX = abs(sigmaX)./sigmaXAtPeak;
scaledY = abs(sigmaY)/sigmaYAtPeak;
normalizedSlips = hypot(scaledX, scaledY);

% The pure curves at the pure slips of the same normalized slip
pureSigmaX = normalizedSlips.*sigmaXAtPeak;
isTraction = slipSigns > 0;
pureSigmaX(isTraction) = min(pureSigmaX(isTraction), 0.999);
BPhi = Bx*pureSigmaX./(1 - slipSigns.*pureSigmaX);
pureFx = abs(D*sin(C*atan(BPhi - Ex*(BPhi - atan(BPhi)))));
pureSlipAngles = atan(normalizedSlips*sigmaYAtPeak);
BPhi = By*pureSlipAngles;
pureFy = abs(D*sin(C*atan(BPhi - Ey*(BPhi - atan(BPhi)))));

% The force's size and direction, from elastic to sliding
betaElastic = atan2(scaledY, scaledX);
betaSliding = atan2(abs(sigmaY), abs(sigmaX));
turnedShares = (2/pi)*atan(normalizedSlips.^2);
saturations = min(normalizedSlips, 1);
blendedFx = pureFx - saturations.*(pureFx - pureFy).*sin(betaElastic).^2;
blendedFy = pureFy + saturations.*(pureFx - pureFy).*cos(betaElastic).^2;
forceAngles = (1 - turnedShares).*betaElastic + turnedShares.*betaSliding;
pureMz = Dm*sin(Cm*atan(Bm*pureSlipAngles));
tireForces = [slipSigns.*cos(forceAngles).*blendedFx, ...
	-sign(sigmaY).*sin(forceAngles).*blendedFy, ...
	sign(sigmaY).*sin(betaElastic).*pureMz];
end % Ends fcn_INTERNAL_magicFormula

%% fcn_INTERNAL_brush
function tireForces = fcn_INTERNAL_brush(slipAngles, slipRatios, Ca, Cx, mu, extraFriction, speedScale, Fz, halfPatchLength)
% The same steps as fcn_VD_tireBrush's: friction at the sliding speed, then
% the gripping and the sliding part of the patch
tangents = tan(slipAngles);
slidingForces = mu*Fz*(1 + extraFriction*exp(-(slipRatios.^2 + tangents.^2)/speedScale^2));
sigmaX = slipRatios./(1 + slipRatios);
sigmaY = tangents./(1 + slipRatios);
psi = min(hypot(Cx*sigmaX, Ca*sigmaY)./(3*slidingForces), 1);
slipSizes = max(hypot(sigmaX, sigmaY), eps);
grippingShares = (1 - psi).^2;
slidingParts = slidingForces.*psi.^2.*(3 - 2*psi)./slipSizes;
tireForces = [Cx*sigmaX.*grippingShares + slidingParts.*sigmaX, ...
	-(Ca*sigmaY.*grippingShares + slidingParts.*sigmaY), ...
	Ca*sigmaY*(halfPatchLength/3).*grippingShares.*(1 - 4*psi) ...
	+ 3*slidingForces*halfPatchLength.*sigmaY./slipSizes.*psi.^2.*grippingShares];
end % Ends fcn_INTERNAL_brush
