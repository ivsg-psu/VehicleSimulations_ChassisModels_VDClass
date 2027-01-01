function [staticRatios, speedScale, velocityExponent] = fcn_VD_tireBrushStaticRatio(stiffnessRatios, peakOverSliding, options)
%% fcn_VD_tireBrushStaticRatio
% The brush tire's static friction, as a ratio to its sliding friction,
% solved so that its braking force peaks at a chosen height. The friction
% falls with the sliding speed by Svendenius's (4.14):
%
%      J. Svendenius, "Tire Models for Use in Braking Applications",
%      licentiate thesis ISRN LUTFD2/TFRT--3232--SE, Lund Institute of
%      Technology, November 2003, eq. (4.14), p. 74:
%
%      mu(v_s) = mu + (mu_s - mu) exp(-(|v_s|/v_st)^epsilon)
%
% mu is the sliding friction. This function gives mu_s/mu, and the two
% numbers that the tire's anchors do not set: v_st as a ratio to the
% wheel's forward speed, and epsilon. fcn_VD_tireBrush and the vehicle
% models' solvers (option TirePeakOverSliding of fcn_VD_st5dofRK4 and
% fcn_VD_dt7dofRK4) take all three from here.
%
% FORMAT:
%
%      [staticRatios, speedScale, velocityExponent] = ...
%          fcn_VD_tireBrushStaticRatio(stiffnessRatios, peakOverSliding, (FigNum=...))
%
% INPUTS:
%
%      stiffnessRatios: N x 1, C_x/(mu Fz) of each tire: its longitudinal
%      stiffness [N] over its sliding force [N]. More than 0.
%
%      peakOverSliding: the braking curve's peak over its sliding force,
%      one number, 1 to 2.5. 1: one constant friction (staticRatios are 1).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 is fast mode: input checks are skipped. Nothing is
%      plotted. Default [].
%
% OUTPUTS:
%
%      staticRatios: N x 1, mu_s/mu.
%
%      speedScale: v_st over the wheel's forward speed.
%
%      velocityExponent: epsilon.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      fcn_VD_tireBrushStaticRatio(73000/(0.75*4086), 1.15)
%
%     See the script: script_test_fcn_VD_tireBrushStaticRatio
%     for a full test suite.
%
% This function was written on 2026_12_22 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrushStaticRatio
%   % * First write (W138, D265): moved out of fcn_VD_tireBrush, unchanged,
%   %   so the vehicle models use the same solve
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrushStaticRatio
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	stiffnessRatios
	peakOverSliding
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
	if ~isnumeric(stiffnessRatios) || any(~(stiffnessRatios(:) > 0)) || any(~isfinite(stiffnessRatios(:)))
		error('fcn_VD_tireBrushStaticRatio:badStiffness', 'stiffnessRatios must be finite numbers more than 0.');
	end
	if ~isnumeric(peakOverSliding) || ~isscalar(peakOverSliding) || ~(peakOverSliding >= 1) || peakOverSliding > 2.5
		error('fcn_VD_tireBrushStaticRatio:badPeak', 'peakOverSliding must be one number from 1 to 2.5.');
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
% EDIT HERE: the two parameters of (4.14) that the anchors do not set.
% The thesis fixes them too, to fit its truck tire (epsilon = 0.5, v_st =
% 30 m/s, p. 75); that friction is still far above mu_k at a locked wheel,
% where this repo's anchors ask for the sliding force. So (E, estimated):
velocityExponent = 2;                    % epsilon
speedScale = 0.5;                        % v_st/v_x: at a locked wheel (|v_s| = v_x)
                                         % 98 percent of the fall is done, exp(-4) is left
% Of the pairs tried, this one comes close to both the cornering peak and
% the sliding force (D256; the table is in TireAnchors 6.9).

staticRatios = ones(numel(stiffnessRatios), 1);
if peakOverSliding > 1
	[distinctRatios, ~, groupNumbers] = unique(round(stiffnessRatios(:), 9));
	for ith_group = 1:numel(distinctRatios)
		staticRatios(groupNumbers == ith_group) = fcn_INTERNAL_staticRatio(distinctRatios(ith_group), peakOverSliding, speedScale, velocityExponent);
	end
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
% (nothing to plot)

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

%% fcn_INTERNAL_staticRatio
function staticRatio = fcn_INTERNAL_staticRatio(stiffnessRatio, peakOverSliding, speedScale, velocityExponent)
% mu_s/mu_k, solved so that pure braking peaks at peakOverSliding x mu_k Fz.
% The solve takes most of a call's time and its answer depends only on the
% four inputs, so each answer is kept and reused when the same four numbers
% come again. The load enters only through stiffnessRatio, C_x/(mu_k Fz), so
% where C_x grows in proportion to the load (fcn_VD_tireModel) only a new
% friction is solved anew. All four numbers are compared, so a kept answer
% cannot be used for another tire; "clear functions" empties the list.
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
	error('fcn_VD_tireBrushStaticRatio:peakOutOfReach', ...
		'This tire is too soft (C_x/(mu Fz) = %.2f) for its braking force to peak at %.2f x sliding.', stiffnessRatio, peakOverSliding);
end
staticRatio = fzero(peakGap, [1 4]);

mostKept = 1000;   % then start over, so a long simulation cannot fill the memory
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
