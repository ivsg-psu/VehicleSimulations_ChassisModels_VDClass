function [wheelLabels, signatures, isConsistent] = fcn_VD_wheelLabelsFromForces(brakeForces, steerForces, options)
%% fcn_VD_wheelLabelsFromForces
% Names each wheel of a model from what it does to the body: one wheel at
% a time is braked (B), then steered a small positive angle (S), all other
% wheels doing nothing, and the net forces on the body are recorded (Sean's
% inject/measure test, D219). The signs of the net lateral force, the net
% longitudinal force and the yaw moment then say which wheel it was, in
% ISO body axes (x forward, y left, z up; README C1, C2):
%
%                 B (braked)       S (steered +)
%   front left    ( 0, -, + )      ( +, 0, + )
%   rear left     ( 0, -, + )      ( +, 0, - )
%   rear right    ( 0, -, - )      ( +, 0, - )
%   front right   ( 0, -, - )      ( +, 0, + )
%
% in the order (F_lateral, F_longitudinal, moment). Braking tells left
% from right (a brake on the left yaws the car left), steering tells front
% from rear (a front tire pushed left yaws it left, a rear one right). A
% sign is "0" when its size is below ZeroFraction of the largest of the
% three. Every force makes a moment, so the moment is never "0" here.
% Steering is not needed: without it (steerForces all NaN) only the side
% is found, and the label is "left" or "right".
%
% FORMAT:
%
%      [wheelLabels, signatures, isConsistent] = fcn_VD_wheelLabelsFromForces( ...
%          brakeForces, steerForces, (ZeroFraction=...), (FigNum=...))
%
% INPUTS:
%
%      brakeForces: N x 3, one row per wheel index of the model, [F_lateral
%      F_longitudinal moment] on the body when only that wheel is braked
%      (any consistent units: N, N, N-m, or accelerations).
%
%      steerForces: N x 3, the same when only that wheel is steered a small
%      positive angle (left). NaN rows (or all NaN) when the model cannot
%      steer that wheel.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      ZeroFraction: a value smaller than this fraction of the largest of
%      its row counts as 0. Default 0.05.
%
%      FigNum: -1 is fast mode (input checks skipped). Nothing is drawn.
%      Default [].
%
% OUTPUTS:
%
%      wheelLabels: N x 1 string, each wheel's name: "FL", "RL", "RR", "FR"
%      (README C5 letters), "left" or "right" (no steering result), or
%      "?" (the signs fit no wheel).
%
%      signatures: N x 1 string, the signs found, e.g. "B(0,-,+) S(+,0,+)".
%
%      isConsistent: true if every wheel got a name and no two the same.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % A model in the order [FL; FR; RL; RR]
%      brake = [0 -1 0.8; 0 -1 -0.8; 0 -1 0.8; 0 -1 -0.8];
%      steer = [1 0 1.3; 1 0 1.3; 1 0 -1.5; 1 0 -1.5];
%      labels = fcn_VD_wheelLabelsFromForces(brake, steer)   % ["FL"; "FR"; "RL"; "RR"]
%
%     See the script: script_test_fcn_VD_wheelLabelsFromForces
%     for a full test suite; fcn_VD_dt7dofCheckWheelOrder uses it.
%
% This function was written on 2026_12_19 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelLabelsFromForces
%   % * First write (W018, D219): Sean's wheel-labeling test
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelLabelsFromForces
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	brakeForces
	steerForces
	options.ZeroFraction = 0.05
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
	if ~isnumeric(brakeForces) || size(brakeForces,2) ~= 3 || size(brakeForces,1) < 1 || any(~isfinite(brakeForces(:)))
		error('fcn_VD_wheelLabelsFromForces:badBrake', 'brakeForces must be N x 3 finite numbers [F_lateral F_longitudinal moment], one row per wheel.');
	end
	if ~isnumeric(steerForces) || ~isequal(size(steerForces), size(brakeForces))
		error('fcn_VD_wheelLabelsFromForces:badSteer', 'steerForces must be the same size as brakeForces (NaN where a wheel cannot steer).');
	end
	if ~isnumeric(options.ZeroFraction) || ~isscalar(options.ZeroFraction) || ~(options.ZeroFraction > 0 && options.ZeroFraction < 1)
		error('fcn_VD_wheelLabelsFromForces:badZeroFraction', 'ZeroFraction must be one number between 0 and 1.');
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
% Sean's table (D219), rows FL, RL, RR, FR (README C5), signs of
% (F_lateral, F_longitudinal, moment)
expectedLabels = ["FL"; "RL"; "RR"; "FR"];
expectedBrake = [0 -1 1; 0 -1 1; 0 -1 -1; 0 -1 -1];
expectedSteer = [1 0 1; 1 0 -1; 1 0 -1; 1 0 1];

numberOfWheels = size(brakeForces, 1);
wheelLabels = strings(numberOfWheels, 1);
signatures = strings(numberOfWheels, 1);
for ith_wheel = 1:numberOfWheels
	brakeSigns = fcn_INTERNAL_signs(brakeForces(ith_wheel,:), options.ZeroFraction);
	hasSteer = all(isfinite(steerForces(ith_wheel,:)));
	signatures(ith_wheel) = "B" + fcn_INTERNAL_text(brakeSigns);
	if hasSteer
		steerSigns = fcn_INTERNAL_signs(steerForces(ith_wheel,:), options.ZeroFraction);
		signatures(ith_wheel) = signatures(ith_wheel) + " S" + fcn_INTERNAL_text(steerSigns);
		isMatch = all(expectedBrake == brakeSigns, 2) & all(expectedSteer == steerSigns, 2);
		if 1 == sum(isMatch)
			wheelLabels(ith_wheel) = expectedLabels(isMatch);
		else
			wheelLabels(ith_wheel) = "?";
		end
	else
		% Braking alone: the side only
		if isequal(brakeSigns(1:2), [0 -1]) && brakeSigns(3) == 1
			wheelLabels(ith_wheel) = "left";
		elseif isequal(brakeSigns(1:2), [0 -1]) && brakeSigns(3) == -1
			wheelLabels(ith_wheel) = "right";
		else
			wheelLabels(ith_wheel) = "?";
		end
	end
end
namedWheels = wheelLabels(ismember(wheelLabels, expectedLabels));
isConsistent = ~any(wheelLabels == "?") && numel(unique(namedWheels)) == numel(namedWheels);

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
% Nothing to plot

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

%% fcn_INTERNAL_signs
function signs = fcn_INTERNAL_signs(values, zeroFraction)
% +1, -1 or 0 for each value; 0 when it is small next to the largest
largest = max(abs(values));
signs = sign(values);
signs(abs(values) < zeroFraction*largest) = 0;
end % Ends fcn_INTERNAL_signs

%% fcn_INTERNAL_text
function text = fcn_INTERNAL_text(signs)
% (0,-,+) style text for a row of signs
symbols = ["-", "0", "+"];
text = "(" + strjoin(symbols(signs + 2), ",") + ")";
end % Ends fcn_INTERNAL_text
