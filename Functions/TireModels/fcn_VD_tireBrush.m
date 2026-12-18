function tireForces = fcn_VD_tireBrush(tireSlips, corneringStiffnesses, longitudinalStiffnesses, ...
	frictionCoefficients, normalForces, options)
%% fcn_VD_tireBrush
% The combined-slip brush tire (Svendenius), one row per tire, in the tire
% models' folder. It runs the very code the st5dof and dt7dof models use
% (fcn_VD_st5dofTireForcesBrush for the forces,
% fcn_VD_dt7dofAligningMomentsBrush for the aligning moment), so its
% numbers are theirs; those functions stay where they are, and the vehicle
% models move to the tire folder later (D205). They take a fixed number of
% wheels (2 or 4); this wrapper takes any number of tires and feeds them
% through two (or four) at a time.
%
% The brush tire bends over from the linear tire's slopes and reaches the
% friction limit mu Fz when the whole contact patch slides, at
% tan(alpha) = 3 mu Fz / C_alpha (pure cornering). Its aligning moment
% comes from where the force acts in the patch: at zero slip the trail is
% a/3 (a: half the patch length), and the moment falls to zero as the
% patch slides. The moment is computed from the slip angle alone (as in
% dt7dof).
%
% Signs: ISO (README C1, C2; D105): Fy = -C_alpha alpha and
% Mz = +(a/3) C_alpha alpha near zero; Fx = +C_x kappa.
%
% FORMAT:
%
%      tireForces = fcn_VD_tireBrush(tireSlips, corneringStiffnesses, ...
%          longitudinalStiffnesses, frictionCoefficients, normalForces, ...
%          (PatchLengths=...), (FigNum=...))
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
%      fcn_VD_st5dofTireForcesBrush, fcn_VD_dt7dofAligningMomentsBrush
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
end

%% Main code starts here
numberOfTires = size(tireSlips, 1);
normalForces = normalForces(:);
corneringStiffnesses = corneringStiffnesses(:) + zeros(numberOfTires, 1);
longitudinalStiffnesses = longitudinalStiffnesses(:) + zeros(numberOfTires, 1);
frictionCoefficients = frictionCoefficients(:) + zeros(numberOfTires, 1);

tireForces = zeros(numberOfTires, 3);
onGround = find(normalForces > 0 & frictionCoefficients > 0);

% Forces: two tires at a time through the st5dof function (a lone last
% tire goes through with itself)
for ith_pair = 1:2:numel(onGround)
	rows = onGround(min([ith_pair; ith_pair + 1], numel(onGround)));
	pairVehicle = struct('Ca', corneringStiffnesses(rows), 'Cx', longitudinalStiffnesses(rows));
	pairForces = fcn_VD_st5dofTireForcesBrush(tireSlips(rows,1), tireSlips(rows,2), normalForces(rows), ...
		frictionCoefficients(rows), pairVehicle);
	tireForces(rows, 1:2) = pairForces;   % already ISO: Fy negative for a positive slip angle
end

% Aligning moments: four tires at a time through the dt7dof function
if ~isempty(options.PatchLengths)
	patchLengths = options.PatchLengths(:) + zeros(numberOfTires, 1);
	for ith_quad = 1:4:numel(onGround)
		rows = onGround(min(ith_quad + (0:3)', numel(onGround)));
		quadVehicle = struct('Ca', corneringStiffnesses(rows), 'contact_patch_length', patchLengths(rows), 'friction_ratio', 1);
		tireForces(rows, 3) = fcn_VD_dt7dofAligningMomentsBrush(tireSlips(rows,1), normalForces(rows), ...
			frictionCoefficients(rows), quadVehicle);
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

% (none)
