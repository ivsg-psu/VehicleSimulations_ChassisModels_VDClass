function tireForces = fcn_VD_tireLinear(tireSlips, corneringStiffnesses, longitudinalStiffnesses, options)
%% fcn_VD_tireLinear
% The linear tire, one row per tire, in the tire models' folder: the
% force is the stiffness times the slip, with no friction limit:
%
%      Fx = C_x kappa,    Fy = -C_alpha alpha,    Mz = -t Fy
%
% (ISO signs, README C1, C2; D105). It is the same formula as the st2dof
% model's fcn_VD_st2dofTireForcesLinear (which works per axle, from the
% vehicle structure); that function stays as it is (the vehicle models
% move to the tire folder later, D205). Its test checks the two agree.
%
% FORMAT:
%
%      tireForces = fcn_VD_tireLinear(tireSlips, corneringStiffnesses, ...
%          longitudinalStiffnesses, (PneumaticTrails=...), (FigNum=...))
%
% INPUTS:
%
%      tireSlips: N x 2, [slipAngle slipRatio] per tire: alpha in rad,
%      kappa = (R omega - V)/V.
%
%      corneringStiffnesses: C_alpha [N/rad], N x 1 or one number, 0 or
%      more.
%
%      longitudinalStiffnesses: C_x [N], N x 1 or one number, 0 or more.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      PneumaticTrails: t [m], N x 1 or one number. Default 0 (no moment).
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
%
% EXAMPLES:
%
%      tireForces = fcn_VD_tireLinear([0.02 0; 0.01 -0.05], [41680; 38091], [93579; 61429], ...
%          PneumaticTrails=0.03, FigNum=1);
%
%     See the script: script_test_fcn_VD_tireLinear
%     for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireLinear
%   % * First write (card #2, D205 (c)): the linear tire in the tire
%   %   folder, one row per tire
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireLinear
%   % * Section titles and header as in the IVSG template; same code (W189)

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
	options.PneumaticTrails = 0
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
	fcn_DebugTools_checkInputsToFunctions(tireSlips, '2column_of_numbers');
	numberOfTires = size(tireSlips, 1);
	inputValues = {corneringStiffnesses, longitudinalStiffnesses, options.PneumaticTrails};
	inputNames = {'corneringStiffnesses', 'longitudinalStiffnesses', 'PneumaticTrails'};
	for ith_input = 1:numel(inputValues)
		thisValue = inputValues{ith_input};
		if ~isnumeric(thisValue) || ~(isscalar(thisValue) || numel(thisValue) == numberOfTires) ...
				|| any(~isfinite(thisValue(:))) || any(thisValue(:) < 0)
			error('fcn_VD_tireLinear:badParameter', '%s must be one number or one per tire, finite and 0 or more.', inputNames{ith_input});
		end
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
lateralForces = -corneringStiffnesses(:).*tireSlips(:,1);
longitudinalForces = longitudinalStiffnesses(:).*tireSlips(:,2);
aligningMoments = -options.PneumaticTrails(:).*lateralForces;
tireForces = [longitudinalForces lateralForces aligningMoments];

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
	bar(axesHandle, tireForces(:,1:2));
	grid(axesHandle, 'on');
	xlabel(axesHandle, 'Tire');
	ylabel(axesHandle, 'Force [N]');
	legend(axesHandle, {'F_x', 'F_y'}, 'Location', 'best');
	title(axesHandle, 'Linear tire, per tire');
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
