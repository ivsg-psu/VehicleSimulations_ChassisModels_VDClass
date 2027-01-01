function vehicleState = fcn_VD_st2dofStatesToStruct(states, U, options)
%% fcn_VD_st2dofStatesToStruct
% Turns the st2dof state vector into a structure with NAMED fields. This is
% the ONE place that says which column of the st2dof state is which, so
% controllers and plots can use names (vehicleState.Y) instead of column
% numbers (states(4)), which are easy to get wrong.
%
% The st2dof state order (used by fcn_VD_st2dofDerivatives,
% fcn_VD_st2dofRK4 and the st2dof Simulink model) is:
%
%     states = [V r X Y Phi]
%
% FORMAT:
%
%      vehicleState = fcn_VD_st2dofStatesToStruct(states, U, (FigNum=...))
%
% INPUTS:
%
%      states: a 1x5 st2dof state vector [V r X Y Phi]:
%          V   : body-fixed lateral velocity, in m/s
%          r   : yaw rate, in rad/s
%          X   : global X position of the CG, in m
%          Y   : global Y position of the CG, in m
%          Phi : yaw angle, in rad, from the X axis toward the Y axis
%
%      U: the longitudinal velocity, in m/s (an input, not a state, in
%      the st2dof model).
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      FigNum: unused (no plot); -1 skips input checks. Default: [].
%
% OUTPUTS:
%
%      vehicleState: a structure with fields V, r, X, Y, Phi and U.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_st2dofStatesToStruct
%     for a full test suite.
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofStatesToStruct
%   % * First write (W019): one home for the st2dof state order.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofStatesToStruct
%   % * Moved from Functions/Controllers to Functions/st2dof_MATLAB, name unchanged (W043, D065)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofStatesToStruct
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - Same kind of function for st5dof and dt7dof, so every model's state
%   order is written down once.

arguments
	states (1,5) double
	U (1,1) double
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
if ~flag_max_speed
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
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
% The arguments block above checks the inputs; the rest is checked where it is used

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
vehicleState = struct( ...
	'V',   states(1), ...
	'r',   states(2), ...
	'X',   states(3), ...
	'Y',   states(4), ...
	'Phi', states(5), ...
	'U',   U);

%% Plot the results (for debugging)?
% No plot: this function only renames numbers.

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
