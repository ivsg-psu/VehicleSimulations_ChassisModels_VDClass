function vehicleState = fcn_VD_statesToStruct(states, modelName, options)
%% fcn_VD_statesToStruct
% Turns any model's states into a structure with NAMED fields, using the
% one list of state orders in fcn_VD_getStateNames. Works for one state
% vector or a whole history (one row per time), so plots and controllers
% can write vehicleState.Phi instead of states(:,5). (VDCore W030)
%
% FORMAT:
%
%      vehicleState = fcn_VD_statesToStruct(states, modelName, (FigNum=...))
%
% INPUTS:
%
%      states: the model's states, either one vector (1 x n or n x 1) or a
%      history N x n, one row per time (as the RK4 functions return).
%      n must match the model's number of states.
%
%      modelName: text, a model known to fcn_VD_getStateNames (for
%      example "st2dof", "st5dof", "dt7dof").
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      FigNum: unused (no plot); -1 skips input checks. Default: [].
%
% OUTPUTS:
%
%      vehicleState: a structure with one field per state, named as in
%      fcn_VD_getStateNames. Each field is a number (one vector in) or an
%      N x 1 column (a history in).
%
% DEPENDENCIES:
%
%      fcn_VD_getStateNames
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_statesToStruct
%     for a full test suite.
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_statesToStruct
%   % * First write (VDCore W030).
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_statesToStruct
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - fcn_VD_st2dofStatesToStruct (Controllers) could call this one; it
%   also adds U, which is an input in st2dof, not a state.

arguments
	states {mustBeNumeric}
	modelName {mustBeTextScalar}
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
stateNames = fcn_VD_getStateNames(modelName, FigNum=-1);
numStates = length(stateNames);

% A single vector may come as a row or a column; a history is N x n
if isvector(states) && numel(states)==numStates
	states = states(:)';
end
if size(states,2)~=numStates
	error('fcn_VD_statesToStruct:wrongSize', ...
		'Model "%s" has %d states, but the states given have %d columns (size %s).', ...
		char(modelName), numStates, size(states,2), mat2str(size(states)));
end

vehicleState = struct();
for ith_state = 1:numStates
	vehicleState.(stateNames(ith_state)) = states(:,ith_state);
end

%% Plot the results (for debugging)?
% No plot: this function only renames numbers.

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
