function steeringActuator = fcn_VD_steeringActuatorForSimulink(steeringSubsystem, deltaT, options)
%% fcn_VD_steeringActuatorForSimulink
% Turns the closed-loop solvers' option SteeringSubsystem into the variable
% steeringActuator that the Simulink models read, so a Simulink run takes
% the SAME structure as its MATLAB twin.
%
% The models hold one shared part, sub_VD_steeringActuator.slx, between the
% steering command and the tires. It calls the actuator's MATLAB function
% once per deltaT and holds the angle it returns, as fcn_VD_st5dofRK4 and
% the other MATLAB solvers do. Simulink cannot hold a function handle in a
% block parameter or a structure in a block's memory, so this function
% turns the handle into its name and the states into a row of numbers with
% their field names beside them.
%
% FORMAT:
%
%      steeringActuator = fcn_VD_steeringActuatorForSimulink( ...
%          steeringSubsystem, deltaT, (FigNum=...))
%
% INPUTS:
%
%      steeringSubsystem: [] (no actuator: the command goes straight to
%      the tires) or the structure of the solvers' option
%      SteeringSubsystem, with fields Function, Parameters and, optionally,
%      InitialStates (see fcn_VD_st2dofClosedLoopRK4). The function must
%      have a name (not an anonymous @(...) function), and each field of
%      its states must be one number.
%
%      deltaT: the time step, in s.
%
%      (OPTIONAL INPUTS)
%
%      FigNum (Name=Value): -1 skips input checks (fast mode). There is no
%      plot. Default: [].
%
% OUTPUTS:
%
%      steeringActuator: a structure with
%          FlagOn             : 1 with an actuator, 0 without
%          FunctionName       : the actuator's name (text)
%          Parameters         : its parameters, unchanged
%          StateNames         : the names of its states' fields
%          FlagInitialStates  : 1 when InitialStateValues are to be used, 0
%                               to start as the Parameters say
%          InitialStateValues : the starting states, a 1xN row
%
% DEPENDENCIES:
%
%      the actuator's Function
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_steeringActuatorForSimulink
%     for a full test suite.
%
% This function was written on 2026_12_22 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_steeringActuatorForSimulink
%   % * First write (SUB-Q003): the steering actuator in Simulink
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_steeringActuatorForSimulink
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	steeringSubsystem
	deltaT (1,1) double {mustBePositive}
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
if flag_check_inputs && ~isempty(steeringSubsystem)
	if ~isstruct(steeringSubsystem) || ~all(isfield(steeringSubsystem, {'Function','Parameters'}))
		error('fcn_VD_steeringActuatorForSimulink:steeringSubsystem', 'SteeringSubsystem must be [] or a structure with fields Function and Parameters.');
	end
	if isa(steeringSubsystem.Function, 'function_handle') && startsWith(func2str(steeringSubsystem.Function), '@')
		error('fcn_VD_steeringActuatorForSimulink:anonymousFunction', 'Simulink needs the actuator''s name: put the function in a file of its own.');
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
steeringActuator = struct('FlagOn', 0, 'FunctionName', '', 'Parameters', struct(), ...
	'StateNames', {{}}, 'FlagInitialStates', 0, 'InitialStateValues', 0);
if ~isempty(steeringSubsystem)
	steeringActuator.FlagOn = 1;
	if isa(steeringSubsystem.Function, 'function_handle')
		steeringActuator.FunctionName = func2str(steeringSubsystem.Function);
	else
		steeringActuator.FunctionName = char(steeringSubsystem.Function);
	end
	steeringActuator.Parameters = steeringSubsystem.Parameters;

	% One trial call, only to learn which states the actuator keeps
	initialStates = [];
	if isfield(steeringSubsystem, 'InitialStates')
		initialStates = steeringSubsystem.InitialStates;
	end
	[~, exampleStates] = feval(steeringActuator.FunctionName, 0, initialStates, steeringActuator.Parameters, deltaT, 'FigNum', -1);
	if ~isstruct(exampleStates) || ~isscalar(exampleStates) || ...
			~all(structfun(@(value) isnumeric(value) && isscalar(value), exampleStates))
		error('fcn_VD_steeringActuatorForSimulink:states', '%s must keep its states in a structure whose fields are single numbers.', steeringActuator.FunctionName);
	end
	steeringActuator.StateNames = fieldnames(exampleStates)';
	steeringActuator.InitialStateValues = zeros(1, numel(steeringActuator.StateNames));
	if ~isempty(initialStates)
		steeringActuator.FlagInitialStates = 1;
		steeringActuator.InitialStateValues = cellfun(@(name) initialStates.(name), steeringActuator.StateNames);
	end
end

%% Plot the results (for debugging)?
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

% (none)
