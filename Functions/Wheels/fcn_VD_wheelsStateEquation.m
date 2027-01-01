function statesDerivative = fcn_VD_wheelsStateEquation(time, states, acceleration, options)
%% fcn_VD_wheelsStateEquation
% The rates of a car's velocity states from its accelerations: in axes that
% turn with the car, dU/dt = ax + r V and dV/dt = ay - r U. Any number of
% wheels.
%
% FORMAT:
%
%      statesDerivative = fcn_VD_wheelsStateEquation( ...
%          time, states, acceleration, (FigNum=...))
%
% INPUTS:
%
%      time: not used; it is here because solvers call f(time, states).
%
%      states: (3 + N) x 1, [U; V; r; each wheel's spin speed].
%
%      acceleration: (3 + N) x 1, from fcn_VD_wheelsBodyAcceleration.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips the input checks (fast mode). Nothing is plotted.
%      Default [].
%
% OUTPUTS:
%
%      statesDerivative: (3 + N) x 1, the time derivative of states.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      statesDerivative = fcn_VD_wheelsStateEquation(0, [20; 0.3; 0.2; 66; 67], [-1; 4; 0.1; 2; 2]);
%
%     See the script: script_test_fcn_VD_wheelsStateEquation
%     for a full test suite.
%
% The formulas were written by Satya Prasad (2021).
% This function was written on 2026_12_23 by
% S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsStateEquation
%   % * First write (W172, Q391 B): one function in place of the twins
%   %   fcn_VD_st5dofStateEquation and fcn_VD_dt7dofStateEquation.
%   %   The formulas are theirs, unchanged
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsStateEquation
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	time
	states
	acceleration
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if flag_max_speed
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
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
	validateattributes(states, {'numeric'}, {'column','nonnan'}, mfilename, 'states');
	validateattributes(acceleration, {'numeric'}, {'column','nonnan','numel',numel(states)}, mfilename, 'acceleration');
	if numel(states) < 4
		error('fcn_VD_wheelsStateEquation:states', 'states must be [U; V; r; each wheel''s spin speed].');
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
statesDerivative = [acceleration(1) + states(3)*states(2); acceleration(2) - states(3)*states(1); acceleration(3:end)];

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
% Nothing more is plotted here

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
