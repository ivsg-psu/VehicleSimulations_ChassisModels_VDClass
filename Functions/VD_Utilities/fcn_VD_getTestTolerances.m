function tolerance = fcn_VD_getTestTolerances(toleranceName, options)
%% fcn_VD_getTestTolerances
% The ONE place where VDClass's pass/fail tolerances for tests are set
% (README guideline D2), so a number is tuned here, once, and every test
% and comparison script uses the same value.
%
% FORMAT:
%
%      tolerance = fcn_VD_getTestTolerances((toleranceName), (FigNum=...))
%
% INPUTS:
%
%      (OPTIONAL INPUTS)
%
%      toleranceName: the name of one tolerance (text). If left out or
%      empty, all of them are returned as a structure. The names are:
%
%          'MATLABvsSimulink' : the largest allowed difference between a
%                               MATLAB simulation and its Simulink twin, on
%                               every state and every input, at every time
%                               step. Both must use the same solver (ode4,
%                               classic Runge-Kutta) and the same fixed
%                               time step. Units are those of each signal
%                               (m, m/s, rad, rad/s). Value: 1E-6.
%          'SimulinkSolver'   : the solver both must use: 'ode4'.
%
%      FigNum (Name=Value): not used for plotting; -1 skips input checks
%      (fast mode). Default: [].
%
% OUTPUTS:
%
%      tolerance: the named value, or a structure of all of them.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      maxDifference = max(abs(stateTrajectoryMATLAB - stateTrajectorySimulink), [], 'all');
%      assert(maxDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));
%
%     See the script: script_test_fcn_VD_getTestTolerances
%     for a full test suite.
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getTestTolerances
%   % * First write (W058): MATLAB vs Simulink within 1E-6, same solver
%   %   and step (Sean, 2026-12-02 09:57, D098).
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getTestTolerances
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	toleranceName = ''
	options.FigNum = []
end

%% Debugging and Input checks
flag_check_inputs = ~isequal(options.FigNum,-1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EDIT HERE: the tolerances (the one list, README D2)
allTolerances = struct( ...
	'MATLABvsSimulink', 1E-6, ...
	'SimulinkSolver', 'ode4');
% End of EDIT HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if isempty(toleranceName)
	tolerance = allTolerances;
	return
end

toleranceName = char(toleranceName);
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
if flag_check_inputs && ~isfield(allTolerances, toleranceName)
	error('fcn_VD_getTestTolerances:unknownName', ...
		'Unknown tolerance ''%s''. Expected one of: %s', toleranceName, strjoin(fieldnames(allTolerances)', ', '));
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
tolerance = allTolerances.(toleranceName);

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

end % Ends main function
