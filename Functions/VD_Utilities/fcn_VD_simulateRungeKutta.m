function [stateHistory, timeHistory] = fcn_VD_simulateRungeKutta(derivativeFunction, initialStates, simulationTimes, options)
%% fcn_VD_simulateRungeKutta
% Simulates a model over a whole list of times with the classic 4th-order
% Runge-Kutta method (the same method as Simulink's ode4), keeping the
% states as a COLUMN vector inside the solver (README B2 and C3).
%
% It is the column-wise solver of W057, built beside fcn_VD_RungeKutta
% (README B1): fcn_VD_RungeKutta takes one step and leaves the loop over
% time to each model's RK4 function; this function does the loop once,
% for every model.
%
% MANY RUNS AT ONCE (MultipleRuns=true, D044): the four Runge-Kutta lines
% do not care how many columns the states have. Give K starting states as
% the K columns of an n x K matrix, and a derivative that works on all K
% columns at once, and all K runs are integrated together, with no loop
% over runs: 1 run or a million use the same lines (D040). This is how
% maneuver envelopes are computed (many steering commands from one
% starting state).
%
% FORMAT:
%
%      [stateHistory, timeHistory] = fcn_VD_simulateRungeKutta( ...
%          derivativeFunction, initialStates, simulationTimes, ...
%          (Inputs=...), (MultipleRuns=...), (FigNum=...))
%
% INPUTS:
%
%      derivativeFunction: a function handle, called as
%
%          dStatesDt = derivativeFunction(t, states, inputs)
%
%      where t is a time (1x1), states is an n x 1 column, inputs is one
%      1 x m row of Inputs (or [] when there are no Inputs), and dStatesDt
%      must be an n x 1 column. With MultipleRuns=true, states is n x K,
%      inputs is 1 x m (the same for every run) or K x m (one row per
%      run), and dStatesDt must be n x K.
%
%      initialStates: n x 1 column, the states at simulationTimes(1). With
%      MultipleRuns=true, n x K: one column per run.
%
%      simulationTimes: N x 1 column of times, strictly increasing (the
%      steps do not have to be equal), in seconds.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Inputs: N x m, one row per time in simulationTimes. The row for
%      time k is held constant during the step from time k to time k+1
%      (zero-order hold), as the models' RK4 functions do. The last row
%      is not used for a step but is kept so rows match times. With
%      MultipleRuns=true it may also be N x m x K: different inputs for
%      each run (page k for run k). Default: [] (no inputs).
%
%      MultipleRuns: false (default) or true. true allows initialStates to
%      have K columns, one per run. It must be asked for, so that states
%      given by mistake as a row still stop with an error (README C3).
%
%      FigNum: a figure number to plot every state against time. If -1,
%      skips all input checks and plotting (fast mode, for callers that
%      have already checked their inputs). Default: [] (no plot).
%
% OUTPUTS:
%
%      stateHistory: N x n, one row per time, one column per state (row k
%      is the states at simulationTimes(k); row 1 is initialStates').
%      With MultipleRuns=true: N x n x K, page k for run k (also when
%      K = 1, so the shape does not depend on K).
%
%      timeHistory: N x 1, the same as simulationTimes.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % dy/dt = -y, from y = 1
%      times = (0:0.01:1)';
%      y = fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, times);
%
%      % The same, from 1000 starting values at once
%      y = fcn_VD_simulateRungeKutta(@(t,y,u) -y, linspace(0,1,1000), times, MultipleRuns=true);
%      % y is 101 x 1 x 1000
%
%     See the script: script_test_fcn_VD_simulateRungeKutta
%     for a full test suite.
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_simulateRungeKutta
%   % * First write (W057): column-wise states, whole time history,
%   %   zero-order hold on inputs (Sean, 2026-12-02 09:57, D098: "states
%   %   and long variables should always be entered column-wise").
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_simulateRungeKutta
%   % * MultipleRuns=true: K runs at once, states n x K, output
%   %   N x n x K, inputs shared or one set per run (Q044 A, D044).
%   %   Calls without it behave exactly as before.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_simulateRungeKutta
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - Move the models' RK4 functions to this solver one at a time, each
%   with its tests (README B1); then fcn_VD_RungeKutta goes to DEPRECATED.

arguments
	derivativeFunction
	initialStates
	simulationTimes
	options.Inputs = []
	options.MultipleRuns = false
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

inputsVsTime = options.Inputs;
flagMultipleRuns = isequal(options.MultipleRuns, true);
Nstates = size(initialStates,1);
Nruns = size(initialStates,2);
Ntimes = size(simulationTimes,1);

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
	if ~isa(derivativeFunction,'function_handle')
		error('fcn_VD_simulateRungeKutta:badFunction', ...
			'derivativeFunction must be a function handle.');
	end
	if ~flagMultipleRuns && (~isnumeric(initialStates) || ~iscolumn(initialStates) || isempty(initialStates))
		error('fcn_VD_simulateRungeKutta:statesNotColumn', ...
			'initialStates must be an n x 1 column of numbers (README C3); it is %d x %d. (For K runs at once, give n x K with MultipleRuns=true.)', ...
			size(initialStates,1), size(initialStates,2));
	end
	if flagMultipleRuns && (~isnumeric(initialStates) || ~ismatrix(initialStates) || isempty(initialStates))
		error('fcn_VD_simulateRungeKutta:statesNotMatrix', ...
			'With MultipleRuns=true, initialStates must be an n x K matrix of numbers, one column per run.');
	end
	if ~isempty(inputsVsTime) && size(inputsVsTime,3) > 1 && (~flagMultipleRuns || size(inputsVsTime,3) ~= Nruns)
		error('fcn_VD_simulateRungeKutta:inputsPages', ...
			'Inputs with pages (N x m x K) need MultipleRuns=true and one page per run: %d runs, %d pages.', ...
			Nruns, size(inputsVsTime,3));
	end
	if ~isnumeric(simulationTimes) || ~iscolumn(simulationTimes) || Ntimes < 2
		error('fcn_VD_simulateRungeKutta:timesNotColumn', ...
			'simulationTimes must be an N x 1 column with N >= 2.');
	end
	if any(diff(simulationTimes) <= 0)
		error('fcn_VD_simulateRungeKutta:timesNotIncreasing', ...
			'simulationTimes must be strictly increasing.');
	end
	if ~isempty(inputsVsTime) && size(inputsVsTime,1) ~= Ntimes
		error('fcn_VD_simulateRungeKutta:inputsRows', ...
			'Inputs must have one row per time: %d rows expected, %d given.', ...
			Ntimes, size(inputsVsTime,1));
	end
	% The derivative must give back the same size as the states
	firstDerivative = derivativeFunction(simulationTimes(1), initialStates, fcn_INTERNAL_inputRow(inputsVsTime,1));
	if ~isequal(size(firstDerivative), [Nstates Nruns])
		error('fcn_VD_simulateRungeKutta:derivativeSize', ...
			'derivativeFunction must return an %d x %d matrix (the size of the states); it returned %d x %d.', ...
			Nstates, Nruns, size(firstDerivative,1), size(firstDerivative,2));
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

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
% Keep the states as columns inside the loop (one column per run); store
% each time as a row (one page per run).
stateHistory = nan(Ntimes, Nstates, Nruns);
timeHistory = simulationTimes;

currentStates = initialStates;
stateHistory(1,:,:) = reshape(currentStates, 1, Nstates, Nruns);
for ith_time = 1:(Ntimes-1)
	thisTime = simulationTimes(ith_time);
	deltaT = simulationTimes(ith_time+1) - thisTime;
	thisInput = fcn_INTERNAL_inputRow(inputsVsTime, ith_time); % held for the whole step

	% Classic Runge-Kutta, 4th order (as in fcn_VD_RungeKutta and ode4)
	k1 = derivativeFunction(thisTime,            currentStates,              thisInput);
	k2 = derivativeFunction(thisTime + deltaT/2, currentStates + (deltaT/2)*k1, thisInput);
	k3 = derivativeFunction(thisTime + deltaT/2, currentStates + (deltaT/2)*k2, thisInput);
	k4 = derivativeFunction(thisTime + deltaT,   currentStates + deltaT*k3,     thisInput);
	currentStates = currentStates + (deltaT/6)*(k1 + 2*k2 + 2*k3 + k4);

	stateHistory(ith_time+1,:,:) = reshape(currentStates, 1, Nstates, Nruns);
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	plot(axesHandle, timeHistory, stateHistory(:,:,1));   % the first run
	xlabel(axesHandle,'Time (s)');
	ylabel(axesHandle,'States');
	legend(axesHandle, compose('state %d',1:Nstates), 'Location','best');
	title(axesHandle,'fcn\_VD\_simulateRungeKutta');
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

%% fcn_INTERNAL_inputRow
function thisInput = fcn_INTERNAL_inputRow(inputsVsTime, rowIndex)
% One row of the inputs (1 x m), or [] when there are no inputs. With one
% page per run (N x m x K), the rows of all runs at this time, one row per
% run (K x m).
if isempty(inputsVsTime)
	thisInput = [];
elseif size(inputsVsTime,3) > 1
	thisInput = permute(inputsVsTime(rowIndex,:,:), [3 2 1]);
else
	thisInput = inputsVsTime(rowIndex,:);
end
end % Ends fcn_INTERNAL_inputRow
