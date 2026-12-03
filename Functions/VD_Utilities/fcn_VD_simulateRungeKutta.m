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
% FORMAT:
%
%      [stateHistory, timeHistory] = fcn_VD_simulateRungeKutta( ...
%          derivativeFunction, initialStates, simulationTimes, ...
%          (Inputs=...), (FigNum=...))
%
% INPUTS:
%
%      derivativeFunction: a function handle, called as
%
%          dStatesDt = derivativeFunction(t, states, inputs)
%
%      where t is a time (1x1), states is an n x 1 column, inputs is one
%      1 x m row of Inputs (or [] when there are no Inputs), and dStatesDt
%      must be an n x 1 column.
%
%      initialStates: n x 1 column, the states at simulationTimes(1).
%
%      simulationTimes: N x 1 column of times, strictly increasing (the
%      steps do not have to be equal), in seconds.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Inputs: N x m, one row per time in simulationTimes. The row for
%      time k is held constant during the step from time k to time k+1
%      (zero-order hold), as the models' RK4 functions do. The last row
%      is not used for a step but is kept so rows match times. Default:
%      [] (no inputs).
%
%      FigNum: a figure number to plot every state against time. If -1,
%      skips all input checks and plotting (fast mode, for callers that
%      have already checked their inputs). Default: [] (no plot).
%
% OUTPUTS:
%
%      stateHistory: N x n, one row per time, one column per state (row k
%      is the states at simulationTimes(k); row 1 is initialStates').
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
Nstates = size(initialStates,1);
Ntimes = size(simulationTimes,1);

if flag_check_inputs
	if ~isa(derivativeFunction,'function_handle')
		error('fcn_VD_simulateRungeKutta:badFunction', ...
			'derivativeFunction must be a function handle.');
	end
	if ~isnumeric(initialStates) || ~iscolumn(initialStates) || isempty(initialStates)
		error('fcn_VD_simulateRungeKutta:statesNotColumn', ...
			'initialStates must be an n x 1 column of numbers (README C3); it is %d x %d.', ...
			size(initialStates,1), size(initialStates,2));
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
	% The derivative must give back a column of the same size
	firstDerivative = derivativeFunction(simulationTimes(1), initialStates, fcn_INTERNAL_inputRow(inputsVsTime,1));
	if ~isequal(size(firstDerivative), [Nstates 1])
		error('fcn_VD_simulateRungeKutta:derivativeSize', ...
			'derivativeFunction must return an %d x 1 column; it returned %d x %d.', ...
			Nstates, size(firstDerivative,1), size(firstDerivative,2));
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

%% Main code starts here
% Keep the states as a column inside the loop; store them as rows.
stateHistory = nan(Ntimes, Nstates);
timeHistory = simulationTimes;

currentStates = initialStates;
stateHistory(1,:) = currentStates';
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

	stateHistory(ith_time+1,:) = currentStates';
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	plot(axesHandle, timeHistory, stateHistory);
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
% One row of the inputs, or [] when there are no inputs.
if isempty(inputsVsTime)
	thisInput = [];
else
	thisInput = inputsVsTime(rowIndex,:);
end
end % Ends fcn_INTERNAL_inputRow
