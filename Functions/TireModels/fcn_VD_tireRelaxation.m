function laggedForces = fcn_VD_tireRelaxation(timeValues, steadyForces, relaxationLength, rollingSpeed, options)
%% fcn_VD_tireRelaxation
% The tire's relaxation length, as a layer on any tire model's output: a
% real tire does not build its force the instant the slip changes; the
% contact patch has to roll some distance (the relaxation length sigma)
% before the carcass deflects to the new slip. So the force F trails the
% steady force F_ss that the tire model gives for the current slip:
%
%      dF/dt = (|V| / sigma) (F_ss - F)
%
% with V the wheel's rolling speed. It relaxes over DISTANCE, not time:
% after the patch rolls one relaxation length, F has gone 63% of the way
% to F_ss (1 - 1/e), whatever the speed. A wheel that does not roll
% (V = 0) keeps its force. The relaxation length grows with the cornering
% stiffness (sigma = C_alpha / k_y, k_y the carcass's lateral
% stiffness), so with a load that changes, sigma changes: give it per
% time step.
%
% This function only filters forces already computed by a tire model
% (for example by fcn_VD_tireFromAnchors). In a vehicle the relaxed force
% changes the motion, and so the slip: there the solvers' option
% TireRelaxationLength solves the same equation together with the motion
% (fcn_VD_st2dofClosedLoopRK4, fcn_VD_st5dofRK4, fcn_VD_dt7dofRK4; W131).
%
% How it steps (exact for a steady force that changes linearly within a
% step, with |V|/sigma taken as the mean of the step's two ends): with
% D = (|V|/sigma) h over a step of length h, E = exp(-D),
%
%      F(k+1) = F_ss(k+1) + (F(k) - F_ss(k)) E
%               - (F_ss(k+1) - F_ss(k)) (1 - E)/D
%
% which keeps F(k+1) = F(k) when D = 0. It is stable for any step.
%
% FORMAT:
%
%      laggedForces = fcn_VD_tireRelaxation(timeValues, steadyForces, ...
%          relaxationLength, rollingSpeed, (InitialForce=...), (FigNum=...))
%
% INPUTS:
%
%      timeValues: N x 1 times, in s, strictly increasing.
%
%      steadyForces: N x M steady forces F_ss (or moments, or any signal
%      to relax), one column per channel (for example Fy and Mz of one
%      tire, or Fy of four tires).
%
%      relaxationLength: sigma, in m, more than 0: one number, or N x 1
%      (one per time, for a load that changes).
%
%      rollingSpeed: V, the wheel's rolling speed, in m/s: one number, or
%      N x 1. Its sign does not matter (|V| is used).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      InitialForce: 1 x M, the forces at the first time. Default []: the
%      steady forces at the first time (the tire starts relaxed).
%
%      FigNum: a figure number to plot the steady and relaxed forces
%      against time. -1 is fast mode: input checks are skipped and
%      nothing is drawn. Default []: no plot.
%
% OUTPUTS:
%
%      laggedForces: N x M, the forces F after relaxation.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%      % A step in the steady lateral force, 20 m/s, relaxation length 0.5 m:
%      % 63% of the way after 0.5 m of rolling, that is 0.025 s
%      timeValues = (0:0.001:0.2)';
%      steadyForces = 3000*(timeValues >= 0.05);
%      laggedForces = fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, 20, FigNum=1);
%
%     See the script: script_test_fcn_VD_tireRelaxation
%     for a full test suite.
%
% REFERENCES:
%
%      H. B. Pacejka, Tire and Vehicle Dynamics, 3rd ed.,
%      Butterworth-Heinemann, 2012, chapter 5 (the relaxation length and
%      the first-order "single contact point" model).
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireRelaxation
%   % * First write (card #2, D202): a first-order lag over distance on
%   %   any tire model's output; not wired into the vehicle models
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireRelaxation
%   % * The header names the solvers' option for it (W131); no code change
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireRelaxation
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireRelaxation
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - A relaxation length from the anchors (C_alpha over a carcass
%   % stiffness), once a carcass stiffness is chosen (W144)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	timeValues
	steadyForces
	relaxationLength
	rollingSpeed
	options.InitialForce = []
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
	fcn_DebugTools_checkInputsToFunctions(timeValues, '1column_of_numbers');
	numberOfTimes = numel(timeValues);
	if numberOfTimes < 2 || any(diff(timeValues) <= 0)
		error('fcn_VD_tireRelaxation:badTime', 'timeValues must hold at least 2 times, strictly increasing.');
	end
	if ~isnumeric(steadyForces) || size(steadyForces, 1) ~= numberOfTimes || any(~isfinite(steadyForces(:)))
		error('fcn_VD_tireRelaxation:badForces', 'steadyForces must be N x M finite numbers, one row per time.');
	end
	if ~isnumeric(relaxationLength) || ~(isscalar(relaxationLength) || numel(relaxationLength) == numberOfTimes) ...
			|| any(~(relaxationLength(:) > 0)) || any(~isfinite(relaxationLength(:)))
		error('fcn_VD_tireRelaxation:badLength', 'relaxationLength must be one number or N x 1, each finite and more than 0.');
	end
	if ~isnumeric(rollingSpeed) || ~(isscalar(rollingSpeed) || numel(rollingSpeed) == numberOfTimes) ...
			|| any(~isfinite(rollingSpeed(:)))
		error('fcn_VD_tireRelaxation:badSpeed', 'rollingSpeed must be one number or N x 1, each finite.');
	end
	if ~isempty(options.InitialForce) && (~isnumeric(options.InitialForce) || numel(options.InitialForce) ~= size(steadyForces, 2))
		error('fcn_VD_tireRelaxation:badInitialForce', 'InitialForce must hold one value per column of steadyForces.');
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
numberOfTimes = numel(timeValues);
timeValues = timeValues(:);
% The rate |V|/sigma at every time (one number or one per time)
decayRate = abs(rollingSpeed(:))./relaxationLength(:);
if isscalar(decayRate)
	decayRate = decayRate*ones(numberOfTimes, 1);
end

laggedForces = zeros(size(steadyForces));
if isempty(options.InitialForce)
	laggedForces(1,:) = steadyForces(1,:);
else
	laggedForces(1,:) = options.InitialForce(:)';
end

for ith_time = 1:(numberOfTimes - 1)
	% How many relaxation lengths the patch rolls in this step
	stepDecay = 0.5*(decayRate(ith_time) + decayRate(ith_time + 1))*(timeValues(ith_time + 1) - timeValues(ith_time));
	decayFactor = exp(-stepDecay);
	if stepDecay > 0
		rampFactor = -expm1(-stepDecay)/stepDecay;   % (1 - E)/D, accurate for small D
	else
		rampFactor = 1;                              % no rolling: the force stays
	end
	steadyBefore = steadyForces(ith_time, :);
	steadyAfter = steadyForces(ith_time + 1, :);
	laggedForces(ith_time + 1, :) = steadyAfter + (laggedForces(ith_time, :) - steadyBefore)*decayFactor ...
		- (steadyAfter - steadyBefore)*rampFactor;
end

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
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	plot(axesHandle, timeValues, steadyForces, '--', 'LineWidth', 1.5, 'DisplayName', 'steady (the tire model)');
	set(axesHandle, 'ColorOrderIndex', 1);
	plot(axesHandle, timeValues, laggedForces, '-', 'LineWidth', 2, 'DisplayName', 'with relaxation');
	xlabel(axesHandle, 'Time [s]');
	ylabel(axesHandle, 'Force');
	title(axesHandle, 'Tire relaxation: the force builds up over a rolling distance');
	legend(axesHandle, 'Location', 'best');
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
