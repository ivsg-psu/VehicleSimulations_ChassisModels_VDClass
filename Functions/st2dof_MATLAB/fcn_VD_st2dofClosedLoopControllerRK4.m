function [stateHistory, controllerStateHistory, t, steeringUsed, lateralOffsets, steeringCommanded] = fcn_VD_st2dofClosedLoopControllerRK4(initialStates, deltaT, timeInterval, controllerType, referencePath, controllerParameters, vehicleParameters, U, options)
%% fcn_VD_st2dofClosedLoopControllerRK4
% Simulates the st2dof (single-track, 2 degree-of-freedom) vehicle driven
% by a steering controller chosen by NAME from fcn_VD_controllerDriverPath,
% using 4th-order Runge-Kutta.
%
% The controller is DIGITAL (sampled): it is called once per time step,
% and its steering is held while Runge-Kutta moves the vehicle one step
% (a zero-order hold). Controllers with memory (for example the integral
% and derivative parts of a PID) have CONTROLLER STATES: the controller
% returns the next step's states, and this function passes them back in
% at the next step (D016). This function never needs to know what the
% states mean, so any controller in fcn_VD_controllerDriverPath can be
% swapped in by changing its name.
%
% Optionally, a STEERING SUBSYSTEM (an actuator that follows the command later, for
% example fcn_VD_controllerSubsystemSteeringFirstOrder) sits between the
% controller and the tires, as in fcn_VD_st2dofClosedLoopRK4
% (SteeringSubsystem=...), so a driver can be tuned with the actuator in the
% loop.
%
% FORMAT:
%
%      [stateHistory, controllerStateHistory, t, steeringUsed, lateralOffsets, steeringCommanded] = ...
%          fcn_VD_st2dofClosedLoopControllerRK4(initialStates, deltaT, ...
%          timeInterval, controllerType, referencePath, controllerParameters, ...
%          vehicleParameters, U, (InitialControllerStates=...), ...
%          (MaxLateralError=...), (SteeringSubsystem=...), ...
%          (TireRelaxationLength=...), (FigNum=...))
%
% INPUTS:
%
%      initialStates: a 1x5 st2dof state [V r X Y Phi] (lateral velocity
%      m/s, yaw rate rad/s, X m, Y m, yaw angle rad).
%
%      deltaT: the time step, in s.
%
%      timeInterval: [startTime endTime], in s.
%
%      controllerType: the controller's name (text), as listed by
%      fcn_VD_controllerDriverPath('list'), e.g. 'lookAheadP' or
%      'lookAheadPID'.
%
%      referencePath: an Nx2 matrix of [X Y] points, in m (as from
%      fcn_VD_fillStandardReferencePath).
%
%      controllerParameters: a structure with the fields the controller
%      needs (see fcn_VD_controllerDriverPath).
%
%      vehicleParameters: the VDClass vehicle structure (as from
%      fcn_VD_getStudentVehicle).
%
%      U: the longitudinal velocity, in m/s (constant).
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      InitialControllerStates: a 1xN row of starting controller states.
%      Default: the controller's InitialStates.
%
%      MaxLateralError: stop early once the CG is farther than this from
%      the path, in m. Default Inf (never). All outputs then end at that
%      time (see fcn_VD_st2dofClosedLoopRK4).
%
%      SteeringSubsystem: [] (default: none; the controller's angle goes
%      straight to the tires) or a structure that puts a steering actuator
%      between the controller and the tires, with fields Function,
%      Parameters and, optionally, InitialStates. The same structure as in
%      fcn_VD_st2dofClosedLoopRK4, whose header explains the fields.
%
%      TireRelaxationLength: [] (default: none; the tires' forces follow
%      the slip at once), "rollingRadius", or the distance a tire rolls
%      before its force has gone 63% of the way to a new value, in m, one
%      or [front rear]. U must be more than 0. The same option as in
%      fcn_VD_st2dofClosedLoopRK4.
%
%      FigNum: a figure number to plot the reference and driven paths. -1
%      skips input checks (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      stateHistory: Mx5 vehicle states [V r X Y Phi], one row per t.
%
%      controllerStateHistory: MxN controller states, the ones the
%      controller used at each time in t (Mx0 if none).
%
%      t: Mx1 times, in s.
%
%      steeringUsed: Mx1 steering angle at each time in t, in rad: the
%      angle the tires got (with a SteeringSubsystem, the actuator's angle).
%
%      lateralOffsets: Mx1 look-ahead offset the controller saw at each
%      time in t, in m (positive when left of the path, README C2).
%
%      steeringCommanded: Mx1 steering angle the controller asked for, in
%      rad. Equal to steeringUsed unless a SteeringSubsystem is given.
%
% DEPENDENCIES:
%
%      fcn_VD_controllerDriverPath, fcn_VD_st2dofDerivatives,
%      fcn_VD_st2dofStatesToStruct, fcn_VD_RungeKutta,
%      fcn_VD_pathLateralOffset (only with MaxLateralError),
%      fcn_VD_plotTrajectory (plots only), the SteeringSubsystem's Function
%      (only with SteeringSubsystem), fcn_VD_tireRelaxationLength and
%      fcn_VD_brushModelParameters (only with TireRelaxationLength)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_st2dofClosedLoopControllerRK4
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopControllerRK4
%   % * First write (W019, D015, D016): controller chosen by name, called
%   %   once per step (zero-order hold); its states passed step to step.
%   % * Outputs renamed stateHistory and controllerStateHistory: time is
%   %   in t, not in them, so they are not trajectories (README C8, VDClass
%   %   D018, W027). Callers take outputs by position, so none change.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopControllerRK4
%   % * Moved from Functions/Controllers to Functions/st2dof_MATLAB, name unchanged (W043, D065)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopControllerRK4
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopControllerRK4
%   % * The plot reads X and Y by name, not by column number (W006)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopControllerRK4
%   % * New option SteeringSubsystem and sixth output steeringCommanded, as
%   %   in fcn_VD_st2dofClosedLoopRK4 (SUB-Q001). Off by default; calls
%   %   without it are unchanged.
%   % * New option TireRelaxationLength, as in fcn_VD_st2dofClosedLoopRK4, so
%   %   a driver can be tuned with it in the loop (W149, L035). Off by
%   %   default; calls without it are unchanged.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopControllerRK4
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopControllerRK4
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	initialStates (1,5) double
	deltaT (1,1) double {mustBePositive}
	timeInterval (1,2) double
	controllerType {mustBeTextScalar}
	referencePath (:,2) double
	controllerParameters (1,1) struct
	vehicleParameters (1,1) struct
	U (1,1) double
	options.InitialControllerStates = []
	options.MaxLateralError (1,1) double {mustBePositive} = Inf
	options.SteeringSubsystem = []
	options.TireRelaxationLength = []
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

controllerType = char(controllerType);
controllerInfo = fcn_VD_controllerDriverPath(controllerType);   % also checks the name
numControllerStates = controllerInfo.NumStates;
if isempty(options.InitialControllerStates)
	initialControllerStates = controllerInfo.InitialStates;
else
	initialControllerStates = reshape(options.InitialControllerStates, 1, []);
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
	if timeInterval(2) <= timeInterval(1)
		error('fcn_VD_st2dofClosedLoopControllerRK4:badInterval', 'timeInterval must be [startTime endTime] with endTime > startTime.');
	end
	if numel(initialControllerStates) ~= numControllerStates
		error('fcn_VD_st2dofClosedLoopControllerRK4:badControllerStates', ...
			'%s has %d controller state(s); InitialControllerStates has %d.', controllerType, numControllerStates, numel(initialControllerStates));
	end
	if ~isempty(options.SteeringSubsystem) && (~isstruct(options.SteeringSubsystem) || ...
			~all(isfield(options.SteeringSubsystem, {'Function','Parameters'})))
		error('fcn_VD_st2dofClosedLoopControllerRK4:steeringSubsystem', 'SteeringSubsystem must be [] or a structure with fields Function and Parameters.');
	end
	if ~isempty(options.TireRelaxationLength) && U <= 0
		error('fcn_VD_st2dofClosedLoopControllerRK4:relaxationSpeed', 'TireRelaxationLength needs a speed U above 0: a tire that does not roll keeps its force.');
	end
	% One full check of the controller's parameters before the loop (the
	% loop itself runs the controller in fast mode)
	fcn_VD_controllerDriverPath(controllerType, fcn_VD_st2dofStatesToStruct(initialStates, U, FigNum=-1), ...
		initialControllerStates, referencePath, controllerParameters, deltaT);
end

flag_do_plots = ~isempty(options.FigNum) && ~flag_max_speed;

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
simulationTimes = (timeInterval(1):deltaT:timeInterval(2))';
numTimeSteps = length(simulationTimes);

stateHistory = nan(numTimeSteps, 5);
controllerStateHistory = nan(numTimeSteps, numControllerStates);
t = simulationTimes;
steeringUsed = nan(numTimeSteps, 1);
lateralOffsets = nan(numTimeSteps, 1);
steeringCommanded = nan(numTimeSteps, 1);

% The steering actuator (optional): its starting states
flagSteeringSubsystem = ~isempty(options.SteeringSubsystem);
if flagSteeringSubsystem
	steeringSubsystem = options.SteeringSubsystem;
	steeringSubsystemStates = [];
	if isfield(steeringSubsystem,'InitialStates')
		steeringSubsystemStates = steeringSubsystem.InitialStates;
	end
end

% The tires' relaxation length (optional, W131), per axle. Only
% "rollingRadius" needs the rolling radii (from the tire's sidewall code)
flagRelaxation = ~isempty(options.TireRelaxationLength);
if flagRelaxation
	axleRadii = [1; 1];   % not used with a length in m
	if ~isnumeric(options.TireRelaxationLength)
		brushParameters = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);
		axleRadii = brushParameters.Re(:).*[1; 1];
	end
	vehicleParameters.TireRelaxationLength = fcn_VD_tireRelaxationLength(options.TireRelaxationLength, axleRadii)';
	numSubsteps = max(ceil(deltaT*U/(1.5*min(vehicleParameters.TireRelaxationLength))), 1);
end

flag_check_error = isfinite(options.MaxLateralError);
currentStates = initialStates;
currentControllerStates = initialControllerStates;
for ith_time = 1:numTimeSteps
	thisTime = simulationTimes(ith_time);
	stateHistory(ith_time,:) = currentStates;
	controllerStateHistory(ith_time,:) = currentControllerStates;

	% The controller, once per step: steering to hold, and its next states
	vehicleState = fcn_VD_st2dofStatesToStruct(currentStates, U, FigNum=-1);
	[steeringAngle, nextControllerStates, controllerOutputs] = fcn_VD_controllerDriverPath(controllerType, vehicleState, ...
		currentControllerStates, referencePath, controllerParameters, deltaT, FigNum=-1);
	steeringCommanded(ith_time,1) = steeringAngle;

	% The steering actuator (optional): the controller's angle is its
	% command; the tires get the angle it returns, held for this step
	if flagSteeringSubsystem
		[steeringAngle, steeringSubsystemStates] = feval(steeringSubsystem.Function, steeringAngle, ...
			steeringSubsystemStates, steeringSubsystem.Parameters, deltaT, 'FigNum', -1);
	end
	steeringUsed(ith_time,1) = steeringAngle;
	lateralOffsets(ith_time,1) = controllerOutputs.LateralOffset;

	% Stop early if the CG has wandered too far from the path
	if flag_check_error
		cgError = fcn_VD_pathLateralOffset(currentStates(3:4), referencePath, FigNum=-1);
		if abs(cgError) > options.MaxLateralError
			stateHistory = stateHistory(1:ith_time,:);
			controllerStateHistory = controllerStateHistory(1:ith_time,:);
			t = t(1:ith_time);
			steeringUsed = steeringUsed(1:ith_time);
			lateralOffsets = lateralOffsets(1:ith_time);
			steeringCommanded = steeringCommanded(1:ith_time);
			break;
		end
	end

	% One Runge-Kutta step of the vehicle, steering held
	if ith_time < numTimeSteps
		if ~flagRelaxation
			[~, currentStates] = fcn_VD_RungeKutta( ...
				@(t,y) fcn_VD_st2dofDerivatives(y, steeringAngle, vehicleParameters, U, (-1)), ...
				currentStates, thisTime, deltaT, -1);
			currentStates = reshape(currentStates, 1, []);
		else
			% The tires' forces are two more states, as in
			% fcn_VD_st2dofClosedLoopRK4: they start at the first instant's
			% steady forces, and each step is cut into as many substeps as
			% their time constant sigma/U needs
			if ith_time==1
				fromZero = fcn_VD_st2dofDerivatives([currentStates 0 0], steeringAngle, vehicleParameters, U, (-1));
				groundForces = fromZero(6:7).*vehicleParameters.TireRelaxationLength/U;
			end
			laggedStates = [currentStates groundForces];
			for ith_substep = 1:numSubsteps
				[~, laggedStates] = fcn_VD_RungeKutta( ...
					@(t,y) fcn_VD_st2dofDerivatives(y, steeringAngle, vehicleParameters, U, (-1)), ...
					laggedStates, thisTime + (ith_substep - 1)*deltaT/numSubsteps, deltaT/numSubsteps, -1);
			end
			currentStates = laggedStates(1:5);
			groundForces = laggedStates(6:7);
		end
		currentControllerStates = nextControllerStates;
	end
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	axesHandle = gca(figHandle);
	hold(axesHandle, 'on');
	plot(axesHandle, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1, 'DisplayName', 'Reference path');
	namedStates = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);   % the states by name
	hPlot = fcn_VD_plotTrajectory([namedStates.X namedStates.Y], (options.FigNum));
	set(hPlot, 'DisplayName', sprintf('st2dof closed loop, %s (MATLAB RK4)', controllerType));
	legend(axesHandle, 'Location', 'best', 'Interpreter', 'none');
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
