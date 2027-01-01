function [stateTrajectory, t, steeringUsed, lateralOffsets, steeringCommanded] = fcn_VD_st2dofClosedLoopRK4(initialStates, deltaT, timeInterval, controllerFunction, referencePath, controllerParameters, vehicleParameters, U, options)
%% fcn_VD_st2dofClosedLoopRK4
% Simulates the st2dof (single-track, 2 degree-of-freedom) vehicle with a
% DRIVER STEERING CONTROLLER in the loop, using 4th-order Runge-Kutta.
%
% The vehicle model is the same, tested one used by fcn_VD_st2dofRK4
% (fcn_VD_st2dofDerivatives). The only difference is where the steering
% comes from: instead of a steering-vs-time table, a controller computes
% the steering from the vehicle's state and a reference path.
%
% How the controller is sampled: at the start of each time step the
% controller is called ONCE with the current state, and its steering angle
% is held constant through that step (a "zero-order hold"), just as a
% digital controller in a real vehicle updates once per sample. This also
% makes the MATLAB and Simulink versions comparable exactly: in Simulink
% the controller is a block with sample time deltaT.
%
% Optionally, a STEERING SUBSYSTEM (an actuator that follows the command later, for
% example fcn_VD_controllerSubsystemSteeringFirstOrder) sits between the
% controller and the tires: the controller's angle is then a command, and
% the tires get the actuator's angle (SteeringSubsystem=..., W010, D175).
%
% FORMAT:
%
%      [stateTrajectory, t, steeringUsed, lateralOffsets, steeringCommanded] = ...
%          fcn_VD_st2dofClosedLoopRK4(initialStates, deltaT, timeInterval, ...
%          controllerFunction, referencePath, controllerParameters, ...
%          vehicleParameters, U, (MaxLateralError=...), ...
%          (SteeringSubsystem=...), (TireRelaxationLength=...), (FigNum=...))
%
% INPUTS:
%
%      initialStates: a 1x5 st2dof state [V r X Y Phi] (lateral velocity
%      m/s, yaw rate rad/s, X m, Y m, yaw angle rad). See
%      fcn_VD_st2dofStatesToStruct for the one definition of this order.
%
%      deltaT: the time step, in s (also the controller's sample time).
%
%      timeInterval: [startTime endTime], in s.
%
%      controllerFunction: a function handle with the VDClass controller
%      interface,
%          steeringAngle = controllerFunction(vehicleState, referencePath, controllerParameters)
%      for example @fcn_VD_controllerDriverPathLookAhead. vehicleState is a
%      structure with named fields (V, r, X, Y, Phi, U). A student's own
%      controller with the same inputs and output can be used here.
%
%      referencePath: an Nx2 matrix of [X Y] points, in m, passed to the
%      controller unchanged.
%
%      controllerParameters: a structure passed to the controller
%      unchanged (its fields depend on the controller).
%
%      vehicleParameters: the VDClass vehicle structure (as from
%      fcn_VD_getStudentVehicle), used by fcn_VD_st2dofDerivatives.
%
%      U: the longitudinal velocity, in m/s (constant).
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      MaxLateralError: stop the simulation early once the vehicle's CG is
%      farther than this from the reference path, in m (Default: Inf,
%      never stop). A car more than about 1 m off its lane center is
%      already entering the next lane, so a run that gets there has failed
%      and need not be finished; MaxLateralError=1 saves time when trying
%      many gains. When the run stops, all outputs end at the first time
%      the error was too large (so t is shorter than the full interval).
%
%      SteeringSubsystem: [] (default: none; the controller's angle goes
%      straight to the tires) or a structure that puts a steering actuator
%      between the controller and the tires (W010, D175). Once per deltaT
%      the controller's angle becomes the actuator's command, and the angle
%      the actuator returns is held through the step. Fields:
%          Function      : the actuator, a function handle or its name,
%                          called as [steeringAngle, states] =
%                          Function(steeringCommand, states, Parameters,
%                          deltaT, FigNum=-1); for example
%                          @fcn_VD_controllerSubsystemSteeringFirstOrder
%          Parameters    : the actuator's parameters (for the first-order
%                          actuator: fcn_VD_controllerSubsystemSteeringFirstOrder("defaults"),
%                          then edited)
%          InitialStates : (optional) its starting states, default [] (the
%                          actuator then starts as its Parameters say)
%      The same structure as in fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4.
%
%      TireRelaxationLength: [] (default: none; the tires' forces follow
%      the slip at once) or the distance a tire rolls before its force has
%      gone 63% of the way to a new value (W131): "rollingRadius",
%      its rolling radius (about 0.3 m; needs the vehicle's tire sidewall
%      code), or a number in m, one or [front rear]
%      (fcn_VD_tireRelaxationLength). Each axle's force F then follows
%      dF/dt = (U/sigma)(F_steady - F), solved with the vehicle's motion;
%      it starts at the first instant's steady force. U must be more than
%      0. The same option as in fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4.
%
%      FigNum: a figure number to plot the path and the trajectory. -1
%      skips input checks (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      stateTrajectory: an Nx5 matrix of states [V r X Y Phi], one row per
%      time in t.
%
%      t: an Nx1 vector of times, in s.
%
%      steeringUsed: an Nx1 vector of the steering angle held over the
%      step that starts at each time, in rad: the angle the tires got (with
%      a SteeringSubsystem, the actuator's angle, not the command).
%
%      lateralOffsets: an Nx1 vector of the controller's second output
%      (for the look-ahead controller, the look-ahead point's offset from
%      the path in m, positive when left of the path, README C2), or NaN
%      if the controller has only one output.
%
%      steeringCommanded: an Nx1 vector of the controller's steering angle
%      at each time, in rad. Equal to steeringUsed unless a
%      SteeringSubsystem is given.
%
% DEPENDENCIES:
%
%      fcn_VD_st2dofDerivatives, fcn_VD_RungeKutta,
%      fcn_VD_st2dofStatesToStruct, fcn_VD_pathLateralOffset (only with
%      MaxLateralError), fcn_VD_plotTrajectory (plots only), the
%      SteeringSubsystem's Function (only with SteeringSubsystem),
%      fcn_VD_tireRelaxationLength and fcn_VD_brushModelParameters (only
%      with TireRelaxationLength)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_st2dofClosedLoopRK4
%     for a full test suite.
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopRK4
%   % * First write (W019), from fcn_VD_st2dofRK4: same RK4 loop and
%   %   derivatives, with the steering from a controller in the loop.
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopRK4
%   % * New option MaxLateralError (default Inf, no change for existing
%   %   callers): stops the run once the CG is that far from the path
%   %   (Sean, 2026-12-03 04:45: "if you see a situation where the
%   %   amplitude exceeds 1 meter in tracking error, then the simulation
%   %   should be stopped"). W019.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopRK4
%   % * Moved from Functions/Controllers to Functions/st2dof_MATLAB, name unchanged (W043, D065)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopRK4
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopRK4
%   % * The plot reads X and Y by name, not by column number (W006)
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopRK4
%   % * New option SteeringSubsystem (W010, D175 <- Q198 A): a steering
%   %   actuator, such as fcn_VD_controllerSubsystemSteeringFirstOrder,
%   %   between the controller and the tires. Off by default; calls
%   %   without it are unchanged, bit for bit. New fifth output
%   %   steeringCommanded, the controller's angle before the actuator.
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopRK4
%   % * New option TireRelaxationLength (W131, D261): the tires' forces lag
%   %   over a rolling distance. Off by default; calls without it are
%   %   unchanged, bit for bit.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopRK4
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopRK4
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	initialStates (1,5) double
	deltaT (1,1) double {mustBePositive}
	timeInterval (1,2) double
	controllerFunction (1,1) function_handle
	referencePath (:,2) double
	controllerParameters (1,1) struct
	vehicleParameters (1,1) struct
	U (1,1) double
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
		error('fcn_VD_st2dofClosedLoopRK4:badInterval', 'timeInterval must be [startTime endTime] with endTime > startTime.');
	end
	if ~isempty(options.SteeringSubsystem) && (~isstruct(options.SteeringSubsystem) || ...
			~all(isfield(options.SteeringSubsystem, {'Function','Parameters'})))
		error('fcn_VD_st2dofClosedLoopRK4:steeringSubsystem', 'SteeringSubsystem must be [] or a structure with fields Function and Parameters.');
	end
	if ~isempty(options.TireRelaxationLength) && U <= 0
		error('fcn_VD_st2dofClosedLoopRK4:relaxationSpeed', 'TireRelaxationLength needs a speed U above 0: a tire that does not roll keeps its force.');
	end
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

stateTrajectory = nan(numTimeSteps, 5);
t = simulationTimes;
steeringUsed = nan(numTimeSteps, 1);
lateralOffsets = nan(numTimeSteps, 1);

% Does the controller give a second output (such as its offset)?
numControllerOutputs = abs(nargout(controllerFunction));

flag_check_error = isfinite(options.MaxLateralError);

% The steering actuator (optional): its starting states
flagSteeringSubsystem = ~isempty(options.SteeringSubsystem);
steeringCommanded = nan(numTimeSteps, 1);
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

currentStates = initialStates;
for ith_time = 1:numTimeSteps
	thisTime = simulationTimes(ith_time);
	stateTrajectory(ith_time,:) = currentStates;

	% Stop early if the CG has wandered too far from the path (the run
	% has failed; see MaxLateralError). Outputs end at this time.
	if flag_check_error
		cgError = fcn_VD_pathLateralOffset(currentStates(3:4), referencePath, FigNum=-1);
		if abs(cgError) > options.MaxLateralError
			stateTrajectory = stateTrajectory(1:ith_time,:);
			t = t(1:ith_time);
			steeringUsed = steeringUsed(1:ith_time);
			lateralOffsets = lateralOffsets(1:ith_time);
			steeringCommanded = steeringCommanded(1:ith_time);
			break;
		end
	end

	% The controller, called once per step with the state named by field
	vehicleState = fcn_VD_st2dofStatesToStruct(currentStates, U, FigNum=-1);
	if numControllerOutputs >= 2
		[steeringAngle, lateralOffsets(ith_time,1)] = controllerFunction(vehicleState, referencePath, controllerParameters);
	else
		steeringAngle = controllerFunction(vehicleState, referencePath, controllerParameters);
	end
	steeringCommanded(ith_time,1) = steeringAngle;

	% The steering actuator (optional): the controller's angle is its
	% command; the tires get the angle it returns, held for this step
	if flagSteeringSubsystem
		[steeringAngle, steeringSubsystemStates] = feval(steeringSubsystem.Function, steeringAngle, ...
			steeringSubsystemStates, steeringSubsystem.Parameters, deltaT, 'FigNum', -1);
	end
	steeringUsed(ith_time,1) = steeringAngle;

	% One RK4 step of the vehicle, steering held constant over the step
	if ~flagRelaxation
		[~, currentStates] = fcn_VD_RungeKutta( ...
			@(t,y) fcn_VD_st2dofDerivatives(y, steeringAngle, vehicleParameters, U, (-1)), ...
			currentStates, thisTime, deltaT, -1);
	else
		% The tires' forces relax: two more states, starting at the tire
		% model's forces at the first instant (relaxation's rate from zero force
		% is U/sigma times the steady force), and as many substeps as the
		% relaxation time constant sigma/U needs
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
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	axesHandle = gca(figHandle);
	hold(axesHandle, 'on');
	plot(axesHandle, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1, 'DisplayName', 'Reference path');
	namedStates = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);   % the states by name
	hPlot = fcn_VD_plotTrajectory([namedStates.X namedStates.Y], (options.FigNum));
	set(hPlot, 'DisplayName', 'st2dof closed loop (MATLAB RK4)');
	legend(axesHandle, 'Location', 'best');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
