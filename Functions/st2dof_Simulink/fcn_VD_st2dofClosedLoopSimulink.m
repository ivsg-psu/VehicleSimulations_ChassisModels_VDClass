function [stateTrajectory, t, steeringUsed, steeringCommanded] = fcn_VD_st2dofClosedLoopSimulink(initialStates, deltaT, timeInterval, controllerName, referencePath, controllerParameters, vehicleParameters, U, options)
%% fcn_VD_st2dofClosedLoopSimulink
% Simulink twin of fcn_VD_st2dofClosedLoopRK4: simulates the st2dof vehicle
% with a driver steering controller in the loop, in the Simulink model
% mdl_VD_st2dofClosedLoop_R<release>_SLX. The model's "Driver Steering
% Controller" block calls the SAME MATLAB controller function, once per
% deltaT (through a Zero-Order Hold), and the model uses the ode4 solver
% (classic Runge-Kutta), so the two versions should agree to round-off.
%
% FORMAT:
%
%      [stateTrajectory, t, steeringUsed, steeringCommanded] = ...
%          fcn_VD_st2dofClosedLoopSimulink(initialStates, deltaT, timeInterval, ...
%          controllerName, referencePath, controllerParameters, ...
%          vehicleParameters, U, (SteeringSubsystem=...), (FigNum=...))
%
% INPUTS:
%
%      Same as fcn_VD_st2dofClosedLoopRK4, except:
%
%      controllerName: the controller's function NAME as text (for example
%      'fcn_VD_controllerDriverPathLookAhead'), not a function handle,
%      because a Simulink block parameter cannot hold a handle.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      SteeringSubsystem: [] (default: none) or a structure
%      that puts a steering actuator between the steering command and the
%      tires, with fields Function, Parameters and, optionally,
%      InitialStates: the same structure as in fcn_VD_st2dofClosedLoopRK4.
%
%      FigNum: a figure number to plot the path and the trajectory. -1
%      skips input checks (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      stateTrajectory: an Nx5 matrix of states [V r X Y Phi].
%
%      t: an Nx1 vector of times, in s.
%
%      steeringUsed: an Nx1 vector of the steering held over each step,
%      in rad: the angle the tires got.
%
%      steeringCommanded: an Nx1 vector of the controller's steering angle,
%      in rad. Equal to steeringUsed unless a SteeringSubsystem is given.
%
% DEPENDENCIES:
%
%      mdl_VD_st2dofClosedLoop_R2025b_SLX (Simulink) and its shared part
%      sub_VD_steeringActuator, fcn_VD_steeringActuatorForSimulink,
%      fcn_VD_st2dofStatesToStruct and the named controller (called by the
%      model), fcn_VD_plotTrajectory (plots only),
%      fcn_VD_setSimulinkFileFolders
%      fcn_VD_reloadIfStale
%
% EXAMPLES:
%
%     See the script: script_compare_st2dofClosedLoop_MATvsSIM
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopSimulink
%   % * First write (W019), from fcn_VD_st2dofSimulink.
%   % * Output stateTrajectory is preallocated with 5 columns (the
%   %   original preallocates 3 and then fills 5).
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopSimulink
%   % * Calls fcn_VD_setSimulinkFileFolders before the run, so Simulink's
%   %   working files (.slxc, slprj) go to a scratch folder, not the
%   %   repository (W035, D034).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopSimulink
%   % * Moved from Functions/Controllers to Functions/st2dof_Simulink, name unchanged (W043, D065)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopSimulink
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopSimulink
%   % * The plot reads X and Y by name, not by column number (W006)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopSimulink
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Calls fcn_VD_reloadIfStale before staging the model, so a copy loaded
%   before its file changed (a pull, a merge) is never run (W137, D239)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st2dofClosedLoopSimulink
%   % * New option SteeringSubsystem (SUB-Q003), through the shared part
%   %   sub_VD_steeringActuator. Off by default; runs without it are
%   %   unchanged.

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - Only an R2025b model exists so far; older-release copies are made
%   with Simulink.exportToVersion as in fcn_VD_st2dofSimulink.

arguments
	initialStates (1,5) double
	deltaT (1,1) double {mustBePositive}
	timeInterval (1,2) double
	controllerName (1,:) char
	referencePath (:,2) double
	controllerParameters (1,1) struct
	vehicleParameters (1,1) struct
	U (1,1) double
	options.SteeringSubsystem = []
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
	if ~exist(controllerName, 'file')
		error('fcn_VD_st2dofClosedLoopSimulink:noController', 'Controller function not found on the path: %s', controllerName);
	end
	if timeInterval(2) <= timeInterval(1)
		error('fcn_VD_st2dofClosedLoopSimulink:badInterval', 'timeInterval must be [startTime endTime] with endTime > startTime.');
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
startTime = timeInterval(1);
endTime = timeInterval(2);
numTimeSteps = length((startTime:deltaT:endTime)');

modelToUse = cat(2, 'mdl_VD_st2dofClosedLoop_R', version('-release'), '_SLX.slx');

% Vehicle parameters for the Simulink blocks, computed exactly as in
% fcn_VD_st2dofSimulink
L = vehicleParameters.DistancesWheelbase;
b = vehicleParameters.DistancesCGFromRearAxle;
a = L - b;
m = vehicleParameters.Mass;
Izz = vehicleParameters.Izz;
downForce = m*9.81;
frontDownForce = (b/L)*downForce;
rearDownForce = (a/L)*downForce;
parameters = struct;
parameters.a = a;
parameters.b = b;
parameters.Caf = vehicleParameters.TireFrontCorneringCoefficient * frontDownForce;
parameters.Car = vehicleParameters.TireRearCorneringCoefficient * rearDownForce;
parameters.m = m;
parameters.Izz = Izz;

% Variables the model reads (function variables are not seen by Simulink
% unless passed this way)
fcn_VD_reloadIfStale(erase(modelToUse, '.slx')); % a copy loaded before its file changed (a pull, a merge) would run old code (W137)
modelWithParameters = Simulink.SimulationInput(modelToUse);
modelWithParameters = modelWithParameters.setVariable('initialStates', initialStates);
modelWithParameters = modelWithParameters.setVariable('startTime', startTime);
modelWithParameters = modelWithParameters.setVariable('endTime', endTime);
modelWithParameters = modelWithParameters.setVariable('deltaT', deltaT);
modelWithParameters = modelWithParameters.setVariable('U', U);
modelWithParameters = modelWithParameters.setVariable('parameters', parameters);
modelWithParameters = modelWithParameters.setVariable('referencePath', referencePath);
modelWithParameters = modelWithParameters.setVariable('controllerParameters', controllerParameters);
% The steering actuator (off when SteeringSubsystem is [])
modelWithParameters = modelWithParameters.setVariable('steeringActuator', ...
	fcn_VD_steeringActuatorForSimulink(options.SteeringSubsystem, deltaT, FigNum=options.FigNum), 'Workspace', erase(modelToUse, '.slx'));
% The controller's name goes in as character codes: a Simulink block
% parameter must be numeric. The block turns it back into text.
modelWithParameters = modelWithParameters.setVariable('controllerNameCodes', double(controllerName));

% Simulink's working files (.slxc, slprj) go to a scratch folder outside
% the repository, not the current folder (W035)
fcn_VD_setSimulinkFileFolders(FigNum=-1);

simout = sim(modelWithParameters);

numSimSteps = length(simout.simTime);
if numSimSteps ~= numTimeSteps
	warning('fcn_VD_st2dofClosedLoopSimulink:length', ...
		'Simulink gave %.0f time steps; %.0f expected. Keeping the shorter.', numSimSteps, numTimeSteps);
end
numKeep = min(numTimeSteps, numSimSteps);

t = simout.simTime(1:numKeep,1);
steeringUsed = simout.steeringUsed(1:numKeep,1);
steeringCommanded = simout.steeringCommanded(1:numKeep,1);
stateTrajectory = [ ...
	simout.V(1:numKeep,1), ...
	simout.r(1:numKeep,1), ...
	simout.X(1:numKeep,1), ...
	simout.Y(1:numKeep,1), ...
	simout.phi(1:numKeep,1)];

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	axesHandle = gca(figHandle);
	hold(axesHandle, 'on');
	plot(axesHandle, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1, 'DisplayName', 'Reference path');
	namedStates = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);   % the states by name
	hPlot = fcn_VD_plotTrajectory([namedStates.X namedStates.Y], (options.FigNum));
	set(hPlot, 'DisplayName', 'st2dof closed loop (Simulink ode4)');
	legend(axesHandle, 'Location', 'best');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
