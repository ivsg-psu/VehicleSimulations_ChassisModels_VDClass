function simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, totalTime, options)
%% fcn_VD_dt7dofSimulink
%   Runs the 7-DOF double-track (four-wheel) Simulink model with brush
%   tires, mdl_VD_dt7dofModel, from inside a function, and returns what its
%   To Workspace blocks record. The model reads its settings from MATLAB
%   variables (vehicle, initial, ...). A function's variables are local, so
%   the model cannot see them by itself; this function stages a copy of the
%   model (Simulink.SimulationInput) and hands each variable to that copy
%   with setVariable, the same way fcn_VD_st2dofSimulink does. Nothing is
%   read from, or left in, the base workspace.
%
% FORMAT:
%
%      simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, totalTime, ...
%          (SteeringSubsystem=...), (InputsVsTime=...), (FigNum=...))
%
% INPUTS:
%
%      modelVariables: a structure whose field names are exactly the
%      variable names the model uses, each holding that variable's value.
%      Every per-wheel value (inputs and outputs) is in README C5's order
%      [FL RL RR FR] (W018; before 2026-12-19, FL FR RL RR):
%
%          vehicle              structure: m, Izz, Iw, Re, a, b, L, d,
%                               h_cg, Ca (4x1), Cx (4x1)
%          initial              structure: longitudinalSpeed, wheelSpeeds
%                               (1x4), east, north, heading
%          road_properties      structure: grade, bank_angle (rad); for a
%                               grade that changes along the road (W115)
%                               also GradeReferencePath (N x 2 [X Y], m)
%                               and GradeProfile (K x 3 rows [station
%                               start, station end, grade in rad]): the
%                               model looks up the grade at the CG's
%                               station, level between rows, as
%                               fcn_VD_dt7dofRK4 does
%          friction_coefficient 1x4 road friction coefficient
%          vdParam              structure: longitudinalTransfer and
%                               lateralTransfer (1 = with that load
%                               transfer, 0 = without)
%          steering_amplitude   amplitude of the sine steering input, rad
%          Period               period of the sine steering, s (one period
%                               of steering, then straight wheels)
%          wheel_torque         1x4 wheel torque, N-m
%          deltaT               fixed time step, s (the model uses ode4,
%                               classic Runge-Kutta, at this step)
%
%      totalTime: how long to simulate, in seconds (from time 0)
%
%      (OPTIONAL INPUTS)
%
%      SteeringSubsystem (Name=Value): [] (default: none) or a structure
%      that puts a steering actuator between the steering command and the
%      tires, with fields Function, Parameters and, optionally,
%      InitialStates: the same structure as in fcn_VD_dt7dofRK4.
%      The sine steering is then the actuator's command, taken once per
%      deltaT, and Delta is the angle the tires got.
%
%      InputsVsTime (Name=Value): [] (default: the sine steering and the
%      constant wheel_torque above) or a table of any other inputs, one row
%      per time: [time (s), front steering (rad), the four wheel torques [FL RL RR FR]
%      (N-m)], 6 columns, the same table as fcn_VD_dt7dofRK4 takes. Each
%      time step uses the value at its start, as fcn_VD_dt7dofRK4 does by
%      default. steering_amplitude, Period and wheel_torque are then not
%      used, and may be left out.
%
%      FigNum (Name=Value): a figure number to plot the path into. Empty
%      (the default) plots nothing; -1 skips input checks (fast mode).
%
% OUTPUTS:
%
%      simulinkResults: a structure of the model's recorded signals, one
%      row per time step:
%          Time         Nx1, s
%          States       Nx9, [U V r omega1 omega2 omega3 omega4 ax ay], in
%                       m/s, m/s, rad/s, rad/s (x4), m/s^2, m/s^2
%          Pose         Nx3, [east north heading], m, m, rad
%          Alpha        Nx4 slip angles, rad
%          Kappa        Nx4 wheel slips, no units
%          Fz           Nx4 normal forces, N
%          Fx, Fy       Nx4 tire forces in wheel coordinates, N
%          Delta        Nx4 steering angles, rad
%          SteeringCommanded  Nx1 steering command, rad (the front
%                       wheels' Delta unless there is a SteeringSubsystem)
%          WheelTorque  Nx4 wheel torques, N-m
%      (This model records no aligning moment.)
%
% DEPENDENCIES:
%
%      Simulink, the model mdl_VD_dt7dofModel.slx,
%      its shared part sub_VD_steeringActuator.slx,
%      fcn_VD_steeringActuatorForSimulink, fcn_VD_setSimulinkFileFolders
%      fcn_VD_reloadIfStale
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_dt7dofSimulink
%     for a full test suite, and script_compare_dt7dofOpenLoop_MATvsSIM for
%     the comparison with the MATLAB Runge-Kutta version.
%
% This function was written on 2026_12_08 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSimulink
%   % * First write (W066), staged like fcn_VD_st2dofSimulink (Sean,
%   %   2026-12-08 7:48 PM), so the model runs inside functions and under
%   %   matlab -batch.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSimulink
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSimulink
%   % * road_properties may carry a grade profile along the road; the
%   %   model mdl_VD_dt7dofModel looks it up at the CG (W115, Q225 B)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSimulink
%   % * Every per-wheel input and output in README C5's order FL RL RR FR
%   %   (W018 stage 3, D224, D226). Until the model is rewired (stage 5,
%   %   D225), a TEMPORARY reorder here puts the inputs in the model's
%   %   FL FR RL RR and the outputs back.
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSimulink
%   % * The TEMPORARY reorder is gone: mdl_VD_dt7dofModel now lists its
%   %   wheels FL RL RR FR itself, through the shared dt7dof Subsystem
%   %   References (W018 stage 5, D231)

% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Calls fcn_VD_reloadIfStale before staging the model, so a copy loaded
%   before its file changed (a pull, a merge) is never run (W137, D239)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSimulink
%   % * New option SteeringSubsystem (SUB-Q003), through the shared part
%   %   sub_VD_steeringActuator. Off by default; runs without it are
%   %   unchanged.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSimulink
%   % * New option InputsVsTime (W135, D227): any steering and torques, not
%   %   only the model's built-in sine. Off by default; runs without it are
%   %   unchanged.

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	modelVariables (1,1) struct
	totalTime (1,1) double {mustBePositive}
	options.SteeringSubsystem = []
	options.InputsVsTime double = []
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EDIT HERE: the model, the variables it reads, and the signals its To
% Workspace blocks record (the one list for this model)
modelName = 'mdl_VD_dt7dofModel';
requiredVariables = {'vehicle','initial','road_properties','friction_coefficient', ...
	'vdParam','steering_amplitude','Period','wheel_torque','deltaT'};
recordedSignals = { ... % {name in the model, field name in simulinkResults}
	'time','Time'; 'States','States'; 'pose','Pose'; 'alpha','Alpha'; 'kappa','Kappa'; ...
	'Fz','Fz'; 'Fx','Fx'; 'Fy','Fy'; 'delta','Delta'; 'out_wheel_torque','WheelTorque'; ...
	'steeringCommanded','SteeringCommanded'};
% End of EDIT HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Inputs from a table: the model still wants its built-in input's variables,
% but does not use them
flag_table_inputs = ~isempty(options.InputsVsTime);
if flag_table_inputs
	modelVariables.steering_amplitude = 0;
	modelVariables.Period = 1;
	modelVariables.wheel_torque = zeros(1,4);
	if size(options.InputsVsTime,1) < 2 || size(options.InputsVsTime,2) ~= 6 || any(diff(options.InputsVsTime(:,1)) <= 0)
		error('fcn_VD_dt7dofSimulink:inputsVsTime', 'InputsVsTime must have 6 columns, [time steering torques], and at least two rows, with increasing times.');
	end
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
if ~flag_max_speed
	% Every variable the model reads must be given: a missing one would
	% otherwise be looked up in the base workspace, silently.
	missingVariables = setdiff(requiredVariables, fieldnames(modelVariables));
	if ~isempty(missingVariables)
		error('fcn_VD_dt7dofSimulink:missingVariable', ...
			'modelVariables is missing: %s', strjoin(missingVariables, ', '));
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

%% Stage the model with its variables, then run it
fcn_VD_reloadIfStale(modelName); % a copy loaded before its file changed (a pull, a merge) would run old code (W137)
simulationInput = Simulink.SimulationInput(modelName); % a staged copy of the model's wiring
variableNames = fieldnames(modelVariables);
for ith_variable = 1:numel(variableNames)
	simulationInput = simulationInput.setVariable(variableNames{ith_variable}, ...
		modelVariables.(variableNames{ith_variable})); % makes this variable available to the model
end
% The steering actuator (off when SteeringSubsystem is []); it replaces the
% "off" one kept in the model's own workspace
simulationInput = simulationInput.setVariable('steeringActuator', ...
	fcn_VD_steeringActuatorForSimulink(options.SteeringSubsystem, modelVariables.deltaT, FigNum=options.FigNum), 'Workspace', modelName);
% The input table (off when InputsVsTime is []), in the same way
if flag_table_inputs
	simulationInput = simulationInput.setVariable('externalInputs', ...
		struct('FlagOn', 1, 'InputsVsTime', options.InputsVsTime), 'Workspace', modelName);
end
simulationInput = simulationInput.setModelParameter('StopTime', num2str(totalTime, 17));

% Simulink's working files (.slxc, slprj) go to a scratch folder outside
% the repository, not the current folder (W035)
fcn_VD_setSimulinkFileFolders(FigNum=-1);

simulationOutput = sim(simulationInput);

%% Collect the recorded signals
simulinkResults = struct;
for ith_signal = 1:size(recordedSignals,1)
	simulinkResults.(recordedSignals{ith_signal,2}) = simulationOutput.get(recordedSignals{ith_signal,1});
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
%% Plot the path, if asked
if flag_do_plots
	figHandle = figure(options.FigNum); clf(figHandle);
	axesHandle = axes(figHandle);
	plot(axesHandle, simulinkResults.Pose(:,1), simulinkResults.Pose(:,2), 'b-', 'LineWidth', 1.5);
	grid(axesHandle, 'on'); axis(axesHandle, 'equal');
	xlabel(axesHandle, 'East [m]'); ylabel(axesHandle, 'North [m]');
	title(axesHandle, 'fcn_VD_dt7dofSimulink: path of the CG', 'Interpreter', 'none');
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
