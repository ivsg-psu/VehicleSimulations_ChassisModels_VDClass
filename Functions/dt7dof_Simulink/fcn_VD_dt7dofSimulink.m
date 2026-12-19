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
%      simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, totalTime, (FigNum=...))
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
%          WheelTorque  Nx4 wheel torques, N-m
%      (This model records no aligning moment.)
%
% DEPENDENCIES:
%
%      Simulink, the model mdl_VD_dt7dofModel.slx,
%      fcn_VD_setSimulinkFileFolders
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

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	modelVariables (1,1) struct
	totalTime (1,1) double {mustBePositive}
	options.FigNum = []
end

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
	'Fz','Fz'; 'Fx','Fx'; 'Fy','Fy'; 'delta','Delta'; 'out_wheel_torque','WheelTorque'};
% End of EDIT HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~flag_max_speed
	% Every variable the model reads must be given: a missing one would
	% otherwise be looked up in the base workspace, silently.
	missingVariables = setdiff(requiredVariables, fieldnames(modelVariables));
	if ~isempty(missingVariables)
		error('fcn_VD_dt7dofSimulink:missingVariable', ...
			'modelVariables is missing: %s', strjoin(missingVariables, ', '));
	end
end

%% TEMPORARY (W018 stages 3 to 5, D224, D226): the callers give and get
% every per-wheel value in README C5's order FL RL RR FR, but the model's
% wiring still lists its wheels FL FR RL RR until Sean rewires it (D225).
% So the per-wheel inputs are put in the model's order here, and the
% per-wheel outputs back in C5's order below. Remove both when
% mdl_VD_dt7dofModel is rewired (stage 5).
c5ToModel = [1 4 2 3];   % C5 values(c5ToModel) = the model's FL FR RL RR
modelToC5 = [1 3 4 2];   % the model's values(modelToC5) = C5's FL RL RR FR
modelVariables = fcn_INTERNAL_reorderInputs(modelVariables, c5ToModel);

%% Stage the model with its variables, then run it
simulationInput = Simulink.SimulationInput(modelName); % a staged copy of the model's wiring
variableNames = fieldnames(modelVariables);
for ith_variable = 1:numel(variableNames)
	simulationInput = simulationInput.setVariable(variableNames{ith_variable}, ...
		modelVariables.(variableNames{ith_variable})); % makes this variable available to the model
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
% TEMPORARY (W018, see above): the per-wheel outputs back in C5's order
simulinkResults.States(:,4:7) = simulinkResults.States(:,3 + modelToC5);
for perWheelSignal = ["Alpha" "Kappa" "Fz" "Fx" "Fy" "Delta" "WheelTorque"]
	simulinkResults.(perWheelSignal) = simulinkResults.(perWheelSignal)(:,modelToC5);
end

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

%% fcn_INTERNAL_reorderInputs
function modelVariables = fcn_INTERNAL_reorderInputs(modelVariables, newOrder)
% TEMPORARY (W018): puts every per-wheel input (4 values) in the order
% newOrder; values that are one number for all wheels are left as they are
perWheelVehicleFields = ["Iw" "Re" "Ca" "Cx" "contact_patch_length"];
for fieldName = perWheelVehicleFields
	if isfield(modelVariables.vehicle, fieldName) && 4==numel(modelVariables.vehicle.(fieldName))
		modelVariables.vehicle.(fieldName) = modelVariables.vehicle.(fieldName)(newOrder);
	end
end
if 4==numel(modelVariables.initial.wheelSpeeds)
	modelVariables.initial.wheelSpeeds = modelVariables.initial.wheelSpeeds(newOrder);
end
for variableName = ["friction_coefficient" "wheel_torque"]
	if 4==numel(modelVariables.(variableName))
		modelVariables.(variableName) = modelVariables.(variableName)(newOrder);
	end
end
end % Ends fcn_INTERNAL_reorderInputs
