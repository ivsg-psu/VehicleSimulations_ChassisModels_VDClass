function [vehicleParameters, windowFigure] = fcn_VD_vehicleParameterWindow(vehicleParameters, options)
%% fcn_VD_vehicleParameterWindow
% A window to view and edit a vehicle's parameters, one group at a time
% (demo 9; W127, layout agreed in D185). The steps, listed on the left and
% clickable: 1 Vehicle, 2 Masses, 3 Lengths and CG, 4 Inertia, 5 Tires and
% steering, 6 Engine, 7 Check and save. On each step:
%
%   - a table of the step's fields: name, value (editable), units; the
%     selected field's meaning (its _Text) below the table;
%   - a drawing that redraws as values change: axle loads, the car from
%     the side and from above, the inertias, the tire and the steering
%     axis, the engine's power and torque. The selected field's dimension
%     is drawn thick and orange, and a click on a dimension selects its
%     row;
%   - Back, Next, and Restore file values (this step's fields back to the
%     values the window opened with).
%
% The last step lists every change (field, value in the file, new value),
% values worked out from the fields (static axle loads from the CG,
% weight distribution, tire radius from the sidewall, power from torque
% and speed), and warnings where fields disagree. Save writes the file
% given as SaveFile; Save as asks for a file. Both first rebuild the tire
% structures (fcn_VD_tireDefaultParameters), as fcn_VD_getStudentVehicle
% does, so they follow the new values.
%
% A value out of its allowed range (_AllowableRange), or text where a
% number is needed, is refused: the cell goes back to its old value and
% the message line says why.
%
% The field list, meanings, units and allowed ranges come from
% fcn_VD_vehicleParameterTemplate (one list in one place), so a file saved
% before a field was added still shows the field's meaning and units.
%
% FORMAT:
%
%      [vehicleParameters, windowFigure] = fcn_VD_vehicleParameterWindow(vehicleParameters, ...
%          (SaveFile=...), (Step=...), (Visible=...), (Wait=...), (FigNum=...))
%
% INPUTS:
%
%      vehicleParameters: a VDClass vehicle structure (for example loaded
%      from Data/vehicleParameters_2013ToyotaPriusFour.mat), or the name of
%      a .mat file holding one as the variable vehicleParameters. With a
%      file name, SaveFile defaults to that file.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      SaveFile: the file Save writes. Default "" (Save asks, as Save as).
%
%      Step: the step shown first, 1 to 7. Default 1.
%
%      Visible: false builds the window hidden (for tests). Default true.
%
%      Wait: true (default, when Visible) waits until the window is closed
%      and returns the values as they were then. false returns at once,
%      with the window still open.
%
%      FigNum: -1 skips the input checks. The window is a uifigure of its
%      own; no figure number is used. Default [].
%
% OUTPUTS:
%
%      vehicleParameters: the values when the window closed (Wait true) or
%      when it opened (Wait false).
%
%      windowFigure: the window. Its appdata 'windowActions' holds the
%      window's actions as function handles, so code (a test, a script)
%      can drive it the way a person does:
%         actions.goToStep(n)              show step n
%         actions.selectField(name)        select a field's row
%         actions.setValue(name, text)     type text into a field's value
%         actions.restoreStep()            Restore file values
%         actions.save(fileName)           save to a file
%         actions.current()                the values now
%         actions.messages()               the check step's warnings
%      and its appdata 'windowState' holds the window's state.
%
% DEPENDENCIES:
%
%      fcn_VD_vehicleParameterTemplate
%      fcn_VD_tireDefaultParameters
%
% EXAMPLES:
%
%      vehicleParameters = fcn_VD_vehicleParameterWindow( ...
%          fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), Step=3);
%
%     See the script: script_test_fcn_VD_vehicleParameterWindow
%     for a full test suite.
%
% This function was written on 2026_12_18 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_vehicleParameterWindow
%   % * First write (W127): the stepped window of D185 (Q215 to Q217):
%   %   a table per parameter group, a drawing per step, a check-and-save
%   %   step, clickable steps
%   % * T007 (Sean, 2026-12-18 11:16 PM): "kingpin inclination angle"
%   %   and "caster angle" in the tire drawing
%   % * Check step: gross mass below curb mass, and the mass used outside
%   %   curb to gross, are warned (Sean, T007, 11:18 PM)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_vehicleParameterWindow
%   % * The CG/axle-mass warning says the two should agree; the Prius file
%   %   no longer trips it (B005 fixed, D212)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_vehicleParameterWindow
%   % * Solid lines only, told apart by color and width (L037, W147)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_vehicleParameterWindow
%   % * Section titles and header as in the IVSG template; same code (W189)
%   % * Closing the window keeps its values on groot only when a caller waits
%   %   for them; with Wait=false they stayed there (W205)

% TO-DO:
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu
% - The tire structures TireFront and TireRear are rebuilt on save, not
%   shown; a step for them may come with the tire work (card #2)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	vehicleParameters
	options.SaveFile = ""
	options.Step = 1
	options.Visible = true
	options.Wait = true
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

% A file name: load it, and save back to it by default
if ischar(vehicleParameters) || isstring(vehicleParameters)
	parameterFile = char(vehicleParameters);
	if flag_check_inputs && ~isfile(parameterFile)
		error('fcn_VD_vehicleParameterWindow:noFile', 'No such file: %s', parameterFile);
	end
	loaded = load(parameterFile, 'vehicleParameters');
	vehicleParameters = loaded.vehicleParameters;
	if strlength(string(options.SaveFile)) == 0
		options.SaveFile = parameterFile;
	end
end

steps = fcn_INTERNAL_steps();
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
	if ~isstruct(vehicleParameters) || ~isscalar(vehicleParameters)
		error('fcn_VD_vehicleParameterWindow:badVehicle', 'vehicleParameters must be one structure, or the name of a .mat file holding one.');
	end
	if ~isnumeric(options.Step) || ~isscalar(options.Step) || options.Step ~= round(options.Step) || options.Step < 1 || options.Step > numel(steps)
		error('fcn_VD_vehicleParameterWindow:badStep', 'Step must be a whole number from 1 to %d.', numel(steps));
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
template = fcn_VD_vehicleParameterTemplate(FigNum=-1);

% The window's state: the values it opened with, the values now
state = struct;
state.Original = vehicleParameters;
state.Current = vehicleParameters;
state.Template = template;
state.Steps = steps;
state.StepIndex = options.Step;
state.SelectedField = '';
state.SaveFile = char(string(options.SaveFile));
state.Message = '';
state.IsCallerWaiting = options.Visible && options.Wait;   % does the caller wait for the values?

% The window: steps | table | drawing; meaning below; buttons at the bottom
windowFigure = uifigure('Name', 'Vehicle parameters', 'Position', [80 80 1280 720], ...
	'Visible', fcn_INTERNAL_onOff(options.Visible));
mainGrid = uigridlayout(windowFigure, [4 3], 'ColumnWidth', {190, '1x', '1.3x'}, ...
	'RowHeight', {32, '1x', 96, 40});
handles = struct;
handles.Title = uilabel(mainGrid, 'FontSize', 16, 'FontWeight', 'bold');
handles.Title.Layout.Row = 1; handles.Title.Layout.Column = [1 3];
handles.StepList = uilistbox(mainGrid, 'Items', {''});
handles.StepList.Layout.Row = [2 3]; handles.StepList.Layout.Column = 1;
handles.Table = uitable(mainGrid, 'ColumnName', {'Field', 'Value', 'Units'}, ...
	'ColumnEditable', [false true false], 'RowName', {}, 'ColumnWidth', {'1x', 120, 70}, ...
	'SelectionType', 'row', 'Multiselect', 'off');
handles.Table.Layout.Row = 2; handles.Table.Layout.Column = 2;
handles.Axes = uiaxes(mainGrid);
handles.Axes.Layout.Row = 2; handles.Axes.Layout.Column = 3;
handles.Meaning = uitextarea(mainGrid, 'Editable', 'off', 'Value', {''});
handles.Meaning.Layout.Row = 3; handles.Meaning.Layout.Column = [2 3];
buttonGrid = uigridlayout(mainGrid, [1 7], 'Padding', [0 0 0 0], ...
	'ColumnWidth', {90, 90, 150, '1x', 90, 90, 90});
buttonGrid.Layout.Row = 4; buttonGrid.Layout.Column = [1 3];
handles.Back = uibutton(buttonGrid, 'Text', '< Back');
handles.Next = uibutton(buttonGrid, 'Text', 'Next >');
handles.Restore = uibutton(buttonGrid, 'Text', 'Restore file values');
handles.Status = uilabel(buttonGrid, 'Text', '', 'FontWeight', 'bold');
handles.Save = uibutton(buttonGrid, 'Text', 'Save');
handles.SaveAs = uibutton(buttonGrid, 'Text', 'Save as...');
handles.Close = uibutton(buttonGrid, 'Text', 'Close');
state.Handles = handles;
setappdata(windowFigure, 'windowState', state);

% The actions, for the buttons and for code that drives the window
actions = struct;
actions.goToStep = @(stepNumber) fcn_INTERNAL_goToStep(windowFigure, stepNumber);
actions.selectField = @(fieldName) fcn_INTERNAL_selectField(windowFigure, fieldName);
actions.setValue = @(fieldName, valueText) fcn_INTERNAL_setValue(windowFigure, fieldName, valueText);
actions.restoreStep = @() fcn_INTERNAL_restoreStep(windowFigure);
actions.save = @(fileName) fcn_INTERNAL_save(windowFigure, fileName);
actions.current = @() fcn_INTERNAL_state(windowFigure).Current;
actions.messages = @() fcn_INTERNAL_checks(fcn_INTERNAL_state(windowFigure).Current);
setappdata(windowFigure, 'windowActions', actions);

handles.StepList.ValueChangedFcn = @(source, ~) fcn_INTERNAL_goToStep(windowFigure, find(strcmp(source.Items, source.Value), 1));
handles.Table.CellEditCallback = @(~, event) fcn_INTERNAL_cellEdited(windowFigure, event);
handles.Table.SelectionChangedFcn = @(source, ~) fcn_INTERNAL_rowSelected(windowFigure, source.Selection);
handles.Back.ButtonPushedFcn = @(~, ~) fcn_INTERNAL_goToStep(windowFigure, fcn_INTERNAL_state(windowFigure).StepIndex - 1);
handles.Next.ButtonPushedFcn = @(~, ~) fcn_INTERNAL_goToStep(windowFigure, fcn_INTERNAL_state(windowFigure).StepIndex + 1);
handles.Restore.ButtonPushedFcn = @(~, ~) fcn_INTERNAL_restoreStep(windowFigure);
handles.Save.ButtonPushedFcn = @(~, ~) fcn_INTERNAL_save(windowFigure, '');
handles.SaveAs.ButtonPushedFcn = @(~, ~) fcn_INTERNAL_saveAs(windowFigure);
handles.Close.ButtonPushedFcn = @(~, ~) fcn_INTERNAL_close(windowFigure);
windowFigure.CloseRequestFcn = @(~, ~) fcn_INTERNAL_close(windowFigure);

fcn_INTERNAL_goToStep(windowFigure, options.Step);

% Wait for the window to close (a person using it), or return at once
if options.Visible && options.Wait
	uiwait(windowFigure);
	if isappdata(groot, 'fcn_VD_vehicleParameterWindow_lastValues')
		vehicleParameters = getappdata(groot, 'fcn_VD_vehicleParameterWindow_lastValues');
		rmappdata(groot, 'fcn_VD_vehicleParameterWindow_lastValues');
	end
	windowFigure = [];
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
% The window is the plot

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

%% fcn_INTERNAL_steps
function steps = fcn_INTERNAL_steps()
% The steps and their fields (EDIT HERE: the one list of the window's
% groups; the fields themselves come from fcn_VD_vehicleParameterTemplate)
steps = struct( ...
	'Name', {'Vehicle', 'Masses', 'Lengths and CG', 'Inertia', 'Tires and steering', 'Engine', 'Check and save'}, ...
	'Fields', { ...
	{'Year', 'Make', 'Model', 'Trim'}, ...
	{'Mass', 'MassCurb', 'MassGross', 'MassCurbFrontAxle', 'MassCurbRearAxle'}, ...
	{'DistancesWheelbase', 'DistancesCGFromRearAxle', 'DistancesCGAboveGround', 'DistancesLength', ...
	'DistancesFrontOverhang', 'DistancesRearOverhang', 'DistancesHeight', 'DistancesGroundClearance', ...
	'DistancesFrontTrack', 'DistancesRearTrack', 'DistancesWidth', 'DistancesWidthWithMirrors', 'MinimumTurnRadius'}, ...
	{'Ixx', 'Iyy', 'Izz', 'IxxCurb', 'IyyCurb', 'IzzCurb', 'IxxGross', 'IyyGross', 'IzzGross'}, ...
	{'TireSidewallMarkings', 'TireFrontCorneringCoefficient', 'TireRearCorneringCoefficient', ...
	'TireFrontPneumaticTrail', 'TireRearPneumaticTrail', 'SteeringAxisInclination', 'SteeringCasterAngle', ...
	'SteeringScrubRadius', 'SteeringMechanicalTrail'}, ...
	{'EngineDisplacement', 'EngineCylinders', 'EnginePeakHorsepower', 'EngineSpeedAtPeakHorsepower', ...
	'EngineTorqueAtPeakHorsepower', 'AccelerationZeroToSixtyTime'}, ...
	{}}, ...
	'Drawing', {'vehicle', 'axleLoads', 'sideAndTop', 'inertia', 'tire', 'engine', 'check'});
end % Ends fcn_INTERNAL_steps

%% fcn_INTERNAL_state
function state = fcn_INTERNAL_state(windowFigure)
% The window's state
state = getappdata(windowFigure, 'windowState');
end % Ends fcn_INTERNAL_state

%% fcn_INTERNAL_onOff
function text = fcn_INTERNAL_onOff(flagOn)
% true/false as 'on'/'off'
text = 'off';
if flagOn, text = 'on'; end
end % Ends fcn_INTERNAL_onOff

%% fcn_INTERNAL_goToStep
function fcn_INTERNAL_goToStep(windowFigure, stepNumber)
% Shows one step: its title, its table, its drawing, the buttons it needs
state = fcn_INTERNAL_state(windowFigure);
stepNumber = min(max(stepNumber, 1), numel(state.Steps));
state.StepIndex = stepNumber;
thisStep = state.Steps(stepNumber);
handles = state.Handles;
% The step list: the current step marked by a triangle as well as by the
% list's own highlight (not by color alone)
stepItems = cell(1, numel(state.Steps));
for ith_step = 1:numel(state.Steps)
	marker = '   ';
	if ith_step == stepNumber, marker = char(9654); marker = [marker '  ']; end
	stepItems{ith_step} = sprintf('%s%d  %s', marker, ith_step, state.Steps(ith_step).Name);
end
handles.StepList.Items = stepItems;
handles.StepList.Value = stepItems{stepNumber};
handles.Title.Text = sprintf('Step %d of %d: %s   (%s %s %s %s)', stepNumber, numel(state.Steps), thisStep.Name, ...
	fcn_INTERNAL_valueText(state.Current, state.Template, 'Year'), fcn_INTERNAL_valueText(state.Current, state.Template, 'Make'), ...
	fcn_INTERNAL_valueText(state.Current, state.Template, 'Model'), fcn_INTERNAL_valueText(state.Current, state.Template, 'Trim'));
handles.Back.Enable = fcn_INTERNAL_onOff(stepNumber > 1);
handles.Next.Enable = fcn_INTERNAL_onOff(stepNumber < numel(state.Steps));
isCheckStep = strcmp(thisStep.Drawing, 'check');
handles.Restore.Enable = fcn_INTERNAL_onOff(~isCheckStep);
handles.Save.Visible = fcn_INTERNAL_onOff(isCheckStep);
handles.SaveAs.Visible = fcn_INTERNAL_onOff(isCheckStep);
% The table: this step's fields, or on the check step the changes
if isCheckStep
	handles.Table.ColumnName = {'Changed field', 'In the file', 'Now'};
	handles.Table.ColumnEditable = [false false false];
	handles.Table.Data = fcn_INTERNAL_changes(state);
	state.SelectedField = '';
else
	handles.Table.ColumnName = {'Field', 'Value', 'Units'};
	handles.Table.ColumnEditable = [false true false];
	handles.Table.Data = fcn_INTERNAL_tableRows(state.Current, state.Template, thisStep.Fields);
	if isempty(state.SelectedField) || ~any(strcmp(thisStep.Fields, state.SelectedField))
		state.SelectedField = thisStep.Fields{1};
	end
end
setappdata(windowFigure, 'windowState', state);
fcn_INTERNAL_showSelection(windowFigure);
end % Ends fcn_INTERNAL_goToStep

%% fcn_INTERNAL_tableRows
function rows = fcn_INTERNAL_tableRows(values, template, fieldNames)
% One row per field: name, value as text, units
rows = cell(numel(fieldNames), 3);
for ith_field = 1:numel(fieldNames)
	rows{ith_field,1} = fieldNames{ith_field};
	rows{ith_field,2} = fcn_INTERNAL_valueText(values, template, fieldNames{ith_field});
	rows{ith_field,3} = fcn_INTERNAL_companion(values, template, fieldNames{ith_field}, '_Units');
end
end % Ends fcn_INTERNAL_tableRows

%% fcn_INTERNAL_companion
function text = fcn_INTERNAL_companion(values, template, fieldName, suffix)
% A field's _Units or _Text: from the values if there, else the template
text = '';
for source = {values, template}
	thisSource = source{1};
	if isfield(thisSource, [fieldName suffix]) && ~isempty(thisSource.([fieldName suffix]))
		text = char(string(thisSource.([fieldName suffix])));
		return
	end
end
end % Ends fcn_INTERNAL_companion

%% fcn_INTERNAL_isText
function flagText = fcn_INTERNAL_isText(template, fieldName)
% Text fields have the print format %s
flagText = isfield(template, [fieldName '_PrintFormat']) && contains(template.([fieldName '_PrintFormat']), 's');
end % Ends fcn_INTERNAL_isText

%% fcn_INTERNAL_valueText
function text = fcn_INTERNAL_valueText(values, template, fieldName)
% A field's value as text, in its print format
text = '';
if ~isfield(values, fieldName) || isempty(values.(fieldName)), return, end
value = values.(fieldName);
if ischar(value) || isstring(value)
	text = char(value);
	return
end
printFormat = '%g';
if isfield(template, [fieldName '_PrintFormat']) && ~isempty(template.([fieldName '_PrintFormat']))
	printFormat = template.([fieldName '_PrintFormat']);
end
printFormat = strrep(printFormat, '%.0d', '%.0f');   % %d would print 1380.5 as 1.380500e+03
text = sprintf(printFormat, value);
end % Ends fcn_INTERNAL_valueText

%% fcn_INTERNAL_setValue
function flagAccepted = fcn_INTERNAL_setValue(windowFigure, fieldName, valueText)
% Types text into a field: accepted if it reads as the field's kind (text
% or one number) and lies in its allowed range; refused otherwise, with
% the reason on the message line
state = fcn_INTERNAL_state(windowFigure);
valueText = strtrim(char(string(valueText)));
flagAccepted = false;
if fcn_INTERNAL_isText(state.Template, fieldName)
	newValue = valueText;
	flagAccepted = true;
else
	newValue = str2double(valueText);
	allowedRange = [];
	if isfield(state.Template, [fieldName '_AllowableRange'])
		allowedRange = state.Template.([fieldName '_AllowableRange']);
	end
	if isnan(newValue)
		state.Message = sprintf('%s  %s needs one number; "%s" was not taken.', char(9888), fieldName, valueText);
	elseif ~isempty(allowedRange) && (newValue < allowedRange(1) || newValue > allowedRange(2))
		state.Message = sprintf('%s  %s must be from %g to %g %s; %g was not taken.', char(9888), fieldName, ...
			allowedRange(1), allowedRange(2), fcn_INTERNAL_companion(state.Current, state.Template, fieldName, '_Units'), newValue);
	else
		flagAccepted = true;
	end
end
if flagAccepted
	state.Current.(fieldName) = newValue;
	state.Message = sprintf('%s  %s set to %s', char(10003), fieldName, fcn_INTERNAL_valueText(state.Current, state.Template, fieldName));
end
state.SelectedField = fieldName;
setappdata(windowFigure, 'windowState', state);
% Redraw the step (the table shows the value kept: the new one, or the
% old one back after a refusal)
fcn_INTERNAL_goToStep(windowFigure, state.StepIndex);
end % Ends fcn_INTERNAL_setValue

%% fcn_INTERNAL_cellEdited
function fcn_INTERNAL_cellEdited(windowFigure, event)
% A person typed into a value cell
state = fcn_INTERNAL_state(windowFigure);
fieldName = state.Handles.Table.Data{event.Indices(1), 1};
fcn_INTERNAL_setValue(windowFigure, fieldName, event.NewData);
end % Ends fcn_INTERNAL_cellEdited

%% fcn_INTERNAL_rowSelected
function fcn_INTERNAL_rowSelected(windowFigure, rowSelection)
% A person selected a row
state = fcn_INTERNAL_state(windowFigure);
if isempty(rowSelection) || strcmp(state.Steps(state.StepIndex).Drawing, 'check'), return, end
state.SelectedField = state.Handles.Table.Data{rowSelection(1), 1};
setappdata(windowFigure, 'windowState', state);
fcn_INTERNAL_showSelection(windowFigure);
end % Ends fcn_INTERNAL_rowSelected

%% fcn_INTERNAL_selectField
function fcn_INTERNAL_selectField(windowFigure, fieldName)
% Selects a field's row (from code, or a click on its dimension), going to
% its step first if needed
state = fcn_INTERNAL_state(windowFigure);
stepOfField = find(arrayfun(@(step) any(strcmp(step.Fields, fieldName)), state.Steps), 1);
if isempty(stepOfField), return, end
state.SelectedField = fieldName;
setappdata(windowFigure, 'windowState', state);
if stepOfField ~= state.StepIndex
	fcn_INTERNAL_goToStep(windowFigure, stepOfField);
else
	fcn_INTERNAL_showSelection(windowFigure);
end
end % Ends fcn_INTERNAL_selectField

%% fcn_INTERNAL_showSelection
function fcn_INTERNAL_showSelection(windowFigure)
% The selected row, its meaning, the message line, and the drawing with
% the selected dimension highlighted
state = fcn_INTERNAL_state(windowFigure);
handles = state.Handles;
thisStep = state.Steps(state.StepIndex);
if strcmp(thisStep.Drawing, 'check')
	checkLines = fcn_INTERNAL_checks(state.Current);
	handles.Meaning.Value = checkLines;
else
	rowIndex = find(strcmp(thisStep.Fields, state.SelectedField), 1);
	if ~isempty(rowIndex)
		handles.Table.Selection = rowIndex;
	end
	handles.Meaning.Value = {sprintf('%s: %s', state.SelectedField, ...
		fcn_INTERNAL_companion(state.Current, state.Template, state.SelectedField, '_Text'))};
end
handles.Status.Text = state.Message;
if startsWith(state.Message, char(9888))
	handles.Status.FontColor = [0.75 0.1 0.1];
else
	handles.Status.FontColor = [0.1 0.45 0.1];
end
fcn_INTERNAL_draw(windowFigure);
end % Ends fcn_INTERNAL_showSelection

%% fcn_INTERNAL_restoreStep
function fcn_INTERNAL_restoreStep(windowFigure)
% This step's fields back to the values the window opened with
state = fcn_INTERNAL_state(windowFigure);
for fieldName = state.Steps(state.StepIndex).Fields
	if isfield(state.Original, fieldName{1})
		state.Current.(fieldName{1}) = state.Original.(fieldName{1});
	elseif isfield(state.Current, fieldName{1})
		state.Current.(fieldName{1}) = [];
	end
end
state.Message = sprintf('%s  Step %d back to the file''s values', char(10003), state.StepIndex);
setappdata(windowFigure, 'windowState', state);
fcn_INTERNAL_goToStep(windowFigure, state.StepIndex);
end % Ends fcn_INTERNAL_restoreStep

%% fcn_INTERNAL_changes
function rows = fcn_INTERNAL_changes(state)
% Every field whose value differs from the file's: name, old, new
rows = cell(0, 3);
for thisStep = state.Steps
	for fieldName = thisStep.Fields
		oldText = fcn_INTERNAL_valueText(state.Original, state.Template, fieldName{1});
		newText = fcn_INTERNAL_valueText(state.Current, state.Template, fieldName{1});
		if ~strcmp(oldText, newText)
			rows(end+1, :) = {fieldName{1}, oldText, newText}; %#ok<AGROW>
		end
	end
end
if isempty(rows)
	rows = {'(no changes)', '', ''};
end
end % Ends fcn_INTERNAL_changes

%% fcn_INTERNAL_number
function value = fcn_INTERNAL_number(values, fieldName, defaultValue)
% A field's number, or the default when missing or empty
value = defaultValue;
if isfield(values, fieldName) && isnumeric(values.(fieldName)) && isscalar(values.(fieldName)) && isfinite(values.(fieldName))
	value = values.(fieldName);
end
end % Ends fcn_INTERNAL_number

%% fcn_INTERNAL_tireSize
function [tireRadius, tireWidth, rimRadius] = fcn_INTERNAL_tireSize(values)
% From a sidewall marking such as P195/65R15: width 195 mm, sidewall 65%
% of it, rim 15 inch. Returns m; a Prius-like tire if the marking cannot
% be read.
tireWidth = 0.195; sidewallHeight = 0.195*0.65; rimRadius = 15*0.0254/2;
if isfield(values, 'TireSidewallMarkings') && ~isempty(values.TireSidewallMarkings)
	tokens = regexp(char(values.TireSidewallMarkings), '(\d{3})\s*/\s*(\d{2})\s*[A-Z]*R\s*(\d{2})', 'tokens', 'once');
	if numel(tokens) == 3
		tireWidth = str2double(tokens{1})/1000;
		sidewallHeight = tireWidth*str2double(tokens{2})/100;
		rimRadius = str2double(tokens{3})*0.0254/2;
	end
end
tireRadius = rimRadius + sidewallHeight;
end % Ends fcn_INTERNAL_tireSize

%% fcn_INTERNAL_checks
function lines = fcn_INTERNAL_checks(values)
% Worked-out values and warnings, one line each; a warning starts with a
% warning sign
g = 9.81;
lines = {'Worked out from the fields:'};
mass = fcn_INTERNAL_number(values, 'Mass', NaN);
wheelbase = fcn_INTERNAL_number(values, 'DistancesWheelbase', NaN);
cgFromRear = fcn_INTERNAL_number(values, 'DistancesCGFromRearAxle', NaN);
frontShareCG = cgFromRear/wheelbase;
lines{end+1} = sprintf('  static load per axle from the CG: front %.0f N, rear %.0f N (front share %.1f%%)', ...
	mass*g*frontShareCG, mass*g*(1 - frontShareCG), 100*frontShareCG);
frontAxleMass = fcn_INTERNAL_number(values, 'MassCurbFrontAxle', NaN);
rearAxleMass = fcn_INTERNAL_number(values, 'MassCurbRearAxle', NaN);
frontShareAxles = frontAxleMass/(frontAxleMass + rearAxleMass);
lines{end+1} = sprintf('  front share from the axle masses: %.1f%%', 100*frontShareAxles);
[tireRadius, ~, ~] = fcn_INTERNAL_tireSize(values);
lines{end+1} = sprintf('  tire radius from the sidewall marking: %.4f m', tireRadius);
horsepower = fcn_INTERNAL_number(values, 'EnginePeakHorsepower', NaN);
engineSpeed = fcn_INTERNAL_number(values, 'EngineSpeedAtPeakHorsepower', NaN);
engineTorque = fcn_INTERNAL_number(values, 'EngineTorqueAtPeakHorsepower', NaN);
powerFromTorque = engineTorque*engineSpeed/5252;   % hp, from ft-lb and rpm
lines{end+1} = sprintf('  power from torque x speed / 5252: %.0f hp', powerFromTorque);
casterAngle = fcn_INTERNAL_number(values, 'SteeringCasterAngle', NaN);
lines{end+1} = sprintf('  mechanical trail from caster, R tan(caster): %.4f m', tireRadius*tan(casterAngle));
lines{end+1} = 'Warnings:';
numberOfWarnings = 0;
if abs(frontShareCG - frontShareAxles) > 0.02
	lines{end+1} = sprintf('  %s  The CG position gives %.1f%% on the front axle, the axle masses %.1f%%; they should agree (B005).', ...
		char(9888), 100*frontShareCG, 100*frontShareAxles);
	numberOfWarnings = numberOfWarnings + 1;
end
axleMassSum = frontAxleMass + rearAxleMass;
curbMass = fcn_INTERNAL_number(values, 'MassCurb', NaN);
if abs(axleMassSum - curbMass) > 1
	lines{end+1} = sprintf('  %s  The axle masses add to %.1f kg, the curb mass is %.1f kg.', char(9888), axleMassSum, curbMass);
	numberOfWarnings = numberOfWarnings + 1;
end
grossMass = fcn_INTERNAL_number(values, 'MassGross', NaN);
if grossMass < curbMass
	lines{end+1} = sprintf('  %s  The gross mass, %.1f kg, is less than the curb mass, %.1f kg.', char(9888), grossMass, curbMass);
	numberOfWarnings = numberOfWarnings + 1;
end
if mass < curbMass || mass > grossMass
	lines{end+1} = sprintf('  %s  The mass used, %.1f kg, is outside curb to gross (%.1f to %.1f kg).', char(9888), mass, curbMass, grossMass);
	numberOfWarnings = numberOfWarnings + 1;
end
lengthFromParts = wheelbase +fcn_INTERNAL_number(values, 'DistancesFrontOverhang', NaN) + fcn_INTERNAL_number(values, 'DistancesRearOverhang', NaN);
vehicleLength = fcn_INTERNAL_number(values, 'DistancesLength', NaN);
if abs(lengthFromParts - vehicleLength) > 0.05
	lines{end+1} = sprintf('  %s  Wheelbase + overhangs = %.3f m, but the length is %.3f m.', char(9888), lengthFromParts, vehicleLength);
	numberOfWarnings = numberOfWarnings + 1;
end
if abs(powerFromTorque - horsepower) > 0.05*horsepower
	lines{end+1} = sprintf('  %s  Torque x speed gives %.0f hp at peak power, but the peak power is %.0f hp (a hybrid''s system power?).', ...
		char(9888), powerFromTorque, horsepower);
	numberOfWarnings = numberOfWarnings + 1;
end
mechanicalTrail = fcn_INTERNAL_number(values, 'SteeringMechanicalTrail', NaN);
if abs(tireRadius*tan(casterAngle) - mechanicalTrail) > 0.005
	lines{end+1} = sprintf('  %s  R tan(caster) = %.4f m, but the mechanical trail is %.4f m.', char(9888), tireRadius*tan(casterAngle), mechanicalTrail);
	numberOfWarnings = numberOfWarnings + 1;
end
if numberOfWarnings == 0
	lines{end+1} = sprintf('  %s  none', char(10003));
end
end % Ends fcn_INTERNAL_checks

%% fcn_INTERNAL_save
function fcn_INTERNAL_save(windowFigure, fileName)
% Saves the values (tires rebuilt first) to a file; '' means SaveFile, or
% Save as if there is none
state = fcn_INTERNAL_state(windowFigure);
if isempty(fileName), fileName = state.SaveFile; end
if isempty(fileName)
	fcn_INTERNAL_saveAs(windowFigure);
	return
end
vehicleParameters = state.Current;
neededFields = {'Mass','DistancesWheelbase','DistancesCGFromRearAxle','TireFrontCorneringCoefficient','TireRearCorneringCoefficient'};
if all(isfield(vehicleParameters, neededFields)) && all(cellfun(@(name) isnumeric(vehicleParameters.(name)) && isscalar(vehicleParameters.(name)), neededFields))
	[vehicleParameters.TireFront, vehicleParameters.TireRear] = fcn_VD_tireDefaultParameters(vehicleParameters, FigNum=-1);
end
save(fileName, 'vehicleParameters');
state.Current = vehicleParameters;
state.SaveFile = fileName;
state.Message = sprintf('%s  Saved to %s', char(10003), fileName);
setappdata(windowFigure, 'windowState', state);
fcn_INTERNAL_showSelection(windowFigure);
end % Ends fcn_INTERNAL_save

%% fcn_INTERNAL_saveAs
function fcn_INTERNAL_saveAs(windowFigure)
% Asks for a file, then saves
[fileName, folderName] = uiputfile('*.mat', 'Save the vehicle parameters as');
if isequal(fileName, 0), return, end
fcn_INTERNAL_save(windowFigure, fullfile(folderName, fileName));
end % Ends fcn_INTERNAL_saveAs

%% fcn_INTERNAL_close
function fcn_INTERNAL_close(windowFigure)
% Keeps the values for the caller waiting on the window, then closes it
state = fcn_INTERNAL_state(windowFigure);
if state.IsCallerWaiting
	setappdata(groot, 'fcn_VD_vehicleParameterWindow_lastValues', state.Current);
end
delete(windowFigure);
end % Ends fcn_INTERNAL_close

%% fcn_INTERNAL_draw
function fcn_INTERNAL_draw(windowFigure)
% The step's drawing
state = fcn_INTERNAL_state(windowFigure);
axesHandle = state.Handles.Axes;
cla(axesHandle, 'reset');
hold(axesHandle, 'on');
values = state.Current;
switch state.Steps(state.StepIndex).Drawing
	case 'vehicle'
		fcn_INTERNAL_drawVehicle(axesHandle, values, state.Template);
	case 'axleLoads'
		fcn_INTERNAL_drawAxleLoads(windowFigure, axesHandle, values, state.SelectedField);
	case 'sideAndTop'
		fcn_INTERNAL_drawSideAndTop(windowFigure, axesHandle, values, state.SelectedField);
	case 'inertia'
		fcn_INTERNAL_drawInertia(windowFigure, axesHandle, values, state.SelectedField);
	case 'tire'
		fcn_INTERNAL_drawTire(windowFigure, axesHandle, values, state.SelectedField);
	case 'engine'
		fcn_INTERNAL_drawEngine(windowFigure, axesHandle, values, state.SelectedField);
	case 'check'
		fcn_INTERNAL_drawSideAndTop(windowFigure, axesHandle, values, '');
		title(axesHandle, 'The vehicle as it will be saved');
end
hold(axesHandle, 'off');
end % Ends fcn_INTERNAL_draw

%% fcn_INTERNAL_style
function [lineColor, lineWidth, fontWeight] = fcn_INTERNAL_style(fieldName, selectedField)
% The selected field's dimension: thick and orange, its label bold; the
% others thin and grey
if strcmp(fieldName, selectedField)
	lineColor = [0.9 0.45 0]; lineWidth = 3; fontWeight = 'bold';
else
	lineColor = [0.35 0.35 0.35]; lineWidth = 1.2; fontWeight = 'normal';
end
end % Ends fcn_INTERNAL_style

%% fcn_INTERNAL_dimension
function fcn_INTERNAL_dimension(windowFigure, axesHandle, startPoint, endPoint, labelText, fieldName, selectedField, labelOffset, headMaximum)
% A dimension: an arrow from startPoint to endPoint (pointing in the
% positive direction), its label beside it; both select the field's row
% when clicked. headMaximum: the largest arrowhead, in m (default 0.12, for
% the car; smaller for the tire)
[lineColor, lineWidth, fontWeight] = fcn_INTERNAL_style(fieldName, selectedField);
clickAction = @(~, ~) fcn_INTERNAL_selectField(windowFigure, fieldName);
lineHandle = plot(axesHandle, [startPoint(1) endPoint(1)], [startPoint(2) endPoint(2)], '-', ...
	'Color', lineColor, 'LineWidth', lineWidth, 'Tag', fieldName, 'ButtonDownFcn', clickAction);
headDirection = endPoint - startPoint;
headLength = norm(headDirection);
if headLength > 0
	headDirection = headDirection/headLength;
	if nargin < 9, headMaximum = 0.12; end
	headSize = min(headMaximum, 0.3*headLength);
	sideDirection = [-headDirection(2) headDirection(1)];
	headPoints = [endPoint; endPoint - headSize*headDirection + 0.4*headSize*sideDirection; ...
		endPoint - headSize*headDirection - 0.4*headSize*sideDirection; endPoint];
	fill(axesHandle, headPoints(:,1), headPoints(:,2), lineColor, 'EdgeColor', lineColor, 'Tag', fieldName, 'ButtonDownFcn', clickAction);
end
labelPoint = (startPoint + endPoint)/2 + labelOffset;
text(axesHandle, labelPoint(1), labelPoint(2), labelText, 'Color', lineColor, 'FontWeight', fontWeight, ...
	'HorizontalAlignment', 'center', 'Tag', fieldName, 'ButtonDownFcn', clickAction, 'FontSize', 9);
set(lineHandle, 'PickableParts', 'all');
end % Ends fcn_INTERNAL_dimension

%% fcn_INTERNAL_drawVehicle
function fcn_INTERNAL_drawVehicle(axesHandle, values, template)
% Step 1: a card with the vehicle's name
axis(axesHandle, 'off');
nameText = sprintf('%s %s %s %s', fcn_INTERNAL_valueText(values, template, 'Year'), fcn_INTERNAL_valueText(values, template, 'Make'), ...
	fcn_INTERNAL_valueText(values, template, 'Model'), fcn_INTERNAL_valueText(values, template, 'Trim'));
text(axesHandle, 0.5, 0.6, nameText, 'HorizontalAlignment', 'center', 'FontSize', 20, 'FontWeight', 'bold');
text(axesHandle, 0.5, 0.4, 'The next steps hold its numbers, one group at a time.', 'HorizontalAlignment', 'center', 'FontSize', 11);
xlim(axesHandle, [0 1]); ylim(axesHandle, [0 1]);
end % Ends fcn_INTERNAL_drawVehicle

%% fcn_INTERNAL_drawAxleLoads
function fcn_INTERNAL_drawAxleLoads(windowFigure, axesHandle, values, selectedField)
% Step 2: the mass on each axle, from the axle masses and from the CG
mass = fcn_INTERNAL_number(values, 'Mass', 0);
frontAxleMass = fcn_INTERNAL_number(values, 'MassCurbFrontAxle', 0);
rearAxleMass = fcn_INTERNAL_number(values, 'MassCurbRearAxle', 0);
wheelbase = fcn_INTERNAL_number(values, 'DistancesWheelbase', 1);
cgFromRear = fcn_INTERNAL_number(values, 'DistancesCGFromRearAxle', wheelbase/2);
massFields = {'MassCurbRearAxle', 'MassCurbFrontAxle'};
massValues = [rearAxleMass frontAxleMass];
for ith_axle = 1:2
	[barColor, ~, fontWeight] = fcn_INTERNAL_style(massFields{ith_axle}, selectedField);
	clickAction = @(~, ~) fcn_INTERNAL_selectField(windowFigure, massFields{ith_axle});
	bar(axesHandle, ith_axle, massValues(ith_axle), 0.5, 'FaceColor', barColor, 'Tag', massFields{ith_axle}, 'ButtonDownFcn', clickAction);
	text(axesHandle, ith_axle, massValues(ith_axle), sprintf('%.0f kg', massValues(ith_axle)), 'VerticalAlignment', 'bottom', ...
		'HorizontalAlignment', 'center', 'FontWeight', fontWeight, 'Tag', massFields{ith_axle}, 'ButtonDownFcn', clickAction);
end
% From the CG: the mass times the share each axle carries
cgShares = [1 - cgFromRear/wheelbase, cgFromRear/wheelbase];
[cgColor, cgWidth] = fcn_INTERNAL_style('Mass', selectedField);
plot(axesHandle, [0.7 1.3; 1.7 2.3]', mass*[cgShares; cgShares], '-', 'Color', cgColor, 'LineWidth', cgWidth, ...
	'Tag', 'Mass', 'ButtonDownFcn', @(~, ~) fcn_INTERNAL_selectField(windowFigure, 'Mass'));
xticks(axesHandle, [1 2]);
xticklabels(axesHandle, {'rear axle', 'front axle'});
ylabel(axesHandle, 'mass on the axle [kg]');
title(axesHandle, sprintf('Bars: axle masses. Colored lines: mass x the share the CG position gives (front %.1f%%)', 100*cgShares(2)), 'FontSize', 10);
xlim(axesHandle, [0.4 2.6]);
ylim(axesHandle, [0 1.25*max([massValues mass*cgShares 1])]);
grid(axesHandle, 'on');
end % Ends fcn_INTERNAL_drawAxleLoads

%% fcn_INTERNAL_drawSideAndTop
function fcn_INTERNAL_drawSideAndTop(windowFigure, axesHandle, values, selectedField)
% Step 3: the car from the side (above) and from above (below), to scale,
% every dimension an arrow pointing forward, up or left (the positive
% directions, README C1); the rear axle at x = 0
wheelbase = fcn_INTERNAL_number(values, 'DistancesWheelbase', 2.7);
frontOverhang = fcn_INTERNAL_number(values, 'DistancesFrontOverhang', 0.9);
rearOverhang = fcn_INTERNAL_number(values, 'DistancesRearOverhang', 0.9);
vehicleLength = fcn_INTERNAL_number(values, 'DistancesLength', wheelbase + frontOverhang + rearOverhang);
vehicleHeight = fcn_INTERNAL_number(values, 'DistancesHeight', 1.5);
clearance = fcn_INTERNAL_number(values, 'DistancesGroundClearance', 0.15);
cgFromRear = fcn_INTERNAL_number(values, 'DistancesCGFromRearAxle', wheelbase/2);
cgHeight = fcn_INTERNAL_number(values, 'DistancesCGAboveGround', 0.5);
frontTrack = fcn_INTERNAL_number(values, 'DistancesFrontTrack', 1.5);
rearTrack = fcn_INTERNAL_number(values, 'DistancesRearTrack', 1.5);
vehicleWidth = fcn_INTERNAL_number(values, 'DistancesWidth', 1.75);
mirrorWidth = fcn_INTERNAL_number(values, 'DistancesWidthWithMirrors', vehicleWidth);
[tireRadius, tireWidth] = fcn_INTERNAL_tireSize(values);
greyColor = [0.6 0.6 0.6];
% Side view: ground at y = 0
plot(axesHandle, [-rearOverhang-0.5, wheelbase+frontOverhang+0.5], [0 0], 'k-', 'LineWidth', 1);
rectangle(axesHandle, 'Position', [-rearOverhang, clearance, rearOverhang + wheelbase + frontOverhang, vehicleHeight - clearance], ...
	'Curvature', [0.15 0.35], 'EdgeColor', greyColor, 'LineWidth', 1);
for axlePosition = [0 wheelbase]
	rectangle(axesHandle, 'Position', [axlePosition - tireRadius, 0, 2*tireRadius, 2*tireRadius], 'Curvature', [1 1], ...
		'FaceColor', [0.2 0.2 0.2], 'EdgeColor', 'none');
end
plot(axesHandle, cgFromRear, cgHeight, 'o', 'MarkerSize', 10, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
text(axesHandle, cgFromRear + 0.08, cgHeight + 0.08, 'CG', 'FontWeight', 'bold');
fcn_INTERNAL_dimension(windowFigure, axesHandle, [0 -0.25], [wheelbase -0.25], sprintf('wheelbase %.3f m', wheelbase), 'DistancesWheelbase', selectedField, [0 -0.14]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [0 cgHeight], [cgFromRear cgHeight], sprintf('CG from rear axle %.3f m', cgFromRear), 'DistancesCGFromRearAxle', selectedField, [0 0.12]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [cgFromRear-0.25 0], [cgFromRear-0.25 cgHeight], sprintf('CG height %.3f m', cgHeight), 'DistancesCGAboveGround', selectedField, [-0.45 0]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [-rearOverhang vehicleHeight+0.25], [wheelbase+frontOverhang vehicleHeight+0.25], sprintf('length %.3f m', vehicleLength), 'DistancesLength', selectedField, [0 -0.12]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [wheelbase -0.55], [wheelbase+frontOverhang -0.55], sprintf('front overhang %.3f m', frontOverhang), 'DistancesFrontOverhang', selectedField, [0 -0.14]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [-rearOverhang -0.55], [0 -0.55], sprintf('rear overhang %.3f m', rearOverhang), 'DistancesRearOverhang', selectedField, [0 -0.14]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [wheelbase+frontOverhang+0.25 0], [wheelbase+frontOverhang+0.25 vehicleHeight], sprintf('height %.3f m', vehicleHeight), 'DistancesHeight', selectedField, [0.4 0]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [-rearOverhang/2 0], [-rearOverhang/2 clearance], sprintf('clearance %.3f m', clearance), 'DistancesGroundClearance', selectedField, [-0.1 0.2]);
% Top view, below the side view: its center line at y = topCenter; left
% (+y) is up in the drawing
topCenter = -1.4 - mirrorWidth/2;
rectangle(axesHandle, 'Position', [-rearOverhang, topCenter - vehicleWidth/2, rearOverhang + wheelbase + frontOverhang, vehicleWidth], ...
	'Curvature', [0.2 0.3], 'EdgeColor', greyColor, 'LineWidth', 1);
for wheel = [0 rearTrack; wheelbase frontTrack]'
	for side = [-1 1]
		rectangle(axesHandle, 'Position', [wheel(1) - tireRadius, topCenter + side*wheel(2)/2 - tireWidth/2, 2*tireRadius, tireWidth], ...
			'FaceColor', [0.2 0.2 0.2], 'EdgeColor', 'none');
	end
end
plot(axesHandle, [0.25*wheelbase wheelbase+frontOverhang+0.3], topCenter + [mirrorWidth mirrorWidth]/2, '-', 'Color', 0.5*greyColor + 0.5);
plot(axesHandle, [0.25*wheelbase wheelbase+frontOverhang+0.3], topCenter - [mirrorWidth mirrorWidth]/2, '-', 'Color', 0.5*greyColor + 0.5);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [-0.3 topCenter-rearTrack/2], [-0.3 topCenter+rearTrack/2], sprintf('rear track %.3f m', rearTrack), 'DistancesRearTrack', selectedField, [-0.55 0]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [wheelbase+0.3 topCenter-frontTrack/2], [wheelbase+0.3 topCenter+frontTrack/2], sprintf('front track %.3f m', frontTrack), 'DistancesFrontTrack', selectedField, [0.55 0]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [wheelbase/2-0.3 topCenter-vehicleWidth/2], [wheelbase/2-0.3 topCenter+vehicleWidth/2], sprintf('width %.3f m', vehicleWidth), 'DistancesWidth', selectedField, [-0.45 0]);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [wheelbase+frontOverhang+0.3 topCenter-mirrorWidth/2], [wheelbase+frontOverhang+0.3 topCenter+mirrorWidth/2], sprintf('with mirrors %.3f m', mirrorWidth), 'DistancesWidthWithMirrors', selectedField, [0.62 0]);
axis(axesHandle, 'equal');
axis(axesHandle, 'off');
title(axesHandle, 'From the side (above) and from above (below), to scale; click a dimension to edit it', 'FontSize', 10);
end % Ends fcn_INTERNAL_drawSideAndTop

%% fcn_INTERNAL_drawInertia
function fcn_INTERNAL_drawInertia(windowFigure, axesHandle, values, selectedField)
% Step 4: roll, pitch and yaw inertias: curb, the one used, gross
axisNames = {'Ixx', 'Iyy', 'Izz'};
kindSuffixes = {'Curb', '', 'Gross'};
kindColors = [0.55 0.7 0.85; 0.15 0.35 0.65; 0.55 0.55 0.55];
for ith_axis = 1:3
	for ith_kind = 1:3
		fieldName = [axisNames{ith_axis} kindSuffixes{ith_kind}];
		[selectedColor, ~, fontWeight] = fcn_INTERNAL_style(fieldName, selectedField);
		barColor = kindColors(ith_kind,:);
		if strcmp(fieldName, selectedField), barColor = selectedColor; end
		thisValue = fcn_INTERNAL_number(values, fieldName, 0);
		xPosition = ith_axis + (ith_kind - 2)*0.25;
		clickAction = @(~, ~) fcn_INTERNAL_selectField(windowFigure, fieldName);
		bar(axesHandle, xPosition, thisValue, 0.22, 'FaceColor', barColor, 'Tag', fieldName, 'ButtonDownFcn', clickAction);
		text(axesHandle, xPosition, thisValue, sprintf('%.0f', thisValue), 'VerticalAlignment', 'bottom', ...
			'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', fontWeight, 'Tag', fieldName, 'ButtonDownFcn', clickAction);
	end
end
xticks(axesHandle, 1:3);
xticklabels(axesHandle, {'roll (Ixx)', 'pitch (Iyy)', 'yaw (Izz)'});
ylabel(axesHandle, 'moment of inertia [kg-m^2]');
title(axesHandle, 'Each group: curb (light), used (dark), gross (grey)', 'FontSize', 10);
xlim(axesHandle, [0.5 3.5]);
grid(axesHandle, 'on');
end % Ends fcn_INTERNAL_drawInertia

%% fcn_INTERNAL_drawTire
function fcn_INTERNAL_drawTire(windowFigure, axesHandle, values, selectedField)
% Step 5: the front tire from the front (left: section, kingpin
% inclination, scrub radius) and from the side (right: caster, mechanical
% and pneumatic trail), to scale; units in m
[tireRadius, tireWidth, rimRadius] = fcn_INTERNAL_tireSize(values);
kingpinAngle = fcn_INTERNAL_number(values, 'SteeringAxisInclination', 0.21);
casterAngle = fcn_INTERNAL_number(values, 'SteeringCasterAngle', 0.05);
scrubRadius = fcn_INTERNAL_number(values, 'SteeringScrubRadius', 0.01);
mechanicalTrail = fcn_INTERNAL_number(values, 'SteeringMechanicalTrail', tireRadius*tan(casterAngle));
pneumaticTrail = fcn_INTERNAL_number(values, 'TireFrontPneumaticTrail', 0.03);
plot(axesHandle, [-0.45 0.45], [0 0], 'k-');
plot(axesHandle, [0.45 1.35], [0 0], 'k-');
% Front view at x = 0: the tire section and rim, the steering axis
% through the ground at the scrub radius (outboard is +x here)
rectangle(axesHandle, 'Position', [-tireWidth/2, 0, tireWidth, 2*tireRadius], 'Curvature', [0.4 0.2], 'FaceColor', [0.25 0.25 0.25], 'EdgeColor', 'none');
rectangle(axesHandle, 'Position', [-tireWidth/2, tireRadius - rimRadius, tireWidth, 2*rimRadius], 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none');
axisTop = [scrubRadius - 2.4*tireRadius*tan(kingpinAngle), 2.4*tireRadius];
[axisColor, axisWidth] = fcn_INTERNAL_style('SteeringAxisInclination', selectedField);
plot(axesHandle, [scrubRadius axisTop(1)], [0 axisTop(2)], '-', 'Color', axisColor, 'LineWidth', axisWidth, 'Tag', 'SteeringAxisInclination', ...
	'ButtonDownFcn', @(~, ~) fcn_INTERNAL_selectField(windowFigure, 'SteeringAxisInclination'));
text(axesHandle, axisTop(1), axisTop(2) + 0.04, sprintf('kingpin inclination angle %.3f rad (%.1f deg)', kingpinAngle, kingpinAngle*180/pi), 'Color', axisColor, ...
	'HorizontalAlignment', 'center', 'FontSize', 9, 'Tag', 'SteeringAxisInclination', 'ButtonDownFcn', @(~, ~) fcn_INTERNAL_selectField(windowFigure, 'SteeringAxisInclination'));
fcn_INTERNAL_dimension(windowFigure, axesHandle, [0 -0.05], [scrubRadius -0.05], sprintf('scrub %.3f m', scrubRadius), 'SteeringScrubRadius', selectedField, [0.02 -0.05], 0.004);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [-tireWidth/2-0.06 0], [-tireWidth/2-0.06 2*tireRadius], ...
	sprintf('%s', char(values.TireSidewallMarkings)), 'TireSidewallMarkings', selectedField, [-0.12 0], 0.03);
text(axesHandle, 0, -0.2, 'from the front', 'HorizontalAlignment', 'center', 'FontSize', 9);
% Side view at x = 0.9 (forward is +x): the steering axis tilted back by
% the caster, meeting the ground ahead of the contact point by the
% mechanical trail; the tire force acts behind it by the pneumatic trail
sideCenter = 0.9;
rectangle(axesHandle, 'Position', [sideCenter - tireRadius, 0, 2*tireRadius, 2*tireRadius], 'Curvature', [1 1], 'FaceColor', [0.25 0.25 0.25], 'EdgeColor', 'none');
rectangle(axesHandle, 'Position', [sideCenter - rimRadius, tireRadius - rimRadius, 2*rimRadius, 2*rimRadius], 'Curvature', [1 1], 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none');
[casterColor, casterWidth] = fcn_INTERNAL_style('SteeringCasterAngle', selectedField);
groundPoint = sideCenter + mechanicalTrail;
plot(axesHandle, [groundPoint groundPoint - 2.4*tireRadius*tan(casterAngle)], [0 2.4*tireRadius], '-', 'Color', casterColor, 'LineWidth', casterWidth, ...
	'Tag', 'SteeringCasterAngle', 'ButtonDownFcn', @(~, ~) fcn_INTERNAL_selectField(windowFigure, 'SteeringCasterAngle'));
text(axesHandle, groundPoint - 2.4*tireRadius*tan(casterAngle), 2.4*tireRadius + 0.04, sprintf('caster angle %.3f rad (%.1f deg)', casterAngle, casterAngle*180/pi), ...
	'Color', casterColor, 'HorizontalAlignment', 'center', 'FontSize', 9, 'Tag', 'SteeringCasterAngle', ...
	'ButtonDownFcn', @(~, ~) fcn_INTERNAL_selectField(windowFigure, 'SteeringCasterAngle'));
fcn_INTERNAL_dimension(windowFigure, axesHandle, [sideCenter -0.05], [groundPoint -0.05], sprintf('mechanical trail %.4f m', mechanicalTrail), 'SteeringMechanicalTrail', selectedField, [0.1 -0.05], 0.006);
fcn_INTERNAL_dimension(windowFigure, axesHandle, [sideCenter -0.17], [sideCenter - pneumaticTrail -0.17], sprintf('pneumatic trail %.3f m', pneumaticTrail), 'TireFrontPneumaticTrail', selectedField, [-0.1 -0.05], 0.01);
text(axesHandle, sideCenter, -0.32, 'from the side (forward is right)', 'HorizontalAlignment', 'center', 'FontSize', 9);
frontCoefficient = fcn_INTERNAL_number(values, 'TireFrontCorneringCoefficient', NaN);
rearCoefficient = fcn_INTERNAL_number(values, 'TireRearCorneringCoefficient', NaN);
title(axesHandle, sprintf('Front tire and steering axis, to scale. Cornering coefficients: front %.3g, rear %.3g per rad', ...
	frontCoefficient, rearCoefficient), 'FontSize', 10);
axis(axesHandle, 'equal');
axis(axesHandle, 'off');
end % Ends fcn_INTERNAL_drawTire

%% fcn_INTERNAL_drawEngine
function fcn_INTERNAL_drawEngine(windowFigure, axesHandle, values, selectedField)
% Step 6: peak power and the torque at that speed, against engine speed,
% with the constant-power curve through the peak (torque = 5252 hp / rpm)
horsepower = fcn_INTERNAL_number(values, 'EnginePeakHorsepower', NaN);
engineSpeed = fcn_INTERNAL_number(values, 'EngineSpeedAtPeakHorsepower', NaN);
engineTorque = fcn_INTERNAL_number(values, 'EngineTorqueAtPeakHorsepower', NaN);
speedRange = linspace(0.3*engineSpeed, 1.3*engineSpeed, 100);
plot(axesHandle, speedRange, 5252*horsepower./speedRange, '-', 'Color', [0.5 0.5 0.5], 'DisplayName', 'torque that would give the peak power');
[powerColor, ~, powerWeight] = fcn_INTERNAL_style('EnginePeakHorsepower', selectedField);
[torqueColor, ~, torqueWeight] = fcn_INTERNAL_style('EngineTorqueAtPeakHorsepower', selectedField);
[speedColor, speedWidth] = fcn_INTERNAL_style('EngineSpeedAtPeakHorsepower', selectedField);
xline(axesHandle, engineSpeed, '-', 'Color', speedColor, 'LineWidth', speedWidth, 'Tag', 'EngineSpeedAtPeakHorsepower', ...
	'ButtonDownFcn', @(~, ~) fcn_INTERNAL_selectField(windowFigure, 'EngineSpeedAtPeakHorsepower'), 'HandleVisibility', 'off');
plot(axesHandle, engineSpeed, horsepower, 's', 'MarkerSize', 11, 'MarkerFaceColor', powerColor, 'MarkerEdgeColor', 'k', ...
	'Tag', 'EnginePeakHorsepower', 'ButtonDownFcn', @(~, ~) fcn_INTERNAL_selectField(windowFigure, 'EnginePeakHorsepower'), 'DisplayName', 'peak power [hp]');
plot(axesHandle, engineSpeed, engineTorque, 'o', 'MarkerSize', 11, 'MarkerFaceColor', torqueColor, 'MarkerEdgeColor', 'k', ...
	'Tag', 'EngineTorqueAtPeakHorsepower', 'ButtonDownFcn', @(~, ~) fcn_INTERNAL_selectField(windowFigure, 'EngineTorqueAtPeakHorsepower'), 'DisplayName', 'torque at peak power [ft-lb]');
text(axesHandle, engineSpeed, horsepower, sprintf('  %.0f hp', horsepower), 'FontWeight', powerWeight, 'Color', powerColor);
text(axesHandle, engineSpeed, engineTorque, sprintf('  %.0f ft-lb', engineTorque), 'FontWeight', torqueWeight, 'Color', torqueColor);
ylim(axesHandle, [0 1.3*max([horsepower engineTorque 1])]);
xlabel(axesHandle, 'engine speed [rpm]');
ylabel(axesHandle, 'hp, or ft-lb');
legend(axesHandle, 'Location', 'southwest');
title(axesHandle, sprintf('Torque x speed / 5252 = %.0f hp at peak power', engineTorque*engineSpeed/5252), 'FontSize', 10);
grid(axesHandle, 'on');
end % Ends fcn_INTERNAL_drawEngine
