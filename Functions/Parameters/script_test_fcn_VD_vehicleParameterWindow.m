% script_test_fcn_VD_vehicleParameterWindow.m
% tests fcn_VD_vehicleParameterWindow: demo 9's stepped window to view and
% edit a vehicle's parameters (W127, D185)

% REVISION HISTORY:
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_vehicleParameterWindow
%   % * First write (W127)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_vehicleParameterWindow
%   % * TEST 20003: the fixed Prius file gives no B005 warning; axle masses
%   %   set to the old values do (D212)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_vehicleParameterWindow
%   % * TEST 20001: no step draws a dotted or dashed line (L037, W147)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_vehicleParameterWindow
%   % * Section titles and header as in the IVSG template; same code (W189)
%   % * TEST 20006: a closed window leaves its values behind only for a caller
%   %   that waits for them (W205)

% TO-DO:
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: open the window on a copy of the Prius file, at the lengths step
figNum = 10001;
titleString = sprintf('DEMO case: the window on a copy of the Prius file, lengths step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% For automatic testing only: a copy, so the file in Data is never changed
demoVehicleFile = fullfile(tempdir, 'vehicleParameters_windowTestCopy.mat');
copyfile(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), demoVehicleFile, 'f');

% Inputs: the vehicle file (Save writes back to it); the step to open on
% (3, Lengths and CG). For automatic testing only: hidden, and no waiting.
[vehicleParameters, windowFigure] = fcn_VD_vehicleParameterWindow(demoVehicleFile, Step=3, Visible=false, Wait=false);

% Check variable types and sizes
assert(isstruct(vehicleParameters));
assert(isa(windowFigure, 'matlab.ui.Figure'));
windowState = getappdata(windowFigure, 'windowState');
assert(windowState.StepIndex == 3);
assert(strcmp(windowState.SelectedField, 'DistancesWheelbase'));   % the step's first field
assert(size(windowState.Handles.Table.Data, 1) == 13);              % the 13 length fields
% The drawing holds the wheelbase dimension, clickable
assert(~isempty(findobj(windowState.Handles.Axes, 'Tag', 'DistancesWheelbase')));
delete(windowFigure);


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: every step opens, with its own fields and drawing; Back and Next stop at the ends
figNum = 20001;
titleString = sprintf('TEST case: every step opens');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
[~, windowFigure] = fcn_VD_vehicleParameterWindow(vehicleParameters, Visible=false, Wait=false);
windowActions = getappdata(windowFigure, 'windowActions');
for stepNumber = 1:7
	windowActions.goToStep(stepNumber);
	windowState = getappdata(windowFigure, 'windowState');
	assert(windowState.StepIndex == stepNumber);
	assert(startsWith(windowState.Handles.StepList.Value, char(9654)));   % the current step is marked by a triangle
	assert(~isempty(windowState.Handles.Table.Data));
	% No dotted or dashed lines (L037); grid lines are not looked at
	assert(~any(ismember(get(findall(windowFigure, '-property', 'LineStyle'), {'LineStyle'}), {'--', ':', '-.'})));
end
windowActions.goToStep(99);
assert(getappdata(windowFigure, 'windowState').StepIndex == 7);   % past the end: the last step
windowActions.goToStep(0);
assert(getappdata(windowFigure, 'windowState').StepIndex == 1);
delete(windowFigure);

%% TEST case: a value is taken in range, refused out of range or as text
figNum = 20002;
titleString = sprintf('TEST case: edits taken and refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, windowFigure] = fcn_VD_vehicleParameterWindow(vehicleParameters, Step=3, Visible=false, Wait=false);
windowActions = getappdata(windowFigure, 'windowActions');
windowActions.setValue('DistancesWheelbase', '2.75');
assert(windowActions.current().DistancesWheelbase == 2.75);
assert(startsWith(getappdata(windowFigure, 'windowState').Message, char(10003)));
windowActions.setValue('DistancesWheelbase', '-3');        % out of range: refused
assert(windowActions.current().DistancesWheelbase == 2.75);
assert(startsWith(getappdata(windowFigure, 'windowState').Message, char(9888)));
windowActions.setValue('DistancesWheelbase', 'long');      % not a number: refused
assert(windowActions.current().DistancesWheelbase == 2.75);
windowActions.setValue('Make', 'Honda');                    % a text field takes text
assert(strcmp(windowActions.current().Make, 'Honda'));
% The table shows the value kept
windowActions.goToStep(3);
tableData = getappdata(windowFigure, 'windowState').Handles.Table.Data;
assert(strcmp(tableData{strcmp(tableData(:,1), 'DistancesWheelbase'), 2}, sprintf('%.2f', 2.75)) || ...
	str2double(tableData{strcmp(tableData(:,1), 'DistancesWheelbase'), 2}) == 2.75);

%% TEST case: Restore file values, the list of changes, the warnings
figNum = 20003;
titleString = sprintf('TEST case: restore, changes, warnings');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

windowActions.goToStep(7);
changeRows = getappdata(windowFigure, 'windowState').Handles.Table.Data;
assert(any(strcmp(changeRows(:,1), 'DistancesWheelbase')) && any(strcmp(changeRows(:,1), 'Make')));
windowActions.goToStep(3);
windowActions.restoreStep();
assert(windowActions.current().DistancesWheelbase == vehicleParameters.DistancesWheelbase);
assert(strcmp(windowActions.current().Make, 'Honda'));      % another step's change stays
% The Prius file's CG and axle masses agree since B005's fix (D212): no
% warning; axle masses that disagree with the CG (the file's old 765.9 kg
% front) give one
warningLines = windowActions.messages();
assert(~any(contains(warningLines, 'B005')));
windowActions.setValue('MassCurbFrontAxle', '765.9');
windowActions.setValue('MassCurbRearAxle', '614.1');
warningLines = windowActions.messages();
assert(any(contains(warningLines, 'B005')));
assert(any(startsWith(strtrim(warningLines), char(9888))));
windowActions.setValue('MassCurbFrontAxle', sprintf('%.1f', vehicleParameters.MassCurbFrontAxle));
windowActions.setValue('MassCurbRearAxle', sprintf('%.1f', vehicleParameters.MassCurbRearAxle));
% Masses that do not fit together: gross below curb, the mass used outside
% curb to gross (Sean's T007 try: curb 101 kg, gross 200 kg, mass 1380 kg)
assert(~any(contains(warningLines, 'gross mass')) && ~any(contains(warningLines, 'outside curb to gross')));
windowActions.setValue('MassCurb', '101');
windowActions.setValue('MassGross', '200');
warningLines = windowActions.messages();
assert(~any(contains(warningLines, 'is less than the curb mass')));   % 200 > 101: fine
assert(any(contains(warningLines, 'outside curb to gross')));         % 1380 is not in 101 to 200
windowActions.setValue('MassCurb', '150');   % in range, and above the gross mass
windowActions.setValue('MassGross', '120');
warningLines = windowActions.messages();
assert(any(contains(warningLines, 'is less than the curb mass')));
delete(windowFigure);

%% TEST case: a click on a dimension selects its row; selecting a field of another step goes there
figNum = 20004;
titleString = sprintf('TEST case: dimension clicks and field selection');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, windowFigure] = fcn_VD_vehicleParameterWindow(vehicleParameters, Step=3, Visible=false, Wait=false);
windowState = getappdata(windowFigure, 'windowState');
trackLine = findobj(windowState.Handles.Axes, 'Type', 'line', 'Tag', 'DistancesFrontTrack');
trackLine(1).ButtonDownFcn(trackLine(1), []);               % as a click does
windowState = getappdata(windowFigure, 'windowState');
assert(strcmp(windowState.SelectedField, 'DistancesFrontTrack'));
assert(isequal(windowState.Handles.Table.Selection, find(strcmp(windowState.Handles.Table.Data(:,1), 'DistancesFrontTrack'))));
% The selected dimension is drawn thick and orange
trackLine = findobj(windowState.Handles.Axes, 'Type', 'line', 'Tag', 'DistancesFrontTrack');
assert(trackLine(1).LineWidth == 3);
windowActions = getappdata(windowFigure, 'windowActions');
windowActions.selectField('SteeringCasterAngle');
assert(getappdata(windowFigure, 'windowState').StepIndex == 5);
delete(windowFigure);

%% TEST case: Save writes the file, with the tires rebuilt from the new values
figNum = 20005;
titleString = sprintf('TEST case: save');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

saveFile = fullfile(tempdir, 'vehicleParameters_windowTestSave.mat');
[~, windowFigure] = fcn_VD_vehicleParameterWindow(vehicleParameters, Step=5, Visible=false, Wait=false);
windowActions = getappdata(windowFigure, 'windowActions');
windowActions.setValue('TireFrontCorneringCoefficient', '9');
windowActions.save(saveFile);
loaded = load(saveFile, 'vehicleParameters');
assert(loaded.vehicleParameters.TireFrontCorneringCoefficient == 9);
assert(loaded.vehicleParameters.TireFront.CorneringCoefficient == 9);   % the tire follows
assert(isequal(rmfield(loaded.vehicleParameters, {'TireFrontCorneringCoefficient','TireFront','TireRear'}), ...
	rmfield(vehicleParameters, {'TireFrontCorneringCoefficient','TireFront','TireRear'})));   % nothing else changed
delete(windowFigure);
delete(saveFile);

%% TEST case: closing leaves the values behind only for a caller that waits
figNum = 20006;
titleString = sprintf('TEST case: closing with and without a waiting caller');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

valuesName = 'fcn_VD_vehicleParameterWindow_lastValues';   % where a waiting caller finds them, on groot
if isappdata(groot, valuesName)
	rmappdata(groot, valuesName);
end
for flagCallerWaits = [false true]
	[~, windowFigure] = fcn_VD_vehicleParameterWindow(vehicleParameters, Visible=false, Wait=false);
	windowState = getappdata(windowFigure, 'windowState');
	assert(~windowState.IsCallerWaiting);
	windowState.IsCallerWaiting = flagCallerWaits;          % a hidden window has no waiting caller, so the test says so
	setappdata(windowFigure, 'windowState', windowState);
	windowState.Handles.Close.ButtonPushedFcn([], []);      % as a press of Close does
	assert(~isvalid(windowFigure));
	assert(isappdata(groot, valuesName) == flagCallerWaits);
end
assert(isequal(getappdata(groot, valuesName), vehicleParameters));
rmappdata(groot, valuesName);


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic fast mode - FigNum=-1 skips the checks, same window
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode\n',figNum);
[~, windowFigure] = fcn_VD_vehicleParameterWindow(vehicleParameters, Visible=false, Wait=false, FigNum=-1);
assert(getappdata(windowFigure, 'windowState').StepIndex == 1);
delete(windowFigure);


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG

%% Fail conditions
if 1==0
	%% Not a structure or a file
	fcn_VD_vehicleParameterWindow(5);
	%% A step past the last
	fcn_VD_vehicleParameterWindow(vehicleParameters, Step=8);
	%% A file that does not exist
	fcn_VD_vehicleParameterWindow('noSuchFile.mat');
end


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
