function vehicleParameters = fcn_VD_getStudentVehicle(varargin)
%% fcn_VD_getStudentVehicle
% Opens up a submenu system to query student to enter vehicle parameters.
%
% FORMAT:
%
%      vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile),  (figNum))
%
% INPUTS:
%
%      (none)
%
%      (OPTIONAL INPUTS)
%
%      vehicleParametersFile: the filename (including path) as a string,
%      where the vehicle parameters save file is located. If the path is
%      given and the file is not found, the user is queried to load. If
%      figNum is set a value of -1, the file is loaded. If the variable
%      exists, the user is NOT queried for further information. Default
%      file is: fullfile(pwd,'Data','vehicleParameters.mat')

%      figNum: a figure number to plot results. If set to -1, skips any
%      input checking or debugging, no figures will be generated, and sets
%      up code to maximize speed. 
%
% OUTPUTS:
%
%      vehicleParameters: a structure containing the vehicle parameters
%      entered by the student.
%
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_VD_tireDefaultParameters
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_getStudentVehicle
%     for a full test suite.
%
% This function was written on 2026_10_30 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_10_30 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_getStudentVehicle
%   % * First write of the function
%   % * Used fcn_VDCore_getStudent+ID as starter
%
% 2026_11_04b by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_getStudentVehicle
%   % * Added cornering coefficient values
%   % * Added 0-60 times
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStudentVehicle
%   % * Debug flags renamed MATLABFLAG_DEBUGTOOLS_... -> MATLABFLAG_VD_...
%   %   (copy-paste leftover; W062)
%
% (new release)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStudentVehicle
%   % * BUG fix (B004): the front overhang is measured from the front
%   %   axle, not the rear axle, in DistancesFrontOverhang_Text
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStudentVehicle
%   % * New fields, needed by the tire work (W078): the front and rear
%   %   pneumatic trails, and the front kingpin axis (inclination, caster,
%   %   scrub radius, mechanical trail); angles in rad (D187)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStudentVehicle
%   % * TireFront and TireRear: structures for fcn_VD_tireModel (Q024 A,
%   %   D205), not asked; filled by fcn_VD_tireDefaultParameters when the
%   %   vehicle is saved, and for an older file that lacks them. The
%   %   question loop skips structures

% TO-DO:
% 
% 2026_10_19 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 2; % The largest Number of argument inputs to the function
flag_max_speed = 0;
if (nargin==MAX_NARGIN && isequal(varargin{end},-1))
    flag_do_debug = 0; %     % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; %     % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
    MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
else
    debug_figNum = []; %#ok<NASGU>
end
%% check input arguments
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

if 0 == flag_max_speed
    if flag_check_inputs == 1
        % Are there the right number of inputs?
        narginchk(MAX_NARGIN-2,MAX_NARGIN);

    end
end

% Does user want to specify the rangeToPickFrom input?
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters.mat'); % Default
if 1 <= nargin
	temp = varargin{1};
	if ~isempty(temp)
		vehicleParametersFile = temp;
		if 0 == flag_max_speed
			if flag_check_inputs == 1
				% Check the vehicleParametersFile input, make sure it is characters
				fcn_DebugTools_checkInputsToFunctions(vehicleParametersFile,'_of_char_strings');
			end
		end
	end
end

% % Does user want to specify the numToPick input?
% numToPick = length(fromStructure); % Default is to select them all
% if 4 <= nargin
%     temp = varargin{2};
%     if ~isempty(temp)
%         numToPick = temp;
%     end
% end
% 
% % Does user want to specify the flagRandomizeSelections input?
% flagRandomizeSelections = false; % Default is to not randomize
% if 4 <= nargin
%     temp = varargin{1};
%     if ~isempty(temp)
%         flagRandomizeSelections = temp;
%     end
% end

% Check to see if user specifies figNum?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && (MAX_NARGIN == nargin) 
    temp = varargin{end};
    if ~isempty(temp)
        figNum = temp; %#ok<NASGU>
        flag_do_plots = 1;
    end
end


%% Main code starts here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


if exist(vehicleParametersFile,'file')==2
	load(vehicleParametersFile,'vehicleParameters');
	oldParameters = vehicleParameters;
else
	fprintf(1,'Load file not found: \n\t%s\n',vehicleParametersFile);
	oldParameters = struct;
end

if 1 == flag_max_speed
	vehicleParameters = oldParameters;
else
	% Load the template
	vehicleParametersTemplate = fcn_INTERNAL_fillTemplate;

	% Initialize variable
	vehicleParameters = vehicleParametersTemplate;

	% Start to prep the menu
	thisName = 'Week00_vehicleParameters';

	% Fill in test data
	numQuestions = 0; % Initialize the number of questions
	selections = struct(); % Create an empty structure array for selections
	selections(1).AssignmentString = thisName;

	% Copy from oldParameters into vehicleParameters. This is done this way
	% so that the ordering of the parameters, regardless of how they are
	% entered into oldParameters, will always follow the template's order.
	fieldsToFill = fieldnames(vehicleParametersTemplate);
	for ith_field = 1:length(fieldsToFill)
		thisField = fieldsToFill{ith_field};

		if isfield(oldParameters,thisField)
			vehicleParameters.(thisField) = oldParameters.(thisField);
		end
	end

	% Set up menus
	fieldsToFill = fieldnames(vehicleParametersTemplate);
	for ith_field = 1:length(fieldsToFill)
		thisField = fieldsToFill{ith_field};
		% Structures (the tires) are filled, not asked
		if ~contains(thisField,'_') && ~isstruct(vehicleParametersTemplate.(thisField))
			numQuestions = numQuestions+1;
			selections = fcn_INTERNAL_queryField(selections, thisName, thisField, vehicleParameters, numQuestions);
		end
	end

	%%%% Quit
	numQuestions = numQuestions+1;
	selections(numQuestions).MenuChar = 'q';
	selections(numQuestions).Name = 'Quit';
	selections(numQuestions).Text = '(Q)uit this submenu.';
	selections(numQuestions).AnswerDefault = ' ';
	selections(numQuestions).AnswerType = '1column_of_integers';
	selections(numQuestions).AnswerTypeOptions = [1 1];
	selections(numQuestions).AnswerPrintFormat = '%.0f';
	selections(numQuestions).FunctionMore = sprintf('fcn_help_%s(%.0f, answers, selections);',thisName,numQuestions);
	selections(numQuestions).FunctionPreMenu = {[]};
	% selections(numQuestions).FunctionPreMenu = {...
	% 	sprintf('selections = fcn_help_%s(%.0f, answers, selections);',thisName,numQuestions+100)
	% 	};
	selections(numQuestions).FunctionMoreInputs = [];
	selections(numQuestions).FunctionSubmission = 'flag_exitMain = 1; fprintf(1,''Quitting\\n'');';
	selections(numQuestions).FunctionSubmissionOptions = {'.'};
	selections(numQuestions).isAllowableMenuOption = true;

	% Enter menu loop
	fcn_DebugTools_menuManageSelections(selections, (1));


	%%% Grab the seed
	studentIDFile = fullfile(pwd,'Data','answersSoFar_Week00_vehicleParameters.mat');
	if exist(studentIDFile,'file')==2
		variableInfo = whos('-file',studentIDFile);
		variableNames = {variableInfo.name};
		if ~any(strcmp(variableNames,'answers'))
			error('Unable to load student vehicle parameters out of file. Must exit!');
		else
			load(studentIDFile,'answers');
			for ith_answer = 1:(length(selections)-1)
				if ~isempty(answers{ith_answer})
					thisField = selections(ith_answer).Name;
					thisAnswerType = selections(ith_answer).AnswerPrintFormat;
					if contains(thisAnswerType,'d') || contains(thisAnswerType,'f')
						vehicleParameters.(thisField) = str2double(answers{ith_answer});
					else
						vehicleParameters.(thisField) = answers{ith_answer};
					end
				end
			end
		end
	else
		error('Unable to continue because student vehicle parameters not found. Please restart and enter the vehicle parameters!');
	end


	% The tires, from the answers (derived each time, so they follow the
	% cornering coefficients and trails just entered)
	vehicleParameters = fcn_INTERNAL_fillTires(vehicleParameters, true);

	% Process the data
	fprintf(1,'Saving data to file: \n\t%s\n',vehicleParametersFile);
	save(vehicleParametersFile,'vehicleParameters');
end

% An older file without the tires gets them (nothing else changes)
vehicleParameters = fcn_INTERNAL_fillTires(vehicleParameters, false);


%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_plots

    % Nothing to do here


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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

function selections = fcn_INTERNAL_queryField(selections, thisName, thisField,vehicleParameters,numQuestions)

textField = sprintf('%s_Text',thisField);
formatField = sprintf('%s_PrintFormat',thisField);
rangeField = sprintf('%s_AllowableRange',thisField);

defaultAnswer = '-missing-';
if ~isempty(vehicleParameters.(thisField))
	commandToEval = sprintf('sprintf(''%s'',vehicleParameters.%s)',vehicleParameters.(formatField),thisField);
	defaultAnswer = eval(commandToEval);
end

% Standard items
selections(numQuestions).MenuChar = num2str(numQuestions);
selections(numQuestions).Name = thisField;
selections(numQuestions).Text = sprintf(') %s: What is %s?\n',thisField, vehicleParameters.(textField));
selections(numQuestions).AnswerDefault = defaultAnswer;
selections(numQuestions).FunctionMore = sprintf('fcn_help_%s(%.0f, answers, selections);',thisName,numQuestions);
selections(numQuestions).FunctionPreMenu = {[]};
selections(numQuestions).FunctionMoreInputs = {30};
selections(numQuestions).FunctionSubmission = '[answers, numBadOptionInputs, flag_exitMain] = fcn_INTERNAL_enterData(answers, selections, selectedOptionCharacters, numBadOptionInputs)';
selections(numQuestions).FunctionSubmissionOptions = {'.'};
selections(numQuestions).isAllowableMenuOption = true;
selections(numQuestions).AnswerGradingCorrect = nan;
selections(numQuestions).AnswerGradingPoints = 1;
selections(numQuestions).AnswerGradingType = 'not empty';
selections(numQuestions).AnswerGradingOptions = {[]};
selections(numQuestions).AnswerAllowableRange = vehicleParameters.(rangeField);
selections(numQuestions).AnswerPrintFormat = vehicleParameters.(formatField);

if contains(vehicleParameters.(formatField),'d')
	% Integer
	selections(numQuestions).AnswerType = '1column_of_integers';
	selections(numQuestions).AnswerConversionFunction = 'str2double';
	selections(numQuestions).AnswerTypeOptions = [1 1];		
	selections(numQuestions).AnswerConversionFunction = 'str2double';

elseif contains(vehicleParameters.(formatField),'s')
	% String
	selections(numQuestions).AnswerType = '_of_char_strings';
	selections(numQuestions).AnswerConversionFunction = '';
	selections(numQuestions).AnswerTypeOptions = [];
	selections(numQuestions).AnswerConversionFunction = [];

elseif contains(vehicleParameters.(formatField),'f')
	% Float
	selections(numQuestions).AnswerType = '1column_of_numbers';
	selections(numQuestions).AnswerConversionFunction = 'str2double';
	selections(numQuestions).AnswerTypeOptions = [1 1];
	selections(numQuestions).AnswerConversionFunction = 'str2double';

end



end % Ends fcn_INTERNAL_queryField

%% fcn_INTERNAL_fillTires
function vehicleParameters = fcn_INTERNAL_fillTires(vehicleParameters, flagAlways)
% vehicleParameters.TireFront and .TireRear from fcn_VD_tireDefaultParameters
% (Q024 A, D205): always (flagAlways true, after the questions), or only
% when missing or empty (an older file). Nothing is done if the fields the
% defaults need are not filled in yet.
neededFields = {'Mass','DistancesWheelbase','DistancesCGFromRearAxle', ...
	'TireFrontCorneringCoefficient','TireRearCorneringCoefficient'};
if ~isstruct(vehicleParameters) || ~all(isfield(vehicleParameters, neededFields)) ...
		|| any(cellfun(@(name) isempty(vehicleParameters.(name)), neededFields))
	return
end
isMissing = ~isfield(vehicleParameters, 'TireFront') || ~isfield(vehicleParameters, 'TireRear') ...
	|| isempty(fieldnames(vehicleParameters.TireFront)) || isempty(fieldnames(vehicleParameters.TireRear));
if flagAlways || isMissing
	[vehicleParameters.TireFront, vehicleParameters.TireRear] = fcn_VD_tireDefaultParameters(vehicleParameters, FigNum=-1);
end
end % Ends fcn_INTERNAL_fillTires

%% fcn_INTERNAL_fillTemplate
function vehicleParameters = fcn_INTERNAL_fillTemplate
vehicleParameters = struct;

% Fill in descriptors
vehicleParameters.Year = [];
vehicleParameters.Year_Text = 'the model year of the vehicle (example: 2013)';
vehicleParameters.Year_PrintFormat = '%.0d';
vehicleParameters.Year_AllowableRange = [1800 2050];
vehicleParameters.Year_Units = [];

vehicleParameters.Make = [];
vehicleParameters.Make_Text = 'the make of the vehicle - the company name or brand (e.g., Toyota)';
vehicleParameters.Make_PrintFormat = '%s';
vehicleParameters.Make_AllowableRange = [];
vehicleParameters.Make_Units = [];

vehicleParameters.Model = [];
vehicleParameters.Model_Text = 'the model of the vehicle - the specific product line or name given to the vehicle by the manufacturer (e.g., Camry, Prius, or RAV4)';
vehicleParameters.Model_PrintFormat = '%s';
vehicleParameters.Model_AllowableRange = [];
vehicleParameters.Model_Units = [];

vehicleParameters.Trim = [];
vehicleParameters.Trim_Text = 'the trim line of the vehicle - the specific package level or feature set of the model (e.g., LE, XLE, or Limited)';
vehicleParameters.Trim_PrintFormat = '%s';
vehicleParameters.Trim_AllowableRange = [];
vehicleParameters.Trim_Units = [];

% Masses
vehicleParameters.Mass= [];
vehicleParameters.Mass_Text = 'the test mass of the vehicle - the mass being tested (should be between curb and gross masses), in kg';
vehicleParameters.Mass_PrintFormat = '%.2f';
vehicleParameters.Mass_AllowableRange = [100 9000];
vehicleParameters.Mass_Units = 'kg';

vehicleParameters.MassCurb= [];
vehicleParameters.MassCurb_Text = 'the base curb mass of the vehicle - the empty weight, in kg';
vehicleParameters.MassCurb_PrintFormat = '%.2f';
vehicleParameters.MassCurb_AllowableRange = [100 9000];
vehicleParameters.MassCurb_Units = 'kg';

vehicleParameters.MassGross= [];
vehicleParameters.MassGross_Text = 'the gross mass of the vehicle weight - the maximum fully loaded mass including passengers and cargo, in kg';
vehicleParameters.MassGross_PrintFormat = '%.2f';
vehicleParameters.MassGross_AllowableRange = [100 9000];
vehicleParameters.MassGross_Units = 'kg';

vehicleParameters.MassCurbFrontAxle = [];
vehicleParameters.MassCurbFrontAxle_Text = 'the front-axle curb mass of the vehicle, in kg';
vehicleParameters.MassCurbFrontAxle_PrintFormat = '%.2f';
vehicleParameters.MassCurbFrontAxle_AllowableRange = [100 9000];
vehicleParameters.MassCurbFrontAxle_Units = 'kg';

vehicleParameters.MassCurbRearAxle = [];
vehicleParameters.MassCurbRearAxle_Text = 'the rear-axle curb mass of the vehicle, in kg';
vehicleParameters.MassCurbRearAxle_PrintFormat = '%.2f';
vehicleParameters.MassCurbRearAxle_AllowableRange = [100 9000];
vehicleParameters.MassCurbRearAxle_Units = 'kg';

% Inertias
vehicleParameters.Ixx= [];
vehicleParameters.Ixx_Text = 'the test x-axis moment of inertia of the vehicle (roll), in kg-m^2';
vehicleParameters.Ixx_PrintFormat = '%.2f';
vehicleParameters.Ixx_AllowableRange = [1 90000];
vehicleParameters.Ixx_Units = 'kg-m^2';

vehicleParameters.IxxCurb= [];
vehicleParameters.IxxCurb_Text = 'the curb x-axis moment of inertia of the vehicle (roll)  - the minimum value, in kg-m^2';
vehicleParameters.IxxCurb_PrintFormat = '%.2f';
vehicleParameters.IxxCurb_AllowableRange = [1 90000];
vehicleParameters.IxxCurb_Units = 'kg-m^2';

vehicleParameters.IxxGross= [];
vehicleParameters.IxxGross_Text = 'the gross x-axis moment of inertia of the vehicle (roll) - the maximum value, in kg-m^2';
vehicleParameters.IxxGross_PrintFormat = '%.2f';
vehicleParameters.IxxGross_AllowableRange = [1 90000];
vehicleParameters.IxxGross_Units = 'kg-m^2';

vehicleParameters.Iyy= [];
vehicleParameters.Iyy_Text = 'the test y-axis moment of inertia of the vehicle (pitch), in kg-m^2';
vehicleParameters.Iyy_PrintFormat = '%.2f';
vehicleParameters.Iyy_AllowableRange = [1 90000];
vehicleParameters.Iyy_Units = 'kg-m^2';

vehicleParameters.IyyCurb= [];
vehicleParameters.IyyCurb_Text = 'the curb y-axis moment of inertia of the vehicle (pitch)  - the minimum value, in kg-m^2';
vehicleParameters.IyyCurb_PrintFormat = '%.2f';
vehicleParameters.IyyCurb_AllowableRange = [1 90000];
vehicleParameters.IyyCurb_Units = 'kg-m^2';

vehicleParameters.IyyGross= [];
vehicleParameters.IyyGross_Text = 'the gross y-axis moment of inertia of the vehicle (pitch) - the maximum value, in kg-m^2';
vehicleParameters.IyyGross_PrintFormat = '%.2f';
vehicleParameters.IyyGross_AllowableRange = [1 90000];
vehicleParameters.IyyGross_Units = 'kg-m^2';

vehicleParameters.Izz= [];
vehicleParameters.Izz_Text = 'the test x-axis moment of inertia of the vehicle (yaw), in kg-m^2';
vehicleParameters.Izz_PrintFormat = '%.2f';
vehicleParameters.Izz_AllowableRange = [1 90000];
vehicleParameters.Izz_Units = 'kg-m^2';

vehicleParameters.IzzCurb= [];
vehicleParameters.IzzCurb_Text = 'the curb x-axis moment of inertia of the vehicle (yaw)  - the minimum value, in kg-m^2';
vehicleParameters.IzzCurb_PrintFormat = '%.2f';
vehicleParameters.IzzCurb_AllowableRange = [1 90000];
vehicleParameters.IzzCurb_Units = 'kg-m^2';

vehicleParameters.IzzGross= [];
vehicleParameters.IzzGross_Text = 'the gross x-axis moment of inertia of the vehicle (yaw) - the maximum value, in kg-m^2';
vehicleParameters.IzzGross_PrintFormat = '%.2f';
vehicleParameters.IzzGross_AllowableRange = [1 90000];
vehicleParameters.IzzGross_Units = 'kg-m^2';

% Distances
vehicleParameters.DistancesWheelbase = [];
vehicleParameters.DistancesWheelbase_Text = 'the wheel base distance - the distance from the center of the front tires to the center of the rear tires - of the vehicle, in m';
vehicleParameters.DistancesWheelbase_PrintFormat = '%.3f';
vehicleParameters.DistancesWheelbase_AllowableRange = [0.01 90];
vehicleParameters.DistancesWheelbase_Units = 'm';

vehicleParameters.DistancesLength = [];
vehicleParameters.DistancesLength_Text = 'the vehicle length - the distance from the rearmost part of the rear bumper to frontmost part of the front bumper - of the vehicle, in m';
vehicleParameters.DistancesLength_PrintFormat = '%.3f';
vehicleParameters.DistancesLength_AllowableRange = [0.01 90];
vehicleParameters.DistancesLength_Units = 'm';

vehicleParameters.DistancesFrontOverhang = [];
vehicleParameters.DistancesFrontOverhang_Text = 'the front overhang distance - the distance from the center of the front axle to the front-most location of the front bumper, in m';
vehicleParameters.DistancesFrontOverhang_PrintFormat = '%.3f';
vehicleParameters.DistancesFrontOverhang_AllowableRange = [0.01 90];
vehicleParameters.DistancesFrontOverhang_Units = 'm';

vehicleParameters.DistancesRearOverhang = [];
vehicleParameters.DistancesRearOverhang_Text = 'the rear overhang distance - the distance from the center of the rear axle to the rear-most location of the rear bumper, in m';
vehicleParameters.DistancesRearOverhang_PrintFormat = '%.3f';
vehicleParameters.DistancesRearOverhang_AllowableRange = [0.01 90];
vehicleParameters.DistancesRearOverhang_Units = 'm';

vehicleParameters.DistancesFrontTrack = [];
vehicleParameters.DistancesFrontTrack_Text = 'the front track distance - the distance from the center of the front right tires to the center of the front left tires - of the vehicle, in m';
vehicleParameters.DistancesFrontTrack_PrintFormat = '%.3f';
vehicleParameters.DistancesFrontTrack_AllowableRange = [0.01 90];
vehicleParameters.DistancesFrontTrack_Units = 'm';

vehicleParameters.DistancesRearTrack = [];
vehicleParameters.DistancesRearTrack_Text = 'the rear track distance - the distance from the center of the rear right tires to the center of the rear left tires - of the vehicle, in m';
vehicleParameters.DistancesRearTrack_PrintFormat = '%.3f';
vehicleParameters.DistancesRearTrack_AllowableRange = [0.01 90];
vehicleParameters.DistancesRearTrack_Units = 'm';

vehicleParameters.DistancesWidth = [];
vehicleParameters.DistancesWidth_Text = 'the vehicle width - the distance from the rightmost to leftmost component, usually excluding the mirrors - of the vehicle, in m';
vehicleParameters.DistancesWidth_PrintFormat = '%.3f';
vehicleParameters.DistancesWidth_AllowableRange = [0.01 90];
vehicleParameters.DistancesWidth_Units = 'm';

vehicleParameters.DistancesWidthWithMirrors = [];
vehicleParameters.DistancesWidthWithMirrors_Text = 'the vehicle width with mirrors - the distance from the rightmost to leftmost component, INCLUDING the mirrors - of the vehicle, in m';
vehicleParameters.DistancesWidthWithMirrors_PrintFormat = '%.3f';
vehicleParameters.DistancesWidthWithMirrors_AllowableRange = [0.01 90];
vehicleParameters.DistancesWidthWithMirrors_Units = 'm';

vehicleParameters.DistancesHeight = [];
vehicleParameters.DistancesHeight_Text = 'the vehicle height - the distance from the ground to the top-most part of the vehicle, excluding any antennas, in m';
vehicleParameters.DistancesHeight_PrintFormat = '%.3f';
vehicleParameters.DistancesHeight_AllowableRange = [0.01 90];
vehicleParameters.DistancesHeight_Units = 'm';

vehicleParameters.DistancesGroundClearance = [];
vehicleParameters.DistancesGroundClearance_Text = 'the ground clearance - the distance from the ground to the bottom-most part of the vehicle, excluding the tires, in m';
vehicleParameters.DistancesGroundClearance_PrintFormat = '%.3f';
vehicleParameters.DistancesGroundClearance_AllowableRange = [0.01 90];
vehicleParameters.DistancesGroundClearance_Units = 'm';

vehicleParameters.DistancesCGFromRearAxle = [];
vehicleParameters.DistancesCGFromRearAxle_Text = 'the CG distance forward from the center of the rear axle of the vehicle, in m';
vehicleParameters.DistancesCGFromRearAxle_PrintFormat = '%.3f';
vehicleParameters.DistancesCGFromRearAxle_AllowableRange = [0.01 90];
vehicleParameters.DistancesCGFromRearAxle_Units = 'm';

vehicleParameters.DistancesCGAboveGround = [];
vehicleParameters.DistancesCGAboveGround_Text = 'the CG distance of the vehicle above the ground, in m';
vehicleParameters.DistancesCGAboveGround_PrintFormat = '%.3f';
vehicleParameters.DistancesCGAboveGround_AllowableRange = [0.01 90];
vehicleParameters.DistancesCGAboveGround_Units = 'm';

% Tires
vehicleParameters.TireSidewallMarkings = [];
vehicleParameters.TireSidewallMarkings_Text = 'the tire sidewall markings for the vehicle (example: 195/65R15)';
vehicleParameters.TireSidewallMarkings_PrintFormat = '%s';
vehicleParameters.TireSidewallMarkings_AllowableRange = [];
vehicleParameters.TireSidewallMarkings_Units = [];

vehicleParameters.TireFrontCorneringCoefficient = [];
vehicleParameters.TireFrontCorneringCoefficient_Text = 'the front tire cornering coefficient - the cornering stiffness divided by the normal force, in units of 1/rad (typical values are 10 rad^-1)';
vehicleParameters.TireFrontCorneringCoefficient_PrintFormat = '%.3f';
vehicleParameters.TireFrontCorneringCoefficient_AllowableRange = [0.01 90];
vehicleParameters.TireFrontCorneringCoefficient_Units = '1/rad';

vehicleParameters.TireRearCorneringCoefficient = [];
vehicleParameters.TireRearCorneringCoefficient_Text = 'the rear tire cornering coefficient - the cornering stiffness divided by the normal force, in units of 1/rad (typical values are 14 rad^-1)';
vehicleParameters.TireRearCorneringCoefficient_PrintFormat = '%.3f';
vehicleParameters.TireRearCorneringCoefficient_AllowableRange = [0.01 90];
vehicleParameters.TireRearCorneringCoefficient_Units = '1/rad';

% Pneumatic trail (W078, Sean 2026-12-17 10:23 PM: needed before the tire
% work). How far behind the contact patch's center the lateral force acts
% at small slip; aligning moment = -lateral force x trail
vehicleParameters.TireFrontPneumaticTrail = [];
vehicleParameters.TireFrontPneumaticTrail_Text = 'the front tire pneumatic trail at small slip, in m (typical 0.025 to 0.035 m; about the contact-patch length / 6 in the brush model)';
vehicleParameters.TireFrontPneumaticTrail_PrintFormat = '%.4f';
vehicleParameters.TireFrontPneumaticTrail_AllowableRange = [0 0.2];
vehicleParameters.TireFrontPneumaticTrail_Units = 'm';

vehicleParameters.TireRearPneumaticTrail = [];
vehicleParameters.TireRearPneumaticTrail_Text = 'the rear tire pneumatic trail at small slip, in m (typical 0.025 to 0.035 m; about the contact-patch length / 6 in the brush model)';
vehicleParameters.TireRearPneumaticTrail_PrintFormat = '%.4f';
vehicleParameters.TireRearPneumaticTrail_AllowableRange = [0 0.2];
vehicleParameters.TireRearPneumaticTrail_Units = 'm';

% Kingpin (steering) axis of the front wheels (W078): the line the wheel
% steers about. Seen from the front it leans inward (inclination); seen
% from the side it leans back (caster). Where it meets the ground sets the
% scrub radius (sideways, from the patch's center) and the mechanical
% trail (ahead of the patch's center)
vehicleParameters.SteeringAxisInclination = [];
vehicleParameters.SteeringAxisInclination_Text = 'the kingpin (steering) axis inclination seen from the front, top leaning inward, in rad (typical 0.17 to 0.26 rad, 10 to 15 deg)';
vehicleParameters.SteeringAxisInclination_PrintFormat = '%.4f';
vehicleParameters.SteeringAxisInclination_AllowableRange = [0 0.5];
vehicleParameters.SteeringAxisInclination_Units = 'rad';

vehicleParameters.SteeringCasterAngle = [];
vehicleParameters.SteeringCasterAngle_Text = 'the caster angle, the kingpin axis seen from the side, top leaning rearward, in rad (typical 0.03 to 0.12 rad, 2 to 7 deg)';
vehicleParameters.SteeringCasterAngle_PrintFormat = '%.4f';
vehicleParameters.SteeringCasterAngle_AllowableRange = [-0.2 0.3];
vehicleParameters.SteeringCasterAngle_Units = 'rad';

vehicleParameters.SteeringScrubRadius = [];
vehicleParameters.SteeringScrubRadius_Text = 'the scrub radius, how far the kingpin axis meets the ground inboard (+) or outboard (-) of the contact patch''s center, in m (typical -0.02 to 0.05 m)';
vehicleParameters.SteeringScrubRadius_PrintFormat = '%.4f';
vehicleParameters.SteeringScrubRadius_AllowableRange = [-0.1 0.1];
vehicleParameters.SteeringScrubRadius_Units = 'm';

vehicleParameters.SteeringMechanicalTrail = [];
vehicleParameters.SteeringMechanicalTrail_Text = 'the mechanical (caster) trail, how far the kingpin axis meets the ground ahead of the contact patch''s center, in m (about the loaded radius x tan(caster); typical 0.01 to 0.04 m)';
vehicleParameters.SteeringMechanicalTrail_PrintFormat = '%.4f';
vehicleParameters.SteeringMechanicalTrail_AllowableRange = [-0.05 0.1];
vehicleParameters.SteeringMechanicalTrail_Units = 'm';

% Tires, for the tire models' one interface (fcn_VD_tireModel; Q024 A,
% D205). Structures, not asked: filled from the fields above by
% fcn_VD_tireDefaultParameters each time the vehicle is saved.
vehicleParameters.TireFront = struct();
vehicleParameters.TireFront_Text = 'the front tire''s parameters for fcn_VD_tireModel (a structure, filled from the fields above by fcn_VD_tireDefaultParameters; not asked)';
vehicleParameters.TireFront_Units = [];

vehicleParameters.TireRear = struct();
vehicleParameters.TireRear_Text = 'the rear tire''s parameters for fcn_VD_tireModel (a structure, filled from the fields above by fcn_VD_tireDefaultParameters; not asked)';
vehicleParameters.TireRear_Units = [];

% Turn Radius
vehicleParameters.MinimumTurnRadius = [];
vehicleParameters.MinimumTurnRadius_Text = 'the minimum turn radius of the vehicle, in meters';
vehicleParameters.MinimumTurnRadius_PrintFormat = '%.2f';
vehicleParameters.MinimumTurnRadius_AllowableRange = [1 100];
vehicleParameters.MinimumTurnRadius_Units = 'm';

% Engine
vehicleParameters.EngineDisplacement = [];
vehicleParameters.EngineDisplacement_Text = 'the engine displacement, in liters';
vehicleParameters.EngineDisplacement_PrintFormat = '%.2f';
vehicleParameters.EngineDisplacement_AllowableRange = [1 100];
vehicleParameters.EngineDisplacement_Units = 'L';

vehicleParameters.EngineCylinders = [];
vehicleParameters.EngineCylinders_Text = 'the number of cylinders';
vehicleParameters.EngineCylinders_PrintFormat = '%.0d';
vehicleParameters.EngineCylinders_AllowableRange = [1 50];
vehicleParameters.EngineCylinders_Units = [];

vehicleParameters.EnginePeakHorsepower = [];
vehicleParameters.EnginePeakHorsepower_Text = 'the peak power of the engine, in horsepower';
vehicleParameters.EnginePeakHorsepower_PrintFormat = '%.2f';
vehicleParameters.EnginePeakHorsepower_AllowableRange = [1 5000];
vehicleParameters.EnginePeakHorsepower_Units = 'hp';

vehicleParameters.EngineSpeedAtPeakHorsepower = [];
vehicleParameters.EngineSpeedAtPeakHorsepower_Text = 'the engine speed at peak power, in RPM';
vehicleParameters.EngineSpeedAtPeakHorsepower_PrintFormat = '%.2f';
vehicleParameters.EngineSpeedAtPeakHorsepower_AllowableRange = [1 100000];
vehicleParameters.EngineSpeedAtPeakHorsepower_Units = 'rpm';

vehicleParameters.EngineTorqueAtPeakHorsepower = [];
vehicleParameters.EngineTorqueAtPeakHorsepower_Text = 'the engine torque at peak power, in ft-lb';
vehicleParameters.EngineTorqueAtPeakHorsepower_PrintFormat = '%.2f';
vehicleParameters.EngineTorqueAtPeakHorsepower_AllowableRange = [1 10000];
vehicleParameters.EngineTorqueAtPeakHorsepower_Units = 'ft-lb';

vehicleParameters.AccelerationZeroToSixtyTime = [];
vehicleParameters.AccelerationZeroToSixtyTime_Text = 'the 0 to 60 mph fastest time, in seconds';
vehicleParameters.AccelerationZeroToSixtyTime_PrintFormat = '%.2f';
vehicleParameters.AccelerationZeroToSixtyTime_AllowableRange = [0 1000];
vehicleParameters.AccelerationZeroToSixtyTime_Units = 'sec';
end % Ends fcn_INTERNAL_fillTemplate