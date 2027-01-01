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
%      fcn_VD_vehicleParameterTemplate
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
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStudentVehicle
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStudentVehicle
%   % * The template moved to fcn_VD_vehicleParameterTemplate, unchanged
%   %   (W127: demo 9's window reads the same list)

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
% The template now lives in its own function, so demo 9's window reads the
% same list (W127)
vehicleParameters = fcn_VD_vehicleParameterTemplate(FigNum=-1);
end % Ends fcn_INTERNAL_fillTemplate
