function [bestParameters, bestWorstError, structSearch] = fcn_VD_controllerDriverPathTune(controllerType, baseParameters, gainNames, gainValues, vehicleParameters, structScenarios, options)
%% fcn_VD_controllerDriverPathTune
% Finds good settings for a steering controller by trying every
% combination of the given gain values (a grid search). Each combination
% is graded by fcn_VD_controllerDriverPathEvaluate; among those that pass
% every test on every scenario, the one with the smallest worst-case
% lateral error wins.
%
% Students: this is the same search an instructor uses to make answer
% keys. Try your own gains first with fcn_VD_controllerDriverPathEvaluate,
% and see how each gain changes the error, before letting this search for
% you.
%
% Any field of the controller's parameters can be searched, including the
% look-ahead: for example gainNames = {'LookAheadTime', 'ProportionalGain'}.
%
% FORMAT:
%
%      [bestParameters, bestWorstError, structSearch] = ...
%          fcn_VD_controllerDriverPathTune(controllerType, baseParameters, ...
%          gainNames, gainValues, vehicleParameters, structScenarios, ...
%          (DeltaT=..., SettleTime=..., SettleTolerance=..., SettleWindow=..., ...
%          MaxLateralError=..., AssessmentTests=..., SteeringSubsystem=..., ...
%          TireRelaxationLength=..., FigNum=...))
%
% INPUTS:
%
%      controllerType: the controller's name, as listed by
%      fcn_VD_controllerDriverPath('list').
%
%      baseParameters: the controller's parameter structure; the searched
%      fields are overwritten, the others are used as they are.
%
%      gainNames: 1xG cell array of field names to search, e.g.
%      {'ProportionalGain', 'DerivativeGain'}.
%
%      gainValues: 1xG cell array of the values to try for each name, e.g.
%      {logspace(-2,2,17), [0 0.1 0.3 1]}. Every combination is tried.
%
%      vehicleParameters, structScenarios: as for
%      fcn_VD_controllerDriverPathEvaluate.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      DeltaT, SettleTime, SettleTolerance, SettleWindow, MaxLateralError,
%      AssessmentTests, AdditionalTests, SteeringSubsystem,
%      TireRelaxationLength: passed to
%      fcn_VD_controllerDriverPathEvaluate (same defaults).
%
%      FigNum: a figure of the best setting's runs. -1 skips input checks
%      (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      bestParameters: baseParameters with the best gains filled in; []
%      if no combination passed (with a warning).
%
%      bestWorstError: the best setting's worst-case |lateral error|, m
%      (NaN if none passed).
%
%      structSearch: every combination tried, with fields
%          GainNames   1xG the searched names
%          GainGrid    NxG one row per combination
%          FlagPass    Nx1 passed every test?
%          WorstError  Nx1 worst-case |lateral error|, m
%          BestIndex   row of the best setting (NaN if none passed)
%
% DEPENDENCIES:
%
%      fcn_VD_controllerDriverPathEvaluate
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_controllerDriverPathTune
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tuneSteeringController
%   % * First write (VDClass W029, D021): Claude's W019 gain sweep, made a
%   %   public function for answer keys and self-grading.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathTune
%   % * Renamed from fcn_VD_tuneSteeringController and moved from Functions/Controllers to Functions/ControllersDriver (W064, D087, D102)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathTune
%   % * New option SteeringSubsystem: the driver is tuned with a steering
%   %   actuator in the loop (SUB-Q001). Off by default.
%   % * New option TireRelaxationLength, the same (W149)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathTune
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - A grid search is slow for 3+ gains; a coordinate search could follow.
% - With no steering limits in the model, the best gain is often the
%   largest one tried (W019 sweep v3); add steering tests or limits.

arguments
	controllerType (1,:) char
	baseParameters (1,1) struct
	gainNames cell
	gainValues cell
	vehicleParameters (1,1) struct
	structScenarios struct
	options.DeltaT (1,1) double = 0.01
	options.SettleTime (1,1) double = 5
	options.SettleTolerance (1,1) double = 0.01
	options.SettleWindow (1,1) double = 1
	options.MaxLateralError (1,1) double = 1
	options.AssessmentTests struct = struct([])
	options.AdditionalTests struct = struct([])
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
	if isempty(gainNames) || numel(gainNames) ~= numel(gainValues) || ~iscellstr(gainNames)
		error('fcn_VD_controllerDriverPathTune:badGains', 'gainNames (text) and gainValues must be cell arrays of the same, nonzero length.');
	end
	if any(cellfun(@(v) isempty(v) || ~isnumeric(v) || any(~isfinite(v(:))), gainValues))
		error('fcn_VD_controllerDriverPathTune:badGainValues', 'Each entry of gainValues must be a nonempty list of finite numbers.');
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

% Every combination of the gain values, one row each
numGains = numel(gainNames);
gridCells = cell(1, numGains);
[gridCells{:}] = ndgrid(gainValues{:});
gainGrid = cell2mat(cellfun(@(g) g(:), gridCells, 'UniformOutput', false));
numCombinations = size(gainGrid, 1);

evaluateOptions = {'DeltaT', options.DeltaT, 'SettleTime', options.SettleTime, 'SettleTolerance', options.SettleTolerance, ...
	'SettleWindow', options.SettleWindow, 'MaxLateralError', options.MaxLateralError, 'AssessmentTests', options.AssessmentTests, ...
	'AdditionalTests', options.AdditionalTests, 'SteeringSubsystem', options.SteeringSubsystem, ...
	'TireRelaxationLength', options.TireRelaxationLength};

flagPassAll = false(numCombinations, 1);
worstErrors = nan(numCombinations, 1);
for ith_combination = 1:numCombinations
	thisParameters = fcn_INTERNAL_fillGains(baseParameters, gainNames, gainGrid(ith_combination,:));
	% The first run checks the inputs (unless fast mode); the rest skip it
	if ith_combination == 1 && ~flag_max_speed
		evaluateFigNum = [];
	else
		evaluateFigNum = -1;
	end
	[flagPassAll(ith_combination), worstErrors(ith_combination)] = fcn_VD_controllerDriverPathEvaluate( ...
		controllerType, thisParameters, vehicleParameters, structScenarios, evaluateOptions{:}, FigNum=evaluateFigNum);
end

% The best: passed everything, smallest worst case (first one on a tie)
candidateErrors = worstErrors;
candidateErrors(~flagPassAll) = inf;
[bestWorstError, bestIndex] = min(candidateErrors);
if isinf(bestWorstError)
	warning('fcn_VD_controllerDriverPathTune:nonePassed', 'None of the %d gain combinations passed every test.', numCombinations);
	bestParameters = [];
	bestWorstError = NaN;
	bestIndex = NaN;
else
	bestParameters = fcn_INTERNAL_fillGains(baseParameters, gainNames, gainGrid(bestIndex,:));
end

structSearch = struct('GainNames', {gainNames}, 'GainGrid', gainGrid, 'FlagPass', flagPassAll, ...
	'WorstError', worstErrors, 'BestIndex', bestIndex);

%% Plot the results (for debugging)?
if ~isempty(options.FigNum) && ~flag_max_speed && ~isempty(bestParameters)
	fcn_VD_controllerDriverPathEvaluate(controllerType, bestParameters, vehicleParameters, structScenarios, ...
		evaluateOptions{:}, FigNum=options.FigNum);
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

%% fcn_INTERNAL_fillGains
function parameters = fcn_INTERNAL_fillGains(parameters, gainNames, gainRow)
% Writes one row of gain values into the named fields
for ith_gain = 1:numel(gainNames)
	parameters.(gainNames{ith_gain}) = gainRow(ith_gain);
end
% A searched look-ahead time replaces any fixed look-ahead distance
if any(strcmp(gainNames, 'LookAheadTime')) && isfield(parameters, 'LookAheadDistance')
	parameters = rmfield(parameters, 'LookAheadDistance');
end
end % Ends fcn_INTERNAL_fillGains
