function folderUsed = fcn_VD_setSimulinkFileFolders(options)
%% fcn_VD_setSimulinkFileFolders
% Points the folders where Simulink writes its working files outside the
% repository. When a Simulink model is run, Simulink saves a cache file
% (<model>.slxc) and, for some models, a build folder (slprj) in its
% "cache folder" and "code generation folder". By default these are the
% current folder, which is usually the repository, so the files pile up
% there. This function sets both folders to one scratch folder instead
% (by default VDClass_SimulinkCache in the computer's temporary folder),
% making the folder if needed.
%
% The setting lasts until MATLAB is closed (Simulink.fileGenControl keeps
% it for the session only), so every function that runs a Simulink model
% calls this first. If the folders already point to the chosen folder,
% nothing is changed, so repeated calls cost almost nothing.
% Simulink.fileGenControl('reset') puts the user's own Simulink
% preferences back.
%
% It also loads again every loaded model whose file has changed since (for
% example because the repo was updated while MATLAB was open). Simulink
% keeps the old one in memory, and an old model with new functions stops
% with errors that do not say why (B019). A model with changes that are not
% saved is left alone, with a warning.
%
% FORMAT:
%
%      folderUsed = fcn_VD_setSimulinkFileFolders((Folder=..., FigNum=...))
%
% INPUTS:
%
%      (none required)
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      Folder: the folder for Simulink's cache and code generation files.
%      Default: fullfile(tempdir, 'VDClass_SimulinkCache').
%
%      FigNum: no plot is made. Any value other than -1 prints where the
%      folders now point. -1 skips input checks and printing (fast mode).
%      Default: [] (no printing).
%
% OUTPUTS:
%
%      folderUsed: the full path of the folder now used, as text. Empty
%      ('') if Simulink is not installed or not licensed on this computer
%      (then nothing is changed, and a warning is given once).
%
% DEPENDENCIES:
%
%      Simulink (Simulink.fileGenControl). Without Simulink, the function
%      returns '' and changes nothing.
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_setSimulinkFileFolders
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_setSimulinkFileFolders
%   % * First write (VDClass W035, D034): Simulink's cache and code
%   %   generation folders go to a scratch folder outside the repository.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_setSimulinkFileFolders
%   % * Loaded models whose files have changed are loaded again (B019)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	options.Folder (1,:) char = fullfile(tempdir, 'VDClass_SimulinkCache')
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

if flag_check_inputs
	if isempty(strtrim(options.Folder))
		error('fcn_VD_setSimulinkFileFolders:noFolder', 'Folder must not be empty.');
	end
end

flag_do_print = ~isempty(options.FigNum) && ~flag_max_speed;

%% Main code starts here

% Without Simulink there is nothing to set
if ~fcn_INTERNAL_isSimulinkAvailable()
	folderUsed = '';
	warning('fcn_VD_setSimulinkFileFolders:noSimulink', ...
		'Simulink is not available on this computer; its file folders were not changed.');
	return
end

% The full path, so it can be compared with what Simulink reports
folderUsed = fcn_INTERNAL_fullPath(options.Folder);

% Already set? Then change nothing.
currentConfig = Simulink.fileGenControl('getConfig');
if fcn_INTERNAL_isSameFolder(currentConfig.CacheFolder, folderUsed) && ...
		fcn_INTERNAL_isSameFolder(currentConfig.CodeGenFolder, folderUsed)
	flagChanged = false;
else
	% createDir makes the folder if it is missing. keepPreviousPath leaves
	% the old folders on the MATLAB path, so nothing the user put on the
	% path is taken off.
	Simulink.fileGenControl('set', ...
		'CacheFolder', folderUsed, ...
		'CodeGenFolder', folderUsed, ...
		'createDir', true, ...
		'keepPreviousPath', true);
	flagChanged = true;
end

% Models loaded before their files changed
reloadedModels = fcn_INTERNAL_reloadChangedModels();

%% Print the result (no plot)?
if flag_do_print
	if flagChanged
		fprintf(1, 'Simulink cache and code generation folders now: %s\n', folderUsed);
	else
		fprintf(1, 'Simulink cache and code generation folders already: %s\n', folderUsed);
	end
	if ~isempty(reloadedModels)
		fprintf(1, 'Loaded again, because the files had changed: %s\n', strjoin(reloadedModels, ', '));
	end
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

%% fcn_INTERNAL_isSimulinkAvailable
function flagAvailable = fcn_INTERNAL_isSimulinkAvailable()
% True when Simulink is installed and its license can be used.
flagAvailable = ~isempty(ver('simulink')) && license('test', 'Simulink');
end % Ends fcn_INTERNAL_isSimulinkAvailable

%% fcn_INTERNAL_reloadChangedModels
function reloadedModels = fcn_INTERNAL_reloadChangedModels()
% Loads again every loaded model (or subsystem file) whose file now holds
% another version than the one in memory. Simulink counts the version up at
% every save. A model shown in a window is shown again.
reloadedModels = {};
if ~is_simulink_loaded
	return   % no Simulink yet, so no model in memory
end
loadedModels = find_system('SearchDepth', 0, 'Type', 'block_diagram');
for ith_model = 1:numel(loadedModels)
	modelName = loadedModels{ith_model};
	modelFile = get_param(modelName, 'FileName');
	if isempty(modelFile) || ~isfile(modelFile) || strcmp(get_param(modelName, 'BlockDiagramType'), 'library') || ...
			startsWith(modelFile, matlabroot, 'IgnoreCase', true)
		continue
	end
	if strcmp(get_param(modelName, 'ModelVersion'), Simulink.MDLInfo(modelFile).ModelVersion)
		continue
	end
	if strcmp(get_param(modelName, 'Dirty'), 'on')
		warning('fcn_VD_setSimulinkFileFolders:unsavedModel', ...
			'The file of the Simulink model %s has changed, but the open model has changes that are not saved. Close it to use the new file.', modelName);
		continue
	end
	flagShown = strcmp(get_param(modelName, 'Shown'), 'on');
	close_system(modelName, 0);
	if flagShown
		open_system(modelFile);
	else
		load_system(modelFile);
	end
	reloadedModels{end+1} = modelName; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_reloadChangedModels

%% fcn_INTERNAL_fullPath
function fullPathText = fcn_INTERNAL_fullPath(folderText)
% A folder name as a full path, without a trailing separator. A relative
% name is taken from the current folder.
if ~isfolder(folderText) && ~startsWith(folderText, {'\\', '/'}) && isempty(regexp(folderText, '^[A-Za-z]:', 'once'))
	folderText = fullfile(pwd, folderText);
elseif isfolder(folderText)
	folderInfo = dir(folderText);
	folderText = folderInfo(1).folder;
end
fullPathText = char(folderText);
while numel(fullPathText) > 3 && any(fullPathText(end) == ['\' '/'])
	fullPathText = fullPathText(1:end-1);
end
end % Ends fcn_INTERNAL_fullPath

%% fcn_INTERNAL_isSameFolder
function flagSame = fcn_INTERNAL_isSameFolder(folderA, folderB)
% True when two folder names point to the same place (case and a
% trailing separator are ignored, as Windows does).
folderA = regexprep(char(folderA), '[\\/]+$', '');
folderB = regexprep(char(folderB), '[\\/]+$', '');
flagSame = strcmpi(folderA, folderB);
end % Ends fcn_INTERNAL_isSameFolder
