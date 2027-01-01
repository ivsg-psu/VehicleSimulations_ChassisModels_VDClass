function reloadedNames = fcn_VD_reloadIfStale(modelName, options)
%% fcn_VD_reloadIfStale
% Makes sure the copy of a Simulink model held in memory is the one on
% disk. Simulink keeps a loaded model in memory and keeps running that
% copy, even after its file is replaced (by a git pull, a merge, or
% another MATLAB saving it). The old copy then gives old answers with no
% warning: on 2026-12-20 a dt7dof model loaded before the wheel reorder
% made demo 7 report MATLAB and Simulink 8 apart (VDClass W137, D239).
%
% Each function that runs a model calls this just before it simulates.
% The model named, and every loaded Subsystem Reference file whose name
% starts with sub_VD_ (the shared dt7dof parts), are checked:
%   - not loaded: nothing to do (Simulink loads the file when it runs);
%   - loaded, and saved at the same time as its file: nothing to do;
%   - loaded, but its file was saved at a different time: the loaded
%     copy is closed, so the file on disk is loaded and run, and a line
%     says so;
%   - as above, but the loaded copy has unsaved changes: stops with an
%     error that names the model, so no one's edits are thrown away.
%
% How "saved at a different time" is found: every .slx file holds the
% time it was saved (in metadata/coreProperties.xml, inside the file),
% and a loaded model reports the same time as LastModifiedDate. The two
% agree to the second for files from R2019b to R2025b (measured
% 2026-12-20, Project_VDClass\scratch\claudeRun_W137_saveTime.m). A model
% version number does not work for this: older files load with a
% different number than the file holds.
%
% FORMAT:
%
%      reloadedNames = fcn_VD_reloadIfStale(modelName, (FigNum=...))
%
% INPUTS:
%
%      modelName: the model's name, as text, without .slx (for example
%      'mdl_VD_dt7dofModel').
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      FigNum: no plot is made. Any value other than -1 lets the function
%      print a line for each model it reloads. -1 skips input checks and
%      printing (fast mode). Default: [] (print only when a model is
%      reloaded).
%
% OUTPUTS:
%
%      reloadedNames: the names of the models whose loaded copy was
%      closed, as a cell array of text; empty ({}) when every loaded copy
%      was current.
%
% DEPENDENCIES:
%
%      Simulink (get_param, close_system). Without Simulink, nothing is
%      done and {} is returned.
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_reloadIfStale
%     for a full test suite.
%
% This function was written on 2026_12_20 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_reloadIfStale
%   % * First write (VDClass W137, D239, L033): every Simulink wrapper
%   %   calls it, so a model loaded before its file changed is never run.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_reloadIfStale
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	modelName {mustBeTextScalar}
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

modelName = char(modelName);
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
	if isempty(strtrim(modelName)) || endsWith(modelName, {'.slx', '.mdl'})
		error('fcn_VD_reloadIfStale:badName', 'modelName must be a model name without .slx, for example ''mdl_VD_dt7dofModel''.');
	end
end

flag_do_print = ~flag_max_speed;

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
reloadedNames = {};

% Without Simulink nothing can be loaded, so nothing can be stale
if isempty(ver('simulink')) || ~license('test', 'Simulink')
	return
end

% The models to check: the one named, then every loaded shared part
loadedNames = find_system('SearchDepth', 0, 'type', 'block_diagram');
namesToCheck = [{modelName}; loadedNames(startsWith(loadedNames, 'sub_VD_') & ~strcmp(loadedNames, modelName))];

for ith_model = 1:numel(namesToCheck)
	thisName = namesToCheck{ith_model};
	if ~bdIsLoaded(thisName)
		continue   % not in memory: Simulink will load the file itself
	end
	thisFile = get_param(thisName, 'FileName');
	if isempty(thisFile) || ~isfile(thisFile)
		continue   % a model made in memory, or its file is gone: nothing to compare
	end
	[flagStale, loadedTime, fileTime] = fcn_INTERNAL_isStale(thisName, thisFile);
	if ~flagStale
		continue
	end
	if strcmp(get_param(thisName, 'Dirty'), 'on')
		error('fcn_VD_reloadIfStale:unsavedChanges', ...
			['The model %s in memory was saved %s, but its file was saved %s (%s): the file on disk has changed. ' ...
			'The copy in memory also has unsaved changes, so it was not closed. Save it elsewhere or close it ' ...
			'without saving (close_system(''%s'', 0)), then run again.'], ...
			thisName, char(loadedTime), char(fileTime), thisFile, thisName);
	end
	close_system(thisName, 0);
	reloadedNames{end+1, 1} = thisName; %#ok<AGROW>
	if flag_do_print
		fprintf(1, ['fcn_VD_reloadIfStale: %s in memory was saved %s, its file %s; closed it, so the file on disk ' ...
			'is the one run.\n'], thisName, char(loadedTime), char(fileTime));
	end
end

%% Print the result (no plot)
% Printing is done in the loop above, one line per model reloaded.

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
% Nothing more is plotted here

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

%% fcn_INTERNAL_isStale
function [flagStale, loadedTime, fileTime] = fcn_INTERNAL_isStale(modelName, fileName)
% True when the loaded model and its file were saved at different times.
% If either time cannot be read (an .mdl file, an unusual date format),
% the model is left alone and a warning says why.
flagStale = false;
loadedTime = NaT; fileTime = NaT;
try
	loadedTime = datetime(get_param(modelName, 'LastModifiedDate'), 'InputFormat', 'eee MMM d HH:mm:ss yyyy', ...
		'TimeZone', 'local', 'Locale', 'en_US');
	fileTime = fcn_INTERNAL_fileSaveTime(fileName);
catch readError
	warning('fcn_VD_reloadIfStale:cannotCompare', ...
		'Could not compare %s with its file (%s), so it was left as loaded.', modelName, readError.message);
	return
end
% Times are kept to the whole second, and a loaded model reports exactly
% its file's time (measured: 0.0 s apart), so any whole second apart means
% a different save
flagStale = abs(seconds(loadedTime - fileTime)) > 0.5;
end % Ends fcn_INTERNAL_isStale

%% fcn_INTERNAL_fileSaveTime
function fileTime = fcn_INTERNAL_fileSaveTime(fileName)
% The save time Simulink writes into an .slx file. An .slx file is a zip
% package; its metadata/coreProperties.xml holds <dcterms:modified> in
% UTC, for example 2026-12-20T06:10:44Z. Read straight from the package,
% without unzipping, and the file is closed again at once.
zipFile = java.util.zip.ZipFile(fileName);
closeZip = onCleanup(@() zipFile.close()); %#ok<NASGU>
entry = zipFile.getEntry('metadata/coreProperties.xml');
if isempty(entry)
	error('fcn_VD_reloadIfStale:noSaveTime', 'no metadata/coreProperties.xml inside %s', fileName);
end
scanner = java.util.Scanner(zipFile.getInputStream(entry), 'UTF-8').useDelimiter('\\A');
xmlText = char(scanner.next());
scanner.close();
stamp = regexp(xmlText, '<dcterms:modified[^>]*>([^<]+)</dcterms:modified>', 'tokens', 'once');
if isempty(stamp)
	error('fcn_VD_reloadIfStale:noSaveTime', 'no save time inside %s', fileName);
end
fileTime = datetime(stamp{1}, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss''Z''', 'TimeZone', 'UTC');
fileTime.TimeZone = 'local';
end % Ends fcn_INTERNAL_fileSaveTime
