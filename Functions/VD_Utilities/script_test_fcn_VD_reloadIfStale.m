% script_test_fcn_VD_reloadIfStale.m
% tests fcn_VD_reloadIfStale.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_reloadIfStale
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_reloadIfStale
%   % * First write (VDClass W137, D239). Each section makes its own
%   %   throwaway model in the computer's temporary folder, makes it stale
%   %   if it needs to (loads an older save, then puts a newer save in its
%   %   file), and closes and removes it at the end, so it passes when run
%   %   alone.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_reloadIfStale
%   % * New TEST case 20007: every file that runs a model calls it (B019)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_reloadIfStale
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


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

%% DEMO case: a model loaded before its file changed is closed, so the file runs
figNum = 10001;
titleString = sprintf('DEMO case: a stale loaded model is closed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[testFolder, modelFile] = fcn_INTERNAL_makeStaleModel('mdl_VD_testReloadIfStale'); % for automatic testing only: a loaded model older than its file

% The model's name, as a wrapper gives it just before it simulates
reloadedNames = fcn_VD_reloadIfStale('mdl_VD_testReloadIfStale');

% Check variable types
assert(iscell(reloadedNames));

% Check variable values: the stale copy was closed; loading again gives
% the file's version (the Constant's value 2)
assert(isequal(reloadedNames, {'mdl_VD_testReloadIfStale'}));
assert(~bdIsLoaded('mdl_VD_testReloadIfStale'));
load_system(modelFile);
assert(strcmp(get_param('mdl_VD_testReloadIfStale/C', 'Value'), '2'));

% No plot is made
assert(isempty(findall(groot, 'Type', 'figure')));

fcn_INTERNAL_cleanUp(testFolder, {'mdl_VD_testReloadIfStale'}); % for automatic testing only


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

%% TEST case: a model not loaded is left alone
figNum = 20001;
titleString = sprintf('TEST case: not loaded, nothing to do');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(~bdIsLoaded('mdl_VD_testReloadIfStale'));
printedText = evalc('reloadedNames = fcn_VD_reloadIfStale(''mdl_VD_testReloadIfStale'');');
assert(isempty(reloadedNames));
assert(isempty(printedText));

%% TEST case: a loaded model that matches its file stays loaded
figNum = 20002;
titleString = sprintf('TEST case: loaded and current, stays loaded');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[testFolder, modelFile] = fcn_INTERNAL_makeStaleModel('mdl_VD_testReloadIfStale');
fcn_VD_reloadIfStale('mdl_VD_testReloadIfStale');   % closes the stale copy
load_system(modelFile);                             % now loaded and current
printedText = evalc('reloadedNames = fcn_VD_reloadIfStale(''mdl_VD_testReloadIfStale'');');
assert(isempty(reloadedNames));
assert(isempty(printedText));
assert(bdIsLoaded('mdl_VD_testReloadIfStale'));

fcn_INTERNAL_cleanUp(testFolder, {'mdl_VD_testReloadIfStale'});

%% TEST case: a stale model says what it did
figNum = 20003;
titleString = sprintf('TEST case: the printed line names the model');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testFolder = fcn_INTERNAL_makeStaleModel('mdl_VD_testReloadIfStale');
printedText = evalc('fcn_VD_reloadIfStale(''mdl_VD_testReloadIfStale'');');
assert(contains(printedText, 'mdl_VD_testReloadIfStale') && contains(printedText, 'closed it'));

fcn_INTERNAL_cleanUp(testFolder, {'mdl_VD_testReloadIfStale'});

%% TEST case: a stale model with unsaved changes stops with an error, still loaded
figNum = 20004;
titleString = sprintf('TEST case: unsaved changes are never thrown away');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testFolder = fcn_INTERNAL_makeStaleModel('mdl_VD_testReloadIfStale');
set_param('mdl_VD_testReloadIfStale/C', 'Value', '7');   % an edit, not saved
errorIdentifier = '';
try
	fcn_VD_reloadIfStale('mdl_VD_testReloadIfStale');
catch errorCaught
	errorIdentifier = errorCaught.identifier;
end
assert(strcmp(errorIdentifier, 'fcn_VD_reloadIfStale:unsavedChanges'));
assert(bdIsLoaded('mdl_VD_testReloadIfStale'));
assert(strcmp(get_param('mdl_VD_testReloadIfStale/C', 'Value'), '7'));

fcn_INTERNAL_cleanUp(testFolder, {'mdl_VD_testReloadIfStale'});

%% TEST case: a stale shared part (sub_VD_...) is closed too
figNum = 20005;
titleString = sprintf('TEST case: loaded sub_VD_ files are checked as well');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testFolder = fcn_INTERNAL_makeStaleModel('sub_VD_testReloadIfStale');
reloadedNames = fcn_VD_reloadIfStale('mdl_VD_testReloadIfStaleNotLoaded');
assert(isequal(reloadedNames, {'sub_VD_testReloadIfStale'}));
assert(~bdIsLoaded('sub_VD_testReloadIfStale'));

fcn_INTERNAL_cleanUp(testFolder, {'sub_VD_testReloadIfStale'});

%% TEST case: every file that runs a Simulink model calls this function
% A function that forgets it works in a fresh MATLAB and fails, or gives old
% answers, in one that was open while the repo changed (B019)
figNum = 20007;
fprintf(1,'Figure %.0f: TEST case: every file that runs a model has the guard (no plot)\n',figNum);

codeFiles = dir(fullfile('Functions', '**', '*.m'));
codeFiles = codeFiles(~contains({codeFiles.folder}, 'DEPRECATED'));
filesWithoutGuard = {};
for ith_file = 1:numel(codeFiles)
	codeLines = splitlines(string(fileread(fullfile(codeFiles(ith_file).folder, codeFiles(ith_file).name))));
	codeLines = codeLines(~startsWith(strip(codeLines), '%'));
	runsModel = any(~cellfun(@isempty, regexp(codeLines, '(^|[=\s])sim\(', 'once')));
	if runsModel && ~any(contains(codeLines, 'fcn_VD_reloadIfStale('))
		filesWithoutGuard{end+1} = codeFiles(ith_file).name; %#ok<SAGROW>
	end
end
assert(isempty(filesWithoutGuard), 'These files run a Simulink model without fcn_VD_reloadIfStale: %s', strjoin(filesWithoutGuard, ', '));

%% TEST case: bad inputs stop with an error
figNum = 20006;
titleString = sprintf('TEST case: a file name with .slx is refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

errorIdentifier = '';
try
	fcn_VD_reloadIfStale('mdl_VD_dt7dofModel.slx');
catch errorCaught
	errorIdentifier = errorCaught.identifier;
end
assert(strcmp(errorIdentifier, 'fcn_VD_reloadIfStale:badName'));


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

%% Basic example - NO FIGURE, FAST MODE: same result, nothing printed
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);

testFolder = fcn_INTERNAL_makeStaleModel('mdl_VD_testReloadIfStale');
printedText = evalc('reloadedNames = fcn_VD_reloadIfStale(''mdl_VD_testReloadIfStale'', FigNum=-1);');
assert(isequal(reloadedNames, {'mdl_VD_testReloadIfStale'}));
assert(isempty(printedText));

fcn_INTERNAL_cleanUp(testFolder, {'mdl_VD_testReloadIfStale'});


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
	% A file name instead of a model name
	fcn_VD_reloadIfStale('mdl_VD_dt7dofModel.slx');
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

%% fcn_INTERNAL_makeStaleModel
function [testFolder, modelFile] = fcn_INTERNAL_makeStaleModel(modelName)
% A throwaway model, loaded from an older save while its file holds a
% newer one: what a git pull leaves behind in a MATLAB that had the model
% loaded. The older save has a Constant of 1, the newer one 2.
testFolder = fullfile(tempdir, sprintf('VDClass_reloadIfStale_%s', char(datetime('now','Format','yyyyMMddHHmmssSSS'))));
mkdir(testFolder);
modelFile = fullfile(testFolder, [modelName '.slx']);
olderFile = fullfile(testFolder, 'older.slx');
newerFile = fullfile(testFolder, 'newer.slx');
new_system(modelName);
add_block('simulink/Sources/Constant', [modelName '/C'], 'Value', '1');
save_system(modelName, modelFile);
close_system(modelName, 0);
copyfile(modelFile, olderFile);
pause(2.1);   % save times are kept to the whole second: two saves at least 2 s apart
load_system(modelFile);
set_param([modelName '/C'], 'Value', '2');
save_system(modelName);
close_system(modelName, 0);
copyfile(modelFile, newerFile);
copyfile(olderFile, modelFile, 'f');
load_system(modelFile);              % the older save, now in memory
movefile(newerFile, modelFile, 'f'); % and the newer save in its file, renamed over it as git does (writing into a loaded model's file is refused)
end % Ends fcn_INTERNAL_makeStaleModel

%% fcn_INTERNAL_cleanUp
function fcn_INTERNAL_cleanUp(testFolder, modelNames)
% Closes the throwaway models and removes their temporary folder
for ith_model = 1:numel(modelNames)
	if bdIsLoaded(modelNames{ith_model})
		close_system(modelNames{ith_model}, 0);
	end
end
rmdir(testFolder, 's');
end % Ends fcn_INTERNAL_cleanUp
