% script_test_fcn_VD_setSimulinkFileFolders.m
% tests fcn_VD_setSimulinkFileFolders.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_setSimulinkFileFolders
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_setSimulinkFileFolders
%   % * First write (VDClass W035, D034). Each section makes its own
%   %   inputs and ends with Simulink.fileGenControl('reset'), so it passes
%   %   when run alone and leaves the user's Simulink preferences as they
%   %   were.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_setSimulinkFileFolders
%   % * BUG case 90001: a loaded model whose file has changed (B019)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: the default folder, in the computer's temporary folder
figNum = 10001;
titleString = sprintf('DEMO case: Simulink files go to the default scratch folder');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

folderUsed = fcn_VD_setSimulinkFileFolders(FigNum=figNum);

% Check variable types
assert(ischar(folderUsed));

% Check variable values: the folder exists, is outside the current
% folder, and Simulink now uses it for both kinds of files
expectedFolder = fullfile(tempdir, 'VDClass_SimulinkCache');
assert(strcmpi(regexprep(folderUsed, '[\\/]+$', ''), regexprep(expectedFolder, '[\\/]+$', '')));
assert(isfolder(folderUsed));
currentConfig = Simulink.fileGenControl('getConfig');
assert(strcmpi(regexprep(currentConfig.CacheFolder, '[\\/]+$', ''), folderUsed));
assert(strcmpi(regexprep(currentConfig.CodeGenFolder, '[\\/]+$', ''), folderUsed));

% No plot is made
assert(isempty(findall(groot, 'Type', 'figure')));

Simulink.fileGenControl('reset');


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: a given folder that does not exist yet is made
figNum = 20001;
titleString = sprintf('TEST case: a new folder is made');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testFolder = fullfile(tempdir, sprintf('VDClass_SimulinkCache_test_%s', char(datetime('now','Format','yyyyMMddHHmmssSSS'))));
assert(~isfolder(testFolder));
folderUsed = fcn_VD_setSimulinkFileFolders(Folder=testFolder);
assert(isfolder(folderUsed));
currentConfig = Simulink.fileGenControl('getConfig');
assert(strcmpi(regexprep(currentConfig.CacheFolder, '[\\/]+$', ''), folderUsed));

Simulink.fileGenControl('reset');
rmdir(testFolder);

%% TEST case: a second call changes nothing and says so
figNum = 20002;
titleString = sprintf('TEST case: calling twice');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

folderFirst = fcn_VD_setSimulinkFileFolders();
printedText = evalc('folderSecond = fcn_VD_setSimulinkFileFolders(FigNum=figNum);');
assert(strcmp(folderFirst, folderSecond));
assert(contains(printedText, 'already'));

Simulink.fileGenControl('reset');

%% TEST case: the MATLAB path keeps everything it had
figNum = 20003;
titleString = sprintf('TEST case: no folder is taken off the path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

pathBefore = strsplit(path, pathsep);
fcn_VD_setSimulinkFileFolders();
pathAfter = strsplit(path, pathsep);
assert(all(ismember(pathBefore, pathAfter)));

Simulink.fileGenControl('reset');

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: an empty folder name is refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

errorIdentifier = '';
try
	fcn_VD_setSimulinkFileFolders(Folder='  ');
catch errorCaught
	errorIdentifier = errorCaught.identifier;
end
assert(strcmp(errorIdentifier, 'fcn_VD_setSimulinkFileFolders:noFolder'));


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

%% Basic example - NO FIGURE, FAST MODE: same answer, nothing printed
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);

folderNormal = fcn_VD_setSimulinkFileFolders();
Simulink.fileGenControl('reset');
printedText = evalc('folderFast = fcn_VD_setSimulinkFileFolders(FigNum=-1);');
assert(strcmp(folderNormal, folderFast));
assert(isempty(printedText));

Simulink.fileGenControl('reset');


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

%% BUG case: a model whose file changed while it was loaded (B019)
% The old model stayed in memory and met new functions: "Dialog parameter
% index must be in the range from 1 through 3". Here a small model in a
% temporary folder is loaded, its file is replaced by a newer version (as
% an update of the repo does), and the next call must load the new one
figNum = 90001;
fprintf(1,'Figure %.0f: BUG case: a loaded model whose file has changed (no plot)\n',figNum);

testFolder = tempname; mkdir(testFolder);
modelName = 'mdl_VD_testReloadB019';
modelFile = fullfile(testFolder, [modelName '.slx']);
new_system(modelName);
save_system(modelName, modelFile);
add_block('simulink/Sources/Constant', [modelName '/newBlock']);
newerFile = fullfile(testFolder, 'newer.slx');
save_system(modelName, modelFile);          % the newer version ...
copyfile(modelFile, newerFile);             % ... is put aside,
delete_block([modelName '/newBlock']);
close_system(modelName, 0);
new_system(modelName);
save_system(modelName, modelFile);          % and the old one loaded
movefile(modelFile, [modelFile '.old']);
movefile(newerFile, modelFile);
assert(isempty(find_system(modelName, 'SearchDepth', 1, 'Name', 'newBlock')));
printedText = evalc('fcn_VD_setSimulinkFileFolders(FigNum=1);');
assert(contains(printedText, modelName));
assert(isscalar(find_system(modelName, 'SearchDepth', 1, 'Name', 'newBlock')));

% A model with unsaved changes is left alone, with a warning
add_block('simulink/Sources/Constant', [modelName '/unsavedBlock']);
movefile(modelFile, [modelFile '.new']);
movefile([modelFile '.old'], modelFile);
oldWarning = warning('off', 'fcn_VD_setSimulinkFileFolders:unsavedModel');
lastwarn('');
fcn_VD_setSimulinkFileFolders(FigNum=-1);
[~, warningIdentifier] = lastwarn;
warning(oldWarning);
assert(strcmp(warningIdentifier, 'fcn_VD_setSimulinkFileFolders:unsavedModel'));
assert(isscalar(find_system(modelName, 'SearchDepth', 1, 'Name', 'unsavedBlock')));
close_system(modelName, 0);
rmdir(testFolder, 's');


%% Fail conditions
if 1==0
	% An empty folder name
	fcn_VD_setSimulinkFileFolders(Folder='');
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
