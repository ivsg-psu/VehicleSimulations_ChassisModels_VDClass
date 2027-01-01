% script_test_fcn_VD_exportSimulinkReleaseCopies.m
% tests fcn_VD_exportSimulinkReleaseCopies. Every case writes into a
% scratch folder in the computer's temporary folder, never into the
% repository, so running the tests changes no committed model.

% REVISION HISTORY:
%
% As: script_test_fcn_VD_exportSimulinkReleaseCopies
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_exportSimulinkReleaseCopies
%   % * First write (W013)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_exportSimulinkReleaseCopies
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Set up the workspace
close all

% Where the copies go in these tests (outside the repository)
testFolder = fullfile(tempdir, 'VDClass_test_exportSimulinkReleaseCopies');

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

%% DEMO case: save the R2025b st2dof model as R2024b, with printing
figNum = 10001;
titleString = sprintf('DEMO case: save the R2025b st2dof model as R2024b');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

filesWritten = fcn_VD_exportSimulinkReleaseCopies('mdl_VD_st2dof_R2025b_SLX', ...
	Releases={'R2024b'}, OutputFolder=testFolder, FigNum=figNum);

% One file, named for its release, saved in that release's format
assert(iscell(filesWritten) && numel(filesWritten)==1);
assert(strcmp(filesWritten{1}, fullfile(testFolder, 'mdl_VD_st2dof_R2024b_SLX.slx')));
assert(isfile(filesWritten{1}));
assert(strcmp(Simulink.MDLInfo(filesWritten{1}).ReleaseName, 'R2024b'));

% No plot is made
assert(isempty(findall(groot, 'Type', 'figure')));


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

%% TEST case: two releases, oldest kept format
figNum = 20001;
titleString = sprintf('TEST case: two releases, each in its own format');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

releasesAsked = {'R2018b','R2023a'};
filesWritten = fcn_VD_exportSimulinkReleaseCopies('mdl_VD_KinematicPointMassModel_R2025b_SLX', ...
	Releases=releasesAsked, OutputFolder=testFolder);
assert(numel(filesWritten)==2);
for ith_release = 1:2
	assert(isfile(filesWritten{ith_release}));
	assert(strcmp(Simulink.MDLInfo(filesWritten{ith_release}).ReleaseName, releasesAsked{ith_release}));
end

%% TEST case: the source model is not changed, and is left closed
figNum = 20002;
titleString = sprintf('TEST case: the source model is not changed, and is left closed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

sourceFile = which('mdl_VD_st2dof_R2025b_SLX.slx');
sourceBefore = dir(sourceFile);
fcn_VD_exportSimulinkReleaseCopies('mdl_VD_st2dof_R2025b_SLX', Releases={'R2025a'}, OutputFolder=testFolder);
sourceAfter = dir(sourceFile);
assert(sourceAfter.datenum == sourceBefore.datenum && sourceAfter.bytes == sourceBefore.bytes);
assert(~bdIsLoaded('mdl_VD_st2dof_R2025b_SLX'));

%% TEST case: the default list of releases
figNum = 20003;
titleString = sprintf('TEST case: the default list is R2018b up to the one before the source');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The st2dof slip-angle model has only its R2025b copy, so the default
% writes 14 copies (R2018b ... R2025a), named in order
filesWritten = fcn_VD_exportSimulinkReleaseCopies('mdl_VD_st2dofSlipAngles_R2025b_SLX', OutputFolder=testFolder);
assert(numel(filesWritten)==14);
assert(endsWith(filesWritten{1}, 'mdl_VD_st2dofSlipAngles_R2018b_SLX.slx'));
assert(endsWith(filesWritten{end}, 'mdl_VD_st2dofSlipAngles_R2025a_SLX.slx'));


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

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

filesWritten = fcn_VD_exportSimulinkReleaseCopies('mdl_VD_st2dof_R2025b_SLX', ...
	Releases={'R2024a'}, OutputFolder=testFolder, FigNum=-1);
assert(isfile(filesWritten{1}));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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
	%% A name without a release tag
	fcn_VD_exportSimulinkReleaseCopies('mdl_VD_dt7dofModel', OutputFolder=testFolder);

	%% Releases not as a cell array of release names
	fcn_VD_exportSimulinkReleaseCopies('mdl_VD_st2dof_R2025b_SLX', Releases='2024b', OutputFolder=testFolder);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (none)
