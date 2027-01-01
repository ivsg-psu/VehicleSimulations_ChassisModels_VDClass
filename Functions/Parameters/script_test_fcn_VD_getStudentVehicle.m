% script_test_fcn_VD_getStudentVehicle.m
% tests fcn_VD_getStudentVehicle.m

% REVISION HISTORY:
%
% 2026_10_30 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_getStudentVehicle
%   % * First write of the script
%   % * Used script_test_fcn_fcn_VDCore_get+StudentID as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_getStudentVehicle
%   % * The two menu DEMO cases (10001, 10002) run only in an
%   %   interactive MATLAB, so batch test runs do not hang (W062)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_getStudentVehicle
%   % * TEST case 20001: TireFront and TireRear (Q024 A, D205)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_getStudentVehicle
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
% 
% 2026_10_30 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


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

% The first two DEMO cases open the menu and wait for a person to type.
% In a batch run (matlab -batch, no person) they would wait forever or
% fail on input(), so they run only in an interactive MATLAB (W062,
% 2026_12_02). NOTE: case 10002 saves what is typed over the Prius file.
flagRunInteractiveCases = ~batchStartupOptionUsed;

if flagRunInteractiveCases
%% DEMO case: basic example with defaults
figNum = 10001;
titleString = sprintf('DEMO case: basic example with defaults');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Set input arguments
vehicleParametersFile = [];

%%%%%%%%%%
% Call the function
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (figNum));

% sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vehicleParameters));

% Check variable sizes
assert(isequal(size(vehicleParameters),[1 1]));

% Check variable values
% Too many to check

% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: basic example with file specified
figNum = 10002;
titleString = sprintf('DEMO case: basic example with file specified');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Set input arguments
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');

%%%%%%%%%%
% Call the function
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (figNum));

% sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vehicleParameters));

% Check variable sizes
assert(isequal(size(vehicleParameters),[1 1]));

% Check variable values
% Too many to check

% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));
end % Ends if flagRunInteractiveCases

%% DEMO case: basic example with file specified, skip menu
figNum = 10003;
titleString = sprintf('DEMO case: basic example with file specified, skip menu');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Set input arguments
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');

%%%%%%%%%%
% Call the function
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));

% sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vehicleParameters));

% Check variable sizes
assert(isequal(size(vehicleParameters),[1 1]));

% Check variable values
% Too many to check

% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));


%% Check assertions for basic path operations and function testing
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

%% TEST case: the tires: the Prius file has them; an older file gets them, nothing else changes
figNum = 20001;
titleString = sprintf('TEST case: TireFront and TireRear (Q024 A, D205)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
[tireFront, tireRear] = fcn_VD_tireDefaultParameters(vehicleParameters);
assert(isequal(vehicleParameters.TireFront, tireFront) && isequal(vehicleParameters.TireRear, tireRear));

% An older file, without the tires, in a temporary folder (for automatic
% testing only): loading it adds them and leaves every other field as it was
olderVehicle = rmfield(vehicleParameters, {'TireFront', 'TireRear'});
temporaryFolder = tempname;
mkdir(temporaryFolder);
olderFile = fullfile(temporaryFolder, 'olderVehicle.mat');
vehicleParametersSaved = vehicleParameters;
vehicleParameters = olderVehicle;
save(olderFile, 'vehicleParameters');
loadedVehicle = fcn_VD_getStudentVehicle((olderFile), (-1));
assert(isequal(rmfield(loadedVehicle, {'TireFront', 'TireRear'}), olderVehicle));
assert(isequal(loadedVehicle.TireFront, tireFront) && isequal(loadedVehicle.TireRear, tireRear));
delete(olderFile);
rmdir(temporaryFolder);
vehicleParameters = vehicleParametersSaved;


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

%% Basic example - NO FIGURE
% figNum = 80001;
% fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
% figure(figNum); close(figNum);
% 
% % Set input arguments
% vehicleParametersFile = [];
% 
% %%%%%%%%%%
% % Call the function
% vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (figNum));
% 
% % sgtitle(titleString, 'Interpreter','none');
% 
% % Check variable types
% assert(isstruct(vehicleParameters));
% 
% % Check variable sizes
% assert(isequal(size(vehicleParameters),[1 1]));
% 
% % Check variable values
% % Too many to check
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% 
%% Basic fast mode - NO FIGURE, FAST MODE
% figNum = 80002;
% fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
% figure(figNum); close(figNum);
% 
% % Set input arguments
% vehicleParametersFile = [];
% 
% %%%%%%%%%%
% % Call the function
% vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (figNum));
% 
% % sgtitle(titleString, 'Interpreter','none');
% 
% % Check variable types
% assert(isstruct(vehicleParameters));
% 
% % Check variable sizes
% assert(isequal(size(vehicleParameters),[1 1]));
% 
% % Check variable values
% % Too many to check
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% 
%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
% figNum = 80003;
% fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
% figure(figNum);
% close(figNum);
% 
% % Set input arguments
% vehicleParametersFile = [];
%
% Niterations = 3;
% 
% % Do calculation without pre-calculation
% tic;
% for ith_test = 1:Niterations
%     %%%%%%%%%%
%     % Call the function
%     vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (figNum));
% end
% slow_method = toc;
% 
% % Do calculation with pre-calculation, FAST_MODE on
% tic;
% for ith_test = 1:Niterations
%     %%%%%%%%%%
%     % Call the function
%     vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (figNum));
% end
% fast_method = toc;
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% % Plot results as bar chart
% figure(373737);
% clf;
% hold on;
% 
% X = categorical({'Normal mode','Fast mode'});
% X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
% Y = [slow_method fast_method ]*1000/Niterations;
% bar(X,Y)
% ylabel('Execution time (Milliseconds)')
% 
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));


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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§


% %% fcn_INTERNAL_loadExampleData
% function rosterTable = fcn_INTERNAL_loadExampleData_createSubmissionFolders
% 
% % Use the last data
% CSVPath = fullfile(cd,'Data','roster_2026_01_06.csv');
% rosterTable = fcn_LoadRoster_rosterTableFromCSV(CSVPath, (-1));
% 
% 
% end % Ends fcn_INTERNAL_loadExampleData
