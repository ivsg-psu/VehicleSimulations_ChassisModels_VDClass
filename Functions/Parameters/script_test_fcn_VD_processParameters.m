% script_test_fcn_VD_processParameters.m
% tests fcn_VD_processParameters.m

% REVISION HISTORY:
%
% 2026_11_07 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_processParameters
%   % * First write of the script
%   % * Used script_test_fcn_VD_getStudentVehicle as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_processParameters
%   % * DEMO 10001 now checks given fields come back unchanged (W062)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_processParameters
%   % * TEST 20001: overhangs plus wheelbase equal the length, and the
%   %   front overhang's help text names the front axle (B004)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_processParameters
%   % * TEST 20001 also checks the re-saved file's own text (B004)
%   % * TEST 20002: the axle masses agree with the CG position (B005, D212)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_processParameters
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
% 
% 2026_11_07 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: basic example with defaults
figNum = 10001;
titleString = sprintf('DEMO case: basic example with defaults');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Set input arguments
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));

%%%%%%%%%%
% Call the function
vehicleParametersProcessed = fcn_VD_processParameters(vehicleParameters, (figNum));

% sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vehicleParametersProcessed));

% Check variable sizes
assert(isequal(size(vehicleParametersProcessed),[1 1]));

% Check variable values
% Too many to check one by one. Every field given must come back
% unchanged, and template fields must exist (W062, 2026_12_02).
givenFields = fieldnames(vehicleParameters);
for ith_field = 1:length(givenFields)
    assert(isequaln(vehicleParametersProcessed.(givenFields{ith_field}), vehicleParameters.(givenFields{ith_field})));
end
assert(isfield(vehicleParametersProcessed,'Mass'));
assert(isfield(vehicleParametersProcessed,'AccelerationZeroToSixtyTime'));

% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: basic example with file specified
% figNum = 10002;
% titleString = sprintf('DEMO case: basic example with file specified');
% fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
% figure(figNum); close(figNum);
% 
% % Set input arguments
% vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
% 
% %%%%%%%%%%
% % Call the function
% vehicleParameters = fcn_VD_processParameters((vehicleParametersFile), (figNum));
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
% % % Make sure plot opened up
% % assert(isequal(get(gcf,'Number'),figNum));
% 
% %% DEMO case: basic example with file specified, skip menu
% figNum = 10003;
% titleString = sprintf('DEMO case: basic example with file specified, skip menu');
% fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
% figure(figNum); close(figNum);
% 
% % Set input arguments
% vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
% 
% %%%%%%%%%%
% % Call the function
% vehicleParameters = fcn_VD_processParameters((vehicleParametersFile), (-1));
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
% % % Make sure plot opened up
% % assert(isequal(get(gcf,'Number'),figNum));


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

%% TEST case: overhangs and wheelbase add up to the length (B004)
figNum = 20001;
titleString = sprintf('TEST case: overhangs and wheelbase add up to the length (B004)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
vehicleParametersProcessed = fcn_VD_processParameters(vehicleParameters, (-1));

% The front overhang runs from the front axle, the rear overhang from the
% rear axle, so the three distances add up to the vehicle's length
lengthFromParts = vehicleParametersProcessed.DistancesWheelbase + ...
    vehicleParametersProcessed.DistancesFrontOverhang + ...
    vehicleParametersProcessed.DistancesRearOverhang;
assert(abs(lengthFromParts - vehicleParametersProcessed.DistancesLength) < 0.005);

% The template's help text says so, checked on a struct without the
% file's own _Text field (the function keeps a given text)
parametersNoText = rmfield(vehicleParameters, 'DistancesFrontOverhang_Text');
parametersFromTemplate = fcn_VD_processParameters(parametersNoText, (-1));
assert(contains(parametersFromTemplate.DistancesFrontOverhang_Text, 'front axle'));
assert(contains(parametersFromTemplate.DistancesRearOverhang_Text, 'rear axle'));
% The saved Prius file carries the corrected text too (re-saved 2026-12-19)
assert(contains(vehicleParameters.DistancesFrontOverhang_Text, 'front axle'));

%% TEST case: the axle masses agree with the CG position (B005)
figNum = 20002;
titleString = sprintf('TEST case: the axle masses agree with the CG position (B005)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The share of the mass on the front axle is the CG's distance from the
% rear axle over the wheelbase; the file's axle masses must say the same
% (D212: the CG, 1.63 m, is right; the masses were set to match)
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
loaded = load(vehicleParametersFile, 'vehicleParameters');
savedVehicle = loaded.vehicleParameters;
frontShareFromCG = savedVehicle.DistancesCGFromRearAxle/savedVehicle.DistancesWheelbase;
frontShareFromMasses = savedVehicle.MassCurbFrontAxle/(savedVehicle.MassCurbFrontAxle + savedVehicle.MassCurbRearAxle);
assert(abs(frontShareFromMasses - frontShareFromCG) < 0.001);
assert(abs(savedVehicle.MassCurbFrontAxle + savedVehicle.MassCurbRearAxle - savedVehicle.Mass) < 0.1);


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
% vehicleParameters = fcn_VD_processParameters((vehicleParametersFile), (figNum));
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
% vehicleParameters = fcn_VD_processParameters((vehicleParametersFile), (figNum));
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
%     vehicleParameters = fcn_VD_processParameters((vehicleParametersFile), (figNum));
% end
% slow_method = toc;
% 
% % Do calculation with pre-calculation, FAST_MODE on
% tic;
% for ith_test = 1:Niterations
%     %%%%%%%%%%
%     % Call the function
%     vehicleParameters = fcn_VD_processParameters((vehicleParametersFile), (figNum));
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
