% script_test_fcn_VD_dt7dofCheckWheelOrder.m
% tests fcn_VD_dt7dofCheckWheelOrder.m
%
% Run from the repo root (the data is loaded as Data/...).

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofCheckWheelOrder
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofCheckWheelOrder
%   % * First write (W018, D219): dt7dof's wheels, MATLAB and Simulink,
%   %   found where its header says they are

% TO-DO:
%
% (none)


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

%% DEMO case: which wheel is which in the MATLAB dt7dof model
figNum = 10001;
titleString = sprintf('DEMO case: brake, then steer, each wheel alone; name it from the body forces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Input: the Prius's parameters
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
report = fcn_VD_dt7dofCheckWheelOrder(vehicleParameters);

% Check variable types and sizes
assert(isstruct(report) && all(isfield(report, {'ModelOrder','WheelLabels','Signatures','BrakeForces','SteerForces','SpinSlowed','IsCorrect'})));
assert(isequal(size(report.BrakeForces), [4 3]) && isequal(size(report.SteerForces), [4 3]));

% Check variable values: each slot is the wheel the model's header says
for ith_wheel = 1:4
	fprintf(1,'   slot %d (%s): %s -> %s\n', ith_wheel, report.ModelOrder(ith_wheel), report.Signatures(ith_wheel), report.WheelLabels(ith_wheel));
end
assert(isequal(report.WheelLabels, report.ModelOrder));
assert(isequal(report.SpinSlowed, (1:4)'));
assert(report.IsCorrect);


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: the Simulink model's wheels (braking: the side, and the spin)
figNum = 20001;
titleString = sprintf('TEST case: mdl_VD_dt7dofModel, braking each wheel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

report = fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, Source="simulink");
assert(isequal(report.WheelLabels, ["left"; "right"; "left"; "right"]));
assert(isequal(report.SpinSlowed, (1:4)'));
assert(report.IsCorrect);

%% TEST case: a vehicle already in brush form gives the same answer
figNum = 20002;
titleString = sprintf('TEST case: a brush-model vehicle structure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
reportBrush = fcn_VD_dt7dofCheckWheelOrder(vehicle);
assert(isequal(reportBrush.WheelLabels, ["FL"; "FR"; "RL"; "RR"]));


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

reportSlow = fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

reportFast = fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, FigNum=-1);
assert(isequal(reportFast, reportSlow));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 10;
tic;
for ith_test = 1:Niterations
	fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, FigNum=-1);
end
fastTime = toc;
fprintf(1,'   Slow mode %.5f s per call, fast mode %.5f s per call\n', slowTime/Niterations, fastTime/Niterations);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
	%% Not a structure
	fcn_VD_dt7dofCheckWheelOrder(1380);

	%% An unknown source
	fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, Source="carsim");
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

% (none)
