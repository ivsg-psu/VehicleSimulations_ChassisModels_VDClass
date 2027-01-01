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
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofCheckWheelOrder
%   % * W018 stage 1 (D224): TEST 20002 probes fcn_VD_dt7dofRK4; the
%   %   Simulink case checks the new slot fields; sides follow ModelOrder
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofCheckWheelOrder
%   % * Section titles and header as in the IVSG template; same code (W189)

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

%% TEST case: the Simulink model's wheels (braking: the side, and the spin)
figNum = 20001;
titleString = sprintf('TEST case: mdl_VD_dt7dofModel, braking each wheel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

report = fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, Source="simulink");
expectedSides = repmat("right", 4, 1);
expectedSides(endsWith(report.ModelOrder, "L")) = "left";
assert(isequal(report.WheelLabels, expectedSides));
assert(isequal(report.SpinSlowed, (1:4)'));
assert(isequal(report.ForceSlot, (1:4)') && isequal(report.InputSlot, (1:4)'));
assert(isequal(report.FrictionSlot, (1:4)') && isequal(report.ParameterSlot, (1:4)'));
assert(report.IsCorrect);

%% TEST case: the public MATLAB entry point fcn_VD_dt7dofRK4 (W018 stage 1)
figNum = 20002;
titleString = sprintf('TEST case: fcn_VD_dt7dofRK4, braking each wheel; its inputs, outputs, friction and vehicle slots');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

reportRK4 = fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, Source="rk4");
for ith_wheel = 1:4
	fprintf(1,'   slot %d (%s): %s, force %d, input %d, friction %d, Cx %d\n', ith_wheel, reportRK4.ModelOrder(ith_wheel), ...
		reportRK4.WheelLabels(ith_wheel), reportRK4.ForceSlot(ith_wheel), reportRK4.InputSlot(ith_wheel), ...
		reportRK4.FrictionSlot(ith_wheel), reportRK4.ParameterSlot(ith_wheel));
end
assert(isequal(reportRK4.WheelLabels, expectedSides));
assert(isequal(reportRK4.SpinSlowed, (1:4)'));
assert(isequal(reportRK4.ForceSlot, (1:4)') && isequal(reportRK4.InputSlot, (1:4)'));
assert(isequal(reportRK4.FrictionSlot, (1:4)') && isequal(reportRK4.ParameterSlot, (1:4)'));
assert(reportRK4.IsCorrect);

% The two public entry points agree on the braking forces (same model,
% same solver steps: MATLAB = Simulink)
assert(max(abs(reportRK4.BrakeForces - report.BrakeForces), [], 'all') < 1e-3*max(abs(report.BrakeForces), [], 'all'));

%% TEST case: a vehicle already in brush form gives the same answer
figNum = 20003;
titleString = sprintf('TEST case: a brush-model vehicle structure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
reportBrush = fcn_VD_dt7dofCheckWheelOrder(vehicle);
assert(isequal(reportBrush.WheelLabels, reportBrush.ModelOrder));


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
assert(isequaln(reportFast, reportSlow));   % isequaln: the slot fields are NaN for Source "matlab"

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
