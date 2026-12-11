% script_test_mdl_VD_st2dof.m
% tests the Simulink model mdl_VD_st2dof (this release's copy,
% mdl_VD_st2dof_R<release>_SLX), run through its wrapper
% fcn_VD_st2dofSimulink. The wrapper's own test checks its inputs and
% outputs; this script checks the model: it agrees with its MATLAB twin
% (fcn_VD_st2dofRK4), drives straight at speed U when not steered, and
% turns left for positive steering.

% REVISION HISTORY:
%
% As: script_test_mdl_VD_st2dof
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st2dof
%   % * First write, as a placeholder (W038)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st2dof
%   % * Real cases (W001): a DEMO run, MATLAB twin agreement, a straight
%   %   line checked by hand, the sign of a turn, and FAST mode
%   % * States read by name (vehicle.Y), not by column number (W006)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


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

%% DEMO case: one period of sine steering, the standard Prius
figNum = 10001;
titleString = sprintf('DEMO case: one period of sine steering, the standard Prius');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% This release's copy of the model must exist on the path
modelName = ['mdl_VD_st2dof_R' version('-release') '_SLX'];
assert(~isempty(which([modelName '.slx'])), 'No copy of mdl_VD_st2dof for MATLAB release %s', version('-release'));

[vehicleParameters, U, deltaT, timeInterval, inputsVsTime] = fcn_INTERNAL_sineSteerSettings();
[stateTrajectory, t, steeringUsed] = fcn_VD_st2dofSimulink([0 0 0 0 0], deltaT, ...
	timeInterval, inputsVsTime, vehicleParameters, U, (figNum));
sgtitle(titleString, 'Interpreter','none');

% Sizes: one row per time step, [V r X Y Phi]
assert(size(stateTrajectory,2)==5);
assert(isequal(size(t,1), size(stateTrajectory,1), size(steeringUsed,1)));
% The car moves forward
vehicle = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);   % the states by name
assert(vehicle.X(end) > 0);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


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

%% TEST case: the model agrees with its MATLAB twin
figNum = 20001;
titleString = sprintf('TEST case: the model agrees with fcn_VD_st2dofRK4');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, timeInterval, inputsVsTime] = fcn_INTERNAL_sineSteerSettings();
statesSIM = fcn_VD_st2dofSimulink([0 0 0 0 0], deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (-1));
statesMAT = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (-1));
assert(isequal(size(statesSIM), size(statesMAT)));
assert(max(abs(statesSIM - statesMAT), [], 'all') < fcn_VD_getTestTolerances('MATLABvsSimulink'));

%% TEST case: no steering drives straight, at speed U
figNum = 20002;
titleString = sprintf('TEST case: no steering drives straight, at speed U');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT] = fcn_INTERNAL_sineSteerSettings();
noSteering = [0 0; 5 0];
statesSIM = fcn_VD_st2dofSimulink([0 0 0 0 0], deltaT, [0 5], noSteering, vehicleParameters, U, (-1));
% X = U*t; lateral velocity, yaw rate, Y and yaw stay zero
vehicle = fcn_VD_statesToStruct(statesSIM, 'st2dof', FigNum=-1);
assert(abs(vehicle.X(end) - U*5) < 1E-9);
assert(max(abs([vehicle.V vehicle.r vehicle.Y vehicle.Phi]), [], 'all') < 1E-12);

%% TEST case: positive steering turns left (C2 signs)
figNum = 20003;
titleString = sprintf('TEST case: positive steering turns left');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT] = fcn_INTERNAL_sineSteerSettings();
constantLeftSteering = [0 1*pi/180; 3 1*pi/180];
statesSIM = fcn_VD_st2dofSimulink([0 0 0 0 0], deltaT, [0 3], constantLeftSteering, vehicleParameters, U, (-1));
vehicle = fcn_VD_statesToStruct(statesSIM, 'st2dof', FigNum=-1);
assert(vehicle.r(end) > 0); % yaw rate counterclockwise
assert(vehicle.Y(end) > 0); % moved left (+Y)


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
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

[vehicleParameters, U, deltaT, timeInterval, inputsVsTime] = fcn_INTERNAL_sineSteerSettings();
stateTrajectory = fcn_VD_st2dofSimulink([0 0 0 0 0], deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (-1));
assert(size(stateTrajectory,2)==5);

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

%% fcn_INTERNAL_sineSteerSettings
function [vehicleParameters, U, deltaT, timeInterval, inputsVsTime] = fcn_INTERNAL_sineSteerSettings()
% The settings the cases share: the standard Prius at its standard speed
% and time step (fcn_VD_fillStandardTestCase), one 3-second period of
% 2-degree sine steering
standardCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = standardCase.VehicleParameters;
U = standardCase.U;
deltaT = standardCase.DeltaT;
timeInterval = [0 4.5]; % s
simulationTimes = (0:deltaT:4.5)';
inputsVsTime = [simulationTimes (2*pi/180)*sin((2*pi/3)*simulationTimes)]; % [s rad]
end % Ends fcn_INTERNAL_sineSteerSettings
