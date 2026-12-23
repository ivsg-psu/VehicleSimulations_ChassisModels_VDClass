% script_test_mdl_VD_st2dofSlipAngles.m
% tests the Simulink model mdl_VD_st2dofSlipAngles (this release's copy,
% mdl_VD_st2dofSlipAngles_R<release>_SLX): the front and rear slip angles
% of the single-track model, for a given speed, lateral velocity, yaw rate
% and front steering angle. Checks that it agrees with its MATLAB twin
% (fcn_VD_st2dofSlipAngles, linear form) and with the formulas worked by
% hand. The model has no wrapper function, so it is staged here with
% Simulink.SimulationInput (nothing read from the base workspace).

% REVISION HISTORY:
%
% As: script_test_mdl_VD_st2dofSlipAngles
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st2dofSlipAngles
%   % * First write, as a placeholder (W038)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st2dofSlipAngles
%   % * Real cases (W001): a DEMO run, MATLAB twin agreement, and the
%   %   slip angles checked by hand
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st2dofSlipAngles
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)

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

%% DEMO case: slip angles under sine steering
figNum = 10001;
titleString = sprintf('DEMO case: slip angles under sine steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% This release's copy of the model must exist on the path
modelName = ['mdl_VD_st2dofSlipAngles_R' version('-release') '_SLX'];
assert(~isempty(which([modelName '.slx'])), 'No copy of mdl_VD_st2dofSlipAngles for MATLAB release %s', version('-release'));

settings = fcn_INTERNAL_sharedSettings();
[slipAnglesSIM, t] = fcn_INTERNAL_runModel(settings);

% Sizes: one row per time step, [front rear]
assert(isequal(size(slipAnglesSIM), [size(settings.inputsVsTime,1) 2]));
assert(isequal(size(t,1), size(slipAnglesSIM,1)));

figHandle = figure(figNum); clf;
axesHandle = axes(figHandle);
plot(axesHandle, t, slipAnglesSIM*180/pi, 'LineWidth', 1.5);
grid(axesHandle, 'on');
legend(axesHandle, 'front', 'rear', 'Location', 'best');
xlabel(axesHandle, 'Time [s]'); ylabel(axesHandle, 'Slip angle [deg]');
title(axesHandle, titleString, 'Interpreter','none');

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
titleString = sprintf('TEST case: the model agrees with fcn_VD_st2dofSlipAngles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

settings = fcn_INTERNAL_sharedSettings();
slipAnglesSIM = fcn_INTERNAL_runModel(settings);
Nsteps = size(settings.inputsVsTime,1);
slipAnglesMAT = zeros(Nsteps,2);
for ith_step = 1:Nsteps
	steeringAngles = [settings.inputsVsTime(ith_step,2) 0];
	slipAnglesMAT(ith_step,:) = fcn_VD_st2dofSlipAngles(settings.U, settings.V, settings.r, ...
		steeringAngles, settings.vehicleParameters, 1, (-1)); % 1: the linear form
end
assert(max(abs(slipAnglesSIM - slipAnglesMAT), [], 'all') < fcn_VD_getTestTolerances('MATLABvsSimulink'));

%% TEST case: the slip angles, by hand
figNum = 20002;
titleString = sprintf('TEST case: the slip angles, by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Linear single-track slip angles (README C2 signs):
%   front: (V + a*r)/U - delta,   rear: (V - b*r)/U
settings = fcn_INTERNAL_sharedSettings();
slipAnglesSIM = fcn_INTERNAL_runModel(settings);
a = settings.parameters.a;
b = settings.parameters.b;
delta = settings.inputsVsTime(:,2);
frontByHand = (settings.V + a*settings.r)/settings.U - delta;
rearByHand = (settings.V - b*settings.r)/settings.U*ones(size(delta));
assert(max(abs(slipAnglesSIM - [frontByHand rearByHand]), [], 'all') < 1E-12);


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

% (none: the model has no wrapper function, so there is no fast mode)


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

%% fcn_INTERNAL_sharedSettings
function settings = fcn_INTERNAL_sharedSettings()
% The settings the cases share: the Prius, at 20 m/s with 2 m/s lateral
% velocity and 5 deg/s yaw rate, under 10-degree sine steering for 4.5 s
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
settings.vehicleParameters = fcn_VD_getStudentVehicle(vehicleParametersFile, (-1));
settings.U = 20;          % m/s
settings.V = 2;           % m/s
settings.r = 5*pi/180;    % rad/s
settings.deltaT = 0.01;   % s
simulationTimes = (0:settings.deltaT:4.5)';
settings.inputsVsTime = [simulationTimes (10*pi/180)*sin((2*pi/3)*simulationTimes)]; % [s rad]
b = settings.vehicleParameters.DistancesCGFromRearAxle;
settings.parameters.a = settings.vehicleParameters.DistancesWheelbase - b;
settings.parameters.b = b;
end % Ends fcn_INTERNAL_sharedSettings

%% fcn_INTERNAL_runModel
function [slipAngles, t] = fcn_INTERNAL_runModel(settings)
% Runs this release's copy of the model with every variable it reads
% staged by setVariable, and returns [front rear] slip angles and the times
modelName = ['mdl_VD_st2dofSlipAngles_R' version('-release') '_SLX'];
fcn_VD_reloadIfStale(modelName); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
simulationInput = Simulink.SimulationInput(modelName);
simulationInput = simulationInput.setVariable('U', settings.U);
simulationInput = simulationInput.setVariable('V', settings.V);
simulationInput = simulationInput.setVariable('r', settings.r);
simulationInput = simulationInput.setVariable('initialStates', [0 0 0]);
simulationInput = simulationInput.setVariable('startTime', settings.inputsVsTime(1,1));
simulationInput = simulationInput.setVariable('endTime', settings.inputsVsTime(end,1));
simulationInput = simulationInput.setVariable('deltaT', settings.deltaT);
simulationInput = simulationInput.setVariable('inputsVsTime', settings.inputsVsTime);
simulationInput = simulationInput.setVariable('parameters', settings.parameters);
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
simulationOutput = sim(simulationInput);
t = simulationOutput.simTime;
slipAngles = [simulationOutput.alphaFront simulationOutput.alphaRear];
end % Ends fcn_INTERNAL_runModel
