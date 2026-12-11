% script_test_mdl_VD_FirstOrderEngineModel.m
% tests the Simulink model mdl_VD_FirstOrderEngineModel (this release's
% copy, mdl_VD_FirstOrderEngineModel_R<release>_SLX), run through its
% wrapper fcn_VD_FirstOrderEngineModelSimulink. The wrapper's own test
% checks its inputs and outputs; this script checks the model: it agrees
% with its MATLAB twin (fcn_VD_FirstOrderEngineModelRK4), and a constant
% torque T settles at the speed T/B with the time constant J/B.

% REVISION HISTORY:
%
% As: script_test_mdl_VD_FirstOrderEngineModel
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_FirstOrderEngineModel
%   % * First write, as a placeholder (W038)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_FirstOrderEngineModel
%   % * Real cases (W001): a DEMO run, MATLAB twin agreement, the step
%   %   response checked by hand, and FAST mode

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

%% DEMO case: a 10 N-m torque step from rest
figNum = 10001;
titleString = sprintf('DEMO case: a 10 N-m torque step from rest');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% This release's copy of the model must exist on the path
modelName = ['mdl_VD_FirstOrderEngineModel_R' version('-release') '_SLX'];
assert(~isempty(which([modelName '.slx'])), 'No copy of mdl_VD_FirstOrderEngineModel for MATLAB release %s', version('-release'));

[deltaT, timeInterval, inputsVsTime, parameters] = fcn_INTERNAL_stepSettings();
[stateTrajectory, t, inputHistory] = fcn_VD_FirstOrderEngineModelSimulink(0, deltaT, ...
	timeInterval, inputsVsTime, parameters, (figNum));
sgtitle(titleString, 'Interpreter','none');

% Sizes: one row per time step, one state (engine speed)
assert(size(stateTrajectory,2)==1);
assert(isequal(size(t,1), size(stateTrajectory,1), size(inputHistory,1)));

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
titleString = sprintf('TEST case: the model agrees with fcn_VD_FirstOrderEngineModelRK4');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[deltaT, timeInterval, inputsVsTime, parameters] = fcn_INTERNAL_stepSettings();
statesSIM = fcn_VD_FirstOrderEngineModelSimulink(0, deltaT, timeInterval, inputsVsTime, parameters, (-1));
statesMAT = fcn_VD_FirstOrderEngineModelRK4(0, deltaT, timeInterval, inputsVsTime, parameters, (-1));
assert(isequal(size(statesSIM), size(statesMAT)));
assert(max(abs(statesSIM - statesMAT), [], 'all') < fcn_VD_getTestTolerances('MATLABvsSimulink'));

%% TEST case: the step response, by hand
figNum = 20002;
titleString = sprintf('TEST case: the step response, by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% J*dw/dt = T - B*w, from rest: w(t) = (T/B)*(1 - exp(-t*B/J))
[deltaT, timeInterval, inputsVsTime, parameters] = fcn_INTERNAL_stepSettings();
[statesSIM, t] = fcn_VD_FirstOrderEngineModelSimulink(0, deltaT, timeInterval, inputsVsTime, parameters, (-1));
torque = inputsVsTime(1,2);
exactSpeed = (torque/parameters.B)*(1 - exp(-t*parameters.B/parameters.J));
% RK4 at 0.01 s on a 0.8 s time constant is far closer than 1E-6 rad/s
assert(max(abs(statesSIM - exactSpeed)) < 1E-6);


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

[deltaT, timeInterval, inputsVsTime, parameters] = fcn_INTERNAL_stepSettings();
stateTrajectory = fcn_VD_FirstOrderEngineModelSimulink(0, deltaT, timeInterval, inputsVsTime, parameters, (-1));
assert(size(stateTrajectory,2)==1);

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

%% fcn_INTERNAL_stepSettings
function [deltaT, timeInterval, inputsVsTime, parameters] = fcn_INTERNAL_stepSettings()
% The settings the cases share: a constant 10 N-m torque for 5 s on an
% engine with J = 2 kg-m^2 and B = 2.5 N-m/(rad/s) (time constant 0.8 s,
% final speed 4 rad/s), 0.01 s steps
deltaT = 0.01; % s
timeInterval = [0 5]; % s
inputsVsTime = [0 10; 5 10]; % [s N-m]
parameters.J = 2;   % rotational inertia, kg-m^2
parameters.B = 2.5; % viscous drag, (N-m)/(rad/s)
end % Ends fcn_INTERNAL_stepSettings
