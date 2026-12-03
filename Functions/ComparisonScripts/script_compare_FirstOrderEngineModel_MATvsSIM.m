%% script_compare_FirstOrderEngineModel_MATvsSIM.m.m
% This script compares MATLAB with Simulink
% for the 1st order Engine Model

% REVISION HISTORY:
%
% 2026_09_02 by Sean Brennan, sbrennan@psu.edu
% - First write of function
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_FirstOrderEngineModel_MATvsSIM
%   % * Added the MATLAB vs Simulink assert (fcn_VD_getTestTolerances);
%   %   before, the script only checked sizes (W037)
%   % * Comment names the state omegaMotor (README C6; VDCore D110)


% TO-DO:
% - 2026_09_02 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)

%% Prepare the workspace
close all; % close all the plots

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

%% DEMO case: basic call
figNum = 10001;
titleString = sprintf('DEMO case: basic call');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set the simulation time/state arguments
initialStates = 0; % [omegaMotor] in [rad/sec]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 4.5;
timeInterval = [startTime endTime];  % Units are [sec]

% Set up inputs
simulationTimes = (startTime:deltaT:endTime)';
torque_amplitude_Nm = 400; % Newton-meters

% % Set up a sinewave input
% Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
% inputsVsTime = [simulationTimes torque_amplitude_Nm*pi/180*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]

% Set up a step input
stepTorqueInput = ones(length(simulationTimes),1);
stepTorqueInput(1,1) = 0;
inputsVsTime = [simulationTimes torque_amplitude_Nm*stepTorqueInput]; % [times torques]

% Set up parameters
clear parameters
parameters.J = 2;  % J is the rotational inertia of the vehicle, in kg-m^2
parameters.B = 2.5; % B is the rotational viscous drag, in (N-m)/(rad/sec)

% Call the MATLAB RK4 function
[stateTrajectoryMATLAB, tMATLAB, steeringUsedMATLAB] = ...
	fcn_VD_FirstOrderEngineModelRK4(initialStates, deltaT, ...
	timeInterval, inputsVsTime, parameters, (-1));

% Call the Simulink runing RK4 solver
[stateTrajectorySimulink, tSimulink, steeringUsedSimulink] = ...
	fcn_VD_FirstOrderEngineModelSimulink(initialStates, deltaT, ...
	timeInterval, inputsVsTime, parameters, (-1));
sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(stateTrajectoryMATLAB));
assert(isnumeric(stateTrajectorySimulink));
assert(isnumeric(tMATLAB));
assert(isnumeric(tSimulink));
assert(isnumeric(steeringUsedMATLAB));
assert(isnumeric(steeringUsedSimulink));

% Check variable sizes
assert(size(stateTrajectoryMATLAB,1)==size(stateTrajectorySimulink,1));
assert(size(stateTrajectoryMATLAB,2)==size(stateTrajectorySimulink,2));

assert(size(tMATLAB,1)==size(stateTrajectoryMATLAB,1));
assert(size(tMATLAB,1)==size(tSimulink,1));
assert(size(tMATLAB,2)==1);
assert(size(steeringUsedMATLAB,1)==size(stateTrajectoryMATLAB,1));
assert(size(steeringUsedMATLAB,1)==size(steeringUsedSimulink,1));
assert(size(steeringUsedMATLAB,2)==1);

% Check variable values: MATLAB and Simulink must agree (README guideline D2)
maxDifference = max([max(abs(stateTrajectoryMATLAB - stateTrajectorySimulink), [], 'all'); ...
	max(abs(steeringUsedMATLAB - steeringUsedSimulink))]);
fprintf(1,'Max difference MATLAB vs Simulink, state and input: %.3e\n', maxDifference);
assert(maxDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));

figure(figNum);
subplot(4,1,1)
hold on;
h_plot = plot(tMATLAB,steeringUsedMATLAB(:,1),'-', 'LineWidth',5);
set(h_plot,'DisplayName','Input (MATLAB RK4)')
h_plot = plot(tMATLAB,steeringUsedSimulink(:,1),'-');
set(h_plot,'DisplayName','Input (Simulink)')
xlabel('Time [s]','Interpreter','Latex','Fontsize',18)
ylabel('Input Torque [N-m]','Interpreter','Latex','Fontsize',18)
grid on
legend;

subplot(4,1,2)
hold on;
h_plot = plot(tMATLAB,stateTrajectoryMATLAB(:,1),'-', 'LineWidth',5);
set(h_plot,'DisplayName','Engine Rotational Speed (MATLAB RK4)')
h_plot = plot(tMATLAB,stateTrajectorySimulink(:,1),'-');
set(h_plot,'DisplayName','Input (Simulink)')
xlabel('Time [s]','Interpreter','Latex','Fontsize',18)
ylabel('Engine Speed [rad/sec]','Interpreter','Latex','Fontsize',18)
grid on
legend;

subplot(4,1,3)
hold on;
h_plot = plot(tMATLAB,abs(steeringUsedMATLAB(:,1) - steeringUsedSimulink(:,1)),'-', 'LineWidth',5);
set(h_plot,'DisplayName','Absolute input difference abs(MATLAB - Simulink)')
xlabel('Time [s]','Interpreter','Latex','Fontsize',18)
ylabel('Error [N-m]','Interpreter','Latex','Fontsize',18)
grid on
legend;

subplot(4,1,4)
hold on;
h_plot = plot(tMATLAB,abs(stateTrajectoryMATLAB(:,1) - stateTrajectorySimulink(:,1)),'-', 'LineWidth',5);
set(h_plot,'DisplayName','Absolute prediction difference abs(MATLAB - Simulink)')
xlabel('Time [s]','Interpreter','Latex','Fontsize',18)
ylabel('Error [rad/sec]','Interpreter','Latex','Fontsize',18)
grid on
legend;

sgtitle('First Order Engine Model Comparing MATLAB and Simulink RK4')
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

% %% Basic example - NO FIGURE
% figNum = 80001;
% fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
% figure(figNum); close(figNum);
%
% % Set the simulation time/state arguments
% initialStates = [0 0 0]; % [X Y phi] in [m],[m],[rad]
% deltaT = 0.01; % Units are [sec]
% startTime = 0;
% endTime = 4.5;
% timeInterval = [startTime endTime];  % Units are [sec]
%
% % Set up inputs
% steering_amplitude_degrees = 2; % 2 degrees of steering amplitude for input sinewave
% Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
% simulationTimes = (startTime:deltaT:endTime)';
% inputsVsTime = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]
%
% % Set up parameters
% U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)
%
% % Call the function
% [stateTrajectory, t, steeringUsed] = ...
% fcn_VD_FirstOrderEngineModelRK4(initialStates, deltaT, ...
% timeInterval, inputsVsTime, U, ([]));
%
% % sgtitle(titleString, 'Interpreter','none');
%
% % Check variable types
% assert(isnumeric(stateTrajectory));
% assert(isnumeric(t));
% assert(isnumeric(steeringUsed));
%
% % Check variable sizes
% assert(size(stateTrajectory,1)>=1);
% assert(size(stateTrajectory,2)==3);
% assert(size(t,1)==size(stateTrajectory,1));
% assert(size(t,2)==1);
% assert(size(steeringUsed,1)==size(stateTrajectory,1));
% assert(size(steeringUsed,2)==1);
%
% % Check variable values
% % (too complex to check)
%
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
%
%
% %% Basic fast mode - NO FIGURE, FAST MODE
% figNum = 80002;
% fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
% figure(figNum); close(figNum);
%
% % Set the simulation time/state arguments
% initialStates = [0 0 0]; % [X Y phi] in [m],[m],[rad]
% deltaT = 0.01; % Units are [sec]
% startTime = 0;
% endTime = 4.5;
% timeInterval = [startTime endTime];  % Units are [sec]
%
% % Set up inputs
% steering_amplitude_degrees = 2; % 2 degrees of steering amplitude for input sinewave
% Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
% simulationTimes = (startTime:deltaT:endTime)';
% inputsVsTime = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]
%
% % Set up parameters
% U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)
%
% % Call the function
% [stateTrajectory, t, steeringUsed] = ...
% fcn_VD_FirstOrderEngineModelRK4(initialStates, deltaT, ...
% timeInterval, inputsVsTime, U, (-1));
%
% % sgtitle(titleString, 'Interpreter','none');
%
% % Check variable types
% assert(isnumeric(stateTrajectory));
% assert(isnumeric(t));
% assert(isnumeric(steeringUsed));
%
% % Check variable sizes
% assert(size(stateTrajectory,1)>=1);
% assert(size(stateTrajectory,2)==3);
% assert(size(t,1)==size(stateTrajectory,1));
% assert(size(t,2)==1);
% assert(size(steeringUsed,1)==size(stateTrajectory,1));
% assert(size(steeringUsed,2)==1);
%
% % Check variable values
% % (too complex to check)
%
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
%
%
% %% Compare speeds of pre-calculation versus post-calculation versus a fast variant
% figNum = 80003;
% fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
% figure(figNum);
% close(figNum);
%
% % Set the simulation time/state arguments
% initialStates = [0 0 0]; % [X Y phi] in [m],[m],[rad]
% deltaT = 0.01; % Units are [sec]
% startTime = 0;
% endTime = 4.5;
% timeInterval = [startTime endTime];  % Units are [sec]
%
% % Set up inputs
% steering_amplitude_degrees = 2; % 2 degrees of steering amplitude for input sinewave
% Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
% simulationTimes = (startTime:deltaT:endTime)';
% inputsVsTime = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]
%
% % Set up parameters
% U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)
%
% Niterations = 50;
%
% % Do calculation without pre-calculation
% tic;
% for ith_test = 1:Niterations
% 	% Call the function
% 	[stateTrajectory, t, steeringUsed] = ...
% 		fcn_VD_FirstOrderEngineModelRK4(initialStates, deltaT, ...
% 		timeInterval, inputsVsTime, U, ([]));
% end
% slow_method = toc;
%
% % Do calculation with pre-calculation, FAST_MODE on
% tic;
% for ith_test = 1:Niterations
% 	% Call the function
% 	[stateTrajectory, t, steeringUsed] = ...
% 		fcn_VD_FirstOrderEngineModelRK4(initialStates, deltaT, ...
% 		timeInterval, inputsVsTime, U, (-1));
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


