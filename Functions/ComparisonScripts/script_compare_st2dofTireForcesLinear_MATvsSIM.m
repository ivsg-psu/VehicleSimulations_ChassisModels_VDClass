%% script_compare_st2dofTireForcesLinear_MATvsSIM.m.m
% This script compares MATLAB function 'fcn_VD_st2dofTireForcesLinear' with Simulink
% model 'mdl_VD_st2dofTireForcesLinear_R2025b_SLX.slx'

% REVISION HISTORY:
%
% As: script_compare_dtTireForcesLinear_MATvsSIM
%
% 2026_11_11 by Sean Brennan, sbrennan@psu.edu
% - In script_compare_dtTireForcesLinear_MATvsSIM
%   % * First write of script
%   % * Used script_compare_st2dofSlipAngles_MATvsSIM as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st2dofTireForcesLinear_MATvsSIM
%   % * BUG FIX (W037): passed NEGATIVE cornering stiffnesses to the
%   %   Simulink model, which negates them itself, so Simulink gave the
%   %   opposite sign of MATLAB (the 1.5E+07 "error" in the plot). Now
%   %   positive, as everywhere else; MATLAB and Simulink agree.
%   % * The sweep was -90 to 90 RADIANS; now -90 to 90 degrees
%   % * Error plot label: force errors in N (said rad)
%   % * Added the MATLAB vs Simulink assert (fcn_VD_getTestTolerances)
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st2dofTireForcesLinear_MATvsSIM
%   % * Calls fcn_VD_setSimulinkFileFolders before sim, so Simulink's
%   %   working files (.slxc, slprj) go to a scratch folder, not the
%   %   repository (W035)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st2dofTireForcesLinear_MATvsSIM
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st2dofTireForcesLinear_MATvsSIM
%   % * BUG FIX (W080): the model's gain blocks read Caf and Car by name,
%   %   but they were passed only inside "parameters", so sim stopped
%   %   with "Invalid setting ... for parameter 'Gain'". Both are now
%   %   passed on their own too.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st2dofTireForcesLinear_MATvsSIM
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)

% TO-DO:
% - 2026_11_11 by Sean Brennan, sbrennan@psu.edu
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
initialStates = [0 0 0]; % [X Y phi] in [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;


% Set up inputs
anglesToSweepInRadians = (-90:90)'*pi/180; % -90 to 90 degrees, in radians (was -90 to 90 RADIANS)
Nangles = length(anglesToSweepInRadians(:,1));
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));

% Call the function
allLateralForcesMATLAB = zeros(Nangles,2);
for ith_angle = 1:Nangles
	thisAngle = anglesToSweepInRadians(ith_angle);
	slipAnglesInRadians = [thisAngle thisAngle];
	lateralForces = fcn_VD_st2dofTireForcesLinear(slipAnglesInRadians, vehicleParameters, (-1));
	allLateralForcesMATLAB(ith_angle,:) = lateralForces;
end

endTime = startTime+deltaT*(Nangles-1);

simulationTimes = (startTime:deltaT:endTime)';
alphasAndTimeInputs = [simulationTimes anglesToSweepInRadians]; % [times steering angles]
N_timeSteps = length(simulationTimes(:,1));

% Make sure the vectors are the right length
assert(isequal(N_timeSteps,Nangles));

% Call the Simulink runing RK4 solver
% Which model to use? Depends on the version
currentMATLABversion = version('-release');
modelToUse = cat(2,'mdl_VD_st2dofTireForcesLinear_R',currentMATLABversion,'_SLX.slx');

% Set the parameters for simulink (must be done since function variables
% are local and not automatically passed into the model)
% Pull out the parameters
L = vehicleParameters.DistancesWheelbase;
b = vehicleParameters.DistancesCGFromRearAxle;
a = L - b;
m = vehicleParameters.Mass; % mass in kg
Iz = vehicleParameters.Izz; % Inertia in kg-m^2
downForce = m*9.81; % Newtons
frontDownForce = (b/L)*downForce;
rearDownForce = (a/L)*downForce;


% Cornering stiffnesses are POSITIVE, as in fcn_VD_st2dofTireForcesLinear,
% fcn_VD_st2dofDerivatives and fcn_VD_st2dofSimulink; the model applies
% the minus sign itself (Fy = -C*alpha). Until 2026-12-02 this script
% passed -C, so Simulink gave the opposite sign of MATLAB (W037).
Caf = vehicleParameters.TireFrontCorneringCoefficient * frontDownForce; % Cornering stiffness of front axle, N/rad;
Car = vehicleParameters.TireRearCorneringCoefficient * rearDownForce; % Cornering stiffness of rear axle, N/rad;

parameters.Caf = Caf;
parameters.Car = Car;
inputsVsTime = alphasAndTimeInputs;

fcn_VD_reloadIfStale(erase(modelToUse, '.slx')); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
modelWithParameters = Simulink.SimulationInput(modelToUse); % Copies model from the one given into a "hold" model
modelWithParameters = modelWithParameters.setVariable('startTime', startTime);              % makes startTime available to model
modelWithParameters = modelWithParameters.setVariable('endTime', endTime);                  % makes endTime available to model
modelWithParameters = modelWithParameters.setVariable('deltaT', deltaT);                    % makes deltaT available to model
modelWithParameters = modelWithParameters.setVariable('inputsVsTime', inputsVsTime);        % makes inputsVsTime available to model
modelWithParameters = modelWithParameters.setVariable('parameters', parameters);            % makes parameters available to model
% The model's gain blocks read Caf and Car by name ("-Caf", "-Car"), not
% parameters.Caf, so both are passed on their own as well (W080)
modelWithParameters = modelWithParameters.setVariable('Caf', Caf);
modelWithParameters = modelWithParameters.setVariable('Car', Car);

% Run the simulation in SIMULINK
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
simout = sim(modelWithParameters);

% Save the results in a big array (for plotting in next part)
% Before saving, we need to check if the full vector is shorter than
% expected length of N_timeSteps
N_simSteps = length(simout.simTime);
if  N_simSteps~= N_timeSteps
	warning('More time was spent (N=%.0f time steps) than expected (expected %.0f time steps) in the simulation. Keeping only the expected time portion.', N_simSteps,N_timeSteps);
end

% Keep the shorter of either the actual length, or expected length:
shorter_index = min(N_timeSteps,N_simSteps);

% Initialize variables
stateTrajectory = nan(shorter_index,3);
t = nan(shorter_index,1);

% Fill in the results to save
t(:,1)                 = simout.simTime(1:shorter_index,1); % Update time
forceFrontSIMULINK     = simout.Fyf;
forceRearSIMULINK      = simout.Fyr;
allLateralForcesSIMULINK       = [forceFrontSIMULINK forceRearSIMULINK];

% The slip Plots
subplot(2,1,1);
hPlots = fcn_VD_plotTimeLateralTireForce(anglesToSweepInRadians*180/pi, allLateralForcesMATLAB, (figNum));

set(hPlots{1},'LineWidth',5,'Color',0.5*[0 0 1],'DisplayName','F, MATLAB');
set(hPlots{2},'LineWidth',5,'Color',0.5*[1 0 0],'DisplayName','R, MATLAB');
hold on;
hPlots = fcn_VD_plotTimeLateralTireForce(anglesToSweepInRadians*180/pi, allLateralForcesSIMULINK, (figNum));
set(hPlots{1},'LineWidth',1,'Color',1*[0 1 1],'DisplayName','F, SIMULINK');
set(hPlots{2},'LineWidth',1,'Color',1*[1 1 0],'DisplayName','R, SIMULINK');

subplot(2,1,2);
plot(anglesToSweepInRadians*180/pi, abs(allLateralForcesMATLAB(:,1) - allLateralForcesSIMULINK(:,1)),'DisplayName','Front lateral force');
hold on;
plot(anglesToSweepInRadians*180/pi, abs(allLateralForcesMATLAB(:,2) - allLateralForcesSIMULINK(:,2)),'DisplayName','Rear lateral force');
xlabel('Slip Angles [deg]','Interpreter','Latex','Fontsize',18)
ylabel('Force errors [N]','Interpreter','Latex','Fontsize',18)
grid on

% MATLAB and Simulink must agree (README guideline D2)
assert(isequal(size(allLateralForcesMATLAB), size(allLateralForcesSIMULINK)));
maxDifference = max(abs(allLateralForcesMATLAB - allLateralForcesSIMULINK), [], 'all');
fprintf(1,'Max difference MATLAB vs Simulink, lateral forces: %.3e N\n', maxDifference);
assert(maxDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));
% A positive slip angle gives a negative (rightward) force
assert(all(allLateralForcesMATLAB(anglesToSweepInRadians>0,:) < 0, 'all'));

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

% Check variable values
% (too complex to check)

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
% steeringAndTimeInputs = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]
% 
% % Set up parameters
% clear parameters
% parameters.U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)
% parameters.L = 2.5; % wheelbase in meters
%
% % Call the function
% [stateTrajectory, t, steeringUsed] = ...
% fcn_VD_kinematicBicycleRK4(initialStates, deltaT, ...
% timeInterval, steeringAndTimeInputs, U, ([]));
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
% steeringAndTimeInputs = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]
% 
% % Set up parameters
% clear parameters
% parameters.U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)
% parameters.L = 2.5; % wheelbase in meters
% 
% % Call the function
% [stateTrajectory, t, steeringUsed] = ...
% fcn_VD_kinematicBicycleRK4(initialStates, deltaT, ...
% timeInterval, steeringAndTimeInputs, U, (-1));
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
% steeringAndTimeInputs = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]
% 
% % Set up parameters
% clear parameters
% parameters.U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)
% parameters.L = 2.5; % wheelbase in meters
% 
% Niterations = 50;
% 
% % Do calculation without pre-calculation
% tic;
% for ith_test = 1:Niterations
% 	% Call the function
% 	[stateTrajectory, t, steeringUsed] = ...
% 		fcn_VD_kinematicBicycleRK4(initialStates, deltaT, ...
% 		timeInterval, steeringAndTimeInputs, U, ([]));
% end
% slow_method = toc;
% 
% % Do calculation with pre-calculation, FAST_MODE on
% tic;
% for ith_test = 1:Niterations
% 	% Call the function
% 	[stateTrajectory, t, steeringUsed] = ...
% 		fcn_VD_kinematicBicycleRK4(initialStates, deltaT, ...
% 		timeInterval, steeringAndTimeInputs, U, (-1));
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


