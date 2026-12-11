%% script_test_fcn_VD_kinematicBicycleRK4_manyVehicles
% This scripts test the model 'fcn_VD_kinematicBicycleModel' across many
% vehicles

% REVISION HISTORY:
%
% 2026_01_26 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_kinematicBicycleModel_manyVehiclesRK4
%  % * First write of function, 
%  % * Using fcn_VD_bicycle2dofModel as starter
%
% 2026_09_03 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_kinematicBicycleModel_manyVehiclesRK4
%   % * Updated the function inputs for consistency between functions
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_kinematicBicycleRK4_manyVehicles
%   % * Renamed from script_test_fcn_VD_kinematicBicycleModel_manyVehiclesRK4 (W043, D066)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_kinematicBicycleRK4_manyVehicles
%   % * States read by name (vehicle.X), not by column number (W006)

% TO-DO:
% - 2026_01_26 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)

%% Prep the workspace
close all;  % close all the plots

%% Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _       
%  |_   _|                 | |      
%    | |  _ __  _ __  _   _| |_ ___ 
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |                  
%              |_| 
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Set the simulation time/state arguments
initialStates = [0 0 0]; % [X Y phi] in [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 4.5;
timeInterval = [startTime endTime];  % Units are [sec]
simulationTimes = (startTime:deltaT:endTime)';
N_timeSteps = length(simulationTimes);

% Set up inputs
steering_amplitude_degrees = 20; % 2 degrees of steering amplitude for input sinewave
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
simulationTimes = (startTime:deltaT:endTime)';
steeringAndTimeInputs = [simulationTimes steering_amplitude_degrees*pi/180*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]

% Set up parameters
clear parameters
parameters.U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)
parameters.L = 2.5; % wheelbase in meters


%% Fill in the vehicle parameters. 
% Use a structure array so we can have several vehicles

% Approximately a Ford Taurus
clear vehicles
vehicles(1).m          = 1031.9; % kg
vehicles(1).Izz         = 1850; % kg-m^2
vehicles(1).a          = 0.9271; % Distance from front axle to CG, in meters
vehicles(1).b          = 1.5621;  % Distance from rear axle to CG, in meters
vehicles(1).Caf        = 77500; % N/rad;
vehicles(1).Car	       = 116250; % N/rad;

% The number of vehicles is the length of the structure array
N_vehicles = length(vehicles);

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This runs the codes to predict core behavior within SIMULINK and MATLAB,
% looping through each vehicle.
% For this simulation set, the core behavior is
% V: lateral speed
% r: rotational rate of vehicle around z-axis

% Initialize all the arrays with Not-a-Number (nan). When plotting, any
% values that are nan will be left empty.
all_X   = nan(N_timeSteps,N_vehicles);
all_Y   = nan(N_timeSteps,N_vehicles);
all_phi = nan(N_timeSteps,N_vehicles);
all_t   = nan(N_timeSteps,N_vehicles);

% Loop through all the vehicles, simulating the trajectory of each within
% the for loop
for ith_vehicle = 1:N_vehicles
    % Print to the console which vehicle we are working on
    fprintf(1,'Working on vehicle: %d\n', ith_vehicle);
    
    %%%%%%
	%  RK4 in MATLAB Script
	% Call the function
	[stateTrajectory, t, steeringUsed] = ...
		fcn_VD_kinematicBicycleRK4(initialStates, deltaT, ...
		timeInterval, steeringAndTimeInputs, parameters, (-1));

	% Fill in the results to save
	vehicle = fcn_VD_statesToStruct(stateTrajectory, 'kinematicBicycle', FigNum=-1);   % the states by name
	all_t(:,ith_vehicle)   = t;
	all_X(:,ith_vehicle)   = vehicle.X;
	all_Y(:,ith_vehicle)   = vehicle.Y;
	all_phi(:,ith_vehicle) = vehicle.Phi;
end

%% Plot the results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____  _       _   _   _             
%  |  __ \| |     | | | | (_)            
%  | |__) | | ___ | |_| |_ _ _ __   __ _ 
%  |  ___/| |/ _ \| __| __| | '_ \ / _` |
%  | |    | | (_) | |_| |_| | | | | (_| |
%  |_|    |_|\___/ \__|\__|_|_| |_|\__, |
%                                   __/ |
%                                  |___/ 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Start the plotting. Both the plots for each situation should agree with 
% each other (otherwise the equations are not consistent)

figNum = 777;

indexToAttachLabel = (2==all_t);
% Loop through each of the vehicles
for ith_vehicle=1:N_vehicles
    trajectory = [all_X(:,ith_vehicle),all_Y(:,ith_vehicle)];

    % The XY Plots
    fcn_VD_plotTrajectory(trajectory,(figNum));
    text(all_X(indexToAttachLabel,ith_vehicle), all_Y(indexToAttachLabel,ith_vehicle), ...
        ['vehicle' num2str(ith_vehicle)]);
end

 
% % The Steering Input
% h4 = figure(66);
% hold on;
% set(h4,'Name','Steering Input')
% plot(t(:,ith_vehicle),df,'b');
% grid on;
% xlabel('Time (sec)'); 
% ylabel('Steering input (rad)');
% title('Steering Input');