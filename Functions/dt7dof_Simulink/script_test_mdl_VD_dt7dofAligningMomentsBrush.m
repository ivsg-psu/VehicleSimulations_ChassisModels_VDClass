%% script_test_mdl_VD_dt7dofAligningMomentsBrush.m
% Plots the results of outputs of a simulink model: 'mdl_VD_dt7dofAligningMomentsBrush'
% It uses double-track vehicle model and brush tire model.

% REVISION HISTORY:
%
% 2021_07_03 by Satya Prasad, szm888@psu.edu
% - First write of function
%
% 2025_12_29 by Sean Brennan, sbrennan@psu.edu
% - Updated header formatting and comments
% - Updated tab stops
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Calls fcn_VD_setSimulinkFileFolders before sim, so Simulink's working
%   files (.slxc, slprj) go to a scratch folder, not the repository (W035)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofAligningMomentsBrush
%   % * Renamed from script_test_mdl_VD_dtAligningMomentBrush; tests mdl_VD_dt7dofAligningMomentsBrush (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofAligningMomentsBrush
%   % * The model's wheels are in README C5's order FL RL RR FR (W018,
%   %   D225: its Muxes and Demux rewired); vehicle.Ca follows
%   % * New check (the test had none; D228): normal forces match
%   %   fcn_VD_dt7dofNormalForces wheel by wheel; steering moves only
%   %   wheels 1 and 4; left and right slip angles relate as they must
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofAligningMomentsBrush
%   % * The model's subsystems are the shared dt7dof Subsystem References
%   %   (D231): load transfer uses the previous step's acceleration (D233;
%   %   the check compares with that), and the contact patch comes from
%   %   vehicle.contact_patch_length, as in the MATLAB functions (D235)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofAligningMomentsBrush
%   % * The wheels brake and drive: a new input, wheel_slips; new check 4,
%   %   the moments match fcn_VD_dt7dofAligningMomentsBrush (W141)

% TO-DO:
% - 2025_12_29 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)


%% Prep the workspace
close all; % close all the plots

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
%% Define vehicle properties
% Define a MATLAB structure that specifies the physical values for a vehicle.
% For convenience, we ask that you call this stucture 'vehicle'.
vehicle.m   = 1600; % mass (kg)
vehicle.Izz = 2500; % mass moment of inertia (kg m^2)
vehicle.Iw  = 1.2; % mass moment of inertia of a wheel (kg m^2)
vehicle.Re  = 0.32; % effective radius of a wheel (m)
vehicle.a   = 1.3; % length from front axle to CG (m)
vehicle.L   = 2.6; % wheelbase (m)
vehicle.b   = 1.3; % length from rear axle to CG (m)
vehicle.d   = 1.5; % track width (m)
vehicle.h_cg = 0.42; % height of the cg (m)
vehicle.Ca  = [95000; 110000; 110000; 95000]; % wheel cornering stiffnesses, FL RL RR FR (README C5)
vehicle.Cx  = [65000; 65000; 65000; 65000]; % longitudinal stiffnesses

vehicle.contact_patch_length = 0.15; % the contact patch's full length (m); one fact for every block (D235)

%% Define load transfer conditions
vdParam.longitudinalTransfer = 1;
if vdParam.longitudinalTransfer
    vdParam.lateralTransfer = 1;
else
    vdParam.lateralTransfer = 0;
end

%% Define inputs to the vehicle model
U = 24.59; % longitudinal velocity [m/s]
V = 0; % lateral velocity [m/s]
r = 0.5; % yaw rate [rad/s]
steering_amplitude = 2*pi/180; % front steering angle [rad]
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
acceleration = [2, 0.5]; % acceleration
friction_coefficient = [0.9, 0.9, 0.9, 0.9];
wheel_slips = [-0.05; 0.02; -0.01; -0.3]; % (R omega - V)/V at FL RL RR FR, held for the whole run: braking and driving (W141)
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements

% Define items used to determine how long to run sim, number of time points, etc.
TotalTime = 5; % This is how long the simulation will run. Usually 1.5 times the period is enough.
deltaT = 0.01; % simulation step size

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
% Run the simulation in SIMULINK
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
sim('mdl_VD_dt7dofAligningMomentsBrush.slx', TotalTime);

%% Check the wheel order: FL RL RR FR (README C5; W018)
% The model makes its own speeds and accelerations, so the checks use the
% blocks' own settings and how the four wheels relate to each other.
tolerance = 1e-9;
% 1. Normal forces: the accelerations are two sine waves; rebuild them from
%    the Sine Wave blocks' settings and compare, wheel by wheel, with
%    fcn_VD_dt7dofNormalForces (which lists its wheels FL RL RR FR).
sineBlocks = {'mdl_VD_dt7dofAligningMomentsBrush/State Input/Sine Wave1', 'mdl_VD_dt7dofAligningMomentsBrush/State Input/Sine Wave2'};
sineValues = zeros(numel(time), 2);
for ith_sine = 1:2
	sineAmplitude = eval(get_param(sineBlocks{ith_sine}, 'Amplitude'));
	sineFrequency = eval(get_param(sineBlocks{ith_sine}, 'Frequency'));
	sinePhase     = eval(get_param(sineBlocks{ith_sine}, 'Phase'));
	sineBias      = eval(get_param(sineBlocks{ith_sine}, 'Bias'));
	sineValues(:,ith_sine) = sineAmplitude*sin(sineFrequency*time + sinePhase) + sineBias;
end
sineValues = [0 0; sineValues(1:end-1,:)];   % load transfer uses the previous step's acceleration, as fcn_VD_dt7dofDerivatives does (D233)
expectedFz = zeros(numel(time), 4);
for ith_time = 1:numel(time)
	expectedFz(ith_time,:) = fcn_VD_dt7dofNormalForces(sineValues(ith_time,:)', vehicle, road_properties, 'both')';
end
assert(max(abs(Fz - expectedFz), [], 'all') < 1e-6*max(abs(expectedFz), [], 'all'), ...
	'Normal forces differ from fcn_VD_dt7dofNormalForces (wheel order FL RL RR FR?)');
% 2. Front or rear: run again with no steering. Steering changes only the
%    front wheels' (1 and 4) slip angles, both by the same angle.
alphaSteered = alpha; FzSteered = Fz; MzSteered = Mz;
steeringAmplitudeUsed = steering_amplitude;
steering_amplitude = 0;
sim('mdl_VD_dt7dofAligningMomentsBrush.slx', TotalTime);
alphaNoSteer = alpha;
steering_amplitude = steeringAmplitudeUsed;
alpha = alphaSteered; Fz = FzSteered; Mz = MzSteered;
steerEffect = alphaSteered - alphaNoSteer;
assert(max(abs(steerEffect(:,[2 3])), [], 'all') < tolerance, 'Steering changed wheels 2 or 3, which should be the rear wheels (RL RR)');
assert(max(abs(steerEffect(:,1) - steerEffect(:,4))) < tolerance, 'Wheels 1 and 4 (FL FR) do not steer together');
assert(max(abs(steerEffect(:,1))) > 0.5*steeringAmplitudeUsed, 'Wheels 1 and 4 (FL FR) do not steer');
% 3. Left or right: with no steering, tan(slip) = lateral / longitudinal
%    speed at each wheel; left wheels share U - d*r/2 and right wheels
%    U + d*r/2, so tan(a1)/tan(a4) = tan(a2)/tan(a3).
tanSlip = tan(alphaNoSteer);
usableRows = all(abs(tanSlip) > 1e-4, 2);
assert(sum(usableRows) > 10, 'Too few times with slip on every wheel to check left and right');
crossFront = tanSlip(usableRows,1).*tanSlip(usableRows,3);
crossRear  = tanSlip(usableRows,4).*tanSlip(usableRows,2);
assert(max(abs(crossFront - crossRear)./abs(crossFront)) < 1e-9, 'Left and right slip angles are swapped on one axle (expected FL RL RR FR)');

% 4. The aligning moments match the MATLAB function, wheel slip included (W141)
vehicle.friction_ratio = 1;
expectedMz = zeros(numel(time), 4);
for ith_time = 1:numel(time)
	expectedMz(ith_time,:) = fcn_VD_dt7dofAligningMomentsBrush(alpha(ith_time,:)', Fz(ith_time,:)', friction_coefficient', vehicle, wheel_slips)';
end
assert(max(abs(Mz - expectedMz), [], 'all') < 1e-9*max(abs(expectedMz), [], 'all'), 'Aligning moments differ from fcn_VD_dt7dofAligningMomentsBrush');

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
fcn_VD_plotTimeSlipAngle(time, alpha);
fcn_VD_plotTimeNormalForce(time, Fz);

fcn_VD_plotTimeAligningMoment(time, Mz);