%% script_test_fcn_VD_st5dofAligningMomentsBrush.m
% This script tests MATLAB function 'fcn_VD_st5dofAligningMomentsBrush'

% REVISION HISTORY:
%
% 2021_08_13 by Satya Prasad, szm888@psu.edu
% - First write of function
%
% 2025_12_29 by Sean Brennan, sbrennan@psu.edu
% - Updated header formatting and comments
% - Updated tab stops
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_stAligningMomentBrush
%   % * The %% headings after "Prepare the workspace" are now plain
%   %   comments, so the calculation is one section: each %%
%   %   section used variables from the one before, and some
%   %   headings sat inside the for loop, so the sections failed
%   %   when run alone (fcn_DebugTools_testRepoForRelease runs them
%   %   one at a time). No code changed. VDCore W065.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_stAligningMomentBrush
%   % * New last section: odd symmetry in the slip angle (B001 fix,
%   %   D055), and agreement with fcn_VD_dtAligningMomentBrush.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofAligningMomentsBrush
%   % * Renamed from script_test_fcn_VD_stAligningMomentBrush (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofAligningMomentsBrush
%   % * New last section: a vehicle made by fcn_VD_brushModelParameters,
%   %   one patch length per axle (B006)

%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofAligningMomentsBrush
%   % * TEST case 20011: the moment with both slips against a sum over
%   %   the bristles, and against fcn_VD_tireBrush (W141)

% TO-DO:
% - 2025_12_29 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)

%% Prepare the workspace
close all; % close all the plots

% Inputs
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
% Define vehicle properties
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
vehicle.Ca  = 2*[95000; 110000]; % wheel cornering stiffnesses
vehicle.Cx  = 2*[65000; 65000]; % longitudinal stiffnesses

vehicle.contact_patch_length = 0.15;
vehicle.friction_ratio = 1;
vdParam.contactPatchLength = vehicle.contact_patch_length;

% Define load transfer conditions
type_of_transfer = 'longitudinal';
% type_of_transfer = 'default';

% Define inputs to the vehicle model
U = 24.59; % longitudinal velocity [m/s]
V = 0; % lateral velocity [m/s]
r = 0.5; % yaw rate [rad/s]
steering_amplitude = 2*pi/180; % front steering angle [rad]
% road properties
road_properties.grade = 0; road_properties.bank_angle = 0;
% acceleration
acceleration = [2, 0.5];
friction_coefficient = [0.9; 0.9];
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements

% Define items used to determine how long to run sim
TotalTime = 5; % This is how long the simulation will run.
deltaT = 0.01;
N_timeSteps = floor(TotalTime/deltaT)+1; % This is the number of time steps we should have

% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run the simulation in MATLAB
% variables to store outputs of Matlab simulation
matlab_Mz = nan(N_timeSteps,2);
matlab_time = nan(N_timeSteps,1);

counter = 1;
for t = 0:deltaT:TotalTime
    matlab_time(counter) = t;

    % Inputs
    delta_f = (1-1*(0<t-Period))*steering_amplitude*sin((2*pi/Period)*t); % front steering angle
    steering_angle = [delta_f; 0];

    Vx = abs(U*sin((0.5*pi/Period)*t + pi/2));
    Vy = V*sin((pi/Period)*t);
    yaw_rate = r*sin((2*pi/Period)*t);

    ax = acceleration(1)*sin(pi/Period*t);
    ay = acceleration(2)*sin(pi/Period*t);

    % Slips
    % Slip Angle/Lateral Slip
    slip_angle = fcn_VD_st5dofSlipAngles(Vx,Vy,yaw_rate,steering_angle,vehicle);

    % Normal Forces
    normal_force = fcn_VD_st5dofNormalForces([ax;ay],vehicle,road_properties,...
        type_of_transfer);

    % Aligning Moment
    aligning_moment = fcn_VD_st5dofAligningMomentsBrush(slip_angle,normal_force,...
        friction_coefficient,vehicle);

    matlab_Mz(counter,:) = aligning_moment';

    counter = counter+1;
end

% Plot results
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
fcn_VD_plotTimeAligningMoment(matlab_time,matlab_Mz);

%% TEST case: the moment is odd in the slip angle (B001 fixed)
% Turning the other way only flips the sign of the moment, and the
% single-track and double-track versions agree.
oddVehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
for slipDeg = [0.5 2 5 15]
	positiveMoment = fcn_VD_st5dofAligningMomentsBrush( slipDeg*pi/180*[1; 1], [4000; 3000], [0.9; 0.9], oddVehicle);
	negativeMoment = fcn_VD_st5dofAligningMomentsBrush(-slipDeg*pi/180*[1; 1], [4000; 3000], [0.9; 0.9], oddVehicle);
	assert(max(abs(positiveMoment + negativeMoment)) < 1E-9);
	doubleTrack = fcn_VD_dt7dofAligningMomentsBrush(-slipDeg*pi/180*ones(4,1), [4000; 4000; 3000; 3000], 0.9*ones(4,1), oddVehicle);
	assert(max(abs(negativeMoment - doubleTrack([1 3]))) < 1E-9);
end

%% TEST case: a vehicle from the parameter file (one patch length per axle, B006)
% The builder gives one contact-patch length and stiffness per axle (B006:
% the formula used to multiply as if the patch length were one number)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
builtVehicle = fcn_VD_brushModelParameters(loadedVehicle.vehicleParameters, Model="st5dof", FigNum=-1);
assert(numel(builtVehicle.contact_patch_length) == 2);
builtMoment = fcn_VD_st5dofAligningMomentsBrush([2; -1]*pi/180, [8500; 6800], [0.9; 0.9], builtVehicle);
assert(isequal(size(builtMoment), [2 1]) && all(isfinite(builtMoment)));
% Each axle gives what it gives alone, with its own patch length and stiffness
for ith_axle = 1:2
	oneAxle = struct('Ca', builtVehicle.Ca(ith_axle), 'friction_ratio', builtVehicle.friction_ratio, ...
		'contact_patch_length', builtVehicle.contact_patch_length(ith_axle));
	slipHere = [2; -1]*pi/180; loadHere = [8500; 6800];
	oneMoment = fcn_VD_st5dofAligningMomentsBrush(slipHere(ith_axle)*[1; 1], loadHere(ith_axle)*[1; 1], [0.9; 0.9], oneAxle);
	assert(abs(builtMoment(ith_axle) - oneMoment(1)) < 1E-9*max(1, abs(oneMoment(1))));
end

%% TEST case: with wheel slip too, the moment is the sum over the bristles (W141)
figNum = 20011;
titleString = sprintf('TEST case: both slips, against a sum over the bristles (W141)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Each bristle of the patch is followed from the front edge to the rear: it
% grips until its force passes the static friction, then it slides. No
% formula from the function is used.
oneTire = ones(2,1);
bristleVehicle = struct('Ca', 32000, 'Cx', 73000, 'contact_patch_length', 0.18);
normalForce = 4000; friction = 0.8;
largestGap = 0;
for frictionRatio = [1 0.7]
	bristleVehicle.friction_ratio = frictionRatio;
	for slipAngle = [-0.15 -0.03 0.01 0.07 0.2]
		for wheelSlip = [-0.99 -0.3 -0.05 -0.01 0 0.03 0.2]
			moment = fcn_VD_st5dofAligningMomentsBrush(slipAngle*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle, wheelSlip*oneTire);
			expected = fcn_INTERNAL_bristleMoment(slipAngle, wheelSlip, normalForce, friction, bristleVehicle);
			largestGap = max(largestGap, max(abs(moment - expected))/(normalForce*bristleVehicle.contact_patch_length));
			if frictionRatio==1   % the tire library's own code for the same equations
				libraryForces = fcn_VD_tireBrush([slipAngle wheelSlip], bristleVehicle.Ca, bristleVehicle.Cx, friction, normalForce, ...
					PatchLengths=bristleVehicle.contact_patch_length, FigNum=-1);
				assert(abs(moment(1) - libraryForces(3)) < 1E-9*normalForce);
			end
		end
	end
end
fprintf(1,'   largest gap to the bristle sum: %.1e of load x patch length\n', largestGap);
assert(largestGap < 1E-5);

% Zero wheel slip gives what leaving it out gives; a locked wheel slides, so no moment
pureMoment = fcn_VD_st5dofAligningMomentsBrush(0.05*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle);
assert(max(abs(fcn_VD_st5dofAligningMomentsBrush(0.05*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle, 0*oneTire) - pureMoment)) < 1E-9);
assert(all(fcn_VD_st5dofAligningMomentsBrush(0.05*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle, -1*oneTire) == 0));
assert(all(fcn_VD_st5dofAligningMomentsBrush(0*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle, 0*oneTire) == 0));

%% fcn_INTERNAL_bristleMoment
function moment = fcn_INTERNAL_bristleMoment(slipAngle, wheelSlip, normalForce, staticFriction, vehicle)
% The aligning moment of one tire, bristle by bristle (midpoint sum)
numberOfBristles = 20000;
a = vehicle.contact_patch_length/2;
x = a - (2*a/numberOfBristles)*((1:numberOfBristles)' - 0.5);   % front edge to rear edge
sigma = [wheelSlip tan(slipAngle)]/(1 + wheelSlip);
bristleStiffnesses = [vehicle.Cx vehicle.Ca]/(2*a^2);           % N/m^2
pressure = 3*normalForce/(4*a)*(1 - (x/a).^2);                  % N/m
elastic = (a - x).*(bristleStiffnesses.*sigma);                 % N/m, x and y
isSliding = cummax(sqrt(sum(elastic.^2, 2)) > staticFriction*pressure);
sliding = vehicle.friction_ratio*staticFriction*pressure.*(sigma/norm(sigma));
lateralForce = elastic(:,2);
lateralForce(isSliding) = sliding(isSliding, 2);
moment = -sum(x.*lateralForce)*(2*a/numberOfBristles);   % ISO: the ground's lateral force is negative for a positive slip angle
end % Ends fcn_INTERNAL_bristleMoment
