function report = fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, options)
%% fcn_VD_dt7dofCheckWheelOrder
% Finds which wheel is which in the dt7dof model, by Sean's inject/measure
% test (W018, D219): one wheel at a time is braked, then steered a small
% positive angle, all others doing nothing, and the net forces on the body
% are read; fcn_VD_wheelLabelsFromForces names each wheel from their signs.
% A wrong-wheel bug (a value meant for one wheel used for another) shows
% as a label in the wrong place.
%
%   Source "matlab": the MATLAB model, fcn_VD_dt7dofDerivatives, at one
%   instant, the car rolling straight at 20 m/s:
%     braked   that wheel spins 2% slower than it rolls (slip -0.02)
%     steered  that wheel alone at +0.01 rad (8-value inputs, D220)
%     forces   F_lateral = m ay, F_longitudinal = m ax, moment = Izz dr/dt
%   and, as a second check, a brake torque on that wheel alone must slow
%   that wheel's own spin and no other (domega/dt).
%
%   Source "simulink": the Simulink model mdl_VD_dt7dofModel, through
%   fcn_VD_dt7dofSimulink, which steers both front wheels by one angle, so
%   only braking is tested: a brake torque of 300 N-m on one wheel for
%   0.03 s; the forces from the change of the states over that time
%   (m dU/dt, m (dV/dt + r U), Izz dr/dt), and the wheel whose spin slows
%   most must be the braked one.
%
% FORMAT:
%
%      report = fcn_VD_dt7dofCheckWheelOrder(vehicleParameters, (Source=...), (FigNum=...))
%
% INPUTS:
%
%      vehicleParameters: the standard parameter structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat), or a structure
%      already made by fcn_VD_brushModelParameters with Model="dt7dof".
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Source: "matlab" (default) or "simulink".
%
%      FigNum: -1 is fast mode (input checks skipped). Nothing is drawn.
%      Default [].
%
% OUTPUTS:
%
%      report: a structure with
%          Source         "matlab" or "simulink"
%          ModelOrder     the model's own order of its wheels, as its
%                         states list them: ["FL"; "FR"; "RL"; "RR"]
%          WheelLabels    4 x 1 string, the name found for each of the
%                         model's wheel slots (fcn_VD_wheelLabelsFromForces)
%          Signatures     4 x 1 string, the signs measured
%          BrakeForces, SteerForces   4 x 3 [F_lateral F_longitudinal moment]
%          SpinSlowed     4 x 1, the slot whose spin slowed most when each
%                         slot was braked (1:4 when right)
%          IsCorrect      true when every slot's label is its name in
%                         ModelOrder ("left"/"right" its side, for
%                         Simulink) and SpinSlowed is 1:4
%
% DEPENDENCIES:
%
%      fcn_VD_brushModelParameters (when given the standard structure)
%      fcn_VD_dt7dofDerivatives (Source "matlab")
%      fcn_VD_dt7dofSimulink (Source "simulink")
%      fcn_VD_wheelLabelsFromForces
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      report = fcn_VD_dt7dofCheckWheelOrder(vehicleParameters);
%      [report.ModelOrder report.WheelLabels report.Signatures]
%
%     See the script: script_test_fcn_VD_dt7dofCheckWheelOrder
%     for a full test suite.
%
% This function was written on 2026_12_19 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofCheckWheelOrder
%   % * First write (W018, D219, D220): Sean's wheel-labeling test for
%   %   dt7dof, MATLAB and Simulink

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	vehicleParameters
	options.Source = "matlab"
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

if flag_check_inputs
	if ~isstruct(vehicleParameters)
		error('fcn_VD_dt7dofCheckWheelOrder:badVehicle', 'vehicleParameters must be a structure.');
	end
	if ~any(string(options.Source) == ["matlab","simulink"])
		error('fcn_VD_dt7dofCheckWheelOrder:badSource', 'Source must be "matlab" or "simulink".');
	end
end

%% Main code starts here
% The brush-model vehicle, with no drag or rolling resistance, so the
% longitudinal force is the tires' alone
if isfield(vehicleParameters,'Ca') && isfield(vehicleParameters,'m')
	vehicle = vehicleParameters;
else
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
end
for fieldName = ["AeroDragFactor", "RollingResistanceCoefficient"]
	if isfield(vehicle, fieldName)
		vehicle = rmfield(vehicle, fieldName);
	end
end
modelOrder = ["FL"; "FR"; "RL"; "RR"];   % the order of dt7dof's states and inputs (its header)
rollingRadius = vehicle.Re(:).*ones(4,1);
speed = 20;   % m/s

brakeForces = nan(4,3);
steerForces = nan(4,3);
spinSlowed = nan(4,1);
switch string(options.Source)
	case "matlab"
		mu = 0.75*ones(4,1);
		road = struct('grade', 0, 'bank_angle', 0);
		rolling = [speed; 0; 0; speed./rollingRadius; 0; 0; 0];
		for ith_wheel = 1:4
			% Braked: this wheel spins 2% slower than it rolls
			states = rolling;
			states(3 + ith_wheel) = 0.98*states(3 + ith_wheel);
			[~, acceleration] = fcn_VD_dt7dofDerivatives(states, zeros(1,8), vehicle, [0; 0], mu, road, 'none', -1);
			brakeForces(ith_wheel,:) = [vehicle.m*acceleration(2), vehicle.m*acceleration(1), vehicle.Izz*acceleration(3)];
			% Steered: this wheel alone at +0.01 rad
			steering = zeros(1,4);
			steering(ith_wheel) = 0.01;
			[~, acceleration] = fcn_VD_dt7dofDerivatives(rolling, [steering zeros(1,4)], vehicle, [0; 0], mu, road, 'none', -1);
			steerForces(ith_wheel,:) = [vehicle.m*acceleration(2), vehicle.m*acceleration(1), vehicle.Izz*acceleration(3)];
			% A brake torque on this wheel slows this wheel's spin, no other
			torques = zeros(1,4);
			torques(ith_wheel) = -300;
			[~, acceleration] = fcn_VD_dt7dofDerivatives(rolling, [zeros(1,4) torques], vehicle, [0; 0], mu, road, 'none', -1);
			[~, spinSlowed(ith_wheel)] = min(acceleration(4:7));
		end
	case "simulink"
		% Simulink's own vehicle structure (the field names its model reads)
		simulinkVehicle = struct('m', vehicle.m, 'Izz', vehicle.Izz, 'Iw', vehicle.Iw(:), 'Re', rollingRadius, ...
			'a', vehicle.a, 'L', vehicle.L, 'b', vehicle.b, 'd', vehicle.d, 'h_cg', vehicle.h_cg, ...
			'contact_patch_length', vehicle.contact_patch_length(:), 'friction_ratio', vehicle.friction_ratio, ...
			'Ca', vehicle.Ca(:), 'Cx', vehicle.Cx(:));
		initial = struct('longitudinalSpeed', speed, 'wheelSpeeds', (speed./rollingRadius)', 'east', 0, 'north', 0, 'heading', 0);
		% Short, so the yaw the brake starts has not yet built slip angles
		% (over 0.1 s they gave a lateral force 8% of the braking force)
		runTime = 0.03;
		for ith_wheel = 1:4
			torques = zeros(1,4);
			torques(ith_wheel) = -300;
			modelVariables = struct('vehicle', simulinkVehicle, 'initial', initial, ...
				'road_properties', struct('grade', 0, 'bank_angle', 0), 'friction_coefficient', 0.75*ones(1,4), ...
				'vdParam', struct('longitudinalTransfer', 0, 'lateralTransfer', 0), 'steering_amplitude', 0, ...
				'Period', 3, 'wheel_torque', torques, 'deltaT', 0.001);
			results = fcn_VD_dt7dofSimulink(modelVariables, runTime, FigNum=-1);
			states = results.States;
			elapsed = runTime;
			dU = states(end,1) - states(1,1);
			dV = states(end,2) - states(1,2);
			dr = states(end,3) - states(1,3);
			meanR = mean(states(:,3));
			brakeForces(ith_wheel,:) = [vehicle.m*(dV/elapsed + meanR*speed), vehicle.m*dU/elapsed, vehicle.Izz*dr/elapsed];
			[~, spinSlowed(ith_wheel)] = min(states(end,4:7) - states(1,4:7));
		end
end

[wheelLabels, signatures] = fcn_VD_wheelLabelsFromForces(brakeForces, steerForces, FigNum=-1);
if string(options.Source) == "simulink"
	expectedLabels = ["left"; "right"; "left"; "right"];   % the sides of FL FR RL RR
else
	expectedLabels = modelOrder;
end
report = struct('Source', string(options.Source), 'ModelOrder', modelOrder, 'WheelLabels', wheelLabels, ...
	'Signatures', signatures, 'BrakeForces', brakeForces, 'SteerForces', steerForces, 'SpinSlowed', spinSlowed, ...
	'IsCorrect', isequal(wheelLabels, expectedLabels) && isequal(spinSlowed, (1:4)'));

%% Plot the results
% Nothing to plot

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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
