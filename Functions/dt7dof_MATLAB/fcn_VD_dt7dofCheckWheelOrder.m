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
%   Sources "rk4" and "simulink": the public entry points, as other code
%   calls them (W018 stage 1, D224): fcn_VD_dt7dofRK4 (6-column inputs)
%   and fcn_VD_dt7dofSimulink (the Simulink model mdl_VD_dt7dofModel).
%   Both steer the two front wheels by one angle, so only braking is
%   tested: a brake torque of 300 N-m on one slot for 0.03 s; the forces
%   from the change of the states over that time (m dU/dt,
%   m (dV/dt + r U), Izz dr/dt), and the wheel whose spin slows most must
%   be the braked one. Four more checks, each must give slot 1:4:
%     ForceSlot      the slot of the reported longitudinal tire forces
%                    that carries the braking force
%     InputSlot      the slot of the reported torques used that carries
%                    the brake torque
%     FrictionSlot   low friction (0.05) given in the braked slot only cuts
%                    that slot's braking force most
%     ParameterSlot  a soft tire (Cx 1%) in the braked slot of the vehicle
%                    structure cuts that slot's braking force most
%
%   The order the checks expect is set in one place, the EDIT HERE line
%   "modelOrder" in the main code.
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
%      Source: "matlab" (default), "rk4" or "simulink".
%
%      FigNum: -1 is fast mode (input checks skipped). Nothing is drawn.
%      Default [].
%
% OUTPUTS:
%
%      report: a structure with
%          Source         "matlab", "rk4" or "simulink"
%          ModelOrder     the model's own order of its wheels, as its
%                         states list them: ["FL"; "RL"; "RR"; "FR"]
%                         (README C5, since W018 stage 3)
%          WheelLabels    4 x 1 string, the name found for each of the
%                         model's wheel slots (fcn_VD_wheelLabelsFromForces)
%          Signatures     4 x 1 string, the signs measured
%          BrakeForces, SteerForces   4 x 3 [F_lateral F_longitudinal moment]
%          SpinSlowed     4 x 1, the slot whose spin slowed most when each
%                         slot was braked (1:4 when right)
%          ForceSlot, InputSlot, FrictionSlot, ParameterSlot   4 x 1, the
%                         checks above (NaN for Source "matlab")
%          IsCorrect      true when every slot's label is its name in
%                         ModelOrder ("left"/"right" its side, for "rk4"
%                         and "simulink"), SpinSlowed is 1:4, and, for
%                         "rk4" and "simulink", the four slot checks are
%                         1:4
%
% DEPENDENCIES:
%
%      fcn_VD_brushModelParameters (when given the standard structure)
%      fcn_VD_dt7dofDerivatives (Source "matlab")
%      fcn_VD_dt7dofRK4 (Source "rk4")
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
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofCheckWheelOrder
%   % * W018 stage 1 (D224): Source "rk4" probes fcn_VD_dt7dofRK4; "rk4"
%   %   and "simulink" also check the slots of the reported forces and
%   %   torques, of per-wheel friction and of the vehicle's per-wheel Cx;
%   %   the expected order is set in one EDIT HERE line
%   % * W018 stage 3 (D226): the EDIT HERE line now expects README C5's
%   %   FL RL RR FR
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofCheckWheelOrder
%   % * Section titles and header as in the IVSG template; same code (W189)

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

%% check input arguments?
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
if flag_check_inputs
	if ~isstruct(vehicleParameters)
		error('fcn_VD_dt7dofCheckWheelOrder:badVehicle', 'vehicleParameters must be a structure.');
	end
	if ~any(string(options.Source) == ["matlab","rk4","simulink"])
		error('fcn_VD_dt7dofCheckWheelOrder:badSource', 'Source must be "matlab", "rk4" or "simulink".');
	end
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
% EDIT HERE: the one place that says which wheel dt7dof keeps in each slot
% of its states, inputs and outputs (W018 changes it to README C5's
% FL RL RR FR, stage by stage; every check below follows this line)
modelOrder = ["FL"; "RL"; "RR"; "FR"];   % README C5 since W018 stage 3 (was FL FR RL RR)
rollingRadius = vehicle.Re(:).*ones(4,1);
speed = 20;   % m/s

brakeForces = nan(4,3);
steerForces = nan(4,3);
spinSlowed = nan(4,1);
forceSlot = nan(4,1);      % public entry points only: see the header
frictionSlot = nan(4,1);
inputSlot = nan(4,1);
parameterSlot = nan(4,1);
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
	case {"rk4", "simulink"}
		% The public entry points steer both front wheels by one angle, so
		% only braking is tested. Short runs, so the yaw the brake starts
		% has not yet built slip angles (over 0.1 s they gave a lateral
		% force 8% of the braking force)
		runTime = 0.03;
		for ith_wheel = 1:4
			torques = zeros(1,4);
			torques(ith_wheel) = -300;
			mu = 0.75*ones(1,4);
			brakeRun = fcn_INTERNAL_brakeRun(string(options.Source), vehicle, speed, runTime, torques, mu);
			states = brakeRun.States;
			dU = states(end,1) - states(1,1);
			dV = states(end,2) - states(1,2);
			dr = states(end,3) - states(1,3);
			meanR = mean(states(:,3));
			brakeForces(ith_wheel,:) = [vehicle.m*(dV/runTime + meanR*speed), vehicle.m*dU/runTime, vehicle.Izz*dr/runTime];
			[~, spinSlowed(ith_wheel)] = min(states(end,4:7) - states(1,4:7));
			% Outputs: the braked wheel's own slot carries the braking force
			[~, forceSlot(ith_wheel)] = min(brakeRun.LongitudinalForces);
			% Inputs: the torque used shows up in the braked wheel's slot
			[~, inputSlot(ith_wheel)] = min(brakeRun.TorquesUsed);
			% Per-wheel friction: low friction under this wheel's slot only
			% must cut this wheel's braking force, and no other's
			slipperyMu = mu;
			slipperyMu(ith_wheel) = 0.05;
			slippery = fcn_INTERNAL_brakeRun(string(options.Source), vehicle, speed, runTime, torques, slipperyMu);
			[~, frictionSlot(ith_wheel)] = max(abs(brakeRun.LongitudinalForces) - abs(slippery.LongitudinalForces));
			% Per-wheel vehicle values: a soft tire (Cx 1% of its value)
			% in this wheel's slot only must cut this wheel's braking force
			softVehicle = vehicle;
			softVehicle.Cx = vehicle.Cx(:).*ones(4,1);
			softVehicle.Cx(ith_wheel) = 0.01*softVehicle.Cx(ith_wheel);
			soft = fcn_INTERNAL_brakeRun(string(options.Source), softVehicle, speed, runTime, torques, mu);
			[~, parameterSlot(ith_wheel)] = max(abs(brakeRun.LongitudinalForces) - abs(soft.LongitudinalForces));
		end
end

[wheelLabels, signatures] = fcn_VD_wheelLabelsFromForces(brakeForces, steerForces, FigNum=-1);
if string(options.Source) == "matlab"
	expectedLabels = modelOrder;
	slotChecks = true;
else
	% Braking alone gives the side: FL and RL are "left"
	expectedLabels = repmat("right", 4, 1);
	expectedLabels(endsWith(modelOrder, "L")) = "left";
	slotChecks = isequal(forceSlot, (1:4)') && isequal(frictionSlot, (1:4)') ...
		&& isequal(inputSlot, (1:4)') && isequal(parameterSlot, (1:4)');
end
report = struct('Source', string(options.Source), 'ModelOrder', modelOrder, 'WheelLabels', wheelLabels, ...
	'Signatures', signatures, 'BrakeForces', brakeForces, 'SteerForces', steerForces, 'SpinSlowed', spinSlowed, ...
	'ForceSlot', forceSlot, 'FrictionSlot', frictionSlot, 'InputSlot', inputSlot, 'ParameterSlot', parameterSlot, ...
	'IsCorrect', isequal(wheelLabels, expectedLabels) && isequal(spinSlowed, (1:4)') && slotChecks);

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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

%% fcn_INTERNAL_brakeRun
function brakeRun = fcn_INTERNAL_brakeRun(source, vehicle, speed, runTime, torques, mu)
% One short braking run through a public entry point, the car rolling
% straight at "speed" with the wheels unsteered. torques (1x4) and mu
% (1x4) are given in dt7dof's own slots. Returns the states [U V r omega x4]
% over time, and, at the end of the run, the longitudinal tire force and
% the torque used in each slot (as the entry point reports them).
rollingRadius = vehicle.Re(:).*ones(4,1);
switch source
	case "rk4"
		% Wheel torques per slot, held for the whole run (6-column inputs)
		inputsVsTime = [0 0 torques; 1 0 torques];
		[stateTrajectory, ~, inputsUsed, results] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], 0.001, [0 runTime], ...
			inputsVsTime, vehicle, FrictionCoefficient=mu(:), LoadTransfer="none", FigNum=-1);
		brakeRun.States = stateTrajectory(:,1:7);
		brakeRun.LongitudinalForces = results.TireForcesLongitudinal(end,:);
		brakeRun.TorquesUsed = inputsUsed(end,2:5);
	case "simulink"
		% Simulink's own vehicle structure (the field names its model reads)
		simulinkVehicle = struct('m', vehicle.m, 'Izz', vehicle.Izz, 'Iw', vehicle.Iw(:), 'Re', rollingRadius, ...
			'a', vehicle.a, 'L', vehicle.L, 'b', vehicle.b, 'd', vehicle.d, 'h_cg', vehicle.h_cg, ...
			'contact_patch_length', vehicle.contact_patch_length(:), 'friction_ratio', vehicle.friction_ratio, ...
			'Ca', vehicle.Ca(:), 'Cx', vehicle.Cx(:));
		initial = struct('longitudinalSpeed', speed, 'wheelSpeeds', (speed./rollingRadius)', 'east', 0, 'north', 0, 'heading', 0);
		modelVariables = struct('vehicle', simulinkVehicle, 'initial', initial, ...
			'road_properties', struct('grade', 0, 'bank_angle', 0), 'friction_coefficient', mu(:)', ...
			'vdParam', struct('longitudinalTransfer', 0, 'lateralTransfer', 0), 'steering_amplitude', 0, ...
			'Period', 3, 'wheel_torque', torques, 'deltaT', 0.001);
		results = fcn_VD_dt7dofSimulink(modelVariables, runTime, FigNum=-1);
		brakeRun.States = results.States(:,1:7);
		brakeRun.LongitudinalForces = results.Fx(end,:);
		brakeRun.TorquesUsed = results.WheelTorque(end,:);
end
end % Ends fcn_INTERNAL_brakeRun
