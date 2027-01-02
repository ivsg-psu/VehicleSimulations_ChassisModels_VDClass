function [stateTrajectory, t, inputsUsed, results] = fcn_VD_dt14dofRK4(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, options)
%% fcn_VD_dt14dofRK4
% Simulates the four-wheel car on its suspension, dt14dof, by 4th-order
% Runge-Kutta: a stiff body on four springs, dampers, wheels and brush tires
% that drives and steers over a road with bumps. Its equations are in
% fcn_VD_dt14dofDerivatives.
%
% Its twin in Simulink, called the same way, is fcn_VD_dt14dofSimulink.
%
% It is called as fcn_VD_dt7dofRK4 is. What is new is the road's height, and
% that each tire's load comes from its spring and the road, at every instant,
% instead of from a load-transfer formula.
%
% The car steers, brakes and accelerates. How much it pitches then depends on its
% swing arms, which a car from fcn_VD_dt14dofParameters(..., ArmPivots=...) has
% (W157). SpeedToHold adds the small torque on the front wheels that keeps the
% speed while the car steers.
%
% FORMAT:
%
%      [stateTrajectory, t, inputsUsed, results] = fcn_VD_dt14dofRK4( ...
%          initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, ...
%          (SpeedToHold=...), (RoadSurface=...), (TireShape=...), ...
%          (FrictionCoefficient=...), (TireRelaxationLength=...), ...
%          (SteeringController=...), (InternalStep=...), (StopSpeed=...), (FigNum=...))
%
% INPUTS:
%
%      initialStates: 1 x 6, [X Y Phi U V r]: the car then starts at rest on
%      its springs, riding on the road, its wheels rolling. Or 1 x 24, all states
%      in the order of fcn_VD_getStateNames("dt14dof"). NOTE: the place on the
%      map comes first (README C4); in fcn_VD_dt7dofRK4 it comes last.
%
%      deltaT: the time between results, s.
%
%      timeInterval: [startTime endTime], s.
%
%      inputsVsTime: M x 3, [t steering totalTorque], the torque split evenly
%      between the front wheels; or M x 6, [t steering, the torque of each
%      wheel in the order FL RL RR FR]. Joined by straight lines, 0 outside
%      them. rad (positive to the left) and N*m.
%
%      vehicleParameters: the standard structure, or a car from
%      fcn_VD_dt14dofParameters, to change its springs, wheels or inertias.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      SpeedToHold: [] (default) holds no speed. A number, m/s, adds a torque
%      on the front wheels in proportion to the missing speed; an error in speed
%      fades with a time constant of 0.5 s.
%
%      RoadSurface: [] (default) is level ground. Or a road structure, as
%      fcn_VD_roadSurface reads it: its heights, and its friction if it has a
%      Friction layer.
%
%      TireShape: "envelope" (default): one contact point on the road after a
%      circle of the tire's size has rolled over it once (D337); or "point", on
%      the road as it is.
%
%      FrictionCoefficient: one value or 4 x 1. Default 0.75. Not used where the
%      road has a Friction layer.
%
%      TireRelaxationLength: [] (default: none; the tires' forces follow the slip
%      at once) or the distance a tire rolls before its side force has gone 63% of
%      the way to a new value, as in fcn_VD_dt7dofRK4: "rollingRadius", the tire's
%      rolling radius (about 0.3 m), or a number in m, one or one per tire
%      (fcn_VD_tireRelaxationLength). Each side force starts at the first instant's
%      steady force. It never passes what friction and the load of this instant
%      leave it beside the force along the wheel. So a tire that leaves the road
%      loses its side force, and after landing it must roll to build it up again:
%      the force is the push of bent sidewalls, which spring back in the air. The
%      forces along the wheel follow at once. Not in fcn_VD_dt14dofSimulink.
%
%      SteeringController: [] (default: the steering comes from inputsVsTime) or a
%      structure that lets a driver steer along a path, as in fcn_VD_dt7dofRK4: a
%      controller of fcn_VD_controllerDriverPath, called once per deltaT, its
%      steering held for that step. The steering column of inputsVsTime is then
%      ignored. Fields: Type (the controller's name, for example 'lookAheadPID'),
%      ReferencePath (N x 2 [X Y], m), Parameters, and optionally InitialStates.
%      Not in fcn_VD_dt14dofSimulink.
%
%      InternalStep: the longest time step taken inside, s. Default 1E-3 (D338).
%      Steps are shorter at low speed, where the wheels' spin settles faster.
%
%      StopSpeed: the run ends when the speed U falls below it, m/s. Default
%      0.5: the tire equations divide by U.
%
%      FigNum: [] (default) plots nothing. A number plots the path, the body's
%      motions and the tires' loads in that figure. -1 is fast mode: input
%      checks are skipped and nothing is plotted.
%
% OUTPUTS:
%
%      stateTrajectory: N x 24, one row per time (fcn_VD_statesToStruct names
%      the columns).
%
%      t: N x 1, s.
%
%      inputsUsed: N x 5, [steering, each wheel's torque], the speed's torque
%      included.
%
%      results: a structure; fields are N x 4 in the order FL RL RR FR, in m or
%      N, unless noted
%          RoadHeights        : under each wheel, the road as it is
%          BodyHeights        : of the body right above each wheel
%          SpringElongations  : positive is longer than at rest
%          SuspensionForces, AntiRollForces, ArmForces : up on the body
%          TireForces         : up on the wheel, 0 in the air
%          IsAirborne         : true where a tire does not touch the road
%          TireForcesLongitudinal, TireForcesLateral : in the wheel's own frame
%          TireForcesLateralSteady : what the tire model gives at once; only with
%                               TireRelaxationLength (TireForcesLateral is then
%                               the force on the ground)
%          LateralOffset      : N x 1, m, the offset from the path that the
%                               controller saw (+ = left); only with
%                               SteeringController
%          ControllerStates   : N x n; only with SteeringController
%          Acceleration       : N x 2, m/s^2, along the car and to its left
%          EndReason         : "end of time", "stopped" or "spun out"
%          Car                : the structure used
%
% DEPENDENCIES:
%
%      fcn_VD_dt14dofDerivatives
%      fcn_VD_dt14dofParameters
%      fcn_VD_suspensionRoadMotion
%      fcn_VD_roadSurface
%      fcn_VD_roadSurfaceTireEnvelope
%      fcn_VD_wheelsVelocities
%      fcn_VD_statesToStruct
%      fcn_VD_tireRelaxationLength (only with TireRelaxationLength)
%      fcn_VD_controllerDriverPath (only with SteeringController)
%
% EXAMPLES:
%
%      % 20 m/s, steering 2 degrees to the left after 1 s
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      steering = [0 0 0; 1 0 0; 1.2 2*pi/180 0; 5 2*pi/180 0];     % [t steering torque]
%      [states, t] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 4], steering, vehicleParameters, SpeedToHold=20, FigNum=1);
%
%     See the script: script_test_fcn_VD_dt14dofRK4
%     for a full test suite.
%
% This function was written on 2026_12_30 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt14dofRK4
%   % * First write (W156, D347 to D350)
%   % * Header only: the model can also brake and accelerate (D351)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt14dofRK4
%   % * results also has the swing arms' forces, ArmForces (W157)
%   % * New options TireRelaxationLength and SteeringController, as in
%   %   fcn_VD_dt7dofRK4 (W194, Q476). Without them, the same results as before,
%   %   bit for bit

% TO-DO:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu
% - The steering actuator, torque controller and anti-lock brakes of
%   % fcn_VD_brushVehicleRK4
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu
% - Tire relaxation and a driver in Simulink too (fcn_VD_dt14dofSimulink)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	initialStates
	deltaT
	timeInterval
	inputsVsTime
	vehicleParameters
	options.SpeedToHold = []
	options.RoadSurface = []
	options.TireShape = "envelope"
	options.FrictionCoefficient = 0.75
	options.TireRelaxationLength = []
	options.SteeringController = []
	options.InternalStep = 1E-3
	options.StopSpeed = 0.5
	options.FigNum = []
end

%% Debugging and Input checks
figNum = options.FigNum;
flag_max_speed = isequal(figNum,-1);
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
	fcn_INTERNAL_checkInputs(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, options);
end

% Does user want to show the plots?
flag_do_plots = ~flag_max_speed && ~isempty(figNum);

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
% The car
if isfield(vehicleParameters, 'Corners')
	car = vehicleParameters;
else
	car = fcn_VD_dt14dofParameters(vehicleParameters, FigNum=-1);
end
wheelPlaces = [car.Layout.X car.Layout.Y];                  % from the center of mass, [forward left]
rollingRadii = car.Vehicle.Re(:);

% The road as it is, and as the tires feel it
trueRoad = options.RoadSurface;
if isempty(trueRoad)
	trueRoad = struct('Type', 'flat', 'Height', 0);
end
feltRoad = trueRoad;
if strcmp(options.TireShape, "envelope") && strcmpi(trueRoad.Type, 'stGrid')
	feltRoad = fcn_VD_roadSurfaceTireEnvelope(trueRoad, car.Corners.TireRadii(1), FigNum=-1);
end
hasRoadFriction = isfield(trueRoad, 'Friction') && ~isempty(trueRoad.Friction);
friction = options.FrictionCoefficient(:).*ones(4,1);

% The starting states, as a column. From [X Y Phi U V r], the wheels stand on the
% road and roll, and the body rides on them with its springs as long as at rest
states = initialStates(:);
if numel(states) == 6
	[places, velocities] = fcn_INTERNAL_wheelMotion(states, wheelPlaces);
	[startHeights, startRates] = fcn_INTERNAL_roadUnder(trueRoad, places, velocities);
	heaveRollPitch = [ones(4,1) wheelPlaces(:,2) -wheelPlaces(:,1)]\[startHeights startRates];
	rollingSpeeds = fcn_VD_wheelsVelocities(states(4), states(5), states(6), 4, car.Vehicle, FigNum=-1);
	states = [states; rollingSpeeds(:,1)./rollingRadii; reshape(heaveRollPitch', 6, 1); reshape([startHeights startRates]', 8, 1)];
end

% The torque that holds the speed, for the whole car per m/s of missing speed
speedTimeConstant = 0.5;                                    % s
speedTorqueRate = 0;
speedToHold = 0;
if ~isempty(options.SpeedToHold)
	speedToHold = options.SpeedToHold;
	speedTorqueRate = car.Vehicle.m*mean(rollingRadii)/speedTimeConstant;
end
inputsAt = @(time, theseStates) fcn_INTERNAL_inputs(time, inputsVsTime, speedTorqueRate*(speedToHold - theseStates(4)));

% The tires' relaxation length, if asked for: their side forces are four more
% states. They are set at the first instant, below
hasRelaxation = ~isempty(options.TireRelaxationLength);
if hasRelaxation
	car.Vehicle.TireRelaxationLength = fcn_VD_tireRelaxationLength(options.TireRelaxationLength, rollingRadii);
end

% The driver who steers along a path, if asked for
hasDriver = ~isempty(options.SteeringController);
if hasDriver
	driver = options.SteeringController;
	driverInfo = fcn_VD_controllerDriverPath(driver.Type);
	driverStates = driverInfo.InitialStates;
	if isfield(driver, 'InitialStates') && ~isempty(driver.InitialStates)
		driverStates = reshape(driver.InitialStates, 1, []);
	end
end

% Runge-Kutta is written out here, not called from fcn_VD_simulateRungeKutta,
% because between steps it must keep a braked wheel from spinning backward,
% choose the step from the speed, and end at StopSpeed
t = (timeInterval(1):deltaT:timeInterval(2))';
Ntimes = numel(t);
stateTrajectory = nan(Ntimes, 24);
inputsUsed = nan(Ntimes, 5);
fourColumns = nan(Ntimes, 4);
results = struct('RoadHeights', fourColumns, 'BodyHeights', fourColumns, 'SpringElongations', fourColumns, ...
	'SuspensionForces', fourColumns, 'AntiRollForces', fourColumns, 'ArmForces', fourColumns, 'TireForces', fourColumns, 'IsAirborne', false(Ntimes, 4), ...
	'TireForcesLongitudinal', fourColumns, 'TireForcesLateral', fourColumns, 'Acceleration', nan(Ntimes, 2), ...
	'EndReason', "end of time", 'Car', car);
if hasRelaxation, results.TireForcesLateralSteady = fourColumns; end
if hasDriver
	results.LateralOffset = nan(Ntimes, 1);
	results.ControllerStates = nan(Ntimes, driverInfo.NumStates);
end
lastRow = Ntimes;
for ith_time = 1:Ntimes
	[places, velocities] = fcn_INTERNAL_wheelMotion(states, wheelPlaces);
	if hasRoadFriction
		[~, ~, friction] = fcn_VD_roadSurface(trueRoad, places, FigNum=-1);     % held for this step
	end
	if hasDriver
		% The driver looks at the car now; the steering is held until the next look
		vehicleState = struct('X', states(1), 'Y', states(2), 'Phi', states(3), 'U', states(4), 'V', states(5), 'r', states(6));
		results.ControllerStates(ith_time,:) = driverStates;
		[steeringNow, driverStates, driverOutputs] = fcn_VD_controllerDriverPath(driver.Type, vehicleState, driverStates, driver.ReferencePath, ...
			driver.Parameters, deltaT, FigNum=-1);
		results.LateralOffset(ith_time) = driverOutputs.LateralOffset;
		inputsAt = @(time, theseStates) fcn_INTERNAL_inputs(time, inputsVsTime, speedTorqueRate*(speedToHold - theseStates(4)), steeringNow);
	end
	derivatives = @(time, theseStates) fcn_INTERNAL_derivatives(theseStates, inputsAt(time, theseStates), feltRoad, car, wheelPlaces, friction);

	% Keep the results at this time
	theseInputs = inputsAt(t(ith_time), states);
	[~, forces] = derivatives(t(ith_time), states);
	if hasRelaxation
		if ith_time == 1
			% The side forces start as the tire model gives them; with 24 states, the
			% derivatives are those of tires without relaxation
			states = [states; forces.LateralForces]; %#ok<AGROW>
			[~, forces] = derivatives(t(ith_time), states);
		end
		results.TireForcesLateralSteady(ith_time,:) = forces.LateralForcesSteady';
	end
	stateTrajectory(ith_time,:) = states(1:24)';
	inputsUsed(ith_time,:) = theseInputs;
	bodyHeights = states(11) + wheelPlaces(:,2)*states(13) - wheelPlaces(:,1)*states(15);
	results.RoadHeights(ith_time,:) = fcn_INTERNAL_roadUnder(trueRoad, places, velocities)';
	results.BodyHeights(ith_time,:) = bodyHeights';
	results.SpringElongations(ith_time,:) = (bodyHeights - states(17:2:23))';
	results.SuspensionForces(ith_time,:) = forces.SuspensionForces';
	results.AntiRollForces(ith_time,:) = forces.AntiRollForces';
	results.ArmForces(ith_time,:) = forces.ArmForces';
	results.TireForces(ith_time,:) = forces.TireForces';
	results.IsAirborne(ith_time,:) = forces.TireForces' <= 0;
	results.TireForcesLongitudinal(ith_time,:) = forces.LongitudinalForces';
	results.TireForcesLateral(ith_time,:) = forces.LateralForces';
	results.Acceleration(ith_time,:) = forces.Acceleration;

	if ith_time == Ntimes
		break
	end
	if states(4) < options.StopSpeed
		% The tire equations divide by U, so the run cannot go on
		lastRow = ith_time;
		results.EndReason = "stopped";
		if abs(states(5)) >= options.StopSpeed
			results.EndReason = "spun out";
		end
		break
	end

	% The small steps: no longer than InternalStep, nor than 1.5 times the time in
	% which a wheel's spin settles, Iw*U/(Re^2*Cx); Runge-Kutta needs less than 2.8
	spinTime = min(car.Vehicle.Iw(:)*states(4)./(rollingRadii.^2.*car.Vehicle.Cx(:)));
	if hasRelaxation                                    % the side forces settle in the time it takes to roll that length
		spinTime = min(spinTime, min(car.Vehicle.TireRelaxationLength)/states(4));
	end
	numSteps = ceil(deltaT/min(options.InternalStep, 1.5*spinTime) - 1E-9);
	step = deltaT/numSteps;
	for ith_step = 1:numSteps
		time = t(ith_time) + (ith_step - 1)*step;
		if hasRelaxation
			% A side force goes on from what the road could hold: what a tire lost
			% does not come back with its load
			[k1, forcesNow] = derivatives(time, states);
			states(25:28) = forcesNow.LateralForces;
		else
			k1 = derivatives(time,          states);
		end
		k2 = derivatives(time + step/2, states + step/2*k1);
		k3 = derivatives(time + step/2, states + step/2*k2);
		k4 = derivatives(time + step,   states + step*k3);
		states = states + step/6*(k1 + 2*k2 + 2*k3 + k4);
		states(7:10) = max(states(7:10), 0);                % a braked wheel locks; it does not spin backward
	end
end

% Leave out the rows after an early end
stateTrajectory = stateTrajectory(1:lastRow,:);
inputsUsed = inputsUsed(1:lastRow,:);
t = t(1:lastRow);
for perTimeName = string(fieldnames(results))'
	if size(results.(perTimeName), 1) == Ntimes
		results.(perTimeName) = results.(perTimeName)(1:lastRow,:);
	end
end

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
if flag_do_plots
	named = fcn_VD_statesToStruct(stateTrajectory, "dt14dof", FigNum=-1);
	figHandle = figure(figNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, 2, 2, 'TileSpacing', 'compact');
	pathAxes = nexttile(tiles);
	plot(pathAxes, named.X, named.Y, '-', 'LineWidth', 2);
	grid(pathAxes, 'on');
	axis(pathAxes, 'equal');
	xlabel(pathAxes, 'X [m]');
	ylabel(pathAxes, 'Y [m]');
	heaveAxes = nexttile(tiles);
	plot(heaveAxes, t, 100*named.z, '-', 'LineWidth', 2, 'Color', [0.85 0.33 0.10]);
	grid(heaveAxes, 'on');
	xlabel(heaveAxes, 'Time [s]');
	ylabel(heaveAxes, 'Heave [cm]');
	angleAxes = nexttile(tiles);
	hold(angleAxes, 'on');
	grid(angleAxes, 'on');
	plot(angleAxes, t, 180/pi*named.roll, '-', 'LineWidth', 2, 'DisplayName', 'roll, right side down');
	plot(angleAxes, t, 180/pi*named.pitch, '-', 'LineWidth', 2, 'DisplayName', 'pitch, nose down');
	xlabel(angleAxes, 'Time [s]');
	ylabel(angleAxes, 'Angle [deg]');
	legend(angleAxes, 'Location', 'best');
	loadAxes = nexttile(tiles);
	hold(loadAxes, 'on');
	grid(loadAxes, 'on');
	wheelNames = {'front left','rear left','rear right','front right'};
	for ith_wheel = 1:4
		plot(loadAxes, t, results.TireForces(:,ith_wheel)/1000, '-', 'LineWidth', 1.5, 'DisplayName', wheelNames{ith_wheel});
	end
	xlabel(loadAxes, 'Time [s]');
	ylabel(loadAxes, 'Tire force, up [kN]');
	legend(loadAxes, 'Location', 'best');
end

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

%% fcn_INTERNAL_derivatives
function [dStatesDt, forces] = fcn_INTERNAL_derivatives(states, inputs, feltRoad, car, wheelPlaces, friction)
% The road under the four tires now, and from it the car's derivatives
[places, velocities] = fcn_INTERNAL_wheelMotion(states, wheelPlaces);
[roadHeights, roadHeightRates] = fcn_INTERNAL_roadUnder(feltRoad, places, velocities);
if nargout > 1
	[dStatesDt, forces] = fcn_VD_dt14dofDerivatives(states, inputs, roadHeights, roadHeightRates, car, FrictionCoefficient=friction, FigNum=-1);
else
	dStatesDt = fcn_VD_dt14dofDerivatives(states, inputs, roadHeights, roadHeightRates, car, FrictionCoefficient=friction, FigNum=-1);
end
end % Ends fcn_INTERNAL_derivatives

%% fcn_INTERNAL_wheelMotion
function [places, velocities] = fcn_INTERNAL_wheelMotion(states, wheelPlaces)
% Where each wheel is on the map, [X Y], and how fast it moves there
heading = states(3);
turn = [cos(heading) sin(heading); -sin(heading) cos(heading)];             % for rows [forward left]
places = states(1:2)' + wheelPlaces*turn;
velocities = [states(4) - wheelPlaces(:,2)*states(6), states(5) + wheelPlaces(:,1)*states(6)]*turn;
end % Ends fcn_INTERNAL_wheelMotion

%% fcn_INTERNAL_roadUnder
function [heights, heightRates] = fcn_INTERNAL_roadUnder(road, places, velocities)
% The road's height under each wheel, and how fast it changes. On a straight road
% that starts at [0 0] and goes along X, station and transverse are X and Y,
% which is much faster to look up
if strcmpi(road.Type, 'flat')
	height = 0;
	if isfield(road, 'Height') && ~isempty(road.Height)
		height = road.Height;
	end
	heights = height*ones(4,1);
	heightRates = zeros(4,1);
	return
end
coordinates = "XY";
centerline = road.ReferencePath;
if all(centerline(:,2) == 0) && centerline(1,1) == 0 && all(diff(centerline(:,1)) > 0)
	coordinates = "ST";
end
[heights, heightRates] = fcn_VD_suspensionRoadMotion(road, places, velocities, InputCoordinates=coordinates, FigNum=-1);
end % Ends fcn_INTERNAL_roadUnder

%% fcn_INTERNAL_inputs
function inputs = fcn_INTERNAL_inputs(time, inputsVsTime, speedTorque, driverSteering)
% [steering, each wheel's torque] at one time, the speed's torque included: half
% of it on each front wheel. driverSteering, if given, replaces the table's steering
steeringAndTorque = zeros(1, size(inputsVsTime,2) - 1);
if time >= inputsVsTime(1,1) && time <= inputsVsTime(end,1)
	row = find(inputsVsTime(:,1) <= time, 1, 'last');
	row = min(row, size(inputsVsTime,1) - 1);
	share = (time - inputsVsTime(row,1))/(inputsVsTime(row+1,1) - inputsVsTime(row,1));
	steeringAndTorque = (1 - share)*inputsVsTime(row,2:end) + share*inputsVsTime(row+1,2:end);
end
if numel(steeringAndTorque) == 2
	wheelTorques = steeringAndTorque(2)/2*[1 0 0 1];
else
	wheelTorques = steeringAndTorque(2:5);
end
if nargin > 3
	steeringAndTorque(1) = driverSteering;
end
inputs = [steeringAndTorque(1), wheelTorques + speedTorque/2*[1 0 0 1]];
end % Ends fcn_INTERNAL_inputs

%% fcn_INTERNAL_checkInputs
function fcn_INTERNAL_checkInputs(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, options)
% Every check, with a message that says what is expected
stopWith = @(id, message) error(['fcn_VD_dt14dofRK4:' id], '%s', message);
isPositive = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0;
if ~isnumeric(initialStates) || ~isrow(initialStates) || ~any(numel(initialStates) == [6 24]) || ~all(isfinite(initialStates))
	stopWith('initialStates', 'initialStates must be 1 x 6, [X Y Phi U V r], or 1 x 24, all states in the order of fcn_VD_getStateNames("dt14dof").');
end
for positiveName = ["InternalStep" "StopSpeed"]
	if ~isPositive(options.(positiveName))
		stopWith('positive', char(positiveName + " must be one number, more than 0."));
	end
end
if initialStates(4) <= options.StopSpeed
	stopWith('tooSlow', 'The starting speed U, the 4th value of initialStates, must be above StopSpeed.');
end
if ~isPositive(deltaT)
	stopWith('deltaT', 'deltaT must be one number of seconds, more than 0.');
end
if ~isnumeric(timeInterval) || ~isequal(size(timeInterval), [1 2]) || ~all(isfinite(timeInterval)) || timeInterval(2) <= timeInterval(1)
	stopWith('timeInterval', 'timeInterval must be [startTime endTime], the end after the start.');
end
if ~isnumeric(inputsVsTime) || ~any(size(inputsVsTime,2) == [3 6]) || size(inputsVsTime,1) < 2 || ~all(isfinite(inputsVsTime(:))) || any(diff(inputsVsTime(:,1)) <= 0)
	stopWith('inputsVsTime', 'inputsVsTime must be M x 3, [t steering totalTorque], or M x 6, [t steering, each wheel''s torque], with 2 or more rows and times that increase.');
end
if ~isstruct(vehicleParameters) || ~isscalar(vehicleParameters)
	stopWith('vehicleParameters', 'vehicleParameters must be the standard parameter structure, or a car from fcn_VD_dt14dofParameters.');
end
if ~isempty(options.SpeedToHold) && ~isPositive(options.SpeedToHold)
	stopWith('speedToHold', 'SpeedToHold must be [] or one number of m/s, more than 0.');
end
if ~(ischar(options.TireShape) || (isstring(options.TireShape) && isscalar(options.TireShape))) || ~any(strcmp(options.TireShape, ["point" "envelope"]))
	stopWith('tireShape', 'TireShape must be "point" or "envelope".');
end
friction = options.FrictionCoefficient;
if ~isnumeric(friction) || ~any(numel(friction) == [1 4]) || ~all(isfinite(friction(:))) || any(friction(:) <= 0)
	stopWith('frictionCoefficient', 'FrictionCoefficient must be more than 0: one value, or 4 x 1.');
end
if ~isempty(options.TireRelaxationLength)
	fcn_VD_tireRelaxationLength(options.TireRelaxationLength, ones(4,1));       % it checks itself
end
driver = options.SteeringController;
if ~isempty(driver) && (~isstruct(driver) || ~isscalar(driver) || ~all(isfield(driver, {'Type','ReferencePath','Parameters'})))
	stopWith('steeringController', 'SteeringController must be [] or a structure with fields Type, ReferencePath and Parameters.');
end
if ~isempty(options.RoadSurface)
	fcn_VD_roadSurface(options.RoadSurface, initialStates(1:2));                % the road checks itself
end
if ~isempty(options.FigNum) && ~(isPositive(options.FigNum) && mod(options.FigNum,1) == 0)
	stopWith('figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
end
end % Ends fcn_INTERNAL_checkInputs
