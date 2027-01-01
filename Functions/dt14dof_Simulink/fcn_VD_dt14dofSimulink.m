function [stateTrajectory, t, inputsUsed, results] = fcn_VD_dt14dofSimulink(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, options)
%% fcn_VD_dt14dofSimulink
% Simulates the four-wheel car on its suspension, dt14dof, in Simulink, with
% the model mdl_VD_dt14dofModel. It is called exactly as fcn_VD_dt14dofRK4 is and
% returns the same results in the same order, so the two can be compared by
% changing one name.
%
% WHAT IS SHARED WITH THE MATLAB VERSION, and so is not checked by comparing the
% two: the starting states and the checks of the inputs (this function asks
% fcn_VD_dt14dofRK4 for its first moment), the car's parameters, and the road's
% heights and friction (README B4). The model's own blocks are the springs,
% dampers, stops and anti-roll bars, the tires' loads, the equations of motion
% and the input table; slips and tire forces are dt7dof's shared Simulink parts.
%
% ONE DIFFERENCE: Simulink's step is fixed for the whole run.
% fcn_VD_dt14dofRK4 shortens its steps when the car becomes slow, since a wheel's
% spin then settles faster. This function takes the step that suits the starting
% speed, and warns if the car became too slow for it.
%
% FORMAT:
%
%      [stateTrajectory, t, inputsUsed, results] = fcn_VD_dt14dofSimulink( ...
%          initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, ...
%          (SpeedToHold=...), (RoadSurface=...), (TireShape=...), ...
%          (FrictionCoefficient=...), (InternalStep=...), (StopSpeed=...), (FigNum=...))
%
% INPUTS:
%
%      All inputs and options are those of fcn_VD_dt14dofRK4; its help explains
%      each one. In short: initialStates is [X Y Phi U V r] or all 24 states;
%      inputsVsTime is [t steering totalTorque] or [t steering, the torque of
%      each wheel FL RL RR FR].
%
%      FigNum: [] (default) plots nothing. A number plots the path, and roll and
%      pitch, in that figure. -1 is fast mode: input checks are skipped and
%      nothing is plotted.
%
% OUTPUTS:
%
%      As fcn_VD_dt14dofRK4: stateTrajectory (N x 24), t (N x 1), inputsUsed
%      (N x 5) and the structure results, with the same fields.
%
% DEPENDENCIES:
%
%      Simulink, the model mdl_VD_dt14dofModel.slx, and in it sfcn_VD_dt14dofRoad,
%      sub_VD_dt7dofSlipAngles, sub_VD_dt7dofWheelSlips, sub_VD_dt7dofTireForcesBrush
%      fcn_VD_dt14dofRK4
%      fcn_VD_suspensionRoadMotion
%      fcn_VD_roadSurfaceTireEnvelope
%      fcn_VD_setSimulinkFileFolders
%      fcn_VD_reloadIfStale
%      fcn_VD_statesToStruct
%
% EXAMPLES:
%
%      % 20 m/s, steering 2 degrees to the left after 1 s
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      steering = [0 0 0; 1 0 0; 1.2 2*pi/180 0; 5 2*pi/180 0];     % [t steering torque]
%      [states, t] = fcn_VD_dt14dofSimulink([0 0 0 20 0 0], 0.01, [0 4], steering, vehicleParameters, SpeedToHold=20, FigNum=1);
%
%     See the script: script_test_fcn_VD_dt14dofSimulink
%     for a full test suite, with the comparison to fcn_VD_dt14dofRK4.
%
% This function was written on 2026_12_30 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt14dofSimulink
%   % * First write (W156, L032)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt14dofSimulink
%   % * The swing arms, as in MATLAB: armGains for the model's sheet of that name,
%   %   and ArmForces in results (W157)
%   % * The roll centers, as in MATLAB (W197)

% TO-DO:
%
% (none)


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
	% The two that are used before fcn_VD_dt14dofRK4 checks all the others, below
	if ~isnumeric(deltaT) || ~isscalar(deltaT) || ~isfinite(deltaT) || deltaT <= 0
		error('fcn_VD_dt14dofSimulink:deltaT', 'deltaT must be one number of seconds, more than 0.');
	end
	if ~isnumeric(timeInterval) || ~isequal(size(timeInterval), [1 2]) || ~all(isfinite(timeInterval)) || timeInterval(2) <= timeInterval(1)
		error('fcn_VD_dt14dofSimulink:timeInterval', 'timeInterval must be [startTime endTime], the end after the start.');
	end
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
modelName = 'mdl_VD_dt14dofModel';

% The first moment of the MATLAB version: it checks the inputs, fills in the car,
% and sets it on the road if only 6 states are given
firstOptions = options;
if isempty(firstOptions.FigNum) || ~flag_max_speed
	firstOptions.FigNum = [];                               % checks, but no plot
end
firstOptions = namedargs2cell(firstOptions);
[firstStates, ~, ~, firstResults] = fcn_VD_dt14dofRK4(initialStates, deltaT, timeInterval(1) + [0 deltaT], inputsVsTime, vehicleParameters, firstOptions{:});
car = firstResults.Car;
wheelPlaces = [car.Layout.X car.Layout.Y];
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
% On a straight road that starts at [0 0] and goes along X, station and
% transverse are X and Y, which is faster to look up
coordinates = "XY";
if isfield(trueRoad, 'ReferencePath')
	centerline = trueRoad.ReferencePath;
	if all(centerline(:,2) == 0) && centerline(1,1) == 0 && all(diff(centerline(:,1)) > 0)
		coordinates = "ST";
	end
end
roadForSimulink = struct('FeltRoad', feltRoad, 'TrueRoad', trueRoad, 'Coordinates', coordinates, ...
	'HasFriction', isfield(trueRoad, 'Friction') && ~isempty(trueRoad.Friction), 'Friction', options.FrictionCoefficient(:).*ones(4,1));

% The torque that holds the speed, as in fcn_VD_dt14dofRK4: gone in 0.5 s
speedHold = struct('Speed', 0, 'TorqueRate', 0);
if ~isempty(options.SpeedToHold)
	speedHold = struct('Speed', options.SpeedToHold, 'TorqueRate', car.Vehicle.m*mean(rollingRadii)/0.5);
end

% The time step: a whole number of steps between results. 1.5 times the time in
% which a wheel's spin settles, Iw*U/(Re^2*Cx), is the longest one
stepsNeeded = @(speed) ceil(deltaT/min(options.InternalStep, 1.5*min(car.Vehicle.Iw(:)*speed./(rollingRadii.^2.*car.Vehicle.Cx(:)))) - 1E-9);
numSteps = stepsNeeded(firstStates(1,4));

% Everything the model reads. It holds no values of a car or a run itself (README
% B4), and nothing is read from, or left in, the base workspace. It starts at 0 s
modelVariables = struct;
modelVariables.car = car;
modelVariables.vehicle = car.Vehicle;                       % read by dt7dof's shared parts
% Four matrices that would be too long to read inside a block. Corners from the
% body's [heave; roll; pitch]; turned over, it also gives lift and moments from forces
modelVariables.cornersFromBody = [ones(4,1) wheelPlaces(:,2) -wheelPlaces(:,1)];
frontBar = car.Body.AntiRollStiffnesses(1);
rearBar = car.Body.AntiRollStiffnesses(2);
modelVariables.antiRollBars = [-frontBar 0 0 frontBar; 0 -rearBar rearBar 0; 0 rearBar -rearBar 0; frontBar 0 0 -frontBar];
% The swing arms' push on the body per tire force along the car, 0 without arms: it
% pulls the front down and pushes the rear up while the tires drive
armGains = struct('Braking', zeros(4,1), 'Driving', zeros(4,1), 'Side', zeros(4,1));
if isfield(car, 'Arms')
	upAtRear = car.Layout.Rear - car.Layout.Front;
	armGains = struct('Braking', upAtRear.*car.Arms.BrakingRatios, 'Driving', upAtRear.*car.Arms.DrivingRatios, 'Side', zeros(4,1));
	if isfield(car.Arms, 'RollCenterHeights')             % and per force to the left, through the roll centers
		armGains.Side = -car.Arms.RollCenterHeights./car.Layout.Y;
	end
end
modelVariables.armGains = armGains;
% The left sides of section 3.1 in Documentation_VDClass_FourWheelSuspension.md
massTimesHeight = car.Vehicle.m*car.Vehicle.h_cg;
aboutTheGround = car.Body.Mass*car.Body.HeightOfMassCenter^2 + sum(car.Corners.WheelMasses.*car.Corners.TireRadii.^2);
modelVariables.massTimesHeight = massTimesHeight;
modelVariables.massAcrossRoll = [car.Vehicle.m -massTimesHeight; -massTimesHeight car.Body.RollInertia + aboutTheGround];
modelVariables.massAlongPitch = [car.Vehicle.m massTimesHeight; massTimesHeight car.Body.PitchInertia + aboutTheGround];
modelVariables.initialStates =firstStates(1,:)';
modelVariables.inputsTable = fcn_INTERNAL_inputsTable(inputsVsTime, timeInterval);
modelVariables.speedHold = speedHold;
modelVariables.stopSpeed = options.StopSpeed;
modelVariables.deltaT = deltaT;
modelVariables.innerStep = deltaT/numSteps;

fcn_VD_reloadIfStale(modelName);                            % never run a copy loaded before its file changed (W137)
simulationInput = Simulink.SimulationInput(modelName);      % a staged copy of the model
for variableName = string(fieldnames(modelVariables))'
	simulationInput = simulationInput.setVariable(char(variableName), modelVariables.(variableName));
end
% The road takes the place of the level one kept in the model's own workspace,
% which its road block needs when the model is opened
simulationInput = simulationInput.setVariable('roadForSimulink', roadForSimulink, 'Workspace', modelName);
lastTime = floor((timeInterval(2) - timeInterval(1))/deltaT + 1E-9)*deltaT;
simulationInput = simulationInput.setModelParameter('StopTime', num2str(lastTime, 17));
fcn_VD_setSimulinkFileFolders(FigNum=-1);                   % Simulink's working files stay out of the repo (W035)
simulationOutput = sim(simulationInput);

% The model records every step; keep the ones asked for
keep = @(signalName) fcn_INTERNAL_keepRows(simulationOutput.get(signalName), numSteps);
t = timeInterval(1) + keep('time');
stateTrajectory = keep('States');
inputsUsed = keep('InputsUsed');
bodyHeights = stateTrajectory(:,11) + stateTrajectory(:,13).*wheelPlaces(:,2)' - stateTrajectory(:,15).*wheelPlaces(:,1)';
results = struct('RoadHeights', fcn_INTERNAL_roadHeights(trueRoad, coordinates, stateTrajectory, wheelPlaces), ...
	'BodyHeights', bodyHeights, 'SpringElongations', bodyHeights - stateTrajectory(:,17:2:23), ...
	'SuspensionForces', keep('SuspensionForces'), 'AntiRollForces', keep('AntiRollForces'), 'ArmForces', keep('ArmForces'), 'TireForces', keep('TireLoads'), ...
	'IsAirborne', keep('TireLoads') <= 0, 'TireForcesLongitudinal', keep('Fx'), 'TireForcesLateral', keep('Fy'), ...
	'Acceleration', keep('Acceleration'), 'EndReason', "end of time", 'Car', car);
if t(end) < timeInterval(1) + lastTime - deltaT/2
	results.EndReason = "stopped";
	if abs(stateTrajectory(end,5)) >= options.StopSpeed
		results.EndReason = "spun out";
	end
end

% Was the step short enough at the slowest moment, too?
slowestSpeed = max(min(stateTrajectory(:,4)), options.StopSpeed);
if stepsNeeded(slowestSpeed) > numSteps
	warning('fcn_VD_dt14dofSimulink:stepTooLong', ['The car slowed to %.1f m/s, where a wheel''s spin needs steps of %.2g s; this run used %.2g s. ' ...
		'Set InternalStep=%.2g, or use fcn_VD_dt14dofRK4, which shortens its steps itself.'], ...
		slowestSpeed, deltaT/stepsNeeded(slowestSpeed), deltaT/numSteps, deltaT/stepsNeeded(slowestSpeed));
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
	tiles = tiledlayout(figHandle, 2, 1, 'TileSpacing', 'compact');
	pathAxes = nexttile(tiles);
	plot(pathAxes, named.X, named.Y, '-', 'LineWidth', 2);
	grid(pathAxes, 'on');
	axis(pathAxes, 'equal');
	xlabel(pathAxes, 'X [m]');
	ylabel(pathAxes, 'Y [m]');
	angleAxes = nexttile(tiles);
	hold(angleAxes, 'on');
	grid(angleAxes, 'on');
	plot(angleAxes, t, 180/pi*named.roll, '-', 'LineWidth', 2, 'DisplayName', 'roll, right side down');
	plot(angleAxes, t, 180/pi*named.pitch, '-', 'LineWidth', 2, 'DisplayName', 'pitch, nose down');
	xlabel(angleAxes, 'Time [s]');
	ylabel(angleAxes, 'Angle [deg]');
	legend(angleAxes, 'Location', 'best');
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

%% fcn_INTERNAL_inputsTable
function inputsTable = fcn_INTERNAL_inputsTable(inputsVsTime, timeInterval)
% The table as the model's From Workspace block wants it: [t steering, torque of
% FL RL RR FR], time from the start of the run. The block gives 0 after the last
% row; before the first one it would extend the line, so rows of 0 go there
if size(inputsVsTime,2) == 3
	inputsVsTime = [inputsVsTime(:,1:2) inputsVsTime(:,3)/2*[1 0 0 1]];
end
inputsTable = [inputsVsTime(:,1) - timeInterval(1), inputsVsTime(:,2:6)];
if inputsTable(1,1) > 0
	% The same time twice is a jump
	inputsTable = [0 zeros(1,5); inputsTable(1,1) zeros(1,5); inputsTable];
end
end % Ends fcn_INTERNAL_inputsTable

%% fcn_INTERNAL_keepRows
function rows = fcn_INTERNAL_keepRows(signalHistory, numSteps)
% One row per result: every numSteps-th step
rows = signalHistory(1:numSteps:end,:);
end % Ends fcn_INTERNAL_keepRows

%% fcn_INTERNAL_roadHeights
function roadHeights = fcn_INTERNAL_roadHeights(road, coordinates, states, wheelPlaces)
% The road as it is under each wheel at every time, N x 4
roadHeights = nan(size(states,1), 4);
for ith_wheel = 1:4
	places = states(:,1:2) + [cos(states(:,3)) sin(states(:,3))]*wheelPlaces(ith_wheel,1) + [-sin(states(:,3)) cos(states(:,3))]*wheelPlaces(ith_wheel,2);
	roadHeights(:,ith_wheel) = fcn_VD_suspensionRoadMotion(road, places, [0 0], InputCoordinates=coordinates, FigNum=-1);
end
end % Ends fcn_INTERNAL_roadHeights
