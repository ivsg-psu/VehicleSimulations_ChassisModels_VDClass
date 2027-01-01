function envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories, options)
%% fcn_VD_maneuverEnvelopesSimulate
% Where a vehicle can be after following each of K steering commands: its
% MANEUVER ENVELOPE, in the vehicle's own frame (it starts at the origin,
% facing +X). All K maneuvers are integrated in ONE call to the Runge-Kutta
% solver, one column per maneuver (fcn_VD_simulateRungeKutta with
% MultipleRuns=true, D044), so 100 000 maneuvers cost about as much code
% as one (design note Documentation_VDClass_ManeuverEnvelopes.md, section
% 2 step 3).
%
% Two models, both at constant speed:
%   * "kinematicBicycle" (default): right for the shape of the envelope
%     when the turns stay inside the friction limit, which
%     fcn_VD_maneuverEnvelopesCapability makes sure of.
%   * "st2dof": the single-track model with linear tires (as
%     fcn_VD_st2dofRK4), starting with no sideways velocity and no yaw
%     rate, the usual highway assumption (D044). Its tires make force
%     only with slip, and slip appears only when the vehicle turns less
%     than the steering commands; the kinematic model has no slip. So
%     with the same steering the st2dof envelope is narrower (at 55 mph
%     for the Prius, about half as wide; W041): the difference is what
%     the tires add.
%
% Because the envelope is computed in the vehicle frame, placing it
% anywhere else is a rotation and a shift, not a new simulation (step 6).
%
% FORMAT:
%
%      envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, ...
%          steeringHistories, (Model=...), (VehicleParameters=...), ...
%          (FigNum=...))
%
% INPUTS:
%
%      capability: from fcn_VD_maneuverEnvelopesCapability, for ONE speed. Uses its
%      Speed and Wheelbase.
%
%      times: N x 1 column of times, strictly increasing, in seconds.
%
%      steeringHistories: N x K road-wheel angles (rad), one column per
%      maneuver, for example from fcn_VD_maneuverEnvelopesPrimitives. Row k is held
%      during the step from times(k) to times(k+1). For the outline, the
%      columns must be ordered from the rightmost maneuver to the
%      leftmost (as fcn_VD_maneuverEnvelopesPrimitives gives them).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Model: "kinematicBicycle" (default) or "st2dof".
%
%      VehicleParameters: needed for "st2dof": the standard structure with
%      DistancesWheelbase, DistancesCGFromRearAxle, Mass, Izz,
%      TireFrontCorneringCoefficient, TireRearCorneringCoefficient (for
%      example Data/vehicleParameters_2013ToyotaPriusFour.mat). Default [].
%
%      FigNum: a figure number to plot the paths and the outline. If -1,
%      skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      envelope: a structure with
%          Times              N x 1, s
%          Poses              N x 3 x K, [X Y Phi] (m, m, rad), page k for
%                             maneuver k, in the vehicle frame
%          EndPoses           K x 3, the pose at the last time
%          OutlinePath        M x 2, [X Y] around the swept area: the
%                             rightmost path out, the end points from right
%                             to left, the leftmost path back, closed
%          SweptArea          m^2, the area inside OutlinePath
%          Speed, Wheelbase   copied from capability
%          Model              the model used
%          LateralStates      for "st2dof" only: N x 2 x K, [V r] (m/s,
%                             rad/s); [] for the kinematic bicycle
%      The outline joins the end points with straight lines, so with few
%      maneuvers it cuts a little off the true area.
%
% DEPENDENCIES:
%
%      fcn_VD_simulateRungeKutta
%      fcn_VD_kinematicBicycleDerivatives
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);
%      times = (0:0.01:2)';
%      steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times);
%      envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories, FigNum=1);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesSimulate
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelope
%   % * First write (W040 step 5; design note section 2 step 3)
%   % * Model="st2dof", starting with V = 0, r = 0 (W040 step 8, D044)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesSimulate
%   % * Renamed from fcn_VD_maneuverEnvelope so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesSimulate
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Speed that changes along the maneuver (braking envelopes, st5dof).
% - Keep only the end poses when K is very large (memory: N x 3 x K).

arguments
	capability
	times
	steeringHistories
	options.Model = "kinematicBicycle"
	options.VehicleParameters = []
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
	if ~isstruct(capability) || ~all(isfield(capability, {'Speed','Wheelbase'})) || numel(capability.Speed)~=1
		error('fcn_VD_maneuverEnvelopesSimulate:badCapability', 'capability must come from fcn_VD_maneuverEnvelopesCapability, for one speed.');
	end
	if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || any(diff(times) <= 0)
		error('fcn_VD_maneuverEnvelopesSimulate:badTimes', 'times must be an N x 1 column, N >= 2, strictly increasing.');
	end
	if ~isnumeric(steeringHistories) || ~ismatrix(steeringHistories) || size(steeringHistories,1)~=numel(times)
		error('fcn_VD_maneuverEnvelopesSimulate:badSteering', ...
			'steeringHistories must be N x K, one row per time (%d rows expected, %d given).', numel(times), size(steeringHistories,1));
	end
	if ~any(options.Model==["kinematicBicycle","st2dof"])
		error('fcn_VD_maneuverEnvelopesSimulate:badModel', 'Model must be "kinematicBicycle" or "st2dof".');
	end
	if options.Model=="st2dof"
		neededFields = {'DistancesWheelbase','DistancesCGFromRearAxle','Mass','Izz','TireFrontCorneringCoefficient','TireRearCorneringCoefficient'};
		if ~isstruct(options.VehicleParameters) || ~all(isfield(options.VehicleParameters, neededFields))
			error('fcn_VD_maneuverEnvelopesSimulate:badVehicle', 'Model="st2dof" needs VehicleParameters with the fields %s.', strjoin(neededFields, ', '));
		end
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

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
speed = capability.Speed;
wheelbase = capability.Wheelbase;
[Ntimes, Nmaneuvers] = size(steeringHistories);

% Each maneuver has its own steering: inputs N x 1 x K (page k, run k).
inputPages = reshape(steeringHistories, Ntimes, 1, Nmaneuvers);

if options.Model=="kinematicBicycle"
	% All K maneuvers start at the origin, facing +X: states 3 x K.
	startStates = zeros(3, Nmaneuvers);

	% The derivative takes all K poses at once (3 x K) and K steering values.
	derivativeFunction = @(t, poses, steering) ...
		fcn_VD_kinematicBicycleDerivatives(poses, steering, speed, wheelbase, -1);

	poses = fcn_VD_simulateRungeKutta(derivativeFunction, startStates, times, ...
		Inputs=inputPages, MultipleRuns=true, FigNum=-1);              % N x 3 x K
	lateralStates = [];
else
	% st2dof states [V r X Y Phi], 5 x K, all starting at zero (D044).
	startStates = zeros(5, Nmaneuvers);
	derivativeFunction = @(t, states, steering) ...
		fcn_INTERNAL_st2dofDerivatives(states, steering, speed, options.VehicleParameters);
	allStates = fcn_VD_simulateRungeKutta(derivativeFunction, startStates, times, ...
		Inputs=inputPages, MultipleRuns=true, FigNum=-1);              % N x 5 x K
	lateralStates = allStates(:,1:2,:);
	poses = allStates(:,3:5,:);
end

endPoses = reshape(poses(end,:,:), 3, Nmaneuvers)';                 % K x 3

% The outline: out along the rightmost path, across the end points from
% right to left, back along the leftmost path to the start.
rightPath = poses(:,1:2,1);
leftPath = poses(:,1:2,Nmaneuvers);
outlinePath = [rightPath; endPoses(2:end-1,1:2); flipud(leftPath)];
sweptArea = polyarea(outlinePath(:,1), outlinePath(:,2));

envelope = struct( ...
	'Times', times, ...
	'Poses', poses, ...
	'EndPoses', endPoses, ...
	'OutlinePath', outlinePath, ...
	'SweptArea', sweptArea, ...
	'Speed', speed, ...
	'Wheelbase', wheelbase, ...
	'Model', options.Model, ...
	'LateralStates', lateralStates);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	fill(axesHandle, outlinePath(:,1), outlinePath(:,2), [0.85 0.9 1], 'EdgeColor', 'b', 'DisplayName', 'swept area');
	% At most about 50 paths drawn, so a huge K still plots quickly
	plotEvery = max(1, floor(Nmaneuvers/50));
	for ith_maneuver = 1:plotEvery:Nmaneuvers
		plot(axesHandle, poses(:,1,ith_maneuver), poses(:,2,ith_maneuver), '-', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
	end
	plot(axesHandle, endPoses(:,1), endPoses(:,2), 'k.', 'DisplayName', 'end points');
	plot(axesHandle, 0, 0, 'ro', 'MarkerFaceColor', 'r', 'DisplayName', 'start');
	xlabel(axesHandle, 'X, vehicle frame (m)');
	ylabel(axesHandle, 'Y, vehicle frame (m)');
	title(axesHandle, sprintf('Maneuver envelope (%s): %d maneuvers, %.1f m/s, %.1f s, area %.0f m^2', ...
		options.Model, Nmaneuvers, speed, times(end)-times(1), sweptArea));
	legend(axesHandle, 'Location', 'best');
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

%% fcn_INTERNAL_st2dofDerivatives
function dStatesDt = fcn_INTERNAL_st2dofDerivatives(states, steering, U, vehicle)
% The st2dof model with linear tires, written out for K vehicles at once
% (states 5 x K, [V; r; X; Y; Phi]; steering K x 1 or 1 x K). The same
% equations as fcn_VD_st2dofDerivatives (its slip angles, linear tire
% forces, lateral dynamics and body-to-world velocities), which takes one
% vehicle; the test script checks they agree.
L = vehicle.DistancesWheelbase;
b = vehicle.DistancesCGFromRearAxle;
a = L - b;
m = vehicle.Mass;
Izz = vehicle.Izz;
weight = m*9.81;
Caf = vehicle.TireFrontCorneringCoefficient*(b/L)*weight;   % front axle, N/rad
Car = vehicle.TireRearCorneringCoefficient*(a/L)*weight;    % rear axle, N/rad

V = states(1,:);
r = states(2,:);
yaw = states(5,:);
delta = reshape(steering, 1, []);

% Slip angles (small-angle form, as fcn_VD_st2dofSlipAngles with its linear flag)
alphaFront = (V + a*r)/U - delta;
alphaRear = (V - b*r)/U;
forceFront = -Caf*alphaFront;
forceRear = -Car*alphaRear;

dVdt = (forceFront + forceRear)/m - U*r;
drdt = (a*forceFront - b*forceRear)/Izz;
dXdt = U*cos(yaw) - V.*sin(yaw);
dYdt = U*sin(yaw) + V.*cos(yaw);
dStatesDt = [dVdt; drdt; dXdt; dYdt; r];
end % Ends fcn_INTERNAL_st2dofDerivatives
