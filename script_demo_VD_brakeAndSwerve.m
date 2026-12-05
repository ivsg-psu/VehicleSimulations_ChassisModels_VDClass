% script_demo_VD_brakeAndSwerve.m
% Braking, swerving, and both at once, with the vehicle models that let
% the speed change: st5dof (single track, brush tires) and dt7dof (double
% track, brush tires). The st2dof model, which holds the speed constant,
% is the reference for small steering.
%
%   1. Parameters   where the brush-tire numbers come from
%   2. Braking      stopping distance vs brake torque, both models and the
%                   textbook U^2/(2 mu g)
%   3. Swerving     one sine of steering, open loop, at three sizes: the
%                   linear st2dof model against the brush-tire models,
%                   which saturate (not a lane change: see the step)
%   4. Both         a closed-loop lane change with and without hard
%                   braking, dry and wet: braking uses up the grip that
%                   steering needs, and locked wheels cannot steer
%
% What each step shows, and why it is built that way:
% Documents/Documentation_VDClass_DemoBrakeAndSwerve.md
%   5. Split mu     braking with the left wheels on dry road and the right
%                   on ice (only the double-track model can show this)
%   6. Make it yours
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path. The whole
% demo takes about 10 s (most of it the closed-loop runs of step 4).

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_brakeAndSwerve
%   % * First write (W036, D047): the st5dof and dt7dof wrappers
%   %   (fcn_VD_st5dofRK4, fcn_VD_dt7dofRK4) on braking and swerving.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_brakeAndSwerve
%   % * Step 3 relabeled: one sine of steering, open loop, not a lane
%   %   change (Sean 21:23: its "lane changes" ended 1.7, 5 and 10 m over).
%   % * Step 4 made closed loop (W045, D063 <- Q063 A): a steering
%   %   controller follows a one-lane change while braking.

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Add a menu entry for this demo in script_demo_VD.m (W033, D029).

%% 1. Parameters: where the brush-tire numbers come from
% The standard Prius file has no tire stiffnesses, wheel inertia or
% rolling radius in the form the brush model needs, so
% fcn_VD_brushModelParameters works them out from the tire size on the
% sidewall, the tire pressures and the axle loads (README, "Vehicle and
% road parameters", tables B and C).
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
[vehicleSingleTrack, tireGeometry] = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
vehicleDoubleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
fprintf(1, '\nStep 1: brush-tire parameters for the %s (tire %s)\n', 'Prius', vehicleParameters.TireSidewallMarkings);
fprintf(1, '   per wheel, front / rear:\n');
fprintf(1, '   cornering stiffness Ca   %8.0f / %8.0f N/rad\n', vehicleDoubleTrack.Ca([1 3]));
fprintf(1, '   longitudinal stiff. Cx   %8.0f / %8.0f N\n', vehicleDoubleTrack.Cx([1 3]));
fprintf(1, '   contact patch length     %8.1f / %8.1f mm\n', 1000*tireGeometry.ContactPatchLength);
fprintf(1, '   rolling radius Re        %8.4f / %8.4f m\n', vehicleDoubleTrack.Re([1 3]));
fprintf(1, '   wheel spin inertia Iw    %8.3f / %8.3f kg-m^2\n', vehicleDoubleTrack.Iw([1 3]));
fprintf(1, '   CG height %.3f m; drag factor %.3f N/(m/s)^2; rolling resistance %.4f\n', ...
	vehicleSingleTrack.h_cg, vehicleSingleTrack.AeroDragFactor, vehicleSingleTrack.RollingResistanceCoefficient);

% The road is not part of the vehicle: friction comes from its own table
fcn_VD_roadFrictionCoefficient('list');
muDry = fcn_VD_roadFrictionCoefficient('dry');
muWet = fcn_VD_roadFrictionCoefficient('wet');

%% 2. Braking: stopping distance vs brake torque
% Straight braking from 55 mph. One total brake torque is split front and
% rear by the load on each axle at that moment (the "ideal" split, D053).
% More torque stops shorter, until the tires lock and slide; then the
% distance is about U^2/(2 mu g) (plus a little from drag).
% EDIT HERE: the speed and the brake torques (N-m, all four wheels)
speedStart = 55*0.44704;                       % m/s
brakeTorques = [1000 1500 2000 2500 3000 4000 6000];

stoppingSingleTrack = nan(size(brakeTorques));
stoppingDoubleTrack = nan(size(brakeTorques));
peakDeceleration = nan(size(brakeTorques));
for ith_torque = 1:numel(brakeTorques)
	brakeInputs = [0 0 -brakeTorques(ith_torque); 30 0 -brakeTorques(ith_torque)];   % [t steer totalTorque]
	[~, ~, ~, resultsST] = fcn_VD_st5dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
		FrictionCoefficient=muDry, FigNum=-1);
	[~, ~, ~, resultsDT] = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
		FrictionCoefficient=muDry, FigNum=-1);
	stoppingSingleTrack(ith_torque) = resultsST.StopDistance;
	stoppingDoubleTrack(ith_torque) = resultsDT.StopDistance;
	peakDeceleration(ith_torque) = max(-resultsST.Acceleration(:,1))/9.81;
end
textbookDistance = speedStart^2/(2*muDry*9.81);

fprintf(1, '\nStep 2: braking from %.0f mph on a dry road (mu = %.2f)\n', speedStart/0.44704, muDry);
fprintf(1, '   %12s %14s %14s %12s\n', 'torque (N-m)', 'st5dof (m)', 'dt7dof (m)', 'peak (g)');
for ith_torque = 1:numel(brakeTorques)
	fprintf(1, '   %12.0f %14.1f %14.1f %12.2f\n', brakeTorques(ith_torque), stoppingSingleTrack(ith_torque), ...
		stoppingDoubleTrack(ith_torque), peakDeceleration(ith_torque));
end
fprintf(1, '   textbook locked-wheel distance U^2/(2 mu g): %.1f m\n', textbookDistance);

figBraking = figure(2); clf(figBraking);
brakingAxes = axes(figBraking); hold(brakingAxes, 'on'); grid(brakingAxes, 'on');
plot(brakingAxes, brakeTorques, stoppingSingleTrack, 'bo-', 'LineWidth', 1.5, 'DisplayName', 'st5dof');
plot(brakingAxes, brakeTorques, stoppingDoubleTrack, 'rx--', 'LineWidth', 1.5, 'DisplayName', 'dt7dof');
yline(brakingAxes, textbookDistance, 'k:', 'U^2/(2 \mu g)', 'LineWidth', 1.5, 'HandleVisibility', 'off');
xlabel(brakingAxes, 'Total brake torque (N-m)'); ylabel(brakingAxes, 'Stopping distance (m)');
title(brakingAxes, sprintf('Step 2: stopping from %.0f mph, dry road', speedStart/0.44704));
legend(brakingAxes, 'Location', 'best');

%% 3. Swerving open loop: when does the linear model stop being right?
% One sine of steering at three sizes, no braking, given to all three
% models. This is OPEN LOOP: the steering is fixed ahead of time and
% nobody corrects it, which is exactly what a fair comparison of models
% needs (the same input to each). For a small steer all three models
% agree: the brush tire starts out with the same cornering stiffness as
% the linear tire. For a larger steer the brush tires start to saturate
% and the vehicle moves less than the linear model says.
%
% Note: these are NOT lane changes. Nothing chose the steering sizes to
% move the car one lane (3.66 m), so the car ends wherever that steering
% takes it: about 1.7, 5 and 10 m over. A fixed (open-loop) steering
% command also cannot adjust when the speed, the road or the vehicle
% changes. To change lanes, a driver must steer toward the lane: that is
% closed loop, step 4. (Documents/Documentation_VDClass_DemoBrakeAndSwerve.md.)
% EDIT HERE: the steering sizes (degrees at the road wheel) and period
steeringSizesDeg = [0.5 1.5 3];
steeringPeriod = 3;                            % s
swerveTimes = (0:0.01:6)';
laneWidth = 12*0.3048;                         % one lane, 12 ft, in m

figSwerve = figure(3); clf(figSwerve);
swerveTiles = tiledlayout(figSwerve, 1, numel(steeringSizesDeg), 'TileSpacing', 'compact');
title(swerveTiles, sprintf('Step 3: one sine of steering, open loop, at %.0f mph, dry road (not a lane change)', speedStart/0.44704));
fprintf(1, '\nStep 3: sideways move after one sine of steering (open loop, no braking; one lane is %.2f m)\n', laneWidth);
fprintf(1, '   %10s %12s %12s %12s\n', 'steer (deg)', 'st2dof (m)', 'st5dof (m)', 'dt7dof (m)');
for ith_size = 1:numel(steeringSizesDeg)
	steering = fcn_VD_steeringFillTestCase(1, {steeringSizesDeg(ith_size), steeringPeriod, 0.5}, swerveTimes, -1);
	linearStates = fcn_VD_st2dofRK4([0 0 0 0 0], 0.01, swerveTimes([1 end])', steering, vehicleParameters, speedStart, -1);
	singleStates = fcn_VD_st5dofRK4([speedStart 0 0 0 0 0], 0.01, swerveTimes([1 end])', [steering zeros(size(swerveTimes))], ...
		vehicleParameters, FrictionCoefficient=muDry, FigNum=-1);
	doubleStates = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, swerveTimes([1 end])', [steering zeros(size(swerveTimes))], ...
		vehicleParameters, FrictionCoefficient=muDry, FigNum=-1);
	fprintf(1, '   %10.1f %12.2f %12.2f %12.2f\n', steeringSizesDeg(ith_size), linearStates(end,4), singleStates(end,7), doubleStates(end,9));

	swerveAxes = nexttile(swerveTiles);
	hold(swerveAxes, 'on'); grid(swerveAxes, 'on');
	plot(swerveAxes, linearStates(:,3), linearStates(:,4), 'k-', 'LineWidth', 1.5, 'DisplayName', 'st2dof (linear)');
	plot(swerveAxes, singleStates(:,6), singleStates(:,7), 'b--', 'LineWidth', 1.5, 'DisplayName', 'st5dof');
	plot(swerveAxes, doubleStates(:,8), doubleStates(:,9), 'r:', 'LineWidth', 2, 'DisplayName', 'dt7dof');
	yline(swerveAxes, laneWidth, 'k-.', 'one lane', 'HandleVisibility', 'off');
	xlabel(swerveAxes, 'X (m)'); ylabel(swerveAxes, 'Y (m)');
	title(swerveAxes, sprintf('%.1f deg', steeringSizesDeg(ith_size)));
	if 1==ith_size
		legend(swerveAxes, 'Location', 'southeast');
	end
end

%% 4. Both, closed loop: a lane change while braking
% Now a driver STEERS TOWARD the lane: a steering controller
% (fcn_VD_steeringController, 'stateFeedback') follows a one-lane change
% from fcn_VD_fillStandardReferencePath, once per time step, from where
% the car really is. This is CLOSED LOOP: when braking slows the car, the
% controller sees it and changes the steering, so the car still ends one
% lane over, as long as the tires have grip to spare.
%
% The brakes come on where the lane change starts: not at all, firmly
% (below lock-up on a dry road), and hard enough to lock the wheels. A
% tire has only so much grip (the friction circle): what braking uses,
% steering cannot, and a locked wheel cannot steer at all. With locked
% wheels the car slides straight on, whatever the driver does with the
% steering wheel, which is why cars have ABS. On a wet road the firm brake
% already locks the wheels.
% EDIT HERE: the lane change, the controller, the brake torques (N-m, all
% four wheels), the roads
laneChangeLength = 50;                         % m, from X = 50 m to X = 100 m
laneController = struct('Type', 'stateFeedback', 'Parameters', struct( ...
	'LookAheadDistance', 5, 'ProportionalGain', 0.05, 'HeadingGain', 0.5, 'MaxSteeringAngle', 30*pi/180));
swerveBrakeTorques = [0 2500 6000];
roadCases = struct('Name', {'dry', 'wet'}, 'Mu', {muDry, muWet});

[lanePath, lanePathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=laneChangeLength, FigNum=-1);
laneController.ReferencePath = lanePath;
laneTimes = (0:0.01:8)';
brakeStartTime = 50/speedStart;                % s: the lane change starts 50 m ahead

figBoth = figure(4); clf(figBoth);
bothTiles = tiledlayout(figBoth, 1, numel(roadCases), 'TileSpacing', 'compact');
title(bothTiles, sprintf('Step 4: closed-loop lane change (%.2f m) at %.0f mph while braking (dt7dof)', ...
	lanePathInfo.LaneWidth, speedStart/0.44704));
fprintf(1, '\nStep 4: closed-loop lane change of %.2f m in %.0f m at %.0f mph while braking, dt7dof\n', ...
	lanePathInfo.LaneWidth, laneChangeLength, speedStart/0.44704);
fprintf(1, '   %6s %12s %14s %18s %14s %16s\n', 'road', 'brake (N-m)', 'ends left (m)', 'farthest off (m)', 'wheels lock?', 'stopped in (m)');
brakeColors = {'b', [0.85 0.5 0], 'r'};
for ith_road = 1:numel(roadCases)
	bothAxes = nexttile(bothTiles);
	hold(bothAxes, 'on'); grid(bothAxes, 'on');
	plot(bothAxes, lanePath(:,1), lanePath(:,2), 'k--', 'LineWidth', 1, 'DisplayName', 'lane to follow');
	for ith_brake = 1:numel(swerveBrakeTorques)
		brakeOn = -swerveBrakeTorques(ith_brake)*(laneTimes >= brakeStartTime);
		% The steering column (zeros) is ignored: the controller steers
		[laneStates, ~, ~, laneResults] = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, laneTimes([1 end])', ...
			[laneTimes zeros(size(laneTimes)) brakeOn], vehicleParameters, FrictionCoefficient=roadCases(ith_road).Mu, ...
			SteeringController=laneController, FigNum=-1);
		% How far the CG got from the lane, and whether any wheel locked
		cgOffsets = nan(size(laneStates,1),1);
		for ith_row = 1:size(laneStates,1)
			cgOffsets(ith_row) = fcn_VD_pathLateralOffset(laneStates(ith_row,8:9), lanePath, FigNum=-1);
		end
		flagLocked = any(laneStates(:,4:7)==0, 'all');
		plot(bothAxes, laneStates(:,8), laneStates(:,9), '-', 'Color', brakeColors{ith_brake}, 'LineWidth', 1.5, ...
			'DisplayName', sprintf('brake %.0f N-m', swerveBrakeTorques(ith_brake)));
		fprintf(1, '   %6s %12.0f %14.2f %18.2f %14s %16.1f\n', roadCases(ith_road).Name, swerveBrakeTorques(ith_brake), ...
			laneStates(end,9), max(abs(cgOffsets)), string(flagLocked), laneResults.StopDistance);
	end
	xlabel(bothAxes, 'X (m)'); ylabel(bothAxes, 'Y (m)');
	title(bothAxes, sprintf('%s road, \\mu = %.2f', roadCases(ith_road).Name, roadCases(ith_road).Mu));
	legend(bothAxes, 'Location', 'southeast');
end

%% 5. Split mu: left wheels on dry road, right wheels on ice
% Brake hard in a straight line with no steering. The left tires can pull
% much harder than the right, so the car turns left by itself and spins.
% A single-track model has one wheel per axle, so it cannot show this.
% The run ends when the car's forward speed is gone while it still slides
% sideways (EndReason "spun out"): past that, the tire equations, which
% divide by the forward speed, no longer hold.
% EDIT HERE: the friction of each wheel [FL; FR; RL; RR], the brake torque
splitMu = [muDry; fcn_VD_roadFrictionCoefficient('ice'); muDry; fcn_VD_roadFrictionCoefficient('ice')];
splitBrakeTorque = 4000;                       % N-m, all four wheels
splitInputs = [0 0 -splitBrakeTorque; 10 0 -splitBrakeTorque];
[splitStates, splitTimes, ~, splitResults] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 10], splitInputs, vehicleParameters, ...
	FrictionCoefficient=splitMu, FigNum=-1);
fprintf(1, '\nStep 5: split-mu braking from 20 m/s: after %.2f s the heading is %.0f deg (positive is left); ended: %s\n', ...
	splitTimes(end), splitStates(end,10)*180/pi, splitResults.EndReason);

figSplit = figure(5); clf(figSplit);
splitAxes = axes(figSplit); hold(splitAxes, 'on'); grid(splitAxes, 'on'); axis(splitAxes, 'equal');
plot(splitAxes, splitStates(:,8), splitStates(:,9), 'b-', 'LineWidth', 2);
xlabel(splitAxes, 'X (m)'); ylabel(splitAxes, 'Y (m)');
title(splitAxes, 'Step 5: braking with the left wheels on dry road, the right on ice');

%% 6. Make it yours
% * Change the EDIT HERE values: speeds, torques, steering sizes, roads.
% * Pass your own brush parameters: change a choice in
%   fcn_VD_brushModelParameters (for example TirePressureFront=45*6894.76,
%   or WheelMass) and give the resulting structure to the RK4 functions.
% * Give each wheel its own torque: inputsVsTime with 6 columns
%   [t steer torqueFL torqueFR torqueRL torqueRR] for fcn_VD_dt7dofRK4
%   (try braking only the left wheels).
% * Grade and BankAngle (radians) tilt the road.
% * Step 4: try another controller ('lookAheadP' with LookAheadDistance 10
%   and ProportionalGain 0.05), a shorter lane change (40 m), or a brake
%   torque between 2500 and 6000 N-m: where does the lane change fail?
fprintf(1, '\nDone: see figures 2 to 5.\n');
