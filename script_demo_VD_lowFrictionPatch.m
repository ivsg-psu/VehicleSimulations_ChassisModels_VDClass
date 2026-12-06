% script_demo_VD_lowFrictionPatch.m
% A car driving over road friction that changes from place to place: an
% ice patch across the road, a slippery patch in one lane, and a split-mu
% road (one side slippery). The road is set up by name with
% fcn_VD_fillStandardRoadSurface, and the vehicle models look up the
% friction under each wheel every step (option RoadSurface, W048).
%
%   1. The roads     the standard roads, drawn: where is the friction low?
%   2. Ice patch     straight braking that crosses an ice patch, st5dof and
%                    dt7dof: the wheels lock on the patch and the stop is
%                    longer
%   3. Lane patch    a closed-loop lane change that starts on a slippery
%                    patch in the right lane, with and without braking
%   4. Split mu      straight braking with the left wheels on ice: with no
%                    steering the car turns toward the grippy side; a
%                    driver (steering controller) holding the lane fights it
%   5. Make it yours
%
% What each step shows, and why it is built that way:
% Documents/Documentation_VDClass_DemoLowFrictionPatch.md
%
% Friction patches are boxes in station-transverse coordinates along the
% road's centerline (README C9: t positive to the left of the centerline,
% the double yellow; a car in its own lane has negative t). On the
% standard roads a car at Y = 0 heading +X is centered in the right lane.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path. The whole
% demo takes about 10 s.

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_lowFrictionPatch
%   % * First write (W048; D067 to D070)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - Add a menu entry for this demo in script_demo_VD.m (W033, D029).
% - A step with the friction estimator (fcn_VD_dt7dofEstimateFrictionCoefficient)
%   crossing a patch: estimated vs true mu (Q067 D, not chosen yet).

%% 1. The roads: where is the friction low?
% Each standard road is one call, by name; any number in it can be changed
% by Name=Value (see fcn_VD_fillStandardRoadSurface). The name may be
% written in any common spelling: 'splitMu', 'split mu', 'Split-mu'.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
allRoads = fcn_VD_fillStandardRoadSurface('list');
fprintf(1, '\nStep 1: the standard roads: %s\n', strjoin(allRoads, ', '));
for ith_road = 2:numel(allRoads)       % 'dry' has nothing to draw
	fcn_VD_fillStandardRoadSurface(allRoads{ith_road}, FigNum=10 + ith_road);
end

%% 2. Ice patch: braking that crosses it
% Firm braking from 55 mph, starting at once, below the brake torque that
% locks the wheels on a dry road. An ice patch lies across the whole road,
% 20 m long, starting 30 m ahead. On the patch the same brake torque is far
% more than the tires can carry: the wheels lock, and the car slows only as
% fast as ice allows. Off the patch the wheels spin up again and grip.
% EDIT HERE: speed, brake torque (N-m, all four wheels), where the patch is
speedStart = 55*0.44704;                       % m/s
patchBrakeTorque = 2500;                       % N-m
patchStartAhead = 30;                          % m ahead of the car
patchLength = 20;                              % m

roadDry = fcn_VD_fillStandardRoadSurface('dry');
roadIce = fcn_VD_fillStandardRoadSurface('icePatch', PatchStart=50 + patchStartAhead, PatchLength=patchLength);
brakeInputs = [0 0 -patchBrakeTorque; 30 0 -patchBrakeTorque];
roadCasesA = {roadDry, roadIce};
modelNames = {'st5dof', 'dt7dof'};
fprintf(1, '\nStep 2: braking with %.0f N-m from %.0f mph; ice from %.0f to %.0f m ahead\n', ...
	patchBrakeTorque, speedStart/0.44704, patchStartAhead, patchStartAhead + patchLength);
fprintf(1, '   %8s %8s %16s %20s\n', 'model', 'road', 'stopped in (m)', 'wheels locked (m)');

figIce = figure(2); clf(figIce);
iceTiles = tiledlayout(figIce, 2, 1, 'TileSpacing', 'compact');
title(iceTiles, sprintf('Step 2: braking %.0f N-m from %.0f mph across an ice patch', patchBrakeTorque, speedStart/0.44704));
speedAxes = nexttile(iceTiles); hold(speedAxes, 'on'); grid(speedAxes, 'on');
frictionAxes = nexttile(iceTiles); hold(frictionAxes, 'on'); grid(frictionAxes, 'on');
lineStyles = {'-', '--'};
roadColors = {'b', 'r'};
for ith_model = 1:2
	for ith_road = 1:2
		if ith_model==1
			[states, ~, ~, results] = fcn_VD_st5dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
				RoadSurface=roadCasesA{ith_road}, FigNum=-1);
			positionX = states(:,6); wheelSpeeds = states(:,4:5);
		else
			[states, ~, ~, results] = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, [0 30], brakeInputs, vehicleParameters, ...
				RoadSurface=roadCasesA{ith_road}, FigNum=-1);
			positionX = states(:,8); wheelSpeeds = states(:,4:7);
		end
		flagLocked = any(wheelSpeeds==0, 2);
		lockedText = 'none';
		if any(flagLocked)
			lockedText = sprintf('%.1f to %.1f', min(positionX(flagLocked)), max(positionX(flagLocked)));
		end
		fprintf(1, '   %8s %8s %16.1f %20s\n', modelNames{ith_model}, roadCasesA{ith_road}.Name, results.StopDistance, lockedText);
		plot(speedAxes, positionX, states(:,1), lineStyles{ith_model}, 'Color', roadColors{ith_road}, 'LineWidth', 1.5, ...
			'DisplayName', sprintf('%s, %s road', modelNames{ith_model}, roadCasesA{ith_road}.Name));
		if ith_model==2 && ith_road==2
			plot(frictionAxes, positionX, results.FrictionAtWheels(:,1), 'r-', 'LineWidth', 1.5, 'DisplayName', '\mu under the front left wheel');
			plot(frictionAxes, positionX, results.FrictionAtWheels(:,3), 'm--', 'LineWidth', 1.5, 'DisplayName', '\mu under the rear left wheel');
			plot(frictionAxes, positionX, double(flagLocked), 'k:', 'LineWidth', 1.5, 'DisplayName', 'a wheel is locked (1 = yes)');
		end
	end
end
xregion(speedAxes, patchStartAhead, patchStartAhead + patchLength, 'FaceColor', [0.6 0.8 1], 'DisplayName', 'ice patch');
xlabel(speedAxes, 'X of the CG (m)'); ylabel(speedAxes, 'Speed U (m/s)');
legend(speedAxes, 'Location', 'northeast');
xlabel(frictionAxes, 'X of the CG (m)'); ylabel(frictionAxes, '\mu, or locked');
title(frictionAxes, 'dt7dof on the ice-patch road: the front wheels reach the ice first');
legend(frictionAxes, 'Location', 'east');
linkaxes([speedAxes frictionAxes], 'x');

%% 3. Lane patch: a lane change that starts on a slippery patch
% The driver (steering controller 'stateFeedback', the same as in
% script_demo_VD_brakeAndSwerve step 4) changes from the right lane to the
% left lane over 50 m, from X = 50 m to X = 100 m. A wet, slippery patch
% (mu 0.3) covers the right lane from X = 40 to 75 m, where the steering
% for the lane change is needed most. Only the right lane is slippery: as
% the car moves left, its left wheels leave the patch first.
% EDIT HERE: the patch friction and place, the brake torques (N-m)
lanePatchFriction = 0.3;
lanePatchStation = 90;                         % station 90 m = X 40 m
lanePatchLength = 35;                          % m
laneBrakeTorques = [0 2500];

laneController = struct('Type', 'stateFeedback', 'Parameters', struct( ...
	'LookAheadDistance', 5, 'ProportionalGain', 0.05, 'HeadingGain', 0.5, 'MaxSteeringAngle', 30*pi/180));
[lanePath, lanePathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=50, FigNum=-1);
laneController.ReferencePath = lanePath;
roadLanePatch = fcn_VD_fillStandardRoadSurface('lanePatch', LowFriction=lanePatchFriction, ...
	PatchStart=lanePatchStation, PatchLength=lanePatchLength, LaneWidth=lanePathInfo.LaneWidth);
roadCasesB = {roadDry, roadLanePatch};
laneTimes = (0:0.01:8)';
brakeStartTime = 50/speedStart;                % the brake comes on where the lane change starts

figLane = figure(3); clf(figLane);
laneAxes = axes(figLane); hold(laneAxes, 'on'); grid(laneAxes, 'on');
fcn_INTERNAL_drawFrictionBoxes(laneAxes, roadLanePatch);
plot(laneAxes, lanePath(:,1), lanePath(:,2), 'w--', 'LineWidth', 1.5, 'DisplayName', 'lane to follow');
fprintf(1, '\nStep 3: closed-loop lane change (dt7dof) over a patch of mu %.2f in the right lane\n', lanePatchFriction);
fprintf(1, '   %10s %12s %14s %18s %14s\n', 'road', 'brake (N-m)', 'ends left (m)', 'farthest off (m)', 'wheels lock?');
caseColors = {'b', [0.85 0.5 0]; 'r', [0.5 0 0.5]};
for ith_road = 1:2
	for ith_brake = 1:numel(laneBrakeTorques)
		brakeOn = -laneBrakeTorques(ith_brake)*(laneTimes >= brakeStartTime);
		[laneStates, ~, ~, laneResults] = fcn_VD_dt7dofRK4([speedStart 0 0 0 0 0], 0.01, laneTimes([1 end])', ...
			[laneTimes zeros(size(laneTimes)) brakeOn], vehicleParameters, RoadSurface=roadCasesB{ith_road}, ...
			SteeringController=laneController, FigNum=-1);
		cgOffsets = nan(size(laneStates,1),1);
		for ith_row = 1:size(laneStates,1)
			cgOffsets(ith_row) = fcn_VD_pathLateralOffset(laneStates(ith_row,8:9), lanePath, FigNum=-1);
		end
		fprintf(1, '   %10s %12.0f %14.2f %18.2f %14s\n', roadCasesB{ith_road}.Name, laneBrakeTorques(ith_brake), ...
			laneStates(end,9), max(abs(cgOffsets)), string(any(laneStates(:,4:7)==0, 'all')));
		plot(laneAxes, laneStates(:,8), laneStates(:,9), '-', 'Color', caseColors{ith_road, ith_brake}, 'LineWidth', 1.5, ...
			'DisplayName', sprintf('%s road, brake %.0f N-m', roadCasesB{ith_road}.Name, laneBrakeTorques(ith_brake)));
	end
end
xlim(laneAxes, [0 160]);
ylim(laneAxes, [-4 8]);
xlabel(laneAxes, 'X (m)'); ylabel(laneAxes, 'Y (m)');
title(laneAxes, sprintf('Step 3: lane change at %.0f mph over a patch of \\mu = %.2f in the right lane', speedStart/0.44704, lanePatchFriction));
% Grey legend box, so the white lane line shows in it; grid over the road
legend(laneAxes, 'Location', 'southeast', 'Color', [0.8 0.8 0.8]);
set(laneAxes, 'Layer', 'top');

%% 4. Split mu: the left wheels on ice
% Straight braking from 20 m/s, the car centered on the line between ice
% (left) and dry road (right). The right tires pull back harder, so the
% car turns right by itself. With the road's friction looked up from where
% each wheel IS, a wheel that crosses the line gets the other side's
% friction; fixed per-wheel friction (script_demo_VD_brakeAndSwerve step 5)
% cannot do that.
% Then a driver holds the lane: the same steering controller follows a
% straight path along the car's lane and steers against the turn. At this
% brake torque a few degrees of steering are enough to stop straight; at
% 3000 N-m even full steering (30 deg) cannot save it (a sweep of 1000 to
% 3000 N-m at 20 and 25 m/s: Documents/Documentation_VDClass_DemoLowFrictionPatch.md).
% EDIT HERE: speed, brake torque, the friction of the ice side
splitSpeed = 20;                               % m/s
splitBrakeTorque = 2000;                       % N-m, all four wheels
splitIceFriction = 0.1;

roadSplit = fcn_VD_fillStandardRoadSurface('split mu', LowFriction=splitIceFriction);
splitInputs = [0 0 -splitBrakeTorque; 10 0 -splitBrakeTorque];
straightLane = [-50 0; 500 0];
holdLaneController = laneController;
holdLaneController.ReferencePath = straightLane;
[openStates, ~, ~, openResults] = fcn_VD_dt7dofRK4([splitSpeed 0 0 0 0 0], 0.01, [0 10], splitInputs, vehicleParameters, ...
	RoadSurface=roadSplit, FigNum=-1);
[heldStates, ~, heldInputs, heldResults] = fcn_VD_dt7dofRK4([splitSpeed 0 0 0 0 0], 0.01, [0 10], splitInputs, vehicleParameters, ...
	RoadSurface=roadSplit, SteeringController=holdLaneController, FigNum=-1);
fprintf(1, '\nStep 4: split-mu braking (%.0f N-m) from %.0f m/s, left wheels on mu %.2f\n', splitBrakeTorque, splitSpeed, splitIceFriction);
fprintf(1, '   no steering:        heading at the end %6.1f deg (negative is right), ends Y = %5.2f m, %s\n', ...
	openStates(end,10)*180/pi, openStates(end,9), openResults.EndReason);
fprintf(1, '   driver holds lane:  heading at the end %6.1f deg, farthest from the lane %.2f m, %s; most steering %.1f deg\n', ...
	heldStates(end,10)*180/pi, max(abs(heldStates(:,9))), heldResults.EndReason, max(abs(heldInputs(:,1)))*180/pi);

figSplit = figure(4); clf(figSplit);
splitAxes = axes(figSplit); hold(splitAxes, 'on'); grid(splitAxes, 'on'); axis(splitAxes, 'equal');
fcn_INTERNAL_drawFrictionBoxes(splitAxes, roadSplit);
plot(splitAxes, openStates(:,8), openStates(:,9), 'r-', 'LineWidth', 2, 'DisplayName', 'no steering');
plot(splitAxes, heldStates(:,8), heldStates(:,9), 'b-', 'LineWidth', 2, 'DisplayName', 'driver holds the lane');
% The car's heading every half second, as a short line from the CG
for ith_row = 1:50:size(openStates,1)
	plot(splitAxes, openStates(ith_row,8) + [0 3*cos(openStates(ith_row,10))], openStates(ith_row,9) + [0 3*sin(openStates(ith_row,10))], ...
		'r-', 'LineWidth', 1, 'HandleVisibility', 'off');
end
xlim(splitAxes, [-5 max([openStates(:,8); heldStates(:,8)]) + 5]);
ylim(splitAxes, [-8 6]);
xlabel(splitAxes, 'X (m)'); ylabel(splitAxes, 'Y (m)');
title(splitAxes, sprintf('Step 4: braking %.0f N-m from %.0f m/s, left wheels on \\mu = %.2f (short red lines: heading)', splitBrakeTorque, splitSpeed, splitIceFriction));
legend(splitAxes, 'Location', 'southeast');
set(splitAxes, 'Layer', 'top');   % grid over the road

%% 5. Make it yours
% * Change the EDIT HERE values: speeds, torques, patch places and frictions.
% * Any standard road takes Name=Value changes, for example
%   fcn_VD_fillStandardRoadSurface('gravelShoulder', ShoulderFriction=0.4, FigNum=1).
% * Build your own road: a structure with Friction.Type 'stRegions' and
%   one box per row [sStart sEnd tLow tHigh mu] (fcn_VD_roadSurface). Where
%   boxes overlap, the lowest mu wins.
% * Give the road a curved ReferencePath: the boxes follow the curve.
% * Step 3: move the patch into the left lane (tLow -LaneWidth, tHigh 0),
%   where the lane change ends: is that harder or easier?
fprintf(1, '\nDone: see figures 2 to 4, and 12 to 15 for the roads.\n');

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

%% fcn_INTERNAL_drawFrictionBoxes
function fcn_INTERNAL_drawFrictionBoxes(axesHandle, roadSurface)
% Shades each friction box of a road on an X-Y plot, following the road;
% edges at -Inf/Inf are drawn at the road's ends or 3 lanes out
referencePath = roadSurface.ReferencePath;
pathLength = sum(sqrt(sum(diff(referencePath).^2, 2)));
% The road itself first (the default friction, in no box), then the boxes,
% so a white page is never mistaken for ice
regions = [-Inf Inf -Inf Inf roadSurface.Friction.DefaultValue; roadSurface.Friction.Regions];
% Each box in its friction's color: ice almost white, wet blue-grey, dry grey
[~, boxColors] = fcn_VD_roadFrictionColormap(FrictionValues=regions(:,5), FigNum=-1);
for ith_box = 1:size(regions,1)
	box = regions(ith_box,:);
	box(1:2) = min(max(box(1:2), 0), pathLength);
	box(3:4) = min(max(box(3:4), -12), 12);
	stations = linspace(box(1), box(2), 50)';
	outlineSt = [stations box(3)*ones(50,1); flipud(stations) box(4)*ones(50,1)];
	outlineXY = real(fcn_Path_convertSt2XY(referencePath, outlineSt, [], -1));
	fill(axesHandle, outlineXY(:,1), outlineXY(:,2), boxColors(ith_box,:), 'FaceAlpha', 1, 'EdgeColor', [0.5 0.5 0.5], ...
		'DisplayName', sprintf('\\mu = %.2f%s', box(5), repmat(' (the road)', 1, ith_box==1)));
end
end % Ends fcn_INTERNAL_drawFrictionBoxes
