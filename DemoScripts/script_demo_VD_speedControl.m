%% script_demo_VD_speedControl
% Demo: a speed controller takes a car from rest to 25 m/s and back to rest. Panel
% 1: why the usual tire models fail near zero speed. Panel 2: the kinematic model,
% which works there and only there. Panel 3: one tire model that also works at rest,
% because slip is a state. Panel 4: from rest to 25 m/s and back to rest. Panel 5:
% P and PI controllers, and how quick a PI controller can be. Panel 6: wheels that
% spin on ice. Panel 7: the main points. Panels 4 and 6 are animated, once each.
%
% The drives come from fcn_VD_dt7dofRK4 with its option TireSlipStates (W202), and
% the controllers from fcn_VD_controllerDriverSpeedProportionalIntegral. Panel 1's
% left plot comes from fcn_VD_st2dofRK4. Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_speedControl.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_speedControl
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_speedControl
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, times in s, distances in m, torques in N-m and yaw rates
% in degrees per second (deg/s).
%
% This script was written on 2027_01_01 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_speedControl
%   % * First write (W200, D378, D380, D384), after two rounds of pictures of it
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   %   number, a unit on every number, and the axes' units in square brackets

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
timeConstant = 0.5;                  % s, of the PI controller that drives panel 4; panel 5 compares it
otherTimeConstants = [2 0.25];       % s, panel 5
topSpeed = 25;                       % m/s, panels 4 and 5
targetAcceleration = 2.5;            % m/s^2, how fast the target rises and falls
secondsAtTop = 10;                   % s
maxDriveTorque = 1500;               % N-m, all wheels, panels 4 and 5
stepSpeeds = [20 1 0.3];             % m/s, panel 1, left
stepSteering = 5;                    % deg at the front wheels, panel 1, left
stepDeltaT = 0.01;                   % s, panel 1, left: the time step that is too long for the last speed
turnSteering = 2;                    % deg, panel 2
launchSteering = 1;                  % deg, panel 3, right
iceTorques = [240 300];              % N-m, both front wheels together, panel 6
iceFriction = 0.1;
iceTime = 3;                         % s
timesFaster = 4;                     % panel 4 plays this many times faster than real time
timesSlower = 2;                     % panel 6 plays this many times slower
secondsPerFrame = 0.04;              % s, all animations
secondsPerStill = 3;                 % s, how long a still panel shows while playing; to read on, pause (L044)
secondsAtEnd = 1;                    % s, how long an animation stands still at its end before the next panel

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_dt7dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
	error('Run script_demo_VD first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', num2str(demoMenuChoice));
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: Speed control from rest, and back to rest', demoLabel);

%% The work: every result the panels show, computed first
% The runs take a while, so they are done once and kept in
% Data/demoData_speedControl.mat (fcn_VD_demoStoredResults). They are done
% again when a setting changes, or after typing demoRecompute = true before
% running this script; the menu's test does that
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
prius = vehicleFile.vehicleParameters;
runsFile = fullfile('Data', 'demoData_speedControl.mat');
resultSettings = struct('vehicleParameters', prius, 'timeConstants', [timeConstant otherTimeConstants], 'topSpeed', topSpeed, 'targetAcceleration', targetAcceleration, ...
	'secondsAtTop', secondsAtTop, 'maxDriveTorque', maxDriveTorque, 'stepSpeeds', stepSpeeds, 'stepSteering', stepSteering, 'stepDeltaT', stepDeltaT, ...
	'launchSteering', launchSteering, 'iceTorques', iceTorques, 'iceFriction', iceFriction, 'iceTime', iceTime);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about half a minute");
stepRuns = storedResults.StepRuns;             % panel 1, one run per speed
launchRun = storedResults.LaunchRun;           % panel 3: speeding up with the steering turned a little
speedRuns = storedResults.SpeedRuns;           % panels 4 and 5: PI with each time constant, then P
iceRuns = storedResults.IceRuns;               % panel 6, one run per torque

% The car's numbers, and how fast its tires react
car = fcn_VD_brushModelParameters(prius, Model="dt7dof", FigNum=-1);
frontStiffness = car.Ca(1) + car.Ca(4);                                                   % N/rad, both tires of an axle
rearStiffness = car.Ca(2) + car.Ca(3);
staticLoads = car.m*9.81/(2*car.L)*[car.b; car.a; car.a; car.b];                          % N, FL RL RR FR
slipStates = fcn_VD_tireSlipStates("defaults", car, staticLoads);
rateSpeeds = logspace(-1, log10(30), 100);                                                % m/s
tireRates = struct('Speeds', rateSpeeds, ...
	'Wheels', max(car.Cx(:).*car.Re(:).^2./car.Iw(:))./rateSpeeds, ...                    % 1/s, slip from the speeds
	'Sideways', (frontStiffness + rearStiffness)/car.m./rateSpeeds, ...
	'SlipStates', 2*pi*max(slipStates.FrequencyWheel), ...                                % 1/s, slip as a state
	'Steps', [0.01 0.001], 'StepLimits', 2.8./[0.01 0.001]);                              % Runge-Kutta needs steps below 2.8/rate
crossingSpeeds = tireRates.Wheels(1)*rateSpeeds(1)./tireRates.StepLimits;                 % m/s, below them those steps are too long

% Steady turns: the kinematic car and the one with tires
understeer = car.m/car.L*(car.b/frontStiffness - car.a/rearStiffness);                    % rad per m/s^2
turnSpeeds = linspace(0, 25, 101);                                                        % m/s
steadyTurns = struct('Speeds', turnSpeeds, 'Kinematic', turnSteering*turnSpeeds/car.L, ...                          % deg/s
	'Tires', turnSteering*turnSpeeds./(car.L + understeer*turnSpeeds.^2));
turnDifference = @(speed) 100*(1 - 1/(1 + understeer*speed^2/car.L));                     % percent

% The numbers the texts give
firstAt = @(speed) find(launchRun.Speed >= speed, 1);                                      % the sample at which the car reaches a speed
launchGap = @(speed) 100*abs(launchRun.YawRate(firstAt(speed))/launchRun.Kinematic(firstAt(speed)) - 1);           % percent
speedErrors = arrayfun(@(run) run.Speed - run.Target, speedRuns, 'UniformOutput', false);                            % m/s
riseTime = topSpeed/targetAcceleration;                                                   % s, when the target stops rising
fallTime = riseTime + secondsAtTop;                                                       % s, when it begins to fall
errorTimes = speedRuns(1).Times < fallTime;
largestBehind = cellfun(@(errors) -min(errors(errorTimes)), speedErrors);                 % m/s
largestOver = cellfun(@(errors) max(errors(errorTimes)), speedErrors);                    % m/s
errorsAtTop = cellfun(@(errors) errors(find(errorTimes, 1, 'last')), speedErrors);        % m/s, just before the target falls
restTime = speedRuns(1).RestTime;                                                         % s
iceGrip = iceFriction*(staticLoads(1)*car.Re(1) + staticLoads(4)*car.Re(4));              % N-m, both front wheels at rest
iceEnds = arrayfun(@(run) [run.Speed(end) run.Tread(end)], iceRuns, 'UniformOutput', false);                         % m/s, [car tread]

% Which samples the animations show. Each plays once, then stands still for a moment
frameEvery = @(run, secondsInRun) 1:round(secondsInRun/(run.Times(2) - run.Times(1))):numel(run.Times);
holdAtEnd = @(frames) [frames, repmat(frames(end), 1, round(secondsAtEnd/secondsPerFrame))];
driveFrames = holdAtEnd(frameEvery(speedRuns(1), secondsPerFrame*timesFaster));
iceFrames = holdAtEnd(frameEvery(iceRuns(1), secondsPerFrame/timesSlower));
c = fcn_INTERNAL_colors;

%% The panels: one per step of the story
makePanel = @(heading, body, numSteps, seconds, drawFunction) struct('Lines', {{heading; body}}, 'Nsteps', numSteps, 'Seconds', seconds, ...
	'DrawFcn', drawFunction, 'InPlace', true);
panels = [ ...
	makePanel('Panel 1: Why the usual tire models fail near zero speed', sprintf(['A tire''s SLIP is usually a speed divided by the wheel''s speed, so the slower the car, the faster the tires react. ' ...
		'Left: the same step of steering at three speeds, simulated in steps of %g s. At %g m/s the answer runs away at once. Right: above a thin line, time steps of that size are too long. ' ...
		'With wheel spin, steps of %g s are too long below %.0f m/s, and steps of %g s below %.0f m/s.'], stepDeltaT, stepSpeeds(end), tireRates.Steps(1), crossingSpeeds(1), tireRates.Steps(2), crossingSpeeds(2)), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawFailure(demoAxes, stepRuns, tireRates)); ...
	makePanel('Panel 2: The kinematic model works at low speed, and only there', sprintf(['A KINEMATIC car has wheels that roll where they point, so nothing is divided by speed. In a steady turn with %g degrees of steering it turns almost ' ...
		'like the car with tires at 2 m/s: %.1f%% apart. At %g m/s they are %.0f%% apart.'], turnSteering, turnDifference(2), turnSpeeds(end), turnDifference(turnSpeeds(end))), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSteadyTurns(demoAxes, steadyTurns)); ...
	makePanel('Panel 3: One tire model that also works at rest: slip as a state', sprintf(['Now each tire is a SPRING: sliding stretches it, and rolling relaxes it. Nothing is divided by speed. ' ...
		'Left: the tires no longer react faster as the car slows, so steps of %g s are short enough at every speed. Right: speeding up from rest with %g degree of steering, this car follows the kinematic turn by itself, ' ...
		'%.0f%% apart at 1 m/s and %.0f%% at 2 m/s.'], tireRates.Steps(2), launchSteering, launchGap(1), launchGap(2)), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSlipStates(demoAxes, tireRates, launchRun)); ...
	makePanel(sprintf('Panel 4: From rest to %g m/s, and back to rest', topSpeed), sprintf(['A PI speed controller, with a time constant of %g s, drives the car. Its target rises and falls by %g m/s each second. ' ...
		'The car goes %.1f m/s over when the target stops rising, then settles on it. It is at rest %.2f s after the target is, and the brakes hold it there. Shown %g times faster than real time.'], ...
		timeConstant, targetAcceleration, largestOver(1), restTime - (fallTime + riseTime), timesFaster), ...
		numel(driveFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawDrive(demoAxes, prius, speedRuns(1), driveFrames, stepIndex)); ...
	makePanel('Panel 5: Speed controllers compared: P against PI, and slow against quick', sprintf(['The same drive, up to the moment the target falls. Left: a P controller needs an error to ask for torque, so it stays behind: %.1f m/s while the target rises, and %.2f m/s at the top. ' ...
		'A PI controller adds up past errors, and removes both. Right: the TIME CONSTANT sets how hard a PI controller reacts. With %g s the car falls up to %.1f m/s behind, with %g s up to %.1f m/s, and with %g s up to %.1f m/s.'], ...
		largestBehind(4), -errorsAtTop(4), otherTimeConstants(1), largestBehind(2), timeConstant, largestBehind(1), otherTimeConstants(2), largestBehind(3)), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawControllers(demoAxes, speedRuns, speedErrors, errorTimes, [timeConstant otherTimeConstants timeConstant])); ...
	makePanel('Panel 6: Wheels that spin on ice', sprintf(['Two cars start from rest on ice (friction %g), where the front tires can hold %.0f N-m. With %g N-m the wheels grip, and the tread moves with the car (the yellow marks show how the front wheels turn). ' ...
		'With %g N-m they spin: after %g s the tread runs at %.0f m/s, and the car at %.1f m/s. That is %.0f%% more torque for %.0f%% more speed. Shown %g times slower than real time.'], ...
		iceFriction, iceGrip, iceTorques, iceTime, iceEnds{2}([2 1]), 100*(iceTorques(2)/iceTorques(1) - 1), 100*(iceEnds{2}(1)/iceEnds{1}(1) - 1), timesSlower), ...
		numel(iceFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawIce(demoAxes, prius, iceRuns, iceTorques, iceFrames, stepIndex)); ...
	makePanel('Panel 7 (summary): What the panels showed', '', 1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, { ...
		'With slip from the speeds, the tires react too fast as the car stops', sprintf('Below %.0f m/s even steps of %g s are too long for the wheels (panel 1).', crossingSpeeds(2), tireRates.Steps(2)), c.Orange; ...
		'At low speed a kinematic car turns almost like one with tires', sprintf('%.1f%% apart at 2 m/s, but %.0f%% at %g m/s (panel 2).', turnDifference(2), turnDifference(turnSpeeds(end)), turnSpeeds(end)), c.Red; ...
		sprintf('With slip as a state, one tire model works from rest to %g m/s and back', topSpeed), 'It turns like the kinematic car at low speed (panel 3), and it stops and stays at rest (panel 4).', c.Blue; ...
		'A PI controller removes the error that a P controller leaves', sprintf('A time constant of %g s instead of %g s keeps the car within %.1f m/s instead of %.1f m/s (panel 5).', timeConstant, otherTimeConstants(1), largestBehind(1:2)), c.Violet; ...
		'Past the tires'' grip, more torque spins the wheels', sprintf('%.0f%% more torque, %.0f%% more speed (panel 6).', 100*(iceTorques(2)/iceTorques(1) - 1), 100*(iceEnds{2}(1)/iceEnds{1}(1) - 1)), c.Pink}))];

%% Play the panels
% A reader (or an explanation file) may set demoStartPanel to open the demo at
% that panel
startPanel = 1;
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
end
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_speedControl', StartPanel=startPanel, FigureSize=[960 940]);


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

%% fcn_INTERNAL_computeResults
function storedResults = fcn_INTERNAL_computeResults(settings)
% Every run of the demo, from the settings alone
vehicleParameters = settings.vehicleParameters;
wheelbase = vehicleParameters.DistancesWheelbase;

% Panel 1: a step of steering on the 2-DOF model, whose tires use slip from the speeds
steeringAngle = pi/180*settings.stepSteering;
for ith_speed = numel(settings.stepSpeeds):-1:1
	speed = settings.stepSpeeds(ith_speed);
	[states, times] = fcn_VD_st2dofRK4([0 0 0 0 0], settings.stepDeltaT, [0 1], [0 steeringAngle; 1 steeringAngle], vehicleParameters, speed, -1);
	yawShare = states(:,2)/(speed*tan(steeringAngle)/wheelbase);                          % of the kinematic yaw rate
	yawShare(find(abs(yawShare) > 20, 1) + 1:end) = NaN;                                  % it has run away
	storedResults.StepRuns(ith_speed) = struct('Speed', speed, 'Times', times, 'YawShare', yawShare);
end

% Panels 4 and 5: PI with each time constant, then P with the first one; panel 3:
% the first again, with a little steering
numPI = numel(settings.timeConstants);
for ith_run = numPI + 1:-1:1
	storedResults.SpeedRuns(ith_run) = fcn_INTERNAL_drive(settings, settings.timeConstants(mod(ith_run - 1, numPI) + 1), ith_run > numPI, 0);
end
storedResults.LaunchRun = fcn_INTERNAL_drive(settings, settings.timeConstants(1), false, pi/180*settings.launchSteering);

% Panel 6: a steady torque from rest, on ice
for ith_run = numel(settings.iceTorques):-1:1
	torque = settings.iceTorques(ith_run);
	[states, times, inputsUsed, results] = fcn_VD_dt7dofRK4([0 0 0 0 0 0], 0.01, [0 settings.iceTime], [0 0 torque; settings.iceTime 0 torque], vehicleParameters, ...
		FrictionCoefficient=settings.iceFriction, TireSlipStates="defaults", FigNum=-1);
	storedResults.IceRuns(ith_run) = fcn_INTERNAL_keep(states, times, inputsUsed, results, zeros(size(times)), 0, wheelbase);
end
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_drive
function run = fcn_INTERNAL_drive(settings, timeConstant, flagProportionalOnly, steeringAngle)
% One drive from rest to the top speed and back to rest, by a speed controller
riseTime = settings.topSpeed/settings.targetAcceleration;                                 % s
fallTime = riseTime + settings.secondsAtTop;
endTime = fallTime + riseTime + 4;
targetAt = @(time) max(0, min(min(settings.topSpeed, settings.targetAcceleration*time), settings.topSpeed - settings.targetAcceleration*(time - fallTime)));   % m/s
parameters = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", settings.vehicleParameters, TimeConstant=timeConstant);
parameters.MaxDriveTorque = settings.maxDriveTorque;
if flagProportionalOnly
	parameters.IntegralGain = 0;
end
speedController = struct('Parameters', parameters, 'Function', ...
	@(vehicleState, states, parameters, deltaT, varargin) fcn_INTERNAL_followTarget(vehicleState, states, parameters, deltaT, targetAt));
[states, times, inputsUsed, results] = fcn_VD_dt7dofRK4([0 0 0 0 0 0], 0.01, [0 endTime], [0 steeringAngle 0; endTime steeringAngle 0], settings.vehicleParameters, ...
	TorqueController=speedController, FrictionCoefficient=0.9, TireSlipStates="defaults", FigNum=-1);
run = fcn_INTERNAL_keep(states, times, inputsUsed, results, targetAt(times), steeringAngle, settings.vehicleParameters.DistancesWheelbase);
end % Ends fcn_INTERNAL_drive

%% fcn_INTERNAL_followTarget
function [totalTorque, states] = fcn_INTERNAL_followTarget(vehicleState, states, parameters, deltaT, targetAt)
% The library's PI controller, with a target that changes in time. The states are
% the time so far, and the controller's own one
if isempty(states)
	states = [0 0];
end
parameters.TargetSpeed = targetAt(states(1));
[totalTorque, speedIntegral] = fcn_VD_controllerDriverSpeedProportionalIntegral(vehicleState, states(2), parameters, deltaT, FigNum=-1);
states = [states(1) + deltaT, speedIntegral];
end % Ends fcn_INTERNAL_followTarget

%% fcn_INTERNAL_keep
function run = fcn_INTERNAL_keep(states, times, inputsUsed, results, target, steeringAngle, wheelbase)
% What the drawings and plots need of a run, one row per time
rollingRadius = results.Vehicle.Re(1);                                                    % m, a front wheel
run = struct('Times', times, 'Speed', states(:,1), 'Target', target, 'Place', states(:,8), ...       % s, m/s, m/s, m
	'YawRate', 180/pi*states(:,3), 'Kinematic', 180/pi*states(:,1)*tan(steeringAngle)/wheelbase, ... % deg/s
	'Tread', rollingRadius*states(:,4), 'WheelAngle', cumtrapz(times, states(:,4)), ...              % m/s, rad, the left front wheel
	'Torque', sum(inputsUsed(:,2:5), 2), 'RestTime', results.StopTime);                              % N-m, s
end % Ends fcn_INTERNAL_keep

%% fcn_INTERNAL_drawFailure
function stepLines = fcn_INTERNAL_drawFailure(demoAxes, stepRuns, tireRates)
% Panel 1: the answer that runs away, and how fast the tires react against speed
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
runColors = [c.Dark; c.Middle; c.Brown];
leftAxes = fcn_INTERNAL_plotTile(demoAxes, 1, 'Time [s]', 'Yaw rate / kinematic yaw rate');
for ith_run = 1:numel(stepRuns)
	lines(ith_run) = plot(leftAxes, stepRuns(ith_run).Times, stepRuns(ith_run).YawShare, '-', 'LineWidth', 3, 'Color', runColors(ith_run,:)); %#ok<AGROW>
end
set(leftAxes, 'YLim', [-3 5]);
legend(leftAxes, lines, arrayfun(@(run) sprintf('%g m/s', run.Speed), stepRuns, 'UniformOutput', false), 'Location', 'southeast', 'FontSize', 11);
rightAxes = fcn_INTERNAL_plotTile(demoAxes, 2, 'Speed [m/s]', 'How fast the tires react [1/s]');
wheelLine = plot(rightAxes, tireRates.Speeds, tireRates.Wheels, '-', 'LineWidth', 4, 'Color', c.Orange);
sidewaysLine = plot(rightAxes, tireRates.Speeds, tireRates.Sideways, '-', 'LineWidth', 4, 'Color', c.Teal);
limitLines = fcn_INTERNAL_stepLimits(rightAxes, tireRates, 1:2);
set(rightAxes, 'XScale', 'log', 'YScale', 'log', 'YLim', [1 3E6], 'XMinorGrid', 'off', 'YMinorGrid', 'off');
legend(rightAxes, [wheelLine sidewaysLine limitLines], {'wheel spin', 'sideways', sprintf('limit for steps of %g s', tireRates.Steps(1)), sprintf('limit for steps of %g s', tireRates.Steps(2))}, ...
	'Location', 'northeast', 'FontSize', 11);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawFailure

%% fcn_INTERNAL_drawSteadyTurns
function stepLines = fcn_INTERNAL_drawSteadyTurns(demoAxes, steadyTurns)
% Panel 2: the yaw rate of both cars in steady turns, and their difference
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
leftAxes = fcn_INTERNAL_plotTile(demoAxes, 1, 'Speed [m/s]', 'Yaw rate [deg/s]');
plot(leftAxes, steadyTurns.Speeds, steadyTurns.Kinematic, '-', 'LineWidth', 4, 'Color', c.Red);
plot(leftAxes, steadyTurns.Speeds, steadyTurns.Tires, '-', 'LineWidth', 4, 'Color', c.Orange);
legend(leftAxes, {'kinematic', 'with tires'}, 'Location', 'northwest', 'FontSize', 11);
rightAxes = fcn_INTERNAL_plotTile(demoAxes, 2, 'Speed [m/s]', 'How far apart [%]');
plot(rightAxes, steadyTurns.Speeds(2:end), 100*(1 - steadyTurns.Tires(2:end)./steadyTurns.Kinematic(2:end)), '-', 'LineWidth', 4, 'Color', c.Dark);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawSteadyTurns

%% fcn_INTERNAL_drawSlipStates
function stepLines = fcn_INTERNAL_drawSlipStates(demoAxes, tireRates, run)
% Panel 3: how fast the tires react in both ways, and the turn while speeding up
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
leftAxes = fcn_INTERNAL_plotTile(demoAxes, 1, 'Speed [m/s]', 'How fast the tires react [1/s]');
usualLine = plot(leftAxes, tireRates.Speeds, tireRates.Wheels, '-', 'LineWidth', 4, 'Color', c.Orange);
stateLine = plot(leftAxes, tireRates.Speeds, tireRates.SlipStates*ones(size(tireRates.Speeds)), '-', 'LineWidth', 4, 'Color', c.Blue);
limitLine = fcn_INTERNAL_stepLimits(leftAxes, tireRates, 2);
set(leftAxes, 'XScale', 'log', 'YScale', 'log', 'YLim', [100 2E6], 'XMinorGrid', 'off', 'YMinorGrid', 'off');
legend(leftAxes, [usualLine stateLine limitLine], {'slip from the speeds', 'slip as a state', sprintf('limit for steps of %g s', tireRates.Steps(2))}, 'Location', 'northeast', 'FontSize', 11);
rightAxes = fcn_INTERNAL_plotTile(demoAxes, 2, 'Time [s]', 'Yaw rate [deg/s]');
isShown = run.Times <= 3;
plot(rightAxes, run.Times(isShown), run.Kinematic(isShown), '-', 'LineWidth', 8, 'Color', c.Red);
plot(rightAxes, run.Times(isShown), run.YawRate(isShown), '-', 'LineWidth', 3, 'Color', c.Blue);
legend(rightAxes, {'kinematic', 'slip as a state'}, 'Location', 'northwest', 'FontSize', 11);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawSlipStates

%% fcn_INTERNAL_drawDrive
function stepLines = fcn_INTERNAL_drawDrive(demoAxes, vehicleParameters, run, frames, stepIndex)
% Panel 4, one frame: the car along its road, and below it speed and torque
stepLines = {};
now = frames(stepIndex);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	c = fcn_INTERNAL_colors;
	held.Road = fcn_INTERNAL_tile(demoAxes, [0.09 0.54 0.88 0.18]);
	set(held.Road, 'XLim', [-30, max(run.Place) + 30], 'YLim', [0 1], 'YTick', [], 'YGrid', 'off');
	patch(held.Road, [-30 max(run.Place)+30 max(run.Place)+30 -30], [0 0 0.25 0.25], c.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
	xlabel(held.Road, 'Distance [m] (the car is drawn much larger)', 'FontWeight', 'bold');
	% The car, in axes of its own that move along the road
	roadPlace = get(held.Road, 'InnerPosition');
	figurePixels = getpixelposition(ancestor(demoAxes, 'figure'));
	carWidth = 0.17;
	carHeight = carWidth*figurePixels(3)/figurePixels(4)*1.75/5.0;                        % so that 5.0 m by 1.75 m fill it
	held.CarAxes = fcn_INTERNAL_blankTile(demoAxes, [0.5 0.5 0.1 0.1]);
	set(held.CarAxes, 'InnerPosition', [0.1, roadPlace(2) + 0.25*roadPlace(4), carWidth, carHeight], 'XLim', [-2.5 2.5], 'YLim', [0 1.75], 'DataAspectRatio', [1 1 1]);
	fcn_VD_plotVehicleStickFigureSide(vehicleParameters, struct(), PlotDetails=struct('AxesHandle', held.CarAxes, 'Color', c.Blue));
	held.CarWidth = carWidth;
	speedAxes = fcn_INTERNAL_tile(demoAxes, [0.09 0.07 0.38 0.34]);
	xlabel(speedAxes, 'Time [s]', 'FontWeight', 'bold');
	ylabel(speedAxes, 'Speed [m/s]', 'FontWeight', 'bold');
	targetLine = plot(speedAxes, run.Times, run.Target, '-', 'LineWidth', 9, 'Color', c.Target);
	carLine = plot(speedAxes, run.Times, run.Speed, '-', 'LineWidth', 2.5, 'Color', c.Blue);
	set(speedAxes, 'XLim', run.Times([1 end])', 'YLim', max(run.Target)*[-0.08 1.15]);
	legend(speedAxes, [targetLine carLine], {'target', 'car'}, 'Location', 'south', 'FontSize', 11, 'AutoUpdate', 'off');
	torqueAxes = fcn_INTERNAL_tile(demoAxes, [0.59 0.07 0.38 0.34]);
	xlabel(torqueAxes, 'Time [s]', 'FontWeight', 'bold');
	ylabel(torqueAxes, {'Torque on all wheels [N-m]', '(+ drives, - brakes)'}, 'FontWeight', 'bold');
	plot(torqueAxes, run.Times, run.Torque, '-', 'LineWidth', 2.5, 'Color', c.Dark);
	set(torqueAxes, 'XLim', run.Times([1 end])', 'YLim', [min(run.Torque) max(run.Torque)] + 200*[-1 1]);
	held.Dots = [plot(speedAxes, 0, 0, 'o', 'MarkerSize', 9, 'MarkerFaceColor', c.Blue, 'MarkerEdgeColor', 'k'), ...
		plot(torqueAxes, 0, 0, 'o', 'MarkerSize', 9, 'MarkerFaceColor', c.Dark, 'MarkerEdgeColor', 'k')];
	held.Words = text(held.Road, 0.015, 0.87, '', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 13);
	setappdata(demoAxes, 'demoPanels_held', held);
end
roadPlace = get(held.Road, 'InnerPosition');
roadLimits = get(held.Road, 'XLim');
carPlace = get(held.CarAxes, 'InnerPosition');
carPlace(1) = roadPlace(1) + roadPlace(3)*(run.Place(now) - roadLimits(1))/diff(roadLimits) - held.CarWidth/2;
set(held.CarAxes, 'InnerPosition', carPlace);
set(held.Dots(1), 'XData', run.Times(now), 'YData', run.Speed(now));
set(held.Dots(2), 'XData', run.Times(now), 'YData', run.Torque(now));
set(held.Words, 'String', sprintf('%4.1f s   %4.1f m/s', run.Times(now), abs(run.Speed(now))));
end % Ends fcn_INTERNAL_drawDrive

%% fcn_INTERNAL_drawControllers
function stepLines = fcn_INTERNAL_drawControllers(demoAxes, runs, speedErrors, isShown, timeConstants)
% Panel 5: speed minus target, P against PI, and PI with three time constants
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
plotSets = {[4 1], 2, [c.Violet; c.Blue]; [2 1 3], 3, [c.Sky; c.Blue; c.Green]};           % which runs, in which colors
for ith_plot = 1:2
	[whichRuns, numRuns, runColors] = plotSets{ith_plot,:};
	plotAxes = fcn_INTERNAL_plotTile(demoAxes, ith_plot, 'Time [s]', {'Speed minus target [m/s]', '(negative: the car is behind)'});
	plot(plotAxes, [0 runs(1).Times(find(isShown, 1, 'last'))], [0 0], '-', 'LineWidth', 6, 'Color', c.Target, 'HandleVisibility', 'off');
	names = cell(1, numRuns);
	for ith_run = 1:numRuns
		thisRun = whichRuns(ith_run);
		plot(plotAxes, runs(thisRun).Times(isShown), speedErrors{thisRun}(isShown), '-', 'LineWidth', 3, 'Color', runColors(ith_run,:));
		names{ith_run} = sprintf('%s, %g s', fcn_INTERNAL_pick(thisRun == 4, 'P', 'PI'), timeConstants(thisRun));
	end
	legend(plotAxes, names, 'Location', 'southeast', 'FontSize', 11);
end
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawControllers

%% fcn_INTERNAL_drawIce
function stepLines = fcn_INTERNAL_drawIce(demoAxes, vehicleParameters, runs, torques, frames, stepIndex)
% Panel 6, one frame: a car per torque, with a mark on each front tire that shows
% how it turns, and below them the speed of tread and car
stepLines = {};
c = fcn_INTERNAL_colors;
runColors = [c.Teal; c.Pink];
now = frames(stepIndex);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	for ith_run = 2:-1:1
		iceAxes = fcn_INTERNAL_tile(demoAxes, [0.09, 0.415 + 0.17*(2 - ith_run), 0.88, 0.135]);
		patch(iceAxes, [-4 9 9 -4], [0 0 -0.3 -0.3], c.Ice, 'EdgeColor', 'none');
		held.Cars(ith_run) = fcn_VD_plotVehicleStickFigureSide(vehicleParameters, struct(), PlotDetails=struct('AxesHandle', iceAxes, 'Color', runColors(ith_run,:)));
		held.Marks(ith_run) = plot(iceAxes, 0, 0, 'o', 'MarkerSize', 11, 'MarkerFaceColor', [1 0.85 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
		held.Words(ith_run) = text(iceAxes, 0.985, 0.55, '', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontWeight', 'bold', 'FontSize', 12, 'Color', 0.8*runColors(ith_run,:));
		set(iceAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-3.2 9], 'YLim', [-0.2 1.65], 'YTick', []);
		if ith_run == 2
			xlabel(iceAxes, 'Distance [m]', 'FontWeight', 'bold');
		end
	end
	measures = {@(run) run.Tread, 'Speed of the front tread [m/s]'; @(run) run.Speed, 'Speed of the car [m/s]'};
	for ith_plot = 1:2
		[measure, plotName] = measures{ith_plot,:};
		plotAxes = fcn_INTERNAL_tile(demoAxes, [0.09 + 0.50*(ith_plot - 1), 0.07, 0.38, 0.25]);
		xlabel(plotAxes, 'Time [s]', 'FontWeight', 'bold');
		ylabel(plotAxes, plotName, 'FontWeight', 'bold');
		for ith_run = 1:2
			lines(ith_run) = plot(plotAxes, runs(ith_run).Times, measure(runs(ith_run)), '-', 'LineWidth', 3, 'Color', runColors(ith_run,:)); %#ok<AGROW>
			held.Dots(ith_run,ith_plot) = plot(plotAxes, 0, 0, 'o', 'MarkerSize', 9, 'MarkerFaceColor', runColors(ith_run,:), 'MarkerEdgeColor', 'k', 'UserData', measure(runs(ith_run)));
		end
		set(plotAxes, 'XLim', runs(1).Times([1 end])');
		if ith_plot == 1
			legend(plotAxes, lines, arrayfun(@(torque) sprintf('%g N-m', torque), torques, 'UniformOutput', false), 'Location', 'northwest', 'FontSize', 11, 'AutoUpdate', 'off');
		end
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
for ith_run = 1:2
	run = runs(ith_run);
	[~, drawnPoints] = fcn_VD_plotVehicleStickFigureSide(vehicleParameters, struct('X', run.Place(now)), PlotDetails=struct('Handles', held.Cars(ith_run)));
	[~, frontWheel] = max(drawnPoints.WheelCenters(:,1));
	center = drawnPoints.WheelCenters(frontWheel,:);
	mark = center + 0.87*max(drawnPoints.Tire(:,2))*[sin(run.WheelAngle(now)) cos(run.WheelAngle(now))];      % turning forward is clockwise, seen from the right
	set(held.Marks(ith_run), 'XData', mark(1), 'YData', mark(2));
	set(held.Words(ith_run), 'String', {sprintf('%g N-m', torques(ith_run)), sprintf('front wheels: %.1f turns', run.WheelAngle(now)/(2*pi))});
	for ith_plot = 1:2
		set(held.Dots(ith_run,ith_plot), 'XData', run.Times(now), 'YData', held.Dots(ith_run,ith_plot).UserData(now));
	end
end
end % Ends fcn_INTERNAL_drawIce

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, points)
% Panel 7: the main points, each with the numbers that show it. Only what the
% panels before it show belongs here (L042)
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
numPoints = size(points, 1);
textAxes = fcn_INTERNAL_blankTile(demoAxes, [0.04 0.06 0.92 0.68]);
set(textAxes, 'YLim', [0 numPoints]);
for ith_point = 1:numPoints
	rowMiddle = numPoints + 0.5 - ith_point;
	rectangle(textAxes, 'Position', [0, rowMiddle - 0.43, 1, 0.86], 'Curvature', 0.1, 'FaceColor', [0.96 0.96 0.96], 'EdgeColor', 'none');
	rectangle(textAxes, 'Position', [0, rowMiddle - 0.43, 0.075, 0.86], 'Curvature', 0.1, 'FaceColor', points{ith_point,3}, 'EdgeColor', 'none');
	text(textAxes, 0.037, rowMiddle, sprintf('%d', ith_point), 'FontSize', 20, 'FontWeight', 'bold', 'Color', 'w', 'HorizontalAlignment', 'center');
	text(textAxes, 0.10, rowMiddle + 0.17, points{ith_point,1}, 'FontSize', 13, 'FontWeight', 'bold');
	text(textAxes, 0.10, rowMiddle - 0.17, points{ith_point,2}, 'FontSize', 11, 'Color', [0.25 0.25 0.25]);
end
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_stepLimits
function limitLines = fcn_INTERNAL_stepLimits(plotAxes, tireRates, whichSteps)
% A thin line per time step: tires that react faster than this need shorter steps
c = fcn_INTERNAL_colors;
limitColors = [c.Middle; c.Dark];
for ith_line = numel(whichSteps):-1:1
	thisStep = whichSteps(ith_line);
	limitLines(ith_line) = plot(plotAxes, tireRates.Speeds([1 end]), tireRates.StepLimits(thisStep)*[1 1], '-', 'LineWidth', 1.5, 'Color', limitColors(thisStep,:));
end
end % Ends fcn_INTERNAL_stepLimits

%% fcn_INTERNAL_pick
function choice = fcn_INTERNAL_pick(condition, ifTrue, ifFalse)
% One of two values
if condition
	choice = ifTrue;
else
	choice = ifFalse;
end
end % Ends fcn_INTERNAL_pick

%% fcn_INTERNAL_colors
function c = fcn_INTERNAL_colors
% One thing keeps one color through all panels
c = struct('Orange', [0.93 0.55 0.00], 'Blue', [0.10 0.35 0.75], 'Red', [0.80 0.12 0.12], ...    % slip from the speeds; slip as a state; kinematic
	'Teal', [0.10 0.55 0.55], 'Pink', [0.85 0.25 0.60], 'Violet', [0.45 0.20 0.65], ...          % sideways, and wheels that grip; wheels that spin; P controller
	'Sky', [0.30 0.70 0.90], 'Green', [0.20 0.62 0.30], 'Brown', [0.55 0.30 0.10], ...           % PI, slow and quick; the answer that runs away
	'Dark', [0.2 0.2 0.2], 'Middle', [0.55 0.55 0.55], 'Target', [0.75 0.75 0.75], 'Road', [0.55 0.55 0.55], 'Ice', [0.75 0.88 0.96]);
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_plotTile
function thisAxes = fcn_INTERNAL_plotTile(demoAxes, side, acrossName, upName)
% One of two large plots side by side (side 1: left, 2: right)
thisAxes = fcn_INTERNAL_tile(demoAxes, [0.09 + 0.50*(side - 1), 0.08, 0.38, 0.60]);
xlabel(thisAxes, acrossName, 'FontWeight', 'bold');
ylabel(thisAxes, upName, 'FontWeight', 'bold');
end % Ends fcn_INTERNAL_plotTile

%% fcn_INTERNAL_blankTile
function thisAxes = fcn_INTERNAL_blankTile(demoAxes, place)
% Axes that only hold words, or a car
thisAxes = fcn_INTERNAL_tile(demoAxes, place);
set(thisAxes, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
end % Ends fcn_INTERNAL_blankTile

%% fcn_INTERNAL_tile
function thisAxes = fcn_INTERNAL_tile(demoAxes, place)
% New axes between the narration and the control strip. place: [left bottom width
% height]; left and width are fractions of the figure, bottom and height go from 0,
% just above the strip, to 0.77, just below the narration. The navigator deletes
% every axes tagged 'demoPanels_tile' before the next panel (fcn_VD_demoPanels)
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
figurePixels = getpixelposition(demoFigure);
lowest = 180/figurePixels(4);                               % the strip is 172 pixels tall
scaleUp = (plotBox(2) + plotBox(4) - lowest)/0.77;
thisAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', [place(1), lowest + scaleUp*place(2), place(3), scaleUp*place(4)]);
hold(thisAxes, 'on');
grid(thisAxes, 'on');
box(thisAxes, 'on');
end % Ends fcn_INTERNAL_tile
