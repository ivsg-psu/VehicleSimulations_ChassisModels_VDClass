%% script_demo_VD_swingArmPitch
% Demo: how the pivot of a suspension's swing arm affects how much a car pitches
% when it brakes and when it accelerates, on the four-wheel car with 14 degrees
% of freedom. Panels 1 to 7: braking (why a car pitches, what an arm does,
% anti-dive, anti-lift, anti-pitch, brakes that differ from the design). Panels 8
% to 14: acceleration (which wheels drive, solid axle or independent suspension,
% anti-squat or anti-pitch). Panel 15: one pivot for both. Panel 16: a short arm
% and wheel hop. Panel 17: all design lines. Panel 18: the main points. Panels
% 6, 7, 11, 15 and 16 have steps, such as 11a. All animations play in real time,
% but for 16b, which plays five times slower. Each plays once; Pause gives time to read.
%
% The motion comes from fcn_VD_dt14dofRK4, with the arms that the option
% ArmPivots of fcn_VD_dt14dofParameters gives (W157, D364); panel 16 has its own
% small model of one wheel, at the end of this file. Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_swingArmPitch.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_swingArmPitch
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first, to a panel's number or its name:
%       demoStartPanel = '11a'; script_demo_VD_swingArmPitch
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: distances in m, small motions in cm (the hop in mm), angles in degrees
% (deg), forces in kN and accelerations in g (9.81 m/s^2).
%
% This script was written on 2027_01_01 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_swingArmPitch
%   % * First write (W157, D364, D366), after three rounds of pictures of it
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   %   number, a unit on every number, and the axes' units in square brackets

% TO-DO:
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu
% - Motors in the wheels, or in the middle of the car, that drive and brake (W199)


%% Settings for this demo (EDIT HERE)
brakingInG = 0.5;                    % g, panels 1 to 7 and 15
brakingSpeed = 20;                   % m/s, where the braking starts
frontBrakeShare = 2/3;               % of the braking force, and what the arms are designed for
otherBrakeShares = [0.6 0.8];        % panel 7: brakes that differ from the design
accelerationInG = 0.25;              % g, panels 8 to 15
accelerationSpeed = 10;              % m/s, where the acceleration starts
pivotDistance = 1.4;                 % m ahead of the rear axle, panels 12, 15a and 15b
hopArmLengths = [0.8 0.3 0.1];       % m, panel 16b
motionDrawGain = 4;                  % the body's and the wheels' motion is drawn this many times larger
hopDrawGain = 20;                    % the same in panel 16b
hopSlowMotion = 5;                   % panel 16b plays this many times slower
secondsPerFrame = 0.04;              % s, all animations: also the time that passes in the run, so they play in real time
secondsPerStill = 3;                 % s, how long a still panel shows while playing; to read on, pause (L044)
secondsAtEnd = 1;                    % s, how long an animation stands still at its end before the next panel

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_dt14dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: How the pivot of a suspension''s swing arm affects pitch', demoLabel);

%% The work: every result the panels show, computed first
% The runs take a while, so they are done once and kept in
% Data/demoData_swingArmPitch.mat (fcn_VD_demoStoredResults). They are done
% again when a setting changes, or after typing demoRecompute = true before
% running this script; the menu's test does that
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
prius = vehicleFile.vehicleParameters;
runsFile = fullfile('Data', 'demoData_swingArmPitch.mat');
resultSettings = struct('vehicleParameters', prius, 'brakingInG', brakingInG, 'brakingSpeed', brakingSpeed, 'frontBrakeShare', frontBrakeShare, ...
	'otherBrakeShares', otherBrakeShares, 'accelerationInG', accelerationInG, 'accelerationSpeed', accelerationSpeed, ...
	'pivotDistance', pivotDistance, 'hopArmLengths', hopArmLengths);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 1 min");
runs = storedResults.Runs;                     % every drive, by name
hop = storedResults.Hop;                       % panel 16
car = storedResults.Geometry;                  % lengths in m, and the ratios of the design lines

% What the drawings need
scene = struct('Vehicle', prius, 'Gain', motionDrawGain, 'Car', car, 'SecondsPerFrame', secondsPerFrame, 'SecondsAtEnd', secondsAtEnd);

%% The panels: one per step of the story
panels = [ ...
	fcn_INTERNAL_brakingPanels(scene, runs, brakingInG, otherBrakeShares, secondsPerStill); ...
	fcn_INTERNAL_accelerationPanels(scene, runs, accelerationInG, secondsPerStill); ...
	fcn_INTERNAL_bothPanels(scene, runs, hop, brakingInG, accelerationInG, hopDrawGain, hopSlowMotion, secondsPerStill); ...
	fcn_INTERNAL_closingPanels(scene, runs, secondsPerStill)];

%% Play the panels
% A reader (or an explanation file) may set demoStartPanel to open the demo at
% that panel: its name, '11a', or its number, 11, which opens 11a
if exist('demoStartPanel','var')
	startPanel = fcn_INTERNAL_findPanel({panels.Name}, demoStartPanel);
	clear demoStartPanel
else
	startPanel = 1;
end
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_swingArmPitch', StartPanel=startPanel, FigureSize=[960 940]);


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
% Every drive of the demo, from the settings alone. Each is named after its
% maneuver and what its arms are designed for
plainCar = fcn_VD_dt14dofParameters(settings.vehicleParameters);
vehicle = plainCar.Vehicle;
springRates = plainCar.Corners.SpringRates([1 2]);          % N/m, [front rear]
share = settings.frontBrakeShare;
slope = vehicle.h_cg/vehicle.L;

% The ratios of the 100% design lines: the height of the center of mass over an
% axle's share of the wheelbase
geometry = struct('h', vehicle.h_cg, 'L', vehicle.L, 'a', vehicle.a, 'b', vehicle.b, 'r', vehicle.Re(1), 'Share', share, 'Slope', slope, ...
	'AntiDive', slope/share, 'AntiLift', slope/(1 - share), 'SpringRates', 2*springRates', ...
	'RearPitchFactor', 1 + springRates(2)/springRates(1), 'FrontPitchFactor', 1 + springRates(1)/springRates(2));
r = geometry.r;

noArm = [NaN NaN];
onLine = @(ratio, start) [1, start + ratio];                % a pivot 1 m from the axle, on a line from the road (0) or the wheel's center (r)
brake = @(frontPivot, rearPivot, frontShare) fcn_INTERNAL_drive(settings.vehicleParameters, [frontPivot; rearPivot], "independent", ...
	settings.brakingSpeed, -settings.brakingInG*[frontShare, 1 - frontShare]);
drive = @(frontPivot, rearPivot, axleKinds, frontShare) fcn_INTERNAL_drive(settings.vehicleParameters, [frontPivot; rearPivot], axleKinds, ...
	settings.accelerationSpeed, settings.accelerationInG*[frontShare, 1 - frontShare]);

% Panels 1, 4, 5 and 6: braking, with 0, 50 and 100% at one axle or at both
frontFull = onLine(geometry.AntiDive, 0);
rearFull = onLine(geometry.AntiLift, 0);
runs.BrakeNone = brake(noArm, noArm, share);
runs.BrakeFrontHalf = brake(frontFull.*[1 0.5], noArm, share);
runs.BrakeFront = brake(frontFull, noArm, share);
runs.BrakeRearHalf = brake(noArm, rearFull.*[1 0.5], share);
runs.BrakeRear = brake(noArm, rearFull, share);
runs.BrakeBothHalf = brake(frontFull.*[1 0.5], rearFull.*[1 0.5], share);
runs.BrakeBoth = brake(frontFull, rearFull, share);

% Panel 7: other brakes, with the same arms, then with arms designed for them
others = settings.otherBrakeShares;
runs.BrakeWeakFront = brake(frontFull, rearFull, others(1));
runs.BrakeStrongFront = brake(frontFull, rearFull, others(2));
runs.BrakeMatched = brake(onLine(slope/others(2), 0), onLine(slope/(1 - others(2)), 0), others(2));

% Panels 8 to 13: acceleration
runs.GoRearNone = drive(noArm, noArm, "solid", 0);
runs.GoFrontNone = drive(noArm, noArm, "independent", 1);
runs.GoFourNone = drive(noArm, noArm, "independent", 0.5);
runs.GoSquatHalf = drive(noArm, onLine(slope/2, 0), "solid", 0);
runs.GoSquat = drive(noArm, onLine(slope, 0), "solid", 0);
runs.GoPitch = drive(noArm, onLine(geometry.RearPitchFactor*slope, 0), "solid", 0);
samePivot = settings.pivotDistance*[1 slope];               % on the solid axle's 100% line
runs.GoSamePivot = drive(noArm, samePivot, "independent", 0);
runs.GoSquatIndependent = drive(noArm, samePivot + [0 r], "independent", 0);
runs.GoFrontLift = drive(onLine(slope, r), noArm, "independent", 1);
runs.GoFrontPitch = drive(onLine(geometry.FrontPitchFactor*slope, r), noArm, "independent", 1);
runs.GoFour = drive(onLine(2*slope, r), onLine(2*slope, r), "independent", 0.5);

% Panel 15: one rear pivot, designed for braking, for acceleration, or where both
% lines cross
crossing = r/(geometry.AntiLift - slope);
geometry.Pivots = [settings.pivotDistance*[1 geometry.AntiLift]; samePivot + [0 r]; crossing*[1 geometry.AntiLift]];
geometry.PivotPercents = 100*[geometry.Pivots(:,2)./geometry.Pivots(:,1)/geometry.AntiLift, (geometry.Pivots(:,2) - r)./geometry.Pivots(:,1)/slope];   % [anti-lift anti-squat]
geometry.SamePivotPercent = 100*(samePivot(2) - r)/samePivot(1)/slope;
for ith_pivot = 3:-1:1
	runs.BrakePivot(ith_pivot) = brake(frontFull, geometry.Pivots(ith_pivot,:), share);
	runs.GoPivot(ith_pivot) = drive(noArm, geometry.Pivots(ith_pivot,:), "independent", 0);
end

storedResults = struct('Runs', runs, 'Hop', fcn_INTERNAL_computeHop(plainCar, slope, settings), 'Geometry', geometry);
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_drive
function run = fcn_INTERNAL_drive(vehicleParameters, armPivots, axleKinds, speed, axleForces)
% One drive straight ahead: steady for 0.5 s, then the wheels brake or push with
% axleForces, [front rear] in shares of the car's weight, + forward. Keeps what
% the drawings need, one row per time
car = fcn_VD_dt14dofParameters(vehicleParameters, ArmPivots=armPivots, AxleKinds=axleKinds);
wheelTorques = car.Vehicle.m*9.81*car.Vehicle.Re'/2.*axleForces([1 2 2 1]);                 % N*m, FL RL RR FR
inputs = [0 0 zeros(1,4); 0.5 0 zeros(1,4); 0.7 0 wheelTorques; 9 0 wheelTorques];          % [t steering torques]
[states, run.Times, ~, results] = fcn_VD_dt14dofRK4([0 0 0 speed 0 0], 0.01, [0 2.5], inputs, car, FigNum=-1);
run.Motion = states(:,[11 15 17 19]);                       % height of the body, m, its pitch, rad, and the heights of a front and a rear wheel, m
change = @(values) sum(values(:,[1 4]) - values(1,[1 4]), 2)/1000;                          % kN, both front wheels, from the start
run.FrontLoad = change(results.TireForces);
run.FrontSprings = change(results.SuspensionForces);
run.FrontArms = change(results.ArmForces);
end % Ends fcn_INTERNAL_drive

%% fcn_INTERNAL_computeHop
function hop = fcn_INTERNAL_computeHop(car, slope, settings)
% Panel 16: one driven rear wheel whose pivot moves along the 100% anti-squat
% line. The frequency and damping of its hop against the arm's length, for an
% independent suspension and a solid axle; then the hop itself, for three arms
corners = car.Corners;
wheel = struct('WheelMass', corners.WheelMasses(2), 'SpringRate', corners.SpringRates(2), 'TireStiffness', corners.TireStiffnesses(2), ...
	'Radius', car.Vehicle.Re(2), 'SpinInertia', car.Vehicle.Iw(2), 'SlipStiffness', car.Vehicle.Cx(2), ...
	'RelaxationLength', 0.3, 'ShaftStiffness', 20000, 'Speed', 10, 'Slope', slope, 'Force', settings.accelerationInG*car.Vehicle.m*9.81/2);
wheel.BodyMass = wheel.SpringRate/(2*pi*1.5)^2;             % kg, at 1.5 Hz on its spring, as the car's corners
wheel.Damping = 2*0.45*sqrt(wheel.SpringRate*wheel.BodyMass);
wheel.TireDamping = 2*0.04*sqrt(wheel.TireStiffness*wheel.WheelMass);
wheel.Load = (wheel.BodyMass + wheel.WheelMass)*9.81 + wheel.Force*slope;    % N, on the tire while it accelerates

hop.ArmLengths = [0.1:0.01:0.3 0.35:0.05:2.5]';
for ith_length = numel(hop.ArmLengths):-1:1
	for ith_kind = 1:2                                      % independent, solid
		[hop.Frequencies(ith_length,ith_kind), hop.DampingRatios(ith_length,ith_kind)] = fcn_INTERNAL_hopMode(wheel, hop.ArmLengths(ith_length), ith_kind == 2);
	end
end

% The same kick for three solid axles: the wheel starts upward at 0.1 m/s
timeStep = 1E-4;
keepEvery = 10;
times = (0:timeStep:1.5)';
hop.Times = times(1:keepEvery:end);
hop.Kick = 0.1;
for ith_arm = numel(settings.hopArmLengths):-1:1
	rates = @(states) fcn_INTERNAL_hopRates(states, wheel, settings.hopArmLengths(ith_arm), true, true);
	states = fcn_INTERNAL_hopRest(wheel) + [0; 0; 0; hop.Kick; 0; 0; 0];
	heights = zeros(numel(times), 1);
	loads = zeros(numel(times), 1);
	for ith_time = 1:numel(times)
		assert(isreal(states), 'The arm passed the vertical: make the kick smaller.');
		heights(ith_time) = states(3);
		loads(ith_time) = max(wheel.Load - wheel.TireStiffness*states(3) - wheel.TireDamping*states(4), 0);
		k1 = rates(states);
		k2 = rates(states + timeStep/2*k1);
		k3 = rates(states + timeStep/2*k2);
		k4 = rates(states + timeStep*k3);
		states = states + timeStep/6*(k1 + 2*k2 + 2*k3 + k4);
	end
	hop.Heights(:,ith_arm) = heights(1:keepEvery:end);      % m
	hop.Loads(:,ith_arm) = loads(1:keepEvery:end)/1000;     % kN
	hop.SettleTimes(ith_arm) = times(find(abs(heights) > 0.1*max(abs(heights)), 1, 'last'));     % s, then it stays below a tenth of its largest motion
end
hop.ShownLengths = settings.hopArmLengths;
end % Ends fcn_INTERNAL_computeHop

%% fcn_INTERNAL_hopRest
function states = fcn_INTERNAL_hopRest(wheel)
% The wheel while it accelerates steadily: [body's height and rate; wheel's height
% and rate; spin; force along the road; twist of the drive shaft]
spin = wheel.Speed*(1 + wheel.Force/wheel.SlipStiffness)/wheel.Radius;
states = [0; 0; 0; 0; spin; wheel.Force; wheel.Radius*wheel.Force/wheel.ShaftStiffness];
end % Ends fcn_INTERNAL_hopRest

%% fcn_INTERNAL_hopMode
function [frequency, dampingRatio] = fcn_INTERNAL_hopMode(wheel, armLength, isSolid)
% The hop's frequency (Hz) and damping ratio, from small motions about the
% steady state: the eigenvalues of the slopes of the rates
restStates = fcn_INTERNAL_hopRest(wheel);
smallSteps = 1E-6*[1 1 1 1 1 1000 1];                       % the 6th state is a force, in N
slopes = zeros(7);
for ith_state = 7:-1:1
	step = zeros(7,1);
	step(ith_state) = smallSteps(ith_state);
	slopes(:,ith_state) = (fcn_INTERNAL_hopRates(restStates + step, wheel, armLength, isSolid, false) ...
		- fcn_INTERNAL_hopRates(restStates - step, wheel, armLength, isSolid, false))/(2*smallSteps(ith_state));
end
modes = eig(slopes);
hopMode = modes(imag(modes) > 2*pi*3 & imag(modes) < 2*pi*20);                              % the body moves slower, the shaft faster
assert(isscalar(hopMode), 'Found %d modes between 3 and 20 Hz, not one.', numel(hopMode));
frequency = imag(hopMode)/(2*pi);
dampingRatio = -real(hopMode)/abs(hopMode);
end % Ends fcn_INTERNAL_hopMode

%% fcn_INTERNAL_hopRates
function rates = fcn_INTERNAL_hopRates(states, wheel, armLength, isSolid, canLift)
% The rates of the 7 states of fcn_INTERNAL_hopRest. The arm is a stiff bar from
% the pivot, which goes up and down with the body, to the wheel's center. So the
% center also moves forward and back as it moves up and down; forwardPerUp says
% how much. The explanation page has the equations
bodyHeight = states(1); bodyRate = states(2); wheelHeight = states(3); wheelRate = states(4);
spin = states(5); roadForce = states(6); twist = states(7);

pivotHeight = wheel.Slope*armLength + wheel.Radius*(~isSolid);                              % on its axle's 100% line
rise = wheel.Radius - pivotHeight + wheelHeight - bodyHeight;                               % the wheel's center above the pivot
reach = sqrt(armLength^2 + (wheel.Radius - pivotHeight)^2 - rise^2);                        % the pivot ahead of the center
forwardPerUp = -rise/reach;
apart = wheelRate - bodyRate;

springForce = -wheel.SpringRate*(bodyHeight - wheelHeight) - wheel.Damping*(bodyRate - wheelRate);
load = wheel.Load - wheel.TireStiffness*wheelHeight - wheel.TireDamping*wheelRate;
if canLift
	load = max(load, 0);
end
shaftTorque = wheel.ShaftStiffness*twist;
steadySpin = wheel.Speed*(1 + wheel.Force/wheel.SlipStiffness)/wheel.Radius;
% The arm's push on the body, less its steady part, which the load at rest has. A
% solid axle's arm also holds the shaft's torque
armForce = -forwardPerUp*roadForce - isSolid*shaftTorque/reach + wheel.Force*wheel.Slope;
swingMass = wheel.WheelMass*forwardPerUp^2;
accelerations = [wheel.BodyMass + swingMass, -swingMass; -swingMass, wheel.WheelMass + swingMass] \ ...
	[springForce - armForce; load - wheel.Load - springForce + armForce];

% The tire's force follows its slip after one relaxation length
slipForce = wheel.SlipStiffness*(wheel.Radius*spin - wheel.Speed + forwardPerUp*apart)/wheel.Speed;
rates = [bodyRate; accelerations(1); wheelRate; accelerations(2); (shaftTorque - wheel.Radius*roadForce)/wheel.SpinInertia; ...
	(slipForce - roadForce)*wheel.Speed/wheel.RelaxationLength; steadySpin - spin + isSolid*apart/reach];
end % Ends fcn_INTERNAL_hopRates

%% fcn_INTERNAL_brakingPanels
function panels = fcn_INTERNAL_brakingPanels(scene, runs, brakingInG, otherBrakeShares, secondsPerStill)
% Panels 1 to 7
c = fcn_INTERNAL_colors;
m = fcn_INTERNAL_measures(scene.Car);
car = scene.Car;
percentColors = [c.Red; c.Orange; c.Green];
tiresNote = 'gray: the tires'' part';
percents = [0 0.5 1];

% 1: why a car pitches
run = runs.BrakeNone;
lines = {'Panel 1: Braking: why a car pitches', sprintf(['The brakes pull the car back at the road, but its center of mass is %.2f m higher. This moment moves load from the rear axle to the front axle: ' ...
	'%.1f kN at %g g. The front springs compress and the rear springs extend. The front of the body drops %.1f cm, called DIVE, and the rear rises %.1f cm, called LIFT. ' ...
	'Together they are PITCH: %.1f degrees.'], car.h, run.FrontLoad(end), brakingInG, -m.AtEnd(m.Front, run), m.AtEnd(m.Rear, run), m.AtEnd(m.Pitch, run))};
spec = fcn_INTERNAL_carSpec(run, c.Red, sprintf('Braking at %g g:', brakingInG), {{'suspension arms', 'that give no help'}}, '', ...
	[m.FrontCurve(false); m.RearCurve(false); m.PitchCurve(false)]);
spec.Marks = @(carAxes) fcn_INTERNAL_markBraking(carAxes, scene);
panels = fcn_INTERNAL_carPanel('1', lines, scene, spec);

% 2: what an arm does
lines = {'Panel 2: Braking: the effect of a suspension arm', ['The suspension holding a wheel can be approximated by an arm that swings about a pivot. As the pivot is raised higher above the ground, the braking force ' ...
	'produces a larger moment about the pivot, and this moment pushes the body up. It counteracts the moment that the weight transfer puts on the spring. ' ...
	'If designed correctly, it can eliminate the weight transfer''s effect on the spring at steady state.']};
panels(end+1,1) = fcn_INTERNAL_stillPanel('2', lines, secondsPerStill, @(demoAxes) fcn_INTERNAL_drawArmHeights(demoAxes, scene));

% 3: e, d and the design line
lines = {'Panel 3: Braking: pivot height e, pivot distance d, and the design line', ['Measure the pivot by its height e above the road and its distance d from the axle. The braking force X has the moment X e about the pivot; ' ...
	'the weight transfer W at this axle has the moment W d. The two are equal when e/d = W/X. That is the 100% design: in steady braking the spring then carries none of the weight transfer. ' ...
	'Every pivot with this ratio e/d works the same. Together these pivots form the DESIGN LINE. It is a drawing aid, not a part of the car.']};
panels(end+1,1) = fcn_INTERNAL_stillPanel('3', lines, secondsPerStill, @(demoAxes) fcn_INTERNAL_drawDesignLine(demoAxes, scene));

% 4: anti-dive
these = [runs.BrakeNone runs.BrakeFrontHalf runs.BrakeFront];
lines = {'Panel 4: Braking, front axle: anti-dive', sprintf(['ANTI-DIVE: a front pivot that keeps the front springs from compressing in braking. Assume that the front brakes give 2/3 of the braking force. ' ...
	'Then W/X = h / (2/3 of the wheelbase) = %.2f m / %.2f m = %.2f, so the 100%% line has e/d = %.2f. The front of the body drops %.1f cm instead of %.1f cm. ' ...
	'Nearly all of what is left, %.1f cm, is the front TIRES compressing (gray). The arm cannot change that.'], ...
	car.h, car.Share*car.L, car.AntiDive, car.AntiDive, -m.AtEnd(m.Front, these([3 1])), -m.AtEnd(m.FrontTire, these(3)))};
ratioNames = @(ratio) {'0%:     e/d = 0', sprintf('50%%:   e/d = %.2f', ratio/2), sprintf('100%%: e/d = %.2f', ratio)};
spec = fcn_INTERNAL_carSpec(these, percentColors, sprintf('Front arms only, %g g:', brakingInG), ratioNames(car.AntiDive), tiresNote, [m.FrontCurve(true); m.RearCurve(true)]);
spec.DesignLines = fcn_INTERNAL_percentLines('F', car.Share, 0, percents, percentColors);
meetingPlace = car.a - car.Share*car.L;
spec.Marks = @(carAxes) fcn_INTERNAL_markShare(carAxes, scene, car.a, meetingPlace, sprintf('2/3 of the wheelbase = %.2f m', car.Share*car.L), -0.12);
panels(end+1,1) = fcn_INTERNAL_carPanel('4', lines, scene, spec);

% 5: anti-lift
these = [runs.BrakeNone runs.BrakeRearHalf runs.BrakeRear];
lines = {'Panel 5: Braking, rear axle: anti-lift', sprintf(['ANTI-LIFT: a rear pivot that keeps the rear springs from extending in braking. The weight transfer at the rear is as large as at the front, ' ...
	'but the rear brakes give only 1/3 of the braking force. So W/X is twice as large: h / (1/3 of the wheelbase) = %.2f m / %.2f m = %.2f, and the 100%% line has e/d = %.2f. ' ...
	'The rear of the body rises %.1f cm instead of %.1f cm. Most of what is left, %.1f cm, is the rear TIRES extending (gray).'], ...
	car.h, (1 - car.Share)*car.L, car.AntiLift, car.AntiLift, m.AtEnd(m.Rear, these([3 1])), m.AtEnd(m.RearTire, these(3)))};
spec = fcn_INTERNAL_carSpec(these, percentColors, sprintf('Rear arms only, %g g:', brakingInG), ratioNames(car.AntiLift), tiresNote, [m.FrontCurve(true); m.RearCurve(true)]);
spec.DesignLines = fcn_INTERNAL_percentLines('R', car.Share, 0, percents, percentColors);
spec.Marks = @(carAxes) fcn_INTERNAL_markShare(carAxes, scene, -car.b, meetingPlace, sprintf('1/3 = %.2f m', (1 - car.Share)*car.L), 0.12);
panels(end+1,1) = fcn_INTERNAL_carPanel('5', lines, scene, spec);

% 6a: both axles; 6b: the same runs, and where the load goes
these = [runs.BrakeNone runs.BrakeBothHalf runs.BrakeBoth];
lines = {'Panel 6a: Braking, both axles: anti-pitch', sprintf(['ANTI-PITCH in braking: anti-dive in front (e/d = %.2f) together with anti-lift at the rear (e/d = %.2f). Both 100%% lines meet at one point, ' ...
	'as high as the center of mass. The body pitches %.2f degrees instead of %.2f degrees. The springs add almost nothing to that; what is left is the front tires compressing and the rear tires ' ...
	'extending by %.1f cm each (gray).'], car.AntiDive, car.AntiLift, m.AtEnd(m.Pitch, these([3 1])), m.AtEnd(m.RearTire, these(3)))};
spec = fcn_INTERNAL_carSpec(these, percentColors, sprintf('Both axles, %g g:', brakingInG), {'0%', '50%', '100%'}, tiresNote, [m.FrontCurve(true); m.RearCurve(true); m.PitchCurve(true)]);
spec.DesignLines = [fcn_INTERNAL_percentLines('F', car.Share, 0, percents, percentColors); fcn_INTERNAL_percentLines('R', car.Share, 0, percents, percentColors)];
spec.Marks = @(carAxes) fcn_INTERNAL_pointAt(carAxes, meetingPlace, car.h, c.Green);
panels(end+1,1) = fcn_INTERNAL_carPanel('6a', lines, scene, spec);

lines = {'Panel 6b: Braking, both axles: the same weight transfer, by another way', sprintf(['The same three cars as in 6a. The arms do NOT change the weight transfer: the front tires gain %.1f kN, %.1f kN and %.1f kN. ' ...
	'They change how it gets there. At 0%% all of it goes through the front springs, which compress. At 100%% it goes through the arms, and the springs stay as they were.'], ...
	arrayfun(@(run) run.FrontLoad(end), these))};
spec = fcn_INTERNAL_carSpec(these, percentColors, sprintf('Both axles, %g g:', brakingInG), {'0%', '50%', '100%'}, '', ...
	[m.Curve({'Load added to', 'the front tires [kN]'}, @(run) run.FrontLoad); m.Curve({'of that, through', 'the front springs [kN]'}, @(run) run.FrontSprings); ...
	m.Curve({'and through', 'the front arms [kN]'}, @(run) run.FrontArms)]);
spec.SameLimits = true;
spec.Marks = @(carAxes) fcn_INTERNAL_markLoad(carAxes, scene);
panels(end+1,1) = fcn_INTERNAL_carPanel('6b', lines, scene, spec);

% 7a: the same arms, other brakes; 7b: arms for those brakes
these = [runs.BrakeWeakFront runs.BrakeBoth runs.BrakeStrongFront];
rises = m.AtEnd(m.Rear, these);
lines = {'Panel 7a: Braking: brakes that differ from the design', sprintf(['The arms stay as in panel 6: designed for 2/3 (67%%) of the braking force in front. Only the brakes change. ' ...
	'With 67%% in front, as designed, the rear rises %.1f cm, nearly all of it from the tires (gray). With %.0f%% in front, the rear brakes are too weak for these arms: the rear rises %.1f cm. ' ...
	'With %.0f%% in front, they are too strong: the arms pull the rear DOWN by %.1f cm.'], rises(2), 100*otherBrakeShares(2), rises(3), 100*otherBrakeShares(1), -rises(1))};
spec = fcn_INTERNAL_carSpec(these, [c.Brown; c.Green; c.Violet], 'Actual brakes:', ...
	{sprintf('%.0f%% in front', 100*otherBrakeShares(1)), '67%, as designed', sprintf('%.0f%% in front', 100*otherBrakeShares(2))}, tiresNote, [m.FrontCurve(true); m.RearCurve(true)]);
spec.TireRun = 2;
spec.DesignLines = {'F', car.Share, 1, 0, c.Green; 'R', car.Share, 1, 0, c.Green};
spec.Marks = @(carAxes) fcn_INTERNAL_pointAt(carAxes, meetingPlace, car.h, c.Green);
panels(end+1,1) = fcn_INTERNAL_carPanel('7a', lines, scene, spec);

these = [runs.BrakeStrongFront runs.BrakeMatched];
otherShare = otherBrakeShares(2);
lines = {'Panel 7b: Braking: arms designed again for the actual brakes', sprintf(['Now the brakes give %.0f%% in front on both cars. With the arms designed for 67%%, the rear rises %.1f cm, as in 7a. ' ...
	'With arms designed for %.0f%%, it rises %.1f cm, nearly all from the tires (gray). The point where the lines meet moves to %.0f%% of the wheelbase behind the front axle. ' ...
	'So the arms and the brakes must be designed together.'], 100*otherShare, m.AtEnd(m.Rear, these(1)), 100*otherShare, m.AtEnd(m.Rear, these(2)), 100*otherShare)};
spec = fcn_INTERNAL_carSpec(these, [c.Violet; c.Teal], sprintf('Brakes %.0f%% in front:', 100*otherShare), {'arms for 67%', sprintf('arms for %.0f%%', 100*otherShare)}, tiresNote, ...
	[m.FrontCurve(true); m.RearCurve(true)]);
spec.DesignLines = {'F', car.Share, 1, 0, c.Violet; 'R', car.Share, 1, 0, c.Violet; 'F', otherShare, 1, 0, c.Teal; 'R', otherShare, 1, 0, c.Teal};
spec.Marks = @(carAxes) fcn_INTERNAL_pointAt(carAxes, car.a - [car.Share otherShare]*car.L, car.h, [c.Violet; c.Teal]);
panels(end+1,1) = fcn_INTERNAL_carPanel('7b', lines, scene, spec);
end % Ends fcn_INTERNAL_brakingPanels

%% fcn_INTERNAL_accelerationPanels
function panels = fcn_INTERNAL_accelerationPanels(scene, runs, accelerationInG, secondsPerStill)
% Panels 8 to 14
c = fcn_INTERNAL_colors;
m = fcn_INTERNAL_measures(scene.Car);
car = scene.Car;
percentColors = [c.Red; c.Orange; c.Green];
tiresNote = 'gray: the tires'' part';
slope = car.Slope;
r = car.r;

% 8: why a car pitches, and which wheels drive
run = runs.GoRearNone;
lines = {'Panel 8: Acceleration: why a car pitches, and which wheels can drive', sprintf(['In acceleration the tires push the car forward, and the weight transfer goes the other way: from the front axle to the rear. ' ...
	'The rear springs compress and the rear of the body drops %.1f cm, called SQUAT; the front rises %.1f cm, called LIFT. Without help from the arms, the pitch is the same whichever wheels drive. ' ...
	'But an arm can only use the force of its own wheel. So the arms'' design depends on two things: which wheels drive (here), and the kind of axle (panel 9).'], -m.AtEnd(m.Rear, run), m.AtEnd(m.Front, run))};
panels = fcn_INTERNAL_movingPanel('8', lines, scene, run, @(demoAxes, sample) fcn_INTERNAL_drawDrives(demoAxes, scene, [run runs.GoFrontNone runs.GoFourNone], sample, accelerationInG));

% 9: solid axle or independent suspension
lines = {'Panel 9: Acceleration: solid axle or independent suspension', ['Both pictures show a driven REAR wheel, with its pivot ahead of it. SOLID AXLE: the gears sit in the axle, so the driving torque acts on the arm. ' ...
	'The force works on the arm as if applied at the road, as in braking: the design line starts at the ROAD, and its ratio is e/d. INDEPENDENT: the gears sit on the body, and a half-shaft turns the wheel, ' ...
	'so the arm feels no torque. The force works as if applied at the wheel''s CENTER: the design line starts there, and its ratio is (e - r)/d, with r the wheel''s radius.']};
panels(end+1,1) = fcn_INTERNAL_stillPanel('9', lines, secondsPerStill, @(demoAxes) fcn_INTERNAL_drawAxleKinds(demoAxes, scene));

% 10: anti-squat
these = [runs.GoRearNone runs.GoSquatHalf runs.GoSquat];
lines = {'Panel 10: Acceleration, rear-wheel drive, solid axle: anti-squat', sprintf(['ANTI-SQUAT: a rear pivot that keeps the rear springs from compressing in acceleration. All of the driving force is at the rear axle, ' ...
	'so W/X = h / (the whole wheelbase) = %.2f m / %.2f m = %.2f, and the 100%% line has e/d = %.2f. The rear of the body drops %.1f cm instead of %.1f cm; what is left is the rear TIRES compressing (gray). ' ...
	'The front still rises %.1f cm: the front wheels have no driving force for an arm to use.'], car.h, car.L, slope, slope, -m.AtEnd(m.Rear, these([3 1])), m.AtEnd(m.Front, these(3)))};
spec = fcn_INTERNAL_carSpec(these, percentColors, sprintf('Rear arms, %g g:', accelerationInG), {'0%:     e/d = 0', sprintf('50%%:   e/d = %.2f', slope/2), sprintf('100%%: e/d = %.2f', slope)}, ...
	tiresNote, [m.FrontCurve(true); m.RearCurve(true)]);
spec.DesignLines = fcn_INTERNAL_percentLines('R', 0, 0, [0 0.5 1], percentColors);
spec.Marks = @(carAxes) fcn_INTERNAL_markSquat(carAxes, scene);
panels(end+1,1) = fcn_INTERNAL_carPanel('10', lines, scene, spec);

% 11: anti-squat alone, anti-pitch alone, and both cars together. All three have the
% same limits, so that the plots can be compared
squatRun = runs.GoSquat;
pitchRun = runs.GoPitch;
factor = car.RearPitchFactor;
rearCurves = [m.FrontCurve(true); m.RearCurve(true); m.PitchCurve(true)];
squatLine = {'R', 0, 1, 0, c.Green};
pitchLine = {'R', 1 - 1/factor, 1, 0, c.Blue};
squatName = {'ANTI-SQUAT car:', sprintf('e/d = %.2f', slope)};
pitchName = {'ANTI-PITCH car:', sprintf('e/d = %.2f', factor*slope)};
heading = sprintf('Rear pivot, %g g:', accelerationInG);
squatPoint = @(carAxes) fcn_INTERNAL_pointAt(carAxes, car.a, car.h, c.Green);
pitchPoint = @(carAxes) fcn_INTERNAL_pointAt(carAxes, -car.b + car.L/factor, car.h, c.Blue);

lines = {'Panel 11a: Acceleration, rear-wheel drive, solid axle: anti-squat alone', sprintf(['One car, with its rear pivot on the ANTI-SQUAT line of panel 10. Its goal is a level rear, and it gets it: the rear drops only %.1f cm, ' ...
	'which is the tires'' part (gray). But the front rises %.1f cm, since its wheels do not drive. So the body still pitches %.2f degrees, nose up.'], ...
	-m.AtEnd(m.Rear, squatRun), m.AtEnd(m.Front, squatRun), -m.AtEnd(m.Pitch, squatRun))};
spec = fcn_INTERNAL_carSpec(squatRun, c.Green, heading, {squatName}, tiresNote, rearCurves);
spec.LimitRuns = [squatRun pitchRun];
spec.DesignLines = squatLine;
spec.Marks = squatPoint;
panels(end+1,1) = fcn_INTERNAL_carPanel('11a', lines, scene, spec);

lines = {'Panel 11b: Acceleration, rear-wheel drive, solid axle: anti-pitch alone', sprintf(['Another car, with its rear pivot on a steeper line. Its goal is ANTI-PITCH, no pitch, and it gets it: %.2f degrees, which is the tires'' part (gray). ' ...
	'The front still rises %.1f cm, so the arm must lift the rear as well: by %.1f cm. The rear is not level, so this is not anti-squat. ' ...
	'The line is steeper by 1 + (rear / front spring rate) = 1 + (%.0f kN/m)/(%.0f kN/m) = %.2f.'], -m.AtEnd(m.Pitch, pitchRun), m.AtEnd(m.Front, pitchRun), m.AtEnd(m.Rear, pitchRun), car.SpringRates([2 1])/1000, factor)};
spec.Runs = pitchRun;
spec.Colors = c.Blue;
spec.Names = {pitchName};
spec.DesignLines = pitchLine;
spec.Marks = pitchPoint;
panels(end+1,1) = fcn_INTERNAL_carPanel('11b', lines, scene, spec);

lines = {'Panel 11c: Acceleration, rear-wheel drive, solid axle: anti-squat OR anti-pitch, not both', ['The two cars of 11a and 11b on top of each other: each color is a separate car. The ANTI-SQUAT car (green) keeps its rear level, ' ...
	'in the middle plot, and pitches in the right one. The ANTI-PITCH car (blue) does not pitch, and its rear rises. No curve stays near the gray one in both plots: ' ...
	'an axle has one pivot, so with rear-wheel drive the designer must choose.']};
spec = fcn_INTERNAL_carSpec([squatRun pitchRun], [c.Green; c.Blue], 'Two cars:', {squatName, pitchName}, tiresNote, rearCurves);
spec.DesignLines = [squatLine; pitchLine];
spec.Marks = @(carAxes) [squatPoint(carAxes); pitchPoint(carAxes)];
panels(end+1,1) = fcn_INTERNAL_carPanel('11c', lines, scene, spec);

% 12: the same goal with an independent suspension
these = [runs.GoSquat runs.GoSamePivot runs.GoSquatIndependent];
drops = -m.AtEnd(m.Rear, these);
lines = {'Panel 12: Acceleration, rear-wheel drive: anti-squat, solid axle against independent', sprintf(['The goal of all three cars is ANTI-SQUAT. Green: the solid axle of panel 10, with a pivot on its 100%% line. ' ...
	'Red: the SAME pivot with an independent suspension. Its line starts at the wheel''s center and now slopes DOWN to the pivot: %.0f%% anti-squat, and the rear drops %.1f cm instead of %.1f cm. ' ...
	'Teal: the independent suspension needs its own line, one wheel radius (%.2f m) higher. Then it holds the rear as well as the solid axle does.'], car.SamePivotPercent, drops([2 1]), r)};
spec = fcn_INTERNAL_carSpec(these, [c.Green; c.Red; c.Teal], sprintf('Anti-squat, %g g:', accelerationInG), {'solid axle', {'independent,', 'the SAME pivot'}, {'independent,', 'its own pivot'}}, ...
	tiresNote, [m.FrontCurve(true); m.RearCurve(true)]);
spec.DesignLines = {'R', 0, 1, 0, c.Green; 'R', 0, 1, r, c.Teal};
spec.Marks = @(carAxes) fcn_INTERNAL_markKinds(carAxes, scene);
panels(end+1,1) = fcn_INTERNAL_carPanel('12', lines, scene, spec);

% 13: which wheels drive
these = [runs.GoSquatIndependent runs.GoFrontLift runs.GoFour];
lines = {'Panel 13: Acceleration, independent suspension: rear-, front- and four-wheel drive', sprintf(['The goal: no spring of a DRIVEN axle moves. REAR-WHEEL DRIVE gets anti-squat; the front still rises %.1f cm. ' ...
	'FRONT-WHEEL DRIVE gets anti-lift at the front; the rear still drops %.1f cm. FOUR-WHEEL DRIVE, 50/50, gets both at once, and only there both together give anti-pitch too: %.2f degrees. ' ...
	'Each of its axles has half the force, so its lines are twice as steep: (e - r)/d = %.2f instead of %.2f.'], m.AtEnd(m.Front, these(1)), -m.AtEnd(m.Rear, these(2)), -m.AtEnd(m.Pitch, these(3)), 2*slope, slope)};
spec = fcn_INTERNAL_carSpec(these, [c.Green; c.Violet; c.Brown], sprintf('100%% lines, %g g:', accelerationInG), {'rear-wheel drive', 'front-wheel drive', 'four-wheel drive'}, tiresNote, rearCurves);
spec.DesignLines = {'F', 1, 1, r, c.Violet; 'R', 0, 1, r, c.Green; 'F', 0.5, 1, r, c.Brown; 'R', 0.5, 1, r, c.Brown};
spec.Marks = @(carAxes) fcn_INTERNAL_pointAt(carAxes, [car.a, -car.b, car.a - car.L/2], car.h + r, [c.Green; c.Violet; c.Brown]);
panels(end+1,1) = fcn_INTERNAL_carPanel('13', lines, scene, spec);

% 14: a different kind of axle at each end
lines = {'Panel 14: Acceleration, four-wheel drive: a different kind of axle at each end', sprintf(['Each axle follows its own rule. The SHARE of the driving force sets how steep its line is; ' ...
	'the KIND of axle sets where the line starts: at the road (solid) or at the wheel''s center (independent). With 50/50 drive every line here has the ratio %.2f. ' ...
	'The circles are pivots 1.0 m from their axle: %.2f m high for a solid axle, %.2f m for an independent one. All three cars then have 100%% anti-lift in front and 100%% anti-squat at the rear.'], ...
	2*slope, 2*slope, 2*slope + r)};
panels(end+1,1) = fcn_INTERNAL_stillPanel('14', lines, secondsPerStill, @(demoAxes) fcn_INTERNAL_drawMixedAxles(demoAxes, scene));
end % Ends fcn_INTERNAL_accelerationPanels

%% fcn_INTERNAL_bothPanels
function panels = fcn_INTERNAL_bothPanels(scene, runs, hop, brakingInG, accelerationInG, hopDrawGain, hopSlowMotion, secondsPerStill)
% Panels 15 and 16
c = fcn_INTERNAL_colors;
m = fcn_INTERNAL_measures(scene.Car);
car = scene.Car;
percents = car.PivotPercents;

% 15: one rear pivot, in braking and then in acceleration
noHelp = [runs.BrakeFront runs.GoRearNone];                 % the front arms help in braking in every case
lifts = m.AtEnd(m.Rear, [runs.BrakePivot noHelp(1)]);
squats = m.AtEnd(m.Rear, runs.GoPivot);
texts = { ...
	'15a', 'One pivot, designed for braking: what it does in acceleration', ...
	sprintf(['Rear-wheel drive, independent suspension. An axle has ONE pivot, which works in braking and in acceleration. Here it is designed for BRAKING: 100%% anti-lift, a pivot on the braking line. ' ...
	'In braking the rear rises only %.1f cm, the tires'' part. In ACCELERATION the same pivot lies above the acceleration line and gives %.0f%% anti-squat. That is too much: the arm pushes the rear UP by %.1f cm.'], ...
	lifts(1), percents(1,2), squats(1)), c.Violet; ...
	'15b', 'One pivot, designed for acceleration: what it does in braking', ...
	sprintf(['The same car, with the pivot now designed for ACCELERATION: 100%% anti-squat, a pivot on the acceleration line. In acceleration the rear drops only %.1f cm, the tires'' part. ' ...
	'In BRAKING the same pivot lies below the braking line and gives only %.0f%% anti-lift: the rear rises %.1f cm, against %.1f cm without help.'], -squats(2), percents(2,1), lifts([2 4])), c.Violet; ...
	'15c', 'One pivot that suits both braking and acceleration', ...
	sprintf(['The braking line starts at the road, the acceleration line at the wheel''s center. They cross at one point, %.2f m ahead of the rear axle. ' ...
	'Only a pivot THERE gives 100%% anti-lift in braking and 100%% anti-squat in acceleration. The price is a short arm. Panel 16 shows what a short arm can do to the wheel''s motion.'], car.Pivots(3,1)), c.Green};
brakeCurve = m.RearCurve(true);
brakeCurve.Title = sprintf('BRAKING at %g g', brakingInG);
goCurve = m.RearCurve(true);
goCurve.Title = sprintf('ACCELERATION at %g g', accelerationInG);
goCurve.Phase = 2;
for ith_step = 3:-1:1
	pivotColor = texts{ith_step,4};
	spec = fcn_INTERNAL_carSpec([noHelp(1) runs.BrakePivot(ith_step)], [c.Red; pivotColor], 'The rear pivot:', ...
		{'no help from the arm', {'this pivot:', sprintf('anti-lift %.0f%%', percents(ith_step,1)), sprintf('anti-squat %.0f%%', percents(ith_step,2))}}, 'gray: the tires'' part', [brakeCurve; goCurve]);
	spec.Runs(2,:) = [noHelp(2) runs.GoPivot(ith_step)];    % the second phase
	spec.PhaseTitles = {'now BRAKING', 'now ACCELERATING'};
	spec.SameLimits = true;
	spec.DesignLines = {'R', 0, 1, car.r, [0.55 0.55 0.55]};
	spec.Marks = @(carAxes) fcn_INTERNAL_markOnePivot(carAxes, scene, car.Pivots(ith_step,:), pivotColor);
	panels(ith_step,1) = fcn_INTERNAL_carPanel(texts{ith_step,1}, {['Panel ' texts{ith_step,1} ': ' texts{ith_step,2}], texts{ith_step,3}}, scene, spec);
end

% 16a: how fast a wheel hops, and how soon it stops
at = @(values, armLength) interp1(hop.ArmLengths, values, armLength);
lines = {'Panel 16a: Acceleration: a short arm and wheel hop', sprintf(['WHEEL HOP is the wheel bouncing on its tire. Here the pivot moves along the 100%% anti-squat line of its axle, from d = 2.5 m down to 0.1 m. ' ...
	'With an independent suspension the hop hardly changes. With a SOLID axle it changes little down to about 0.5 m, then fast: at 0.1 m it is slower, %.0f Hz instead of %.0f Hz, and its damping ratio ' ...
	'falls from %.2f to %.2f. The solid axle''s pivot is then close to the road, so the wheel must also swing forward and back as it moves up and down.'], ...
	at(hop.Frequencies(:,2), 0.1), at(hop.Frequencies(:,2), 2.5), at(hop.DampingRatios(:,2), 2.5), at(hop.DampingRatios(:,2), 0.1))};
panels(4,1) = fcn_INTERNAL_stillPanel('16a', lines, secondsPerStill, @(demoAxes) fcn_INTERNAL_drawHopCurves(demoAxes, hop, accelerationInG));

% 16b: what it looks like
lines = {sprintf('Panel 16b: Acceleration, solid axle: what the hop looks like, %g times slower', hopSlowMotion), sprintf(['The same kick, %g m/s upward, hits the wheel of three solid axles, each with its pivot on the 100%% anti-squat line. ' ...
	'With d = %g m the hop is gone after %.1f s, with %g m after %.1f s. With %g m the wheel moves about twice as far and is still swinging after %.1f s; the load on its tire swings between %.1f kN and %.1f kN.'], ...
	hop.Kick, hop.ShownLengths(1), hop.SettleTimes(1), hop.ShownLengths(2), hop.SettleTimes(2), hop.ShownLengths(3), hop.Times(end), min(hop.Loads(:,3)), max(hop.Loads(:,3)))};
samplesPerFrame = round(scene.SecondsPerFrame/hopSlowMotion/(hop.Times(2) - hop.Times(1)));
samples = 1:samplesPerFrame:numel(hop.Times);
panels(5,1) = fcn_INTERNAL_makePanel('16b', lines, numel(samples), scene.SecondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawHop(demoAxes, scene, hop, samples(stepIndex), hopDrawGain));
end % Ends fcn_INTERNAL_bothPanels

%% fcn_INTERNAL_closingPanels
function panels = fcn_INTERNAL_closingPanels(scene, runs, secondsPerStill)
% Panel 17, all design lines; panel 18, the main points. Only what the panels
% before them showed belongs here (L042)
c = fcn_INTERNAL_colors;
m = fcn_INTERNAL_measures(scene.Car);
lines = {'Panel 17: All design lines side by side', ['Each picture shows the 100% lines of one case. Green keeps the springs of the driven or braked axle still. Where that alone does not stop the pitch, blue does. ' ...
	'The ratio is e/d for lines from the road and (e - r)/d for lines from the wheel''s center.']};
panels = fcn_INTERNAL_stillPanel('17', lines, secondsPerStill, @(demoAxes) fcn_INTERNAL_drawAllLines(demoAxes, scene));

brakePitches = m.AtEnd(m.Pitch, [runs.BrakeNone runs.BrakeBoth]);
rises = m.AtEnd(m.Rear, [runs.BrakeBoth runs.BrakeStrongFront]);
goPitches = -m.AtEnd(m.Pitch, [runs.GoSquat runs.GoPitch]);
points = { ...
	'Braking: the pivot''s height and distance set how much the body pitches', ...
	sprintf('Anti-dive in front with anti-lift at the rear: %.2f degrees instead of %.2f degrees (panels 4 to 6).', brakePitches([2 1])), c.Green; ...
	'The tires carry the same weight transfer, and still compress', ...
	sprintf('The arms take the springs'' part only. The tires leave %.2f degrees in braking (panel 6).', brakePitches(2)), c.Dark; ...
	'Braking: arms and brakes are designed together', ...
	sprintf('Arms made for 67%% in front: the rear rises %.1f cm; with brakes at 80%%, %.1f cm (panel 7).', rises), c.Violet; ...
	'Acceleration: with rear-wheel drive, anti-squat or anti-pitch, not both', ...
	sprintf('Pitch %.2f degrees with anti-squat, %.2f degrees with anti-pitch. Four-wheel drive reaches both (panels 11, 13).', goPitches), c.Blue; ...
	'Acceleration: the kind of axle sets where the design line starts', ...
	'At the road for a solid axle, at the wheel''s center for an independent one (panels 9, 12, 14).', c.Teal; ...
	'One pivot suits braking and acceleration only at one place, close to the axle', ...
	sprintf('%.2f m here (panel 15). A short arm on a solid axle can make the wheel hop for long (panel 16).', scene.Car.Pivots(3,1)), c.Orange};
panels(2,1) = fcn_INTERNAL_stillPanel('18', {'Panel 18 (summary): What the panels showed.'}, secondsPerStill, @(demoAxes) fcn_INTERNAL_drawSummary(demoAxes, points));
end % Ends fcn_INTERNAL_closingPanels

%% fcn_INTERNAL_findPanel
function panelIndex = fcn_INTERNAL_findPanel(panelNames, wantedPanel)
% The panel with this name; else the first step of the panel with this number;
% else the panel at this place in the list
wantedName = char(string(wantedPanel));
panelIndex = find(strcmp(panelNames, wantedName), 1);
if isempty(panelIndex)
	panelIndex = find(strcmp(panelNames, [wantedName 'a']), 1);
end
if isempty(panelIndex)
	assert(isnumeric(wantedPanel) && ismember(wantedPanel, 1:numel(panelNames)), 'demoStartPanel must be one of: %s', strjoin(panelNames, ', '));
	panelIndex = wantedPanel;
end
end % Ends fcn_INTERNAL_findPanel

%% fcn_INTERNAL_measures
function m = fcn_INTERNAL_measures(car)
% What the panels read from a run, one value per time: heights in cm, pitch in
% degrees; and the plots that show them, with the tires' part where asked
m.Front = @(run) 100*(run.Motion(:,1) - car.a*run.Motion(:,2));
m.Rear = @(run) 100*(run.Motion(:,1) + car.b*run.Motion(:,2));
m.Pitch = @(run) 180/pi*run.Motion(:,2);
m.FrontTire = @(run) 100*run.Motion(:,3);
m.RearTire = @(run) 100*run.Motion(:,4);
m.TirePitch = @(run) 180/pi*(run.Motion(:,4) - run.Motion(:,3))/car.L;
m.AtEnd = @(measure, runs) arrayfun(@(run) subsref(measure(run), struct('type', '()', 'subs', {{numel(run.Times)}})), runs);
m.Curve = @(name, measure) struct('Name', {name}, 'Measure', measure, 'TirePart', [], 'Title', '', 'Phase', 1);
m.FrontCurve = @(hasTires) fcn_INTERNAL_curve({'Change in body height', 'at the front axle [cm]'}, m.Front, m.FrontTire, hasTires);
m.RearCurve = @(hasTires) fcn_INTERNAL_curve({'Change in body height', 'at the rear axle [cm]'}, m.Rear, m.RearTire, hasTires);
m.PitchCurve = @(hasTires) fcn_INTERNAL_curve({'Pitch of the body [deg]', '(+ nose down)'}, m.Pitch, m.TirePitch, hasTires);
end % Ends fcn_INTERNAL_measures

%% fcn_INTERNAL_curve
function curve = fcn_INTERNAL_curve(name, measure, tirePart, hasTires)
% One plot under the car
if ~hasTires
	tirePart = [];
end
curve = struct('Name', {name}, 'Measure', measure, 'TirePart', tirePart, 'Title', '', 'Phase', 1);
end % Ends fcn_INTERNAL_curve

%% fcn_INTERNAL_carSpec
function spec = fcn_INTERNAL_carSpec(runs, carColors, heading, names, note, curves)
% What a panel with cars and plots shows. runs: one row per phase (braking, then
% acceleration, in panel 15), one column per car. DesignLines: rows of {axle, front
% axle's share of the force, percent/100, height where the line starts, color}
spec = struct('Runs', runs, 'Colors', carColors, 'Heading', heading, 'Names', {names}, 'Note', note, 'Curves', curves, ...
	'DesignLines', {cell(0,5)}, 'Marks', @(carAxes) [], 'TireRun', size(runs,2), 'LimitRuns', [], 'SameLimits', false, 'PhaseTitles', {{}});
end % Ends fcn_INTERNAL_carSpec

%% fcn_INTERNAL_percentLines
function designLines = fcn_INTERNAL_percentLines(axle, frontShare, start, percents, lineColors)
% One axle's design lines for several percentages
designLines = cell(numel(percents), 5);
for ith_line = 1:numel(percents)
	designLines(ith_line,:) = {axle, frontShare, percents(ith_line), start, lineColors(ith_line,:)};
end
end % Ends fcn_INTERNAL_percentLines

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(name, lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads. Every panel moves what it
% drew at its first step (InPlace), so the animations keep real time
panel = struct('Name', name, 'Lines', {lines(:)}, 'Nsteps', numSteps, 'Seconds', secondsPerStep, 'DrawFcn', drawFunction, 'InPlace', true);
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_stillPanel
function panel = fcn_INTERNAL_stillPanel(name, lines, secondsPerStill, drawFunction)
% A panel that does not move
panel = fcn_INTERNAL_makePanel(name, lines, 1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawStill(demoAxes, drawFunction));
end % Ends fcn_INTERNAL_stillPanel

%% fcn_INTERNAL_drawStill
function stepLines = fcn_INTERNAL_drawStill(demoAxes, drawFunction)
% Draws it, unless it is there already
stepLines = {};
if isempty(getappdata(demoAxes, 'demoPanels_held'))
	drawFunction(demoAxes);
	setappdata(demoAxes, 'demoPanels_held', true);
end
end % Ends fcn_INTERNAL_drawStill

%% fcn_INTERNAL_holdLast
function frames = fcn_INTERNAL_holdLast(frames, scene)
% The animation's end stands still for a moment, before the next panel comes
frames = [frames; repmat(frames(end,:), round(scene.SecondsAtEnd/scene.SecondsPerFrame), 1)];
end % Ends fcn_INTERNAL_holdLast

%% fcn_INTERNAL_movingPanel
function panel = fcn_INTERNAL_movingPanel(name, lines, scene, run, drawFunction)
% A panel that plays a drive once, in real time
samples = fcn_INTERNAL_holdLast((1:round(scene.SecondsPerFrame/(run.Times(2) - run.Times(1))):numel(run.Times))', scene);
panel = fcn_INTERNAL_makePanel(name, lines, numel(samples), scene.SecondsPerFrame, @(demoAxes, stepIndex) drawFunction(demoAxes, samples(stepIndex)));
end % Ends fcn_INTERNAL_movingPanel

%% fcn_INTERNAL_carPanel
function panel = fcn_INTERNAL_carPanel(name, lines, scene, spec)
% A panel with cars on top of each other, their design lines, and plots below.
% It plays once; with two phases, one drive and then the other
oneDrive = (1:round(scene.SecondsPerFrame/(spec.Runs(1).Times(2) - spec.Runs(1).Times(1))):numel(spec.Runs(1).Times))';
frames = zeros(0, 2);                                       % [phase sample]
for ith_phase = 1:size(spec.Runs,1)
	frames = [frames; fcn_INTERNAL_holdLast([ith_phase*ones(numel(oneDrive),1), oneDrive], scene)]; %#ok<AGROW>
end
panel = fcn_INTERNAL_makePanel(name, lines, size(frames,1), scene.SecondsPerFrame, ...
	@(demoAxes, stepIndex) fcn_INTERNAL_drawCarPanel(demoAxes, scene, spec, frames(stepIndex,1), frames(stepIndex,2)));
end % Ends fcn_INTERNAL_carPanel

%% fcn_INTERNAL_drawCarPanel
function stepLines = fcn_INTERNAL_drawCarPanel(demoAxes, scene, spec, phase, sample)
% One frame of such a panel
stepLines = {};
numCars = size(spec.Runs, 2);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	held.CarAxes = fcn_INTERNAL_tile(demoAxes, [0.04 0.375 0.66 0.35]);
	held.Cars = fcn_INTERNAL_drawCars(held.CarAxes, scene, spec.Runs(1,:), spec.Colors);
	title(held.CarAxes, sprintf('from the side, front to the right, motion drawn x%g', scene.Gain), 'FontSize', 10);
	fcn_INTERNAL_markCenter(held.CarAxes, scene.Car.h, true);
	fcn_INTERNAL_drawDesignLines(held.CarAxes, scene.Car, spec.DesignLines);
	spec.Marks(held.CarAxes);
	fcn_INTERNAL_listNames(demoAxes, spec);
	held.Dots = fcn_INTERNAL_drawCurves(demoAxes, spec);
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_moveCars(held.Cars, scene, spec.Runs(phase,:), sample);
if ~isempty(spec.PhaseTitles)
	title(held.CarAxes, sprintf('from the side, motion drawn x%g: %s', scene.Gain, spec.PhaseTitles{phase}), 'FontSize', 11);
end
for ith_curve = 1:numel(spec.Curves)
	if spec.Curves(ith_curve).Phase ~= phase
		continue                                            % its drive is not playing: its dots wait
	end
	for ith_car = 1:numCars
		run = spec.Runs(phase,ith_car);
		values = held.Dots(ith_curve,ith_car).UserData;
		set(held.Dots(ith_curve,ith_car), 'XData', run.Times(sample), 'YData', values(sample));
	end
end
end % Ends fcn_INTERNAL_drawCarPanel

%% fcn_INTERNAL_drawCurves
function dots = fcn_INTERNAL_drawCurves(demoAxes, spec)
% The plots in a row under the car: the tires' part in gray below, then one curve
% per car, each with a dot that will move. Each dot keeps its curve's values
numCurves = numel(spec.Curves);
numCars = size(spec.Runs, 2);
lineWidths = [5 2.5 2.5];
if numCurves == 2
	places = [0.10 0.065 0.38 0.255; 0.59 0.065 0.38 0.255];
else
	places = [0.095 0.065 0.225 0.255; 0.42 0.065 0.225 0.255; 0.745 0.065 0.225 0.255];
end
allLimits = zeros(numCurves, 2);
for ith_curve = numCurves:-1:1
	curve = spec.Curves(ith_curve);
	plotAxes(ith_curve) = fcn_INTERNAL_tile(demoAxes, places(ith_curve,:));
	runs = spec.Runs(curve.Phase,:);
	shownValues = 0;
	if ~isempty(curve.TirePart)
		tireValues = curve.TirePart(runs(spec.TireRun));
		shownValues = [shownValues; tireValues]; %#ok<AGROW>
		plot(plotAxes(ith_curve), runs(1).Times, tireValues, '-', 'Color', [0.68 0.68 0.68], 'LineWidth', 8);
	end
	for ith_car = 1:numCars
		values = curve.Measure(runs(ith_car));
		shownValues = [shownValues; values]; %#ok<AGROW>
		plot(plotAxes(ith_curve), runs(ith_car).Times, values, '-', 'Color', spec.Colors(ith_car,:), 'LineWidth', lineWidths(ith_car));
	end
	for ith_car = numCars:-1:1
		values = curve.Measure(runs(ith_car));
		dots(ith_curve,ith_car) = plot(plotAxes(ith_curve), 0, values(1), 'o', 'MarkerSize', 8, 'MarkerFaceColor', spec.Colors(ith_car,:), 'MarkerEdgeColor', 'k', 'UserData', values);
	end
	for run = spec.LimitRuns                                % other runs that the limits must leave room for
		shownValues = [shownValues; curve.Measure(run)]; %#ok<AGROW>
	end
	allLimits(ith_curve,:) = [min(shownValues), max(shownValues)];
	set(plotAxes(ith_curve), 'XLim', runs(1).Times([1 end])');
	xlabel(plotAxes(ith_curve), 'Time [s]', 'FontWeight', 'bold');
	ylabel(plotAxes(ith_curve), curve.Name, 'FontWeight', 'bold');
	title(plotAxes(ith_curve), curve.Title);
end
if spec.SameLimits
	allLimits = repmat([min(allLimits(:,1)), max(allLimits(:,2))], numCurves, 1);
end
for ith_curve = 1:numCurves
	set(plotAxes(ith_curve), 'YLim', allLimits(ith_curve,:) + [-0.1 0.1]*diff(allLimits(ith_curve,:)));
end
end % Ends fcn_INTERNAL_drawCurves

%% fcn_INTERNAL_listNames
function fcn_INTERNAL_listNames(demoAxes, spec)
% Beside the car: what each color stands for
nameAxes = fcn_INTERNAL_blankTile(demoAxes, [0.72 0.38 0.27 0.34]);
text(nameAxes, 0, 0.95, spec.Heading, 'FontWeight', 'bold', 'FontSize', 11);
top = 0.86;
for ith_name = 1:numel(spec.Names)
	nameLines = cellstr(spec.Names{ith_name});
	text(nameAxes, 0, top, nameLines, 'FontWeight', 'bold', 'FontSize', 11.5, 'Color', 0.9*spec.Colors(ith_name,:), 'VerticalAlignment', 'top');
	top = top - 0.085*numel(nameLines) - 0.06;
end
text(nameAxes, 0, 0.04, spec.Note, 'FontWeight', 'bold', 'FontSize', 11, 'Color', [0.5 0.5 0.5]);
end % Ends fcn_INTERNAL_listNames

%% fcn_INTERNAL_drawCars
function cars = fcn_INTERNAL_drawCars(carAxes, scene, runs, carColors)
% The road, and the outline of each car on it; the wheels of the first car only
road = [0.55 0.55 0.55];
patch(carAxes, [-4 4 4 -4], [0 0 -0.6 -0.6], road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(carAxes, [-4 4], [0 0], '-', 'Color', road, 'LineWidth', 2.5);
lineWidths = [5 2.5 2.5];
for ith_car = numel(runs):-1:1
	cars(ith_car) = fcn_VD_plotVehicleStickFigureSide(scene.Vehicle, struct(), PlotDetails=struct('AxesHandle', carAxes, 'MotionDrawGain', scene.Gain, 'Color', carColors(ith_car,:)));
	set(cars(ith_car).Body, 'FaceColor', 'none', 'EdgeColor', carColors(ith_car,:), 'LineWidth', lineWidths(ith_car));
	set([cars(ith_car).Springs(:); cars(ith_car).DamperRods(:); cars(ith_car).DamperTubes(:); cars(ith_car).Mounts(:)], 'Visible', 'off');
	if ith_car > 1
		set([cars(ith_car).Tires(:); cars(ith_car).Hubs(:)], 'Visible', 'off');
	end
end
for ith_car = 2:numel(runs)
	uistack(cars(ith_car).Body, 'top');                     % thin outlines over the wide one
end
set(carAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-2.75 2.15], 'YLim', [-0.28 2.0], 'XTick', [], 'YTick', []);
end % Ends fcn_INTERNAL_drawCars

%% fcn_INTERNAL_moveCars
function fcn_INTERNAL_moveCars(cars, scene, runs, sample)
% Puts each car where it is at this sample of its run
for ith_car = 1:numel(cars)
	motion = runs(ith_car).Motion(sample,:);
	fcn_VD_plotVehicleStickFigureSide(scene.Vehicle, struct('BodyHeight', motion(1), 'BodyPitch', motion(2), 'TireHeights', motion([3 4])), ...
		PlotDetails=struct('Handles', cars(ith_car), 'MotionDrawGain', scene.Gain));
end
end % Ends fcn_INTERNAL_moveCars

%% fcn_INTERNAL_drawStillCar
function carAxes = fcn_INTERNAL_drawStillCar(demoAxes, scene, place, showBody)
% A gray car at rest, as the background for design lines
carAxes = fcn_INTERNAL_tile(demoAxes, place);
carHandles = fcn_INTERNAL_drawCars(carAxes, scene, struct('Motion', zeros(1,4)), [0.75 0.75 0.75]);
set(carHandles.Body, 'LineWidth', 3, 'Visible', matlab.lang.OnOffSwitchState(showBody));
end % Ends fcn_INTERNAL_drawStillCar

%% fcn_INTERNAL_drawDesignLines
function fcn_INTERNAL_drawDesignLines(carAxes, car, designLines)
% Each row of designLines is one line (fcn_INTERNAL_carSpec): from its axle, at the
% road or at the wheel's center, to the height h above its start
for ith_line = 1:size(designLines,1)
	[axle, frontShare, percent, start, lineColor] = designLines{ith_line,:};
	if axle == 'F'
		across = car.a - [0 frontShare]*car.L;
	else
		across = -car.b + [0, 1 - frontShare]*car.L;
	end
	plot(carAxes, across, start + [0 percent*car.h], '-', 'Color', lineColor, 'LineWidth', 3);
	plot(carAxes, across(1), start, 'o', 'MarkerSize', 6, 'MarkerFaceColor', lineColor, 'MarkerEdgeColor', 'k');
end
end % Ends fcn_INTERNAL_drawDesignLines

%% fcn_INTERNAL_markCenter
function fcn_INTERNAL_markCenter(carAxes, height, isNamed)
% The center of mass, and a thin line at its height
plot(carAxes, [-2.3 1.9], [height height], '-', 'Color', [0.80 0.80 0.80], 'LineWidth', 1);
plot(carAxes, 0, height, 'o', 'MarkerSize', 9, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 2);
if isNamed
	text(carAxes, 0.07, height + 0.09, 'center of mass', 'FontSize', 8.5);
end
end % Ends fcn_INTERNAL_markCenter

%% fcn_INTERNAL_pointAt
function pointHandles = fcn_INTERNAL_pointAt(carAxes, across, up, pointColors)
% A diamond where design lines reach the height of the center of mass
pointHandles = gobjects(numel(across), 1);
for ith_point = 1:numel(across)
	pointHandles(ith_point) = plot(carAxes, across(ith_point), up, 'd', 'MarkerSize', 12, 'MarkerFaceColor', pointColors(ith_point,:), 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
end
end % Ends fcn_INTERNAL_pointAt

%% fcn_INTERNAL_pivot
function fcn_INTERNAL_pivot(thisAxes, across, up, pivotColor, markerSize)
% A pivot: a circle with a thick edge
plot(thisAxes, across, up, 'o', 'MarkerSize', markerSize, 'MarkerFaceColor', pivotColor, 'MarkerEdgeColor', 'k', 'LineWidth', 2);
end % Ends fcn_INTERNAL_pivot

%% fcn_INTERNAL_markBraking
function fcn_INTERNAL_markBraking(carAxes, scene)
% Panel 1: the brakes' pull at the road, and the body's inertia
c = fcn_INTERNAL_colors;
car = scene.Car;
fcn_INTERNAL_arrow(carAxes, [car.a 0.03], [car.a - 0.75, 0.03], c.Teal);
fcn_INTERNAL_arrow(carAxes, [-car.b 0.03], [-car.b - 0.40, 0.03], c.Teal);
fcn_INTERNAL_arrow(carAxes, [0.05 car.h], [0.95 car.h], c.Dark);
text(carAxes, 0.32, car.h - 0.13, 'inertia', 'FontWeight', 'bold');
text(carAxes, -0.95, 0.10, 'braking forces', 'Color', c.Teal, 'FontWeight', 'bold');
end % Ends fcn_INTERNAL_markBraking

%% fcn_INTERNAL_markShare
function fcn_INTERNAL_markShare(carAxes, scene, axlePlace, meetingPlace, shareText, heightOffset)
% Panels 4 and 5: the two lengths whose ratio is the slope of the 100% line
c = fcn_INTERNAL_colors;
h = scene.Car.h;
fcn_INTERNAL_pointAt(carAxes, meetingPlace, h, c.Green);
plot(carAxes, [axlePlace meetingPlace], [-0.08 -0.08], '-', 'Color', 'k', 'LineWidth', 2);
plot(carAxes, [axlePlace axlePlace NaN meetingPlace meetingPlace], [-0.13 -0.03 NaN -0.13 -0.03], '-', 'Color', 'k', 'LineWidth', 2);
text(carAxes, (axlePlace + meetingPlace)/2, -0.195, shareText, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9);
barPlace = meetingPlace + heightOffset;
plot(carAxes, [barPlace barPlace], [0 h], '-', 'Color', 'k', 'LineWidth', 2);
plot(carAxes, barPlace + [-0.05 0.05 NaN -0.05 0.05], [0 0 NaN h h], '-', 'Color', 'k', 'LineWidth', 2);
text(carAxes, barPlace, h/2, sprintf('h = %.2f m', h), 'FontWeight', 'bold', 'FontSize', 9, 'BackgroundColor', 'w', 'HorizontalAlignment', 'center', 'Margin', 1);
end % Ends fcn_INTERNAL_markShare

%% fcn_INTERNAL_markLoad
function fcn_INTERNAL_markLoad(carAxes, scene)
% Panel 6b: load arrives at the front tires
c = fcn_INTERNAL_colors;
place = scene.Car.a + 0.42;
fcn_INTERNAL_arrow(carAxes, [place 0.75], [place 0.25], c.Dark);
text(carAxes, place + 0.13, 0.50, '+ load', 'FontWeight', 'bold');
end % Ends fcn_INTERNAL_markLoad

%% fcn_INTERNAL_markSquat
function fcn_INTERNAL_markSquat(carAxes, scene)
% Panel 10: the driving force, and the whole wheelbase
c = fcn_INTERNAL_colors;
car = scene.Car;
fcn_INTERNAL_markShare(carAxes, scene, -car.b, car.a, sprintf('the wheelbase = %.2f m', car.L), 0);
fcn_INTERNAL_arrow(carAxes, [-car.b - 0.72, 0.03], [-car.b - 0.05, 0.03], c.Teal);
end % Ends fcn_INTERNAL_markSquat

%% fcn_INTERNAL_markKinds
function fcn_INTERNAL_markKinds(carAxes, scene)
% Panel 12: the solid axle's pivot, used again, and the independent suspension's own
c = fcn_INTERNAL_colors;
car = scene.Car;
pivotDistance = car.Pivots(2,1);
pivotHeight = pivotDistance*car.Slope;
plot(carAxes, -car.b + [0 pivotDistance], [car.r pivotHeight], '-', 'Color', c.Red, 'LineWidth', 3);
fcn_INTERNAL_pivot(carAxes, -car.b + pivotDistance, pivotHeight, c.Green, 14);
fcn_INTERNAL_pivot(carAxes, -car.b + pivotDistance, pivotHeight + car.r, c.Teal, 14);
fcn_INTERNAL_pointAt(carAxes, car.a, car.h, c.Green);
fcn_INTERNAL_pointAt(carAxes, car.a, car.h + car.r, c.Teal);
end % Ends fcn_INTERNAL_markKinds

%% fcn_INTERNAL_markOnePivot
function fcn_INTERNAL_markOnePivot(carAxes, scene, pivotPlace, pivotColor)
% Panel 15: the line for braking, beside the one for acceleration, and the pivot
c = fcn_INTERNAL_colors;
car = scene.Car;
lineLength = 1.55;
plot(carAxes, -car.b + [0 lineLength], [0 lineLength*car.AntiLift], '-', 'Color', c.Dark, 'LineWidth', 3);
fcn_INTERNAL_pivot(carAxes, -car.b + pivotPlace(1), pivotPlace(2), pivotColor, 14);
text(carAxes, -car.b + 0.42, 0.12, 'braking line', 'FontWeight', 'bold', 'Color', c.Dark);
text(carAxes, -0.28, 0.33, 'acceleration line', 'FontWeight', 'bold', 'Color', [0.45 0.45 0.45]);
end % Ends fcn_INTERNAL_markOnePivot

%% fcn_INTERNAL_drawArmHeights
function fcn_INTERNAL_drawArmHeights(demoAxes, scene)
% Panel 2: the same front wheel with its pivot on the ground, higher, and higher still
c = fcn_INTERNAL_colors;
armLength = 1.4;
pivotHeights = [0 0.5 1]*scene.Car.AntiDive*armLength;
titles = {'pivot on the ground: no push', 'pivot higher: some push', 'higher still: the push balances'};
for ith_picture = 1:3
	wheelAxes = fcn_INTERNAL_drawWheel(demoAxes, [0.03 + 0.325*(ith_picture - 1), 0.22, 0.30, 0.50], -1, armLength, pivotHeights(ith_picture), scene.Car.r, titles{ith_picture});
	fcn_INTERNAL_arrow(wheelAxes, [0 0.03], [-0.85 0.03], c.Teal);
	fcn_INTERNAL_arrow(wheelAxes, [-0.35 1.45], [-0.35 0.97], c.Red);
	if ith_picture > 1
		fcn_INTERNAL_arrow(wheelAxes, [-1.15 0.90], [-1.15, 1.0 + 0.24*(ith_picture - 1)], c.Green);
	end
end
fcn_INTERNAL_words(demoAxes, 0.14, {['\color[rgb]{0.06 0.45 0.5}teal: the braking force     \color[rgb]{0.7 0.1 0.1}red: the weight transfer, which compresses the spring     ' ...
	'\color[rgb]{0.1 0.5 0.2}green: the arm''s push on the body'], '\color[rgb]{0.2 0.2 0.2}white circle: the pivot, fixed to the body     dark bar: the arm     blue: the spring'});
end % Ends fcn_INTERNAL_drawArmHeights

%% fcn_INTERNAL_drawDesignLine
function fcn_INTERNAL_drawDesignLine(demoAxes, scene)
% Panel 3: the pivot's two lengths, the two forces, and the line of all pivots that
% work the same. The ratio drawn, 0.42, is larger than the car's, to be seen easily
c = fcn_INTERNAL_colors;
d = 1.25;
ratio = 0.42;
e = ratio*d;
wheelAxes = fcn_INTERNAL_drawWheel(demoAxes, [0.04 0.06 0.58 0.66], -1, d, e, scene.Car.r, 'one front wheel, braking');
plot(wheelAxes, [0 -1.70], [0 1.70*ratio], '-', 'Color', c.Green, 'LineWidth', 3);
plot(wheelAxes, 0, 0, 'o', 'MarkerSize', 7, 'MarkerFaceColor', c.Green, 'MarkerEdgeColor', 'k');
fcn_INTERNAL_pivot(wheelAxes, -d, e, 'w', 14);
fcn_INTERNAL_pivot(wheelAxes, -0.72, 0.72*ratio, c.Green, 14);
fcn_INTERNAL_arrow(wheelAxes, [0 0.03], [-0.55 0.03], c.Teal);
text(wheelAxes, -0.50, 0.11, 'X', 'Color', c.Teal, 'FontWeight', 'bold', 'FontSize', 14);
fcn_INTERNAL_arrow(wheelAxes, [0.42 0.02], [0.42 0.50], c.Red);
text(wheelAxes, 0.55, 0.30, 'W', 'Color', c.Red, 'FontWeight', 'bold', 'FontSize', 14);
fcn_INTERNAL_dimension(wheelAxes, [-d 0], [-0.13 -0.13], 'd');
fcn_INTERNAL_dimension(wheelAxes, [-1.42 -1.42], [0 e], 'e');
text(wheelAxes, -1.72, 0.755, 'design line', 'Color', 0.8*c.Green, 'FontWeight', 'bold', 'BackgroundColor', 'w');
listAxes = fcn_INTERNAL_blankTile(demoAxes, [0.65 0.06 0.33 0.66]);
listRows = {'white: this car''s pivot', c.Dark; 'green: another pivot, same effect', 0.8*c.Green; '', c.Dark; ...
	'e/d = 0: no help, 0%', c.Red; 'half the ratio: 50%', 0.9*c.Orange; 'e/d = W/X: 100%', 0.9*c.Green; '', c.Dark; ...
	'The percentage is the share of the', c.Dark; 'weight transfer that the arm carries.', c.Dark; 'The spring carries the rest.', c.Dark; 'The TIRES always carry all of it.', c.Dark};
for ith_row = 1:size(listRows,1)
	text(listAxes, 0, 0.94 - 0.08*(ith_row - 1), listRows{ith_row,1}, 'Color', listRows{ith_row,2}, 'FontWeight', 'bold', 'FontSize', 11);
end
end % Ends fcn_INTERNAL_drawDesignLine

%% fcn_INTERNAL_drawAxleKinds
function fcn_INTERNAL_drawAxleKinds(demoAxes, scene)
% Panel 9: a driven rear wheel on a solid axle, and on an independent suspension
c = fcn_INTERNAL_colors;
r = scene.Car.r;
d = 1.25;
ratio = 0.28;                                               % larger than the car's, to be seen easily
titles = {'solid axle: ratio e/d', 'independent: ratio (e - r)/d'};
heightNames = {'e', 'e - r'};
lineColors = [c.Green; c.Teal];
for ith_kind = 1:2
	start = (ith_kind - 1)*r;
	e = start + ratio*d;
	wheelAxes = fcn_INTERNAL_drawWheel(demoAxes, [0.03 + 0.48*(ith_kind - 1), 0.13, 0.46, 0.59], 1, d, e, r, titles{ith_kind});
	plot(wheelAxes, [0 1.62], start + [0 1.62*ratio], '-', 'Color', lineColors(ith_kind,:), 'LineWidth', 3);
	plot(wheelAxes, 0, start, 'o', 'MarkerSize', 8, 'MarkerFaceColor', lineColors(ith_kind,:), 'MarkerEdgeColor', 'k');
	fcn_INTERNAL_pivot(wheelAxes, d, e, 'w', 14);
	fcn_INTERNAL_arrow(wheelAxes, [-0.72 0.03], [-0.02 0.03], c.Teal);
	fcn_INTERNAL_dimension(wheelAxes, [0 d], [-0.13 -0.13], 'd');
	fcn_INTERNAL_dimension(wheelAxes, [1.45 1.45], [start e], heightNames{ith_kind});
	if ith_kind == 1
		plot(wheelAxes, 0, r, 's', 'MarkerSize', 24, 'MarkerFaceColor', c.Orange, 'MarkerEdgeColor', 'k');
		text(wheelAxes, -0.62, 0.70, {'gears in', 'the axle'}, 'FontWeight', 'bold', 'Color', 0.85*c.Orange);
	else
		fcn_INTERNAL_dimension(wheelAxes, [-0.45 -0.45], [0 r], 'r');
		plot(wheelAxes, [0 0.32], [r 0.90], '-', 'Color', c.Orange, 'LineWidth', 4);
		plot(wheelAxes, 0.32, 0.92, 's', 'MarkerSize', 24, 'MarkerFaceColor', c.Orange, 'MarkerEdgeColor', 'k');
		text(wheelAxes, 0.45, 0.95, 'gears on the body', 'FontWeight', 'bold', 'Color', 0.85*c.Orange);
	end
end
fcn_INTERNAL_words(demoAxes, 0.06, {'\color[rgb]{0.06 0.45 0.5}teal arrow: the driving force     \color[rgb]{0.2 0.2 0.2}white circle: the pivot     dark bar: the arm', ...
	'\color[rgb]{0.2 0.2 0.2}In braking, both kinds use the road: the brakes sit at the wheel and hold on to the arm.'});
end % Ends fcn_INTERNAL_drawAxleKinds

%% fcn_INTERNAL_drawDrives
function stepLines = fcn_INTERNAL_drawDrives(demoAxes, scene, runs, sample, accelerationInG)
% Panel 8, one frame: three cars side by side that differ in the wheels that drive
stepLines = {};
c = fcn_INTERNAL_colors;
m = fcn_INTERNAL_measures(scene.Car);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	titles = {'rear-wheel drive', 'front-wheel drive', 'four-wheel drive, 50/50'};
	arrowLengths = [0 0.8; 0.8 0; 0.4 0.4];                 % m, [front rear], as the forces
	wheelPlaces = [scene.Car.a, -scene.Car.b];
	for ith_car = 3:-1:1
		carAxes = fcn_INTERNAL_tile(demoAxes, [0.03 + 0.325*(ith_car - 1), 0.44, 0.30, 0.27]);
		held.Cars(ith_car) = fcn_INTERNAL_drawCars(carAxes, scene, runs(ith_car), c.Red);
		title(carAxes, titles{ith_car}, 'FontSize', 11.5);
		for ith_axle = find(arrowLengths(ith_car,:) > 0)
			fcn_INTERNAL_arrow(carAxes, [wheelPlaces(ith_axle) - arrowLengths(ith_car,ith_axle), 0.03], [wheelPlaces(ith_axle), 0.03], c.Teal);
		end
	end
	fcn_INTERNAL_words(demoAxes, 0.385, {sprintf(['\\color[rgb]{0.06 0.45 0.5}teal: the driving force     \\color[rgb]{0.2 0.2 0.2}acceleration %g g, motion drawn x%g; ' ...
		'the three curves lie on top of each other'], accelerationInG, scene.Gain)});
	spec = fcn_INTERNAL_carSpec(runs, [c.Red; c.Orange; c.Dark], '', {}, '', [m.FrontCurve(false); m.RearCurve(false); m.PitchCurve(false)]);
	held.Dots = fcn_INTERNAL_drawCurves(demoAxes, spec);
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_moveCars(held.Cars, scene, runs, sample);
for ith_dot = 1:numel(held.Dots)
	values = held.Dots(ith_dot).UserData;
	set(held.Dots(ith_dot), 'XData', runs(1).Times(sample), 'YData', values(sample));
end
end % Ends fcn_INTERNAL_drawDrives

%% fcn_INTERNAL_drawMixedAxles
function fcn_INTERNAL_drawMixedAxles(demoAxes, scene)
% Panel 14: three cars with four-wheel drive, and the lines of their kinds of axle
c = fcn_INTERNAL_colors;
car = scene.Car;
titles = {'independent front and rear', 'independent front, solid rear', 'solid front and rear'};
isIndependent = [1 1; 1 0; 0 0];                            % [front rear]
kindColors = [c.Green; c.Teal];                             % solid, independent
pivotPlaces = [car.a - 1, -car.b + 1];                      % m, 1 m from each axle
axleLetters = 'FR';
for ith_car = 1:3
	carAxes = fcn_INTERNAL_drawStillCar(demoAxes, scene, [0.02 + 0.325*(ith_car - 1), 0.34, 0.31, 0.33], true);
	title(carAxes, titles{ith_car}, 'FontSize', 11);
	for ith_axle = 1:2
		start = car.r*isIndependent(ith_car,ith_axle);
		lineColor = kindColors(1 + isIndependent(ith_car,ith_axle),:);
		fcn_INTERNAL_drawDesignLines(carAxes, car, {axleLetters(ith_axle), 0.5, 1, start, lineColor});
		fcn_INTERNAL_pivot(carAxes, pivotPlaces(ith_axle), start + 2*car.Slope, lineColor, 9);
	end
end
fcn_INTERNAL_words(demoAxes, 0.24, {['\color[rgb]{0.1 0.5 0.2}green: a solid axle''s line, from the road     ' ...
	'\color[rgb]{0.06 0.45 0.5}teal: an independent axle''s line, from the wheel''s center']});
end % Ends fcn_INTERNAL_drawMixedAxles

%% fcn_INTERNAL_drawHopCurves
function fcn_INTERNAL_drawHopCurves(demoAxes, hop, accelerationInG)
% Panel 16a: the hop's frequency and damping ratio against the arm's length
c = fcn_INTERNAL_colors;
kindColors = [c.Teal; c.Red];                               % independent, solid
plotSets = {hop.Frequencies, 'Hop frequency [Hz]', [0 14]; hop.DampingRatios, 'Damping ratio of the hop', [0 0.55]};
for ith_plot = 1:2
	plotAxes = fcn_INTERNAL_tile(demoAxes, [0.08 + 0.49*(ith_plot - 1), 0.20, 0.39, 0.50]);
	for ith_kind = 1:2
		plot(plotAxes, hop.ArmLengths, plotSets{ith_plot,1}(:,ith_kind), '-', 'Color', kindColors(ith_kind,:), 'LineWidth', 7 - 2*ith_kind);
	end
	set(plotAxes, 'XLim', [0 2.5], 'YLim', plotSets{ith_plot,3});
	xlabel(plotAxes, 'Distance d from the axle to the pivot [m]', 'FontWeight', 'bold');
	ylabel(plotAxes, plotSets{ith_plot,2}, 'FontWeight', 'bold');
end
fcn_INTERNAL_words(demoAxes, 0.07, {'\color[rgb]{0.06 0.45 0.5}teal: independent suspension     \color[rgb]{0.7 0.1 0.1}red: solid axle', ...
	sprintf('\\color[rgb]{0.3 0.3 0.3}a model of one driven rear wheel, rear-wheel drive, %g g, 10 m/s', accelerationInG)});
end % Ends fcn_INTERNAL_drawHopCurves

%% fcn_INTERNAL_drawHop
function stepLines = fcn_INTERNAL_drawHop(demoAxes, scene, hop, sample, drawGain)
% Panel 16b, one frame: three wheels after the same kick, and their curves
stepLines = {};
c = fcn_INTERNAL_colors;
armColors = [c.Green; c.Orange; c.Red];
plotSets = {1000*hop.Heights, 'Height of the wheel [mm]'; hop.Loads, 'Load on the tire [kN]'};
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	for ith_arm = 3:-1:1
		d = hop.ShownLengths(ith_arm);
		[wheelAxes, held.Wheels(ith_arm)] = fcn_INTERNAL_drawWheel(demoAxes, [0.03 + 0.325*(ith_arm - 1), 0.38, 0.30, 0.34], 1, d, d*scene.Car.Slope, scene.Car.r, ...
			sprintf('d = %g m, motion drawn x%g', d, drawGain));
		set(wheelAxes.Title, 'Color', 0.85*armColors(ith_arm,:));
	end
	lineWidths = [4.5 3 2];
	for ith_plot = 1:2
		plotAxes = fcn_INTERNAL_tile(demoAxes, [0.08 + 0.49*(ith_plot - 1), 0.065, 0.39, 0.265]);
		for ith_arm = 1:3
			values = plotSets{ith_plot,1}(:,ith_arm);
			plot(plotAxes, hop.Times, values, '-', 'Color', armColors(ith_arm,:), 'LineWidth', lineWidths(ith_arm));
			held.Dots(ith_plot,ith_arm) = plot(plotAxes, 0, values(1), 'o', 'MarkerSize', 8, 'MarkerFaceColor', armColors(ith_arm,:), 'MarkerEdgeColor', 'k');
		end
		set(plotAxes, 'XLim', hop.Times([1 end])');
		xlabel(plotAxes, 'Time after the kick [s]', 'FontWeight', 'bold');
		ylabel(plotAxes, plotSets{ith_plot,2}, 'FontWeight', 'bold');
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
for ith_arm = 1:3
	fcn_INTERNAL_moveWheel(held.Wheels(ith_arm), drawGain*hop.Heights(sample,ith_arm));
	for ith_plot = 1:2
		set(held.Dots(ith_plot,ith_arm), 'XData', hop.Times(sample), 'YData', plotSets{ith_plot,1}(sample,ith_arm));
	end
end
end % Ends fcn_INTERNAL_drawHop

%% fcn_INTERNAL_drawAllLines
function fcn_INTERNAL_drawAllLines(demoAxes, scene)
% Panel 17: the 100% lines of seven cases
c = fcn_INTERNAL_colors;
car = scene.Car;
slope = car.Slope;
r = car.r;
share = car.Share;
rearFactor = car.RearPitchFactor;
frontFactor = car.FrontPitchFactor;
cases = { ...                                               % title, lines, their ratios
	'BRAKING, any kind of axle', {'F', share, 1, 0, c.Green; 'R', share, 1, 0, c.Green}, sprintf('Anti-dive %.2f, anti-lift %.2f; together anti-pitch', car.AntiDive, car.AntiLift); ...
	'ACCELERATION, rear-wheel drive, solid axle', {'R', 0, 1, 0, c.Green; 'R', 1 - 1/rearFactor, 1, 0, c.Blue}, sprintf('Anti-squat %.2f, anti-pitch %.2f', slope, slope*rearFactor); ...
	'ACCELERATION, rear-wheel drive, independent', {'R', 0, 1, r, c.Green; 'R', 1 - 1/rearFactor, 1, r, c.Blue}, sprintf('Anti-squat %.2f, anti-pitch %.2f', slope, slope*rearFactor); ...
	'ACCELERATION, front-wheel drive, independent', {'F', 1, 1, r, c.Green; 'F', 1/frontFactor, 1, r, c.Blue}, sprintf('Anti-lift %.2f, anti-pitch %.2f', slope, slope*frontFactor); ...
	'ACCELERATION, four-wheel drive, independent', {'F', 0.5, 1, r, c.Green; 'R', 0.5, 1, r, c.Green}, sprintf('Anti-lift, anti-squat %.2f; together anti-pitch', 2*slope); ...
	'ACCELERATION, four-wheel drive, solid rear only', {'F', 0.5, 1, r, c.Green; 'R', 0.5, 1, 0, c.Green}, sprintf('Anti-lift, anti-squat %.2f; together anti-pitch', 2*slope); ...
	'ACCELERATION, four-wheel drive, solid axles', {'F', 0.5, 1, 0, c.Green; 'R', 0.5, 1, 0, c.Green}, sprintf('Anti-lift, anti-squat %.2f; together anti-pitch', 2*slope)};
tilePlaces = [1 1; 2 1; 2 2; 3 1; 3 2; 4 1; 4 2];           % [row column]
for ith_case = 1:size(cases,1)
	place = [0.02 + 0.49*(tilePlaces(ith_case,2) - 1), 0.806 - 0.195*tilePlaces(ith_case,1), 0.47, 0.130];
	carAxes = fcn_INTERNAL_drawStillCar(demoAxes, scene, place, false);
	set(carAxes, 'XLim', [-2.1 1.5], 'YLim', [-0.06 0.92]);
	title(carAxes, cases{ith_case,1}, 'FontSize', 10);
	xlabel(carAxes, cases{ith_case,3}, 'FontSize', 9.5, 'Color', c.Dark);
	fcn_INTERNAL_markCenter(carAxes, car.h, false);
	fcn_INTERNAL_drawDesignLines(carAxes, car, cases{ith_case,2});
end
listAxes = fcn_INTERNAL_blankTile(demoAxes, [0.55 0.611 0.42 0.13]);
text(listAxes, 0, 0.85, 'green: anti-dive, anti-lift, anti-squat', 'FontWeight', 'bold', 'FontSize', 11, 'Color', 0.85*c.Green);
text(listAxes, 0, 0.50, 'blue: anti-pitch, where green is not enough', 'FontWeight', 'bold', 'FontSize', 11, 'Color', c.Blue);
text(listAxes, 0, 0.15, 'white circle: the center of mass', 'FontWeight', 'bold', 'FontSize', 11, 'Color', c.Dark);
end % Ends fcn_INTERNAL_drawAllLines

%% fcn_INTERNAL_drawSummary
function fcn_INTERNAL_drawSummary(demoAxes, points)
% Panel 18: the main points, each with the numbers that show it
numPoints = size(points, 1);
textAxes = fcn_INTERNAL_blankTile(demoAxes, [0.04 0.01 0.92 0.76]);
set(textAxes, 'YLim', [0 numPoints]);
for ith_point = 1:numPoints
	rowMiddle = numPoints + 0.5 - ith_point;
	rectangle(textAxes, 'Position', [0, rowMiddle - 0.43, 1, 0.86], 'Curvature', 0.1, 'FaceColor', [0.96 0.96 0.96], 'EdgeColor', 'none');
	rectangle(textAxes, 'Position', [0, rowMiddle - 0.43, 0.075, 0.86], 'Curvature', 0.1, 'FaceColor', points{ith_point,3}, 'EdgeColor', 'none');
	text(textAxes, 0.037, rowMiddle, sprintf('%d', ith_point), 'FontSize', 20, 'FontWeight', 'bold', 'Color', 'w', 'HorizontalAlignment', 'center');
	text(textAxes, 0.10, rowMiddle + 0.18, points{ith_point,1}, 'FontSize', 13, 'FontWeight', 'bold');
	text(textAxes, 0.10, rowMiddle - 0.17, points{ith_point,2}, 'FontSize', 11, 'Color', [0.25 0.25 0.25]);
end
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_drawWheel
function [wheelAxes, held] = fcn_INTERNAL_drawWheel(demoAxes, place, side, armLength, pivotHeight, radius, name)
% One wheel under a piece of the body, its spring and its arm. side: -1, the pivot is
% behind it (a front wheel); +1, ahead of it (a rear wheel). held: what moves
wheelAxes = fcn_INTERNAL_tile(demoAxes, place);
road = [0.55 0.55 0.55];
if side < 0
	acrossLimits = [-1.85 0.75];
	bodyOutline = [-1.85 0.80; 0.62 0.80; 0.62 1.05; 0.1 1.15; -0.5 1.55; -1.85 1.55];
else
	acrossLimits = [-0.80 1.80];
	bodyOutline = [1.80 0.80; -0.62 0.80; -0.62 1.10; -0.35 1.55; 1.80 1.55];
end
set(wheelAxes, 'DataAspectRatio', [1 1 1], 'XLim', acrossLimits, 'YLim', [-0.35 1.75], 'XTick', [], 'YTick', []);
patch(wheelAxes, acrossLimits([1 2 2 1]), [0 0 -0.35 -0.35], road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(wheelAxes, acrossLimits, [0 0], '-', 'Color', road, 'LineWidth', 2.5);
patch(wheelAxes, bodyOutline(:,1), bodyOutline(:,2), [0.90 0.90 0.90], 'EdgeColor', [0.4 0.4 0.4], 'LineWidth', 2);
held.Radius = radius;
held.Tire = patch(wheelAxes, 0, 0, [0.80 0.80 0.80], 'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 5);
held.Spring = plot(wheelAxes, 0, 0, '-', 'Color', [0.1 0.35 0.75], 'LineWidth', 2.5);
held.Pivot = [side*armLength, pivotHeight];
held.Arm = plot(wheelAxes, 0, 0, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 7);
fcn_INTERNAL_pivot(wheelAxes, held.Pivot(1), held.Pivot(2), 'w', 11);
held.Hub = plot(wheelAxes, 0, 0, 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k');
title(wheelAxes, name, 'FontSize', 11);
fcn_INTERNAL_moveWheel(held, 0);
end % Ends fcn_INTERNAL_drawWheel

%% fcn_INTERNAL_moveWheel
function fcn_INTERNAL_moveWheel(held, rise)
% Puts the wheel this much higher (m, as drawn); the body and the pivot stay
angles = linspace(0, 2*pi, 60);
center = held.Radius + rise;
set(held.Tire, 'XData', held.Radius*cos(angles), 'YData', center + held.Radius*sin(angles));
springPoints = fcn_VD_plotSpringPoints(-rise, NominalHeight=0.5, FigNum=-1) + [0 center];
set(held.Spring, 'XData', springPoints(:,1), 'YData', springPoints(:,2));
set(held.Arm, 'XData', [0 held.Pivot(1)], 'YData', [center held.Pivot(2)]);
set(held.Hub, 'YData', center);
end % Ends fcn_INTERNAL_moveWheel

%% fcn_INTERNAL_arrow
function fcn_INTERNAL_arrow(thisAxes, from, to, arrowColor)
% A thick arrow
along = (to - from)/norm(to - from);
across = [-along(2) along(1)];
headLength = min(0.17, 0.7*norm(to - from));
headBase = to - headLength*along;
plot(thisAxes, [from(1) headBase(1)], [from(2) headBase(2)], '-', 'Color', arrowColor, 'LineWidth', 5);
head = [to; headBase + 0.09*across; headBase - 0.09*across];
patch(thisAxes, head(:,1), head(:,2), arrowColor, 'EdgeColor', 'none');
end % Ends fcn_INTERNAL_arrow

%% fcn_INTERNAL_dimension
function fcn_INTERNAL_dimension(thisAxes, across, up, name)
% A length with its name, and a short mark at both ends
plot(thisAxes, across, up, '-', 'Color', 'k', 'LineWidth', 2);
marks = 0.05*[diff(up) diff(across)]/norm([diff(up) diff(across)]);
for ith_end = 1:2
	plot(thisAxes, across(ith_end) + [-1 1]*marks(1), up(ith_end) + [-1 1]*marks(2), '-', 'Color', 'k', 'LineWidth', 2);
end
text(thisAxes, mean(across), mean(up), name, 'FontWeight', 'bold', 'FontSize', 13, 'HorizontalAlignment', 'center', 'BackgroundColor', 'w', 'Margin', 1);
end % Ends fcn_INTERNAL_dimension

%% fcn_INTERNAL_words
function fcn_INTERNAL_words(demoAxes, height, textLines)
% Centered words across the panel, for what the colors stand for
wordAxes = fcn_INTERNAL_blankTile(demoAxes, [0.02 height 0.96 0.05]);
text(wordAxes, 0.5, 0.5, textLines, 'FontWeight', 'bold', 'FontSize', 10.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end % Ends fcn_INTERNAL_words

%% fcn_INTERNAL_colors
function c = fcn_INTERNAL_colors
% Green: a design that keeps an axle's springs still (100%), with 50% in orange and
% 0% in red. Blue: always the anti-pitch line of a car with one driven axle. The
% others name kinds of brakes, drives or axles, as listed beside the car
c = struct('Green', [0.13 0.60 0.25], 'Orange', [0.95 0.55 0.05], 'Red', [0.80 0.10 0.10], 'Blue', [0.10 0.35 0.75], ...
	'Violet', [0.45 0.20 0.65], 'Teal', [0.10 0.55 0.60], 'Brown', [0.55 0.32 0.12], 'Dark', [0.2 0.2 0.2]);
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_blankTile
function thisAxes = fcn_INTERNAL_blankTile(demoAxes, place)
% Axes that only hold words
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
