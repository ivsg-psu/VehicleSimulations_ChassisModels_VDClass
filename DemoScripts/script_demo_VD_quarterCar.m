%% script_demo_VD_quarterCar
% Demo: a quarter of a car on its spring, moved up and down by the road.
% Panel 1: the ways to draw the damper (the "shock") with the spring, two
% styles in three positions, all moving. Panel 2: the parts, at rest.
% Panel 3: the quarter-car drives along a smooth but random road, seen from
% the side; the tire is rigid and follows the road, the spring shortens and
% lengthens, and the plot below draws the heights and the spring's change of
% length. Panel 4: a rougher road, and the moments where the road would have
% to pull to keep the tire down: there a real tire lifts off. Panel 5: an
% extreme road, and a model that lets the tire fly and limits the
% suspension's travel. Panels 6 to 8 look at the tire, over sharp edges and
% in slow motion: 6, a tire that can be compressed; 7, a round tire, which
% meets an edge before its center does; 8, a wheel on a pivot arm, which
% moves on an arc. Panel 9: a pothole at 20 m/s, with four ways to let the tire
% meet the road, among them one contact point on a smoothed road.
%
% It is the first of the suspension animations (D318, D320, D321, D323,
% W180 to W183): the spring's points come from fcn_VD_plotSpringPoints, the
% damper's from fcn_VD_plotDamperPoints, the motion from
% fcn_VD_suspensionQuarterCarRigidTire and, in panel 5,
% fcn_VD_suspensionQuarterCarAirborne, in panels 6 to 9
% fcn_VD_suspensionQuarterCarFlexibleTire, the smoothed road from
% fcn_VD_roadSurfaceTireEnvelope, the random roads from
% fcn_VD_roadSurfaceRandomHeight. Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_quarterCar.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_quarterCar
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_quarterCar
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, heights in cm or mm, forces in kN and
% masses in kg.
%
% This script was written on 2026_12_27 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_wheelOnSpring
%   % * First write (W180, D318, Q410)
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_quarterCar
%   % * Renamed from script_demo_VD_wheelOnSpring: the mass is now a box, a
%   %   quarter of the car's body, held above a rigid tire (D320)
%   % * The damper is drawn; new panel 1 compares its looks (W181, D321)
%   % * New panel 4: a rougher road, and where the tire lifts off (W182)
%   % * Panels 3 and 4 are shorter; new panel 5: an extreme road, with the
%   %   tire in the air and the travel limited (W183, D323)
%   % * New panels 6 to 8: a tire that compresses, a round tire, and a
%   %   pivot arm (W186, D326)
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_quarterCar
%   % * The runs of panels 6 to 8 are kept in Data/demoData_quarterCar.mat, so
%   %   the demo opens at once (L041): the shared suspension functions they now
%   %   use are slower. The panels look the same (W190)
%   % * These runs keep their 0.25 ms step, now that the model's own default is
%   %   1 ms (Q422)
%   % * New panel 9: a pothole at 20 m/s, and one contact point on a road that
%   %   the tire's circle has smoothed, beside the other models (Q421)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_quarterCar
%   % * The wheel's default mass is 39 kg, not 20 (Sean, Q430)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_quarterCar
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   %   number, a unit on every number, and the axes' units in square brackets

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
bodyMass = 306;                      % kg: a quarter of the 2013 Prius' sprung mass, about 1225 kg (an estimate, D320)
tireMass = 39;                       % kg: tire, wheel and hub (Q430); panels 3 to 5: only for the road's push and in the air
naturalFrequency = 1.5;             % Hz, of the body on its spring
dampingRatio = 0.45;                 % 1 is critical damping
speed = 10;                          % m/s: with these waves, the road shakes the tire at 0.5 to 2.5 Hz
roadRMSHeight = 0.03;                % m, the road's roughness
roadWaveLengths = [4 20];            % m, its shortest and longest waves
roadSeed = 1;                        % which random road; on this one the tire has no reason to leave the road
roughWaveLengths = [2 10];           % m, panel 4: the same bumps, half as long; here the tire lifts off
jumpSpeed = 15;                      % m/s, panel 5
jumpRMSHeight = 0.12;                % m, panel 5: bumps four times as high
jumpWaveLengths = [8 20];            % m, panel 5
travelLimits = [-0.11 0.11];         % m, panel 5: the spring's shortest and longest elongation (an estimate for the Prius, D323)
tireStiffness = 200000;              % N/m, panels 6 to 8 (D326)
tireDampingRatio = 0.04;             % panels 6 to 8 (D326)
edgeSpeed = 5;                       % m/s, panels 6 and 8
edgeRoad = [0 0; 1.5 0; 1.51 -0.05; 2.0 -0.05; 2.01 0; ...   % m, [station height] of the road's corners: a square pothole,
	4 0; 4.01 0.05; 4.3 0.05; 4.31 0; ...                    % a square bump,
	6.5 0; 7 0.08; 7.5 0; 9 0];                              % and a triangle
rollSpeeds = [3 15];                 % m/s, panel 7: slow and fast; the slow one is animated
rollRoad = [0 0; 1.2 0; 1.21 0.05; 1.6 0.05; 1.61 0; 3 0; 3.5 0.08; 4 0; 5 0];   % m, panel 7: a square bump and a triangle
armLength = 0.4;                     % m, panel 8: from the wheel's center forward to the pivot (an estimate)
holeSpeed = 20;                      % m/s, panel 9
holeRoad = [0 0; 4 0; 4.01 -0.05; 4.5 -0.05; 4.51 0; 9 0];   % m, panel 9: a square pothole, 0.5 m long and 5 cm deep
holeView = [3 6.4];                  % m, panel 9: from where to where the animation shows the drive
holeSlowMotion = 40;                 % panel 9 plays this many times slower than real
slowMotion = 5;                      % panels 6 to 8 play this many times slower than real
damperStyle = "patch";               % how panels 2 to 8 draw the damper: "patch" or "line"
damperPosition = "inside";           % and where: "inside", "right" or "split"
tireRadius = 0.3;                    % m, drawing only
springHeightAtRest = 0.45;           % m, drawing only: from the tire's center to the body, long enough to show above the tire
deltaT = 0.01;                       % s
endTime = 5;                         % s, panels 3 and 4
jumpEndTime = 4.5;                   % s, panel 5
samplesPerFrame = 12;                % one frame every 12 samples: 0.12 s of the run, a little longer than a frame takes to draw
roughSamplesPerFrame = 6;           % panels 4 and 5 play at half speed, since the tire is off the road only briefly
looksElongation = 0.1;               % m, panel 1: how far the body goes up and down
secondsPerStill = 5;                 % how long the still panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_suspensionQuarterCarRigidTire','file') || ~exist('fcn_VD_demoPanels','file')
	error('Run script_demo_VD first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', num2str(demoMenuChoice));
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: A quarter-car on its spring, moved by the road', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The road's height at the tire's center, over time: the tire is at
% station speed*t
roadMotion = @(t) fcn_INTERNAL_roadMotion(t, speed, roadRMSHeight, roadWaveLengths, roadSeed);
times = (0:deltaT:endTime)';
[bodyStates, results] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, Mass=bodyMass, ...
	NaturalFrequency=naturalFrequency, DampingRatio=dampingRatio, TireMass=tireMass, FigNum=-1);

% The same drive on the rougher road
roughRoadMotion = @(t) fcn_INTERNAL_roadMotion(t, speed, roadRMSHeight, roughWaveLengths, roadSeed);
[roughBodyStates, roughResults] = fcn_VD_suspensionQuarterCarRigidTire(roughRoadMotion, times, Mass=bodyMass, ...
	NaturalFrequency=naturalFrequency, DampingRatio=dampingRatio, TireMass=tireMass, FigNum=-1);

% Its lift-off moments: every unbroken stretch where the road would have to
% pull, and the first frame that shows the hardest pull of each
roughFrameIndices = 1:roughSamplesPerFrame:numel(times);
liftOffStarts = find(diff([0; roughResults.IsLiftOff]) == 1);
liftOffEnds = find(diff([roughResults.IsLiftOff; 0]) == -1);
liftOffFrames = zeros(1, numel(liftOffStarts));
for ith_liftOff = 1:numel(liftOffStarts)
	[~, hardestPull] = min(roughResults.RoadForces(liftOffStarts(ith_liftOff):liftOffEnds(ith_liftOff)));
	liftOffFrames(ith_liftOff) = min(ceil((liftOffStarts(ith_liftOff) + hardestPull - 2)/roughSamplesPerFrame) + 1, numel(roughFrameIndices));
end
if isempty(liftOffStarts)
	liftOffText = 'On this road it never happens.';
else
	liftOffText = sprintf('It happens %d times in %g s (the blue marks), each time for %.2f s or less.', ...
		numel(liftOffStarts), endTime, deltaT*(max(liftOffEnds - liftOffStarts) + 1));
end

% The extreme road, with the model that lets the tire fly and stops the
% spring at its travel limits
jumpRoadMotion = @(t) fcn_INTERNAL_roadMotion(t, jumpSpeed, jumpRMSHeight, jumpWaveLengths, roadSeed);
jumpTimes = (0:deltaT:jumpEndTime)';
[jumpBodyStates, jumpResults] = fcn_VD_suspensionQuarterCarAirborne(jumpRoadMotion, jumpTimes, Mass=bodyMass, ...
	NaturalFrequency=naturalFrequency, DampingRatio=dampingRatio, TireMass=tireMass, TravelLimits=travelLimits, FigNum=-1);

% Its flights, and the frame nearest the highest point of each
jumpFrameIndices = 1:roughSamplesPerFrame:numel(jumpTimes);
flightStarts = find(diff([0; jumpResults.IsAirborne]) == 1);
flightEnds = find(diff([jumpResults.IsAirborne; 0]) == -1);
flightFrames = zeros(1, numel(flightStarts));
for ith_flight = 1:numel(flightStarts)
	[~, highestPoint] = max(jumpResults.Clearances(flightStarts(ith_flight):flightEnds(ith_flight)));
	[~, flightFrames(ith_flight)] = min(abs(jumpFrameIndices - (flightStarts(ith_flight) + highestPoint - 1)));
end
if isempty(flightStarts)
	flightText = 'On this road it stays down.';
else
	flightText = sprintf('It flies %d times (the blue marks), for up to %.1f s and up to %.0f cm above the road.', numel(flightStarts), ...
		deltaT*(max(flightEnds - flightStarts) + 1), 100*max(jumpResults.Clearances));
end

% Panels 6 to 8: a tire that can be compressed, over sharp edges. One frame
% shows 0.12 s of slow motion
edgeStep = samplesPerFrame*deltaT/slowMotion/24;            % s, 24 samples per frame
% These runs take a few seconds, so they are done once and kept in
% Data/demoData_quarterCar.mat (fcn_VD_demoStoredResults). They are done again
% when a setting changes, or after typing demoRecompute = true before running
% this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_quarterCar.mat');
resultSettings = struct('edgeRoad', edgeRoad, 'edgeSpeed', edgeSpeed, 'rollRoad', rollRoad, 'rollSpeeds', rollSpeeds, ...
	'holeRoad', holeRoad, 'holeSpeed', holeSpeed, 'holeStep', 1E-4, 'rigidStep', deltaT, 'armLength', armLength, 'edgeStep', edgeStep, 'carOptions', struct('Mass', bodyMass, 'NaturalFrequency', naturalFrequency, ...
	'DampingRatio', dampingRatio, 'TireMass', tireMass, 'TireStiffness', tireStiffness, 'TireDampingRatio', tireDampingRatio, ...
	'TireRadius', tireRadius, 'TravelLimits', travelLimits, 'InternalStep', 2.5E-4));   % s, short, for one contact point on square edges
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 5 s");
edgeRun = storedResults.EdgeRun;          % one contact point
armRun = storedResults.ArmRun;            % the same, on a pivot arm
rollRuns = storedResults.RollRuns;        % a round tire, slow and fast
pointRuns = storedResults.PointRuns;      % the same with one contact point
holeRuns = storedResults.HoleRuns;        % panel 9: a structure with the fields Point, Smoothed, Round and Rigid

% Panel 9: which samples it shows, the hardest push in each model, and how far
% the bodies are from the round tire's
holeStations = holeSpeed*holeRuns.Round.Times;
holeSamplesPerFrame = round(samplesPerFrame*deltaT/holeSlowMotion/(holeRuns.Round.Times(2) - holeRuns.Round.Times(1)));
holeFrames = find(holeStations >= holeView(1), 1):holeSamplesPerFrame:find(holeStations <= holeView(2), 1, 'last');
hardestPush = @(run) max(run.Results.TireForces(:,2))/1000;                              % kN
holePushes = [hardestPush(holeRuns.Round), hardestPush(holeRuns.Smoothed), hardestPush(holeRuns.Point)];
holeBodyGap = @(run) 1000*max(abs(run.States(:,1) - interp1(holeRuns.Round.Times, holeRuns.Round.States(:,1), run.Times)));   % mm
holeBodyGaps = [holeBodyGap(holeRuns.Smoothed), holeBodyGap(holeRuns.Point), holeBodyGap(holeRuns.Rigid)];
[~, hardestSmoothedPush] = max(holeRuns.Smoothed.Results.TireForces(holeFrames,2));
[~, deepestInHole] = min(holeRuns.Smoothed.States(holeFrames,3));

% How far apart the runs that are compared get, in mm
largestGap = @(firstRun, secondRun, column) 1000*max(abs(firstRun.States(:,column) - secondRun.States(:,column)));
rollBodyGaps = [largestGap(rollRuns(1), pointRuns(1), 1), largestGap(rollRuns(2), pointRuns(2), 1)];
rollWheelGaps = [largestGap(rollRuns(1), pointRuns(1), 3), largestGap(rollRuns(2), pointRuns(2), 3)];
armGap = max(largestGap(armRun, edgeRun, 1), largestGap(armRun, edgeRun, 3));

% The moments worth jumping to: the tire squeezed the most and in the air,
% pushed back and forward the hardest, and the arm at its lowest
nearestFrame = @(run, sample) min(max(1, round((sample - 1)/24) + 1), numel(run.FrameIndices));
[~, hardestSqueeze] = max(edgeRun.Results.TireCompressions(edgeRun.FrameIndices));
firstInAir = find(edgeRun.Results.IsAirborne(edgeRun.FrameIndices), 1);
[~, hardestBack] = min(rollRuns(1).Results.TireForces(rollRuns(1).FrameIndices,1));
[~, hardestForward] = max(rollRuns(1).Results.TireForces(rollRuns(1).FrameIndices,1));
[~, largestShift] = max(armRun.Results.WheelShifts);

% The frames, and the two worth jumping to: the spring at its shortest and
% at its longest
frameIndices = 1:samplesPerFrame:numel(times);
frameElongations = results.SpringElongations(frameIndices);
[shortestElongation, shortestFrame] = min(frameElongations);
[longestElongation, longestFrame] = max(frameElongations);

% What the drawing functions need, in one structure per road
carLooks = struct('TireRadius', tireRadius, 'SpringHeightAtRest', springHeightAtRest, 'BodyMass', bodyMass, ...
	'DamperStyle', damperStyle, 'DamperPosition', damperPosition);
% The road drawn under the tire is longer than the run at both ends
roadStations = (-2:0.02:speed*endTime + 2)';
makeRoadProfile = @(waveLengths) fcn_VD_roadSurfaceRandomHeight(roadStations, RMSHeight=roadRMSHeight, ...
	WaveLengths=waveLengths, Seed=roadSeed, FigNum=-1);
sceneData = struct('CarLooks', carLooks, 'Times', times, 'Speed', speed, 'BodyHeights', bodyStates(:,1), 'Results', results, ...
	'FrameIndices', frameIndices, 'RoadStations', roadStations, 'RoadProfile', makeRoadProfile(roadWaveLengths));
roughSceneData = struct('CarLooks', carLooks, 'Times', times, 'Speed', speed, 'BodyHeights', roughBodyStates(:,1), 'Results', roughResults, ...
	'FrameIndices', roughFrameIndices, 'RoadStations', roadStations, 'RoadProfile', makeRoadProfile(roughWaveLengths));
jumpRoadStations = (-4:0.02:jumpSpeed*jumpEndTime + 4)';
jumpSceneData = struct('CarLooks', carLooks, 'Times', jumpTimes, 'Speed', jumpSpeed, 'Results', jumpResults, ...
	'FrameIndices', jumpFrameIndices, 'RoadStations', jumpRoadStations, 'RoadProfile', fcn_VD_roadSurfaceRandomHeight(jumpRoadStations, ...
	RMSHeight=jumpRMSHeight, WaveLengths=jumpWaveLengths, Seed=roadSeed, FigNum=-1));

% Panel 1's motion: up and down twice in 4.5 s
looksSecondsPerFrame = 0.15;
looksElongations = looksElongation*sin(2*pi/2.25*(0:looksSecondsPerFrame:4.5));

%% The panels: one per step of the story
drawStage = @(stage, stageData) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, stageData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1: ways to draw the damper (the "shock", green) with the spring (blue): two styles, in three positions. ' ...
	'Its lower part stands on the tire, its upper part hangs from the body, and one slides in the other.']}, ...
	numel(looksElongations), looksSecondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawLooks(demoAxes, carLooks, looksElongations(stepIndex)), []); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: at rest, a quarter of the car''s body (%g kg) on a spring and a damper, above a rigid tire. ' ...
	'The spring is %.1f kN/m, for a natural frequency of %g Hz; the damping ratio is %g.'], ...
	bodyMass, results.SpringRate/1000, naturalFrequency, dampingRatio)}, 1, secondsPerStill, drawStage("rest", sceneData), []); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: driving at %g m/s: the tire follows the road, and the body follows through the spring. The spring gets up to ' ...
	'%.1f cm shorter and %.1f cm longer than at rest (the blue marks on the progress bar).'], ...
	speed, -100*shortestElongation, 100*longestElongation)}, ...
	numel(frameIndices), samplesPerFrame*deltaT, drawStage("smooth", sceneData), sort([shortestFrame longestFrame])); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: bumps as high, but half as long, at half speed. A road can push but not pull: where its push falls ' ...
	'below 0 kN, a real tire lifts off. %s This model still holds the tire down; the next one lets it fly.'], liftOffText)}, ...
	numel(roughFrameIndices), samplesPerFrame*deltaT, drawStage("rough", roughSceneData), unique(liftOffFrames)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: an extreme road, at %g m/s and shown at half speed. Now the tire can fly, and stops limit the spring to ' ...
	'%.0f cm shorter and %.0f cm longer than at rest. %s'], jumpSpeed, -100*travelLimits(1), 100*travelLimits(2), flightText)}, ...
	numel(jumpFrameIndices), samplesPerFrame*deltaT, @(demoAxes, stepIndex) fcn_INTERNAL_drawJump(demoAxes, jumpSceneData, stepIndex), unique(flightFrames)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: now the tire is a spring too: %g kN/m, with little damping. Sharp edges at %g m/s, %g times slower than real. ' ...
	'It is squeezed %.1f cm at rest and up to %.1f cm here. The road still acts at one point, below the wheel''s center.'], tireStiffness/1000, edgeSpeed, slowMotion, ...
	100*edgeRun.Results.RestCompression, 100*max(edgeRun.Results.TireCompressions))}, ...
	numel(edgeRun.FrameIndices), samplesPerFrame*deltaT, @(demoAxes, stepIndex) fcn_INTERNAL_drawEdges(demoAxes, carLooks, edgeRun, stepIndex), ...
	unique([firstInAir hardestSqueeze])); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7: a round tire meets an edge before its center does: the road pushes it back, then forward. Below, the body with ' ...
	'and without this: at most %.0f mm apart at %g m/s, %.0f mm at %g m/s (the wheel: %.0f mm and %.0f mm). Panel 8 leaves it out.'], ...
	rollBodyGaps(1), rollSpeeds(1), rollBodyGaps(2), rollSpeeds(2), rollWheelGaps(1), rollWheelGaps(2))}, ...
	numel(rollRuns(1).FrameIndices), samplesPerFrame*deltaT, @(demoAxes, stepIndex) fcn_INTERNAL_drawRolling(demoAxes, carLooks, rollRuns, pointRuns, stepIndex), ...
	unique([hardestBack hardestForward])); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 8: the wheel on an arm that turns about a pivot on the body, %g m in front of it, so it moves on an arc: up to ' ...
	'%.1f mm forward. Below, compared with panel 6''s wheel, which moves straight up and down: at most %.1f mm apart, wheel or body.'], armLength, ...
	1000*max(armRun.Results.WheelShifts), ceil(10*armGap)/10)}, ...
	numel(armRun.FrameIndices), samplesPerFrame*deltaT, @(demoAxes, stepIndex) fcn_INTERNAL_drawArm(demoAxes, carLooks, armRun, edgeRun, armLength, stepIndex), ...
	nearestFrame(armRun, largestShift)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 9: a pothole at %g m/s, %g times slower than real. One contact point hits its far edge with %.1f kN, a round tire with ' ...
	'%.1f kN; one point on a road smoothed by the tire''s circle (purple), %.1f kN. These bodies stay within %.0f mm.'], ...
	holeSpeed, holeSlowMotion, holePushes(3), holePushes(1), holePushes(2), ceil(max(holeBodyGaps(1:2))))}, ...
	numel(holeFrames), samplesPerFrame*deltaT, @(demoAxes, stepIndex) fcn_INTERNAL_drawPothole(demoAxes, carLooks, holeRuns, holeFrames, holeView, stepIndex), ...
	unique([deepestInHole hardestSmoothedPush]))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_quarterCar', StartPanel=startPanel);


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

%% fcn_INTERNAL_roadMotion
function [roadHeight, roadHeightRate] = fcn_INTERNAL_roadMotion(t, speed, rmsHeight, waveLengths, seed)
% The road's height under a tire driving at a constant speed, and that
% height's rate of change: the slope times the speed
[roadHeight, roadSlope] = fcn_VD_roadSurfaceRandomHeight(speed*t, RMSHeight=rmsHeight, WaveLengths=waveLengths, Seed=seed, FigNum=-1);
roadHeightRate = speed*roadSlope;
end % Ends fcn_INTERNAL_roadMotion

%% fcn_INTERNAL_computeResults
function storedResults = fcn_INTERNAL_computeResults(settings)
% The runs of panels 6 to 9, from the settings alone
driveOver = @(road, driveSpeed, varargin) fcn_INTERNAL_driveOver(road, driveSpeed, settings.edgeStep, ...
	[namedargs2cell(settings.carOptions), {'FigNum', -1}, varargin]);
storedResults.EdgeRun = driveOver(settings.edgeRoad, settings.edgeSpeed);
storedResults.ArmRun = driveOver(settings.edgeRoad, settings.edgeSpeed, 'ArmLength', settings.armLength);
storedResults.RollRuns = [driveOver(settings.rollRoad, settings.rollSpeeds(1), 'TireShape', "circle"), ...
	driveOver(settings.rollRoad, settings.rollSpeeds(2), 'TireShape', "circle")];
storedResults.PointRuns = [driveOver(settings.rollRoad, settings.rollSpeeds(1)), driveOver(settings.rollRoad, settings.rollSpeeds(2))];

% Panel 9: the pothole with one contact point on the road as it is and on the
% smoothed road, and with a round tire. The tire is on a 1 cm long edge for only
% 0.5 ms, so the samples are close together (holeStep, 0.1 ms) until the hole is
% well behind; then every 2 ms is enough
holeEndTime = (settings.holeRoad(end-1,1) + 2)/settings.holeSpeed;
holeTimes = [0:settings.holeStep:holeEndTime, holeEndTime+0.002:0.002:1.2]';
driveHole = @(tireShape) fcn_INTERNAL_driveOver(settings.holeRoad, settings.holeSpeed, holeTimes, ...
	[namedargs2cell(settings.carOptions), {'FigNum', -1, 'TireShape', tireShape}]);
holeRuns.Point = driveHole("point");
holeRuns.Smoothed = driveHole("envelope");
holeRuns.Round = driveHole("circle");
% The road as a grid with two equal lines across, for the smoothed road that
% is drawn, and for the rigid tire's road motion
roadPath = holeRuns.Point.RoadPath;
roadGrid = struct('Type', 'stGrid', 'Stations', roadPath(:,1)', 'Transverse', [-1 1], 'Heights', repmat(roadPath(:,2)', 2, 1));
smoothedGrid = fcn_VD_roadSurfaceTireEnvelope(roadGrid, settings.carOptions.TireRadius, FigNum=-1);
holeRuns.Smoothed.SmoothedPath = [smoothedGrid.Stations' smoothedGrid.Heights(1,:)'];
% The rigid tire of panels 2 to 4: results only every rigidStep, since the
% model takes short steps between them by itself
roadMotion = @(t) fcn_VD_suspensionRoadMotion(roadGrid, [settings.holeSpeed*t, zeros(size(t))], [settings.holeSpeed 0], FigNum=-1);
holeRuns.Rigid.Times = (0:settings.rigidStep:holeRuns.Round.Times(end))';
holeRuns.Rigid.States = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, holeRuns.Rigid.Times, Mass=settings.carOptions.Mass, ...
	NaturalFrequency=settings.carOptions.NaturalFrequency, DampingRatio=settings.carOptions.DampingRatio, ...
	TireMass=settings.carOptions.TireMass, FigNum=-1);
storedResults.HoleRuns = holeRuns;
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_driveOver
function run = fcn_INTERNAL_driveOver(roadPath, speed, timeStep, modelOptions)
% Drives the quarter-car with a flexible tire once over a road, end to end,
% and keeps what the drawings need. A fast drive gets some time after the
% last corner, for the body to answer. timeStep may also be the list of times
run.Speed = speed;
run.RoadPath = [roadPath; roadPath(end,1) + 100, roadPath(end,2)];
run.Times = timeStep;
if isscalar(timeStep)
	run.Times = (0:timeStep:max(roadPath(end,1)/speed, 1.2))';
end
[run.States, run.Results] = fcn_VD_suspensionQuarterCarFlexibleTire(run.RoadPath, speed, run.Times, modelOptions{:});
run.FrameIndices = 1:24:numel(run.Times);
end % Ends fcn_INTERNAL_driveOver

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction, markSteps)
% One panel, with the fields fcn_VD_demoPanels reads; markSteps are the
% steps worth jumping to, shown as blue ticks on the progress bar
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
panel.Marks = markSteps;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws one panel, from scratch. Stage "rest": on a flat road, with the
% parts named. "smooth" and "rough": one frame of the drive, with the heights
% or with the road's push below it
stepLines = {};
colors = fcn_INTERNAL_colors;
[sideAxes, timeAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.42 0], [0.62 0.29]);
results = sceneData.Results;

if stage == "rest"
	roadHeight = 0; elongation = 0;
	roadAcross = [-2; 2]; roadUp = [0; 0];
	now = 1;
else
	now = sceneData.FrameIndices(stepIndex);
	roadHeight = results.RoadHeights(now);
	elongation = results.SpringElongations(now);
	% The view moves with the tire, which stays at 0
	roadAcross = sceneData.RoadStations - sceneData.Speed*sceneData.Times(now);
	isSeen = roadAcross >= -1.7 & roadAcross <= 1.7;
	roadAcross = roadAcross(isSeen);
	roadUp = sceneData.RoadProfile(isSeen);
end

% The side view: the road, then the car on it
groundBottom = -0.4;
patch(sideAxes, [roadAcross; roadAcross(end); roadAcross(1)], [roadUp; groundBottom; groundBottom], colors.Road, ...
	'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(sideAxes, roadAcross, roadUp, '-', 'LineWidth', 3, 'Color', colors.Road);
fcn_INTERNAL_drawCar(sideAxes, 0, roadHeight, elongation, sceneData.CarLooks, sprintf('1/4 body: %g kg', sceneData.CarLooks.BodyMass));
if stage == "rest"
	text(sideAxes, 0.55, 0.67, 'spring', 'Color', colors.Spring, 'FontWeight', 'bold');
	text(sideAxes, 0.55, 0.54, 'damper', 'Color', colors.DamperRod, 'FontWeight', 'bold');
	text(sideAxes, 0.36, 0.3, 'tire (rigid)', 'Color', colors.Tire, 'FontWeight', 'bold');
	text(sideAxes, 0.36, -0.1, 'road (acts at the dot)', 'Color', 0.7*colors.Road, 'FontWeight', 'bold');
else
	text(sideAxes, 0.55, 0.62, sprintf('spring: %+.1f cm', 100*elongation), 'Color', colors.Spring, 'FontWeight', 'bold', 'FontSize', 12);
end
set(sideAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-1.5 1.5], 'YLim', [-0.2 1.15]);   % the same in every step, so nothing jumps
xlabel(sideAxes, 'Distance from the tire''s center [m]', 'Interpreter', 'none');
ylabel(sideAxes, 'Height [m]', 'Interpreter', 'none');
xlabel(timeAxes, 'Time [s]', 'Interpreter', 'none');
set(timeAxes, 'XLim', sceneData.Times([1 end])');

if stage == "rough"
	% Did the road have to pull at any moment since the last frame?
	sinceLastFrame = max(1, now - diff(sceneData.FrameIndices([1 2])) + 1):now;
	if any(results.IsLiftOff(sinceLastFrame))
		plot(sideAxes, 0, roadHeight, 'o', 'MarkerSize', 11, 'MarkerFaceColor', colors.LiftOff, 'MarkerEdgeColor', 'k');
		text(sideAxes, 0.45, 0.2, 'TIRE LIFTS OFF', 'Color', colors.LiftOff, 'FontWeight', 'bold', 'FontSize', 12);
	end
	fcn_INTERNAL_drawRoadPush(timeAxes, sceneData, now, colors);
	return
end

% The plot over time, drawn up to this moment
curves = 100*[results.RoadHeights, sceneData.BodyHeights, results.SpringElongations];   % cm
curveColors = [colors.Road; colors.Body; colors.Spring];
if stage == "smooth"
	soFar = 1:now;
	for ith_curve = 1:3
		plot(timeAxes, sceneData.Times(soFar), curves(soFar,ith_curve), '-', 'LineWidth', 2.5, 'Color', curveColors(ith_curve,:));
		plot(timeAxes, sceneData.Times(now), curves(now,ith_curve), 'o', 'MarkerSize', 7, 'MarkerFaceColor', curveColors(ith_curve,:), 'MarkerEdgeColor', 'k');
	end
end

set(timeAxes, 'YLim', max(abs(curves), [], 'all')*[-1.1 1.6]);
ylabel(timeAxes, 'Change from rest [cm]', 'Interpreter', 'none');
labelTexts = {'road and tire height', 'body height', 'spring length'};
labelStarts = [0.02 0.32 0.52];
for ith_curve = 1:3
	text(timeAxes, labelStarts(ith_curve), 0.97, labelTexts{ith_curve}, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
		'Color', curveColors(ith_curve,:)*(1 - 0.3*(ith_curve == 1)), 'FontWeight', 'bold');
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawRoadPush
function fcn_INTERNAL_drawRoadPush(timeAxes, sceneData, now, colors)
% The road's push on the tire up to this moment, in red where the road
% would have to pull
pushes = sceneData.Results.RoadForces/1000;     % kN
pulls = pushes;
pulls(~sceneData.Results.IsLiftOff) = NaN;
soFar = 1:now;
plot(timeAxes, sceneData.Times([1 end]), [0 0], '-', 'LineWidth', 1, 'Color', 'k');
plot(timeAxes, sceneData.Times(soFar), pushes(soFar), '-', 'LineWidth', 2.5, 'Color', colors.Push);
plot(timeAxes, sceneData.Times(soFar), pulls(soFar), '-', 'LineWidth', 5, 'Color', colors.LiftOff);
plot(timeAxes, sceneData.Times(now), pushes(now), 'o', 'MarkerSize', 7, 'MarkerFaceColor', colors.Push, 'MarkerEdgeColor', 'k');
pushRange = max(pushes) - min(pushes);
set(timeAxes, 'YLim', [min(pushes) - 0.1*pushRange, max(pushes) + 0.3*pushRange]);
ylabel(timeAxes, 'Force [kN]', 'Interpreter', 'none');
text(timeAxes, 0.02, 0.97, 'the road''s push on the tire', 'Units', 'normalized', 'VerticalAlignment', 'top', 'Color', colors.Push, 'FontWeight', 'bold');
text(timeAxes, 0.42, 0.97, 'below 0 kN: the tire lifts off', 'Units', 'normalized', 'VerticalAlignment', 'top', 'Color', colors.LiftOff, 'FontWeight', 'bold');
end % Ends fcn_INTERNAL_drawRoadPush

%% fcn_INTERNAL_drawJump
function stepLines = fcn_INTERNAL_drawJump(demoAxes, sceneData, stepIndex)
% One frame of the drive on the extreme road: the side view, zoomed out so
% the highest jump fits, and below it the heights of road and tire
stepLines = {};
colors = fcn_INTERNAL_colors;
[sideAxes, timeAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.35 0], [0.69 0.22]);
results = sceneData.Results;
carLooks = sceneData.CarLooks;
now = sceneData.FrameIndices(stepIndex);
roadHeight = results.RoadHeights(now);
tireHeight = results.TireStates(now,1);
elongation = results.SpringElongations(now);

% The view, the same in every step: from below the road to above the body
lowestView = min(results.RoadHeights) - 0.12;
highestView = max(results.TireStates(:,1) + results.SpringElongations) + carLooks.TireRadius + carLooks.SpringHeightAtRest + 0.3;
halfWidth = 1.2*(highestView - lowestView);

% The side view: the road, the car, and the air between them
roadAcross = sceneData.RoadStations - sceneData.Speed*sceneData.Times(now);
isSeen = roadAcross >= -halfWidth & roadAcross <= halfWidth;
roadAcross = roadAcross(isSeen);
roadUp = sceneData.RoadProfile(isSeen);
patch(sideAxes, [roadAcross; roadAcross(end); roadAcross(1)], [roadUp; lowestView; lowestView], colors.Road, ...
	'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(sideAxes, roadAcross, roadUp, '-', 'LineWidth', 3, 'Color', colors.Road);
fcn_INTERNAL_drawCar(sideAxes, 0, tireHeight, elongation, carLooks, sprintf('%g kg', carLooks.BodyMass));
if results.IsAirborne(now)
	plot(sideAxes, [0 0], [roadHeight tireHeight], '-', 'LineWidth', 3, 'Color', colors.LiftOff);
	plot(sideAxes, 0, roadHeight, 'o', 'MarkerSize', 7, 'MarkerFaceColor', colors.Road, 'MarkerEdgeColor', 'k');
	text(sideAxes, 0.6, tireHeight + 0.25, sprintf('IN THE AIR: %.0f cm', 100*results.Clearances(now)), 'Color', colors.LiftOff, 'FontWeight', 'bold', 'FontSize', 12);
end
springText = sprintf('spring: %+.1f cm', 100*elongation);
if results.StopSides(now) ~= 0
	springText = [springText ', on its stop'];
end
text(sideAxes, 0.6, tireHeight + 0.6, springText, 'Color', colors.Spring, 'FontWeight', 'bold', 'FontSize', 12);
set(sideAxes, 'DataAspectRatio', [1 1 1], 'XLim', halfWidth*[-1 1], 'YLim', [lowestView highestView]);
xlabel(sideAxes, 'Distance from the tire''s center [m]', 'Interpreter', 'none');
ylabel(sideAxes, 'Height [m]', 'Interpreter', 'none');

% The heights up to this moment; the tire's is red while it is in the air
soFar = 1:now;
airborneHeights = 100*results.TireStates(:,1);
airborneHeights(~results.IsAirborne) = NaN;
plot(timeAxes, sceneData.Times(soFar), 100*results.RoadHeights(soFar), '-', 'LineWidth', 5, 'Color', colors.Road);
plot(timeAxes, sceneData.Times(soFar), 100*results.TireStates(soFar,1), '-', 'LineWidth', 2, 'Color', colors.Tire);
plot(timeAxes, sceneData.Times(soFar), airborneHeights(soFar), '-', 'LineWidth', 3, 'Color', colors.LiftOff);
allHeights = 100*[results.RoadHeights; results.TireStates(:,1)];
heightRange = max(allHeights) - min(allHeights);
set(timeAxes, 'XLim', sceneData.Times([1 end])', 'YLim', [min(allHeights) - 0.1*heightRange, max(allHeights) + 0.6*heightRange], 'YTick', -200:50:200);
xlabel(timeAxes, 'Time [s]', 'Interpreter', 'none');
ylabel(timeAxes, 'Height [cm]', 'Interpreter', 'none');
labelTexts = {'road height', 'tire height', 'tire in the air'};
labelColors = [0.7*colors.Road; colors.Tire; colors.LiftOff];
for ith_label = 1:3
	text(timeAxes, 0.02 + 0.2*(ith_label - 1), 0.97, labelTexts{ith_label}, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
		'Color', labelColors(ith_label,:), 'FontWeight', 'bold');
end
end % Ends fcn_INTERNAL_drawJump

%% fcn_INTERNAL_drawEdges
function stepLines = fcn_INTERNAL_drawEdges(demoAxes, carLooks, run, stepIndex)
% Panel 6, one frame: the tire squeezed between road and rim, and below it
% the heights of road, wheel and body
stepLines = {};
[sideAxes, timeAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.42 0], [0.62 0.29]);
now = run.FrameIndices(stepIndex);
colors = fcn_INTERNAL_colors;
fcn_INTERNAL_drawFlexibleTireCar(sideAxes, carLooks, run, now, 0);
if run.Results.IsAirborne(now)
	text(sideAxes, 0.45, 0.2, 'TIRE IN THE AIR', 'Color', colors.LiftOff, 'FontWeight', 'bold', 'FontSize', 12);
else
	text(sideAxes, 0.55, 0.23, {'tire squeezed:', sprintf('%.1f cm', 100*run.Results.TireCompressions(now))}, 'Color', colors.Tire, 'FontWeight', 'bold', 'FontSize', 12);
end
fcn_INTERNAL_drawHeights(timeAxes, run, now, colors);
end % Ends fcn_INTERNAL_drawEdges

%% fcn_INTERNAL_drawRolling
function stepLines = fcn_INTERNAL_drawRolling(demoAxes, carLooks, rollRuns, pointRuns, stepIndex)
% Panel 7, one frame of the slow drive: the round tire with the road's push
% on it, and below it the body's height with and without the tire's
% diameter, at both speeds
stepLines = {};
[sideAxes, slowAxes, fastAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.42 0 0], [0.62 0.29 0.29]);
colors = fcn_INTERNAL_colors;
run = rollRuns(1);
now = run.FrameIndices(stepIndex);
wheelCenter = fcn_INTERNAL_drawFlexibleTireCar(sideAxes, carLooks, run, now, 0);

% The road's push, from where the tire touches: 1 m of arrow is 20 kN
tireForce = run.Results.TireForces(now,:);
if any(tireForce ~= 0)
	contactPoint = wheelCenter + [run.Results.ContactOffsets(now), 0] ...
		- [0, sqrt((carLooks.TireRadius - run.Results.TireCompressions(now))^2 - run.Results.ContactOffsets(now)^2)];
	quiver(sideAxes, contactPoint(1), contactPoint(2), tireForce(1)/20000, tireForce(2)/20000, 'off', 'LineWidth', 3, 'Color', colors.Push, 'MaxHeadSize', 0.6);
	plot(sideAxes, contactPoint(1), contactPoint(2), 'o', 'MarkerSize', 7, 'MarkerFaceColor', colors.Push, 'MarkerEdgeColor', 'k');
end
if tireForce(1) < -50
	pushText = {'road pushes back:', sprintf('%.1f kN', -tireForce(1)/1000)};
elseif tireForce(1) > 50
	pushText = {'road pushes forward:', sprintf('%.1f kN', tireForce(1)/1000)};
elseif tireForce(2) > 0
	pushText = 'road pushes up only';
else
	pushText = 'in the air';
end
text(sideAxes, 0.55, 0.25, pushText, 'Color', colors.Push, 'FontWeight', 'bold', 'FontSize', 10);
text(sideAxes, -1.4, 0.95, sprintf('%g m/s', run.Speed), 'FontWeight', 'bold', 'FontSize', 11);

% The body at each speed: wide and pale with one contact point, thin with
% the round tire
comparisonAxes = [slowAxes fastAxes];
plotBox = get(slowAxes, 'InnerPosition');
highest = 100*max(abs([rollRuns(1).States(:,1); pointRuns(1).States(:,1)]));
for ith_speed = 1:2
	thisAxes = comparisonAxes(ith_speed);
	set(thisAxes, 'InnerPosition', [plotBox(1) + (ith_speed - 1)*0.53*plotBox(3), plotBox(2), 0.47*plotBox(3), plotBox(4)]);
	plot(thisAxes, pointRuns(ith_speed).Times, 100*pointRuns(ith_speed).States(:,1), '-', 'LineWidth', 4, 'Color', 1 - 0.4*(1 - colors.Body));
	plot(thisAxes, rollRuns(ith_speed).Times, 100*rollRuns(ith_speed).States(:,1), '-', 'LineWidth', 1.5, 'Color', 0.7*colors.Body);
	set(thisAxes, 'XLim', rollRuns(ith_speed).Times([1 end])', 'YLim', highest*[-0.9 1.9]);
	xlabel(thisAxes, 'Time [s]', 'Interpreter', 'none');
	text(thisAxes, 0.03, 0.96, {sprintf('body at %g m/s:', rollRuns(ith_speed).Speed)}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
	text(thisAxes, 0.50, 0.96, 'one point', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', 1 - 0.6*(1 - colors.Body));
	text(thisAxes, 0.76, 0.96, 'round', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', 0.7*colors.Body);
end
plot(slowAxes, run.Times(now), 100*run.States(now,1), 'o', 'MarkerSize', 7, 'MarkerFaceColor', 0.7*colors.Body, 'MarkerEdgeColor', 'k');
ylabel(slowAxes, 'Height [cm]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_drawRolling

%% fcn_INTERNAL_drawArm
function stepLines = fcn_INTERNAL_drawArm(demoAxes, carLooks, armRun, straightRun, armLength, stepIndex)
% Panel 8, one frame: the wheel on its arm, and below it the heights with
% the arm (thin) over those without it (wide and pale)
stepLines = {};
[sideAxes, timeAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.42 0], [0.62 0.29]);
colors = fcn_INTERNAL_colors;
now = armRun.FrameIndices(stepIndex);

% The arc the wheel's center can move on, seen from the body
arcAngles = asin(linspace(-0.11, 0.11, 21)/armLength);
pivotHeight = carLooks.TireRadius - armRun.Results.RestCompression + armRun.States(now,1);
fcn_INTERNAL_drawFlexibleTireCar(sideAxes, carLooks, armRun, now, armLength);
plot(sideAxes, armLength*(1 - cos(arcAngles)), pivotHeight + armLength*sin(arcAngles), '-', 'LineWidth', 1.5, 'Color', colors.Push);
text(sideAxes, armLength + 0.08, pivotHeight, 'pivot, on the body', 'Color', 0.8*colors.Body, 'FontWeight', 'bold', 'FontSize', 10);
text(sideAxes, -1.4, 0.45, {'wheel moved', sprintf('forward: %.1f mm', 1000*armRun.Results.WheelShifts(now))}, 'Color', colors.Push, 'FontWeight', 'bold', 'FontSize', 10);

pale = @(color) 1 - 0.35*(1 - color);
soFar = 1:now;
plot(timeAxes, straightRun.Times(soFar), 100*straightRun.States(soFar,3), '-', 'LineWidth', 7, 'Color', pale(colors.Tire));
plot(timeAxes, straightRun.Times(soFar), 100*straightRun.States(soFar,1), '-', 'LineWidth', 7, 'Color', pale(colors.Body));
plot(timeAxes, armRun.Times(soFar), 100*armRun.States(soFar,3), '-', 'LineWidth', 1.5, 'Color', colors.Tire);
plot(timeAxes, armRun.Times(soFar), 100*armRun.States(soFar,1), '-', 'LineWidth', 1.5, 'Color', colors.Body);
allHeights = 100*armRun.States(:,[1 3]);
heightLimits = max(abs(allHeights), [], 'all')*[-1.1 2.5];
timeLimits = armRun.Times([1 end])';
set(timeAxes, 'XLim', timeLimits, 'YLim', heightLimits);
xlabel(timeAxes, 'Time [s]', 'Interpreter', 'none');
ylabel(timeAxes, 'Height [cm]', 'Interpreter', 'none');

% The legend: a sample of each line and its name, in two rows (wheel and
% body) and two columns (without and with the arm)
rowNames = {'wheel', 'body'};
rowColors = [colors.Tire; colors.Body];
columnNames = {'moving straight up and down (panel 6)', 'on the pivot arm'};
columnStarts = [0.02 0.62];             % fractions of the plot's width
rowPlaces = [0.91 0.77];                % fractions of its height
for ith_row = 1:2
	rowHeight = heightLimits(1) + rowPlaces(ith_row)*diff(heightLimits);
	for ith_column = 1:2
		sampleTimes = timeLimits(1) + (columnStarts(ith_column) + [0 0.05])*diff(timeLimits);
		if ith_column == 1
			plot(timeAxes, sampleTimes, rowHeight*[1 1], '-', 'LineWidth', 7, 'Color', pale(rowColors(ith_row,:)));
		else
			plot(timeAxes, sampleTimes, rowHeight*[1 1], '-', 'LineWidth', 1.5, 'Color', rowColors(ith_row,:));
		end
		text(timeAxes, sampleTimes(2) + 0.01*diff(timeLimits), rowHeight, [rowNames{ith_row} ', ' columnNames{ith_column}], ...
			'Color', rowColors(ith_row,:), 'FontWeight', 'bold', 'FontSize', 9);
	end
end
end % Ends fcn_INTERNAL_drawArm

%% fcn_INTERNAL_drawPothole
function stepLines = fcn_INTERNAL_drawPothole(demoAxes, carLooks, holeRuns, holeFrames, holeView, stepIndex)
% Panel 9, one frame: the car with one contact point on the smoothed road,
% which is drawn over the real one. Below left: the tire's push in three
% models, up to this moment; below right: the body in four models, all of it
stepLines = {};
[sideAxes, pushAxes, bodyAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.49 0 0], [0.55 0.37 0.37]);
colors = fcn_INTERNAL_colors;
run = holeRuns.Smoothed;
now = holeFrames(stepIndex);
bodyStation = run.Speed*run.Times(now);

% The side view, with the smoothed road and the point where it acts
fcn_INTERNAL_drawFlexibleTireCar(sideAxes, carLooks, run, now, 0);
smoothedPath = run.SmoothedPath;
isSeen = smoothedPath(:,1) > bodyStation - 1.5 & smoothedPath(:,1) < bodyStation + 1.5;
plot(sideAxes, smoothedPath(isSeen,1) - bodyStation, smoothedPath(isSeen,2), '-', 'LineWidth', 2.5, 'Color', colors.Push);
plot(sideAxes, 0, interp1(smoothedPath(:,1), smoothedPath(:,2), bodyStation), 'o', 'MarkerSize', 8, 'MarkerFaceColor', colors.Push, 'MarkerEdgeColor', 'k');
text(sideAxes, 0.55, 0.25, {'smoothed road,', 'acts at the dot'}, 'Color', colors.Push, 'FontWeight', 'bold', 'FontSize', 10);
text(sideAxes, -1.4, 0.95, sprintf('%g m/s', run.Speed), 'FontWeight', 'bold', 'FontSize', 11);
set(sideAxes, 'YLim', [-0.12 1.08]);                           % a little less than in the other panels, so the car is as large

% The two plots share the panel's width
plotBox = get(pushAxes, 'InnerPosition');
set(pushAxes, 'InnerPosition', [plotBox(1), plotBox(2), 0.46*plotBox(3), plotBox(4)]);
set(bodyAxes, 'InnerPosition', [plotBox(1) + 0.56*plotBox(3), plotBox(2), 0.44*plotBox(3), plotBox(4)]);

% The push: the round tire wide and pale, the smoothed road thin on top of it
pale = @(color) 1 - 0.4*(1 - color);
soFar = 1:now;
stations = run.Speed*run.Times;
pushUp = @(thisRun) thisRun.Results.TireForces(:,2)/1000;      % kN
pushes = [pushUp(holeRuns.Point), pushUp(holeRuns.Round), pushUp(holeRuns.Smoothed)];
pushColors = [colors.AsItIs; pale(colors.Push); colors.Push];
pushWidths = [2 6 2];
for ith_model = 1:3
	plot(pushAxes, stations(soFar), pushes(soFar,ith_model), '-', 'LineWidth', pushWidths(ith_model), 'Color', pushColors(ith_model,:));
end
plot(pushAxes, stations(now), pushes(now,3), 'o', 'MarkerSize', 7, 'MarkerFaceColor', colors.Push, 'MarkerEdgeColor', 'k');
set(pushAxes, 'XLim', holeView, 'YLim', [0 1.65*max(pushes, [], 'all')]);
xlabel(pushAxes, 'Distance driven [m]', 'Interpreter', 'none');
ylabel(pushAxes, 'Tire force, up [kN]', 'Interpreter', 'none');
fcn_INTERNAL_labelLines(pushAxes, {'one point, road as it is', 'round tire', 'one point, smoothed road'}, pushColors, pushWidths, 1);

% The body, in the same looks; the rigid tire is the model of panels 2 to 4
bodyRuns = {holeRuns.Rigid, holeRuns.Point, holeRuns.Round, holeRuns.Smoothed};
bodyColors = [colors.Tire; colors.AsItIs; pale(colors.Body); 0.7*colors.Body];
bodyWidths = [2 2 6 2];
bodyHeights = [];
for ith_model = 1:4
	plot(bodyAxes, bodyRuns{ith_model}.Times, 1000*bodyRuns{ith_model}.States(:,1), '-', 'LineWidth', bodyWidths(ith_model), 'Color', bodyColors(ith_model,:));
	bodyHeights = [bodyHeights; 1000*bodyRuns{ith_model}.States(:,1)]; %#ok<AGROW>
end
plot(bodyAxes, run.Times(now), 1000*run.States(now,1), 'o', 'MarkerSize', 7, 'MarkerFaceColor', 0.7*colors.Body, 'MarkerEdgeColor', 'k');
heightRange = max(bodyHeights) - min(bodyHeights);
set(bodyAxes, 'XLim', [0 0.9], 'YLim', [min(bodyHeights) - 0.1*heightRange, max(bodyHeights) + 0.75*heightRange]);
xlabel(bodyAxes, 'Time [s]', 'Interpreter', 'none');
ylabel(bodyAxes, 'Body height [mm]', 'Interpreter', 'none');
fcn_INTERNAL_labelLines(bodyAxes, {'rigid tire', 'one point, as it is', 'round tire', 'smoothed road'}, bodyColors, bodyWidths, 2);
end % Ends fcn_INTERNAL_drawPothole

%% fcn_INTERNAL_labelLines
function fcn_INTERNAL_labelLines(plotAxes, names, lineColors, lineWidths, numColumns)
% A legend at the top of a plot whose limits are set: a sample of each line
% and its name, filled column by column
timeLimits = get(plotAxes, 'XLim');
heightLimits = get(plotAxes, 'YLim');
numRows = ceil(numel(names)/numColumns);
for ith_name = 1:numel(names)
	columnStart = floor((ith_name - 1)/numRows)/numColumns + 0.02;
	rowPlace = 0.93 - 0.125*mod(ith_name - 1, numRows);
	rowHeight = heightLimits(1) + rowPlace*diff(heightLimits);
	sampleTimes = timeLimits(1) + (columnStart + [0 0.07])*diff(timeLimits);
	plot(plotAxes, sampleTimes, rowHeight*[1 1], '-', 'LineWidth', lineWidths(ith_name), 'Color', lineColors(ith_name,:));
	text(plotAxes, sampleTimes(2) + 0.015*diff(timeLimits), rowHeight, names{ith_name}, 'FontWeight', 'bold', 'FontSize', 9, 'Color', 0.75*lineColors(ith_name,:));
end
end % Ends fcn_INTERNAL_labelLines

%% fcn_INTERNAL_drawFlexibleTireCar
function wheelCenter = fcn_INTERNAL_drawFlexibleTireCar(sideAxes, carLooks, run, now, armLength)
% The side view shared by panels 6 to 8: the road, and the quarter-car with
% a tire that the road squeezes; with its arm if armLength is more than 0
colors = fcn_INTERNAL_colors;
bodyStation = run.Speed*run.Times(now);
roadAcross = (-1.7:0.005:1.7)';
roadUp = interp1([-1000; run.RoadPath(:,1)], [run.RoadPath(1,2); run.RoadPath(:,2)], bodyStation + roadAcross);
patch(sideAxes, [roadAcross; roadAcross(end); roadAcross(1)], [roadUp; -0.4; -0.4], colors.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(sideAxes, roadAcross, roadUp, '-', 'LineWidth', 3, 'Color', colors.Road);

wheelShift = run.Results.WheelShifts(now);
wheelCenter = [wheelShift, carLooks.TireRadius - run.Results.RestCompression + run.States(now,3)];
if armLength > 0
	pivot = [armLength, wheelCenter(2) + run.States(now,1) - run.States(now,3)];
	bodyBottom = pivot(2) + carLooks.SpringHeightAtRest;
	plot(sideAxes, pivot([1 1]), [pivot(2) bodyBottom], '-', 'LineWidth', 5, 'Color', colors.Body);
	plot(sideAxes, [wheelCenter(1) pivot(1)], [wheelCenter(2) pivot(2)], '-', 'LineWidth', 5, 'Color', colors.Tire);
	plot(sideAxes, pivot(1), pivot(2), 'o', 'MarkerSize', 9, 'MarkerFaceColor', colors.Body, 'MarkerEdgeColor', 'k');
end
carLooks.RoadUnderTire = [roadAcross roadUp];
carLooks.WheelShift = wheelShift;
elongation = run.Results.SpringElongations(now);
fcn_INTERNAL_drawCar(sideAxes, wheelShift, wheelCenter(2) - carLooks.TireRadius, elongation, carLooks, sprintf('1/4 body: %g kg', carLooks.BodyMass));
text(sideAxes, 0.55, 0.62, sprintf('spring: %+.1f cm', 100*elongation), 'Color', colors.Spring, 'FontWeight', 'bold', 'FontSize', 12);
set(sideAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-1.5 1.5], 'YLim', [-0.2 1.15]);
xlabel(sideAxes, 'Distance from the wheel''s place at rest [m]', 'Interpreter', 'none');
ylabel(sideAxes, 'Height [m]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_drawFlexibleTireCar

%% fcn_INTERNAL_drawHeights
function fcn_INTERNAL_drawHeights(timeAxes, run, now, colors)
% The heights of road, wheel and body up to this moment
curves = 100*[run.Results.RoadHeights, run.States(:,3), run.States(:,1)];     % cm
curveColors = [colors.Road; colors.Tire; colors.Body];
labelTexts = {'road height', 'wheel height', 'body height'};
soFar = 1:now;
for ith_curve = 1:3
	plot(timeAxes, run.Times(soFar), curves(soFar,ith_curve), '-', 'LineWidth', 2.5, 'Color', curveColors(ith_curve,:));
	plot(timeAxes, run.Times(now), curves(now,ith_curve), 'o', 'MarkerSize', 7, 'MarkerFaceColor', curveColors(ith_curve,:), 'MarkerEdgeColor', 'k');
	text(timeAxes, 0.02 + 0.2*(ith_curve - 1), 0.97, labelTexts{ith_curve}, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
		'Color', curveColors(ith_curve,:)*(1 - 0.3*(ith_curve == 1)), 'FontWeight', 'bold');
end
set(timeAxes, 'XLim', run.Times([1 end])', 'YLim', max(abs(curves), [], 'all')*[-1.1 1.6]);
xlabel(timeAxes, 'Time [s]', 'Interpreter', 'none');
ylabel(timeAxes, 'Height from rest [cm]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_drawHeights

%% fcn_INTERNAL_drawLooks
function stepLines = fcn_INTERNAL_drawLooks(demoAxes, carLooks, elongation)
% The two styles (rows) and three positions (columns) of the damper, all
% with the same elongation: the body goes up and down, the tire stands still
stepLines = {};
colors = fcn_INTERNAL_colors;
looksAxes = fcn_INTERNAL_makeAxes(demoAxes, 0, 1.04);
styles = ["patch" "line"];
positions = ["inside" "right" "split"];
columnTitles = ["in the spring" "spring centered" "pair centered"];
columnCenters = [-1.3 0 1.3];                   % m
rowBottoms = [1.3 0];                           % m
for ith_style = 1:2
	for ith_position = 1:3
		carLooks.DamperStyle = styles(ith_style);
		carLooks.DamperPosition = positions(ith_position);
		plot(looksAxes, columnCenters(ith_position) + [-0.45 0.45], rowBottoms(ith_style)*[1 1], '-', 'LineWidth', 3, 'Color', colors.Road);
		fcn_INTERNAL_drawCar(looksAxes, columnCenters(ith_position), rowBottoms(ith_style), elongation, carLooks, '');
	end
	text(looksAxes, -2.2, rowBottoms(ith_style) + 0.5, sprintf('"%s"', styles(ith_style)), 'FontWeight', 'bold', 'FontSize', 12, 'Interpreter', 'none');
end
for ith_position = 1:3
	text(looksAxes, columnCenters(ith_position), 2.6, {sprintf('"%s"', positions(ith_position)), columnTitles(ith_position)}, ...
		'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Interpreter', 'none');
end
set(looksAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-2.3 2], 'YLim', [-0.1 2.8], 'XTick', [], 'YTick', []);
end % Ends fcn_INTERNAL_drawLooks

%% fcn_INTERNAL_drawCar
function fcn_INTERNAL_drawCar(axesHandle, across, tireHeight, elongation, carLooks, bodyText)
% One quarter-car whose tire's lowest point is at (across, tireHeight): damper, spring, the
% tire as an open ring in front of them, and the body on top. With the
% field RoadUnderTire (panels 6 to 8), the tire is flexible: the road
% flattens its ring, and a rim that keeps its shape is drawn inside. With
% WheelShift, an arm has moved the wheel that far, but not the body
isFlexible = isfield(carLooks, 'RoadUnderTire');
bodyAcross = across;
if isfield(carLooks, 'WheelShift')
	bodyAcross = across - carLooks.WheelShift;
end
colors = fcn_INTERNAL_colors;
radius = carLooks.TireRadius;
restHeight = carLooks.SpringHeightAtRest;
tireCenter = tireHeight + radius;
damperShapes = fcn_VD_plotDamperPoints(elongation, DrawStyle=carLooks.DamperStyle, Position=carLooks.DamperPosition, ...
	NominalHeight=restHeight, FigNum=-1);
springPoints = fcn_VD_plotSpringPoints(elongation, NominalHeight=restHeight, FigNum=-1);

% The axle, as wide as the spring and the damper beside each other need
mountEnds = [min(0, damperShapes.SpringOffset), max(0, damperShapes.DamperOffset)];
plot(axesHandle, across + mountEnds, tireCenter*[1 1], '-', 'LineWidth', 4, 'Color', colors.Tire);

lowerPoints = damperShapes.LowerPoints + [across tireCenter];
upperPoints = damperShapes.UpperPoints + [across tireCenter];
if strcmp(carLooks.DamperStyle, "patch")
	patch(axesHandle, lowerPoints(:,1), lowerPoints(:,2), colors.DamperRod, 'EdgeColor', 'k');
	patch(axesHandle, upperPoints(:,1), upperPoints(:,2), colors.DamperTube, 'EdgeColor', 'k');
else
	plot(axesHandle, lowerPoints(:,1), lowerPoints(:,2), '-', 'LineWidth', 2.5, 'Color', colors.DamperRod);
	plot(axesHandle, upperPoints(:,1), upperPoints(:,2), '-', 'LineWidth', 2.5, 'Color', colors.DamperTube);
end
plot(axesHandle, across + damperShapes.SpringOffset + springPoints(:,1), tireCenter + springPoints(:,2), '-', 'LineWidth', 3, 'Color', colors.Spring);

circleAngles = linspace(0, 2*pi, 181);
ringAcross = across + radius*cos(circleAngles);
ringUp = tireCenter + radius*sin(circleAngles);
if isFlexible
	ringUp = max(ringUp, interp1(carLooks.RoadUnderTire(:,1), carLooks.RoadUnderTire(:,2), ringAcross));
	plot(axesHandle, across + 0.62*radius*cos(circleAngles), tireCenter + 0.62*radius*sin(circleAngles), '-', 'LineWidth', 2, 'Color', colors.Rim);
else
	plot(axesHandle, across, tireHeight, 'o', 'MarkerSize', 7, 'MarkerFaceColor', colors.Road, 'MarkerEdgeColor', 'k');
end
plot(axesHandle, ringAcross, ringUp, '-', 'LineWidth', 4, 'Color', colors.Tire);
plot(axesHandle, across, tireCenter, 'o', 'MarkerSize', 8, 'MarkerFaceColor', colors.Tire, 'MarkerEdgeColor', 'k');

bodyBottom = tireCenter + restHeight + elongation;           % the spring's top end
boxWidth = 0.9; boxHeight = 0.22;                            % m
rectangle(axesHandle, 'Position', [bodyAcross - boxWidth/2, bodyBottom, boxWidth, boxHeight], 'FaceColor', colors.Body, 'EdgeColor', 'k');
text(axesHandle, bodyAcross, bodyBottom + boxHeight/2, bodyText, 'Color', 'w', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_colors
function colors = fcn_INTERNAL_colors
% One thing keeps one color through all panels
colors.Road = [0.55 0.55 0.55];
colors.Tire = [0.2 0.2 0.2];
colors.Body = [0.85 0.33 0.10];
colors.Spring = [0 0.4470 0.7410];
colors.Rim = [0.45 0.45 0.45];
colors.DamperRod = [0.27 0.42 0.08];
colors.DamperTube = [0.47 0.67 0.19];
colors.Push = [0.49 0.18 0.56];
colors.LiftOff = [0.86 0 0.1];
colors.AsItIs = [0.10 0.65 0.65];      % panel 9: one contact point on the road as it is
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_makeAxes
function varargout = fcn_INTERNAL_makeAxes(demoAxes, bottoms, heights)
% New axes in the place of the navigator's own, one output each; bottoms and
% heights are fractions of the navigator's plot box. The navigator deletes
% every axes tagged 'demoPanels_tile' before the next step
% (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
varargout = cell(1, numel(bottoms));
for ith_axes = 1:numel(bottoms)
	thisAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', ...
		[plotBox(1), plotBox(2) + bottoms(ith_axes)*plotBox(4), plotBox(3), heights(ith_axes)*plotBox(4)]);
	hold(thisAxes, 'on'); grid(thisAxes, 'on'); box(thisAxes, 'on');
	varargout{ith_axes} = thisAxes;
end
end % Ends fcn_INTERNAL_makeAxes
