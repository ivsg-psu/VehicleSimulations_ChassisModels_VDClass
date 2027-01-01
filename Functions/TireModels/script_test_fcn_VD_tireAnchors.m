% script_test_fcn_VD_tireAnchors.m
% tests fcn_VD_tireAnchors.m
%
% Run from the repo root (the data is loaded as Data/...).

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireAnchors
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireAnchors
%   % * First write (card #2, D197, D198)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireAnchors
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireAnchors
%   % * Follows the anchors of D209: cornering coefficients from the
%   %   file (8 and 11), rated load 5690 N, peak at 0.16 rad
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireAnchors
%   % * Follows D217: the smooth corner of the load rule, the per-axle
%   %   longitudinal coefficient, the moment's peak; new cases for them
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireAnchors
%   % * Follows the moment's new zero crossing, 0.298 rad (D255)

% TO-DO:
%
% (none)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: the anchors of the Prius's front tire, at its static and rated loads
figNum = 10001;
titleString = sprintf('DEMO case: front tire anchors at 4086 N and 5690 N');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The Prius's parameters (cornering coefficients, trails, mass, CG)
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
cFront = vehicleParameters.TireFrontCorneringCoefficient;   % the file's values (8 and 11 since D209)
cRear = vehicleParameters.TireRearCorneringCoefficient;
ratedLoad = 5690;   % the default rated load: load index 89 (D209)
% Inputs: the parameters; the normal force on each tire, in N; which
% axle the tires are on; the figure to draw the load curve in
anchors = fcn_VD_tireAnchors(vehicleParameters, [4086; ratedLoad], "front", FigNum=figNum);

% Check variable types and sizes
assert(isstruct(anchors));
assert(isequal(size(anchors), [2 1]));
assert(all(isfield(anchors, {'CorneringStiffness','LongitudinalStiffness','PeakForce','SlidingForce', ...
	'SlipAngleAtPeak','SlipRatioAtPeak','MomentZeroCrossing','PneumaticTrail','SteeringTrail','CorneringCoefficientOfLoad'})));

% Check variable values: near the static load the file's coefficient (the
% smooth corner rounds it by at most 0.69%, D217); at the rated load 0.8
% of it (D198); the forces follow from mu 0.75 and 1.15
assert(abs(anchors(1).CorneringCoefficient/cFront - 1) < 0.2*0.05*log(2) + 1E-9);
assert(abs(anchors(2).CorneringCoefficient - 0.8*cFront) < 1E-8);
assert(abs(anchors(2).CorneringStiffness - 0.8*cFront*ratedLoad) < 1E-4);
assert(abs(anchors(1).SlidingForce - 0.75*4086) < 1E-9);
assert(abs(anchors(1).PeakForce - 1.15*0.75*4086) < 1E-9);
% The longitudinal coefficient by the vehicle's patch rule (D051, D054,
% D217): the same ratio to the cornering coefficient as the brush tire's
brushVehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
assert(abs(anchors(1).LongitudinalStiffnessCoefficient - cFront*brushVehicle.Cx(1)/brushVehicle.Ca(1)) < 1E-9);
assert(abs(anchors(1).LongitudinalStiffness - anchors(1).LongitudinalStiffnessCoefficient*4086) < 1E-6);
fprintf(1,'   longitudinal coefficient front %.2f, rear %.2f\n', cFront*brushVehicle.Cx(1)/brushVehicle.Ca(1), ...
	cRear*brushVehicle.Cx(2)/brushVehicle.Ca(2));
% The aligning moment peaks at a quarter of its zero crossing (D217)
assert(abs(anchors(1).SlipAngleAtMomentPeak - 0.25*anchors(1).MomentZeroCrossing) < 1E-12);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: constant below the static load, straight line above it, per axle
figNum = 20001;
titleString = sprintf('TEST case: the load sensitivity, front and rear');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
cFront = vehicleParameters.TireFrontCorneringCoefficient;   % the file's values (8 and 11 since D209)
cRear = vehicleParameters.TireRearCorneringCoefficient;
ratedLoad = 5690;   % the default rated load: load index 89 (D209)
g = 9.81;
staticFront = vehicleParameters.Mass*g*vehicleParameters.DistancesCGFromRearAxle/vehicleParameters.DistancesWheelbase/2;
staticRear = vehicleParameters.Mass*g*(vehicleParameters.DistancesWheelbase - vehicleParameters.DistancesCGFromRearAxle)/vehicleParameters.DistancesWheelbase/2;
anchors = fcn_VD_tireAnchors(vehicleParameters, [1000; staticFront; 1000; staticRear; ratedLoad], ...
	["front"; "front"; "rear"; "rear"; "rear"]);
cornerFactor = 1 - 0.2*0.05*log(2);   % the smooth corner at the static load (D217)
assert(abs(anchors(1).CorneringCoefficient - cFront) < 1E-5);   % low load: the file's value
assert(abs(anchors(2).CorneringCoefficient - cornerFactor*cFront) < 1E-9);   % static: rounded by 0.69%
assert(abs(anchors(3).CorneringCoefficient - cRear) < 1E-5);
assert(abs(anchors(4).CorneringCoefficient - cornerFactor*cRear) < 1E-9);
assert(abs(anchors(5).CorneringCoefficient - 0.8*cRear) < 1E-8);   % rated: 0.8 of it
assert(abs(anchors(2).StaticLoad - staticFront) < 1E-9 && abs(anchors(4).StaticLoad - staticRear) < 1E-9);
% Halfway between static and rated, halfway down (a straight line there)
midLoad = (staticFront + ratedLoad)/2;
midAnchor = fcn_VD_tireAnchors(vehicleParameters, midLoad, "front");
assert(abs(midAnchor.CorneringCoefficient - 0.9*cFront) < 1E-5);
% The handle gives the same line
assert(abs(midAnchor.CorneringCoefficientOfLoad(ratedLoad) - 0.8*cFront) < 1E-8);

%% TEST case: the trails: pneumatic for the tire, pneumatic + mechanical for steering
figNum = 20002;
titleString = sprintf('TEST case: trails and aligning stiffness');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

anchors = fcn_VD_tireAnchors(vehicleParameters, 4000, "front");
assert(abs(anchors.PneumaticTrail - vehicleParameters.TireFrontPneumaticTrail) < 1E-12);
assert(abs(anchors.SteeringTrail - (vehicleParameters.TireFrontPneumaticTrail + vehicleParameters.SteeringMechanicalTrail)) < 1E-12);
assert(abs(anchors.AligningStiffness - anchors.PneumaticTrail*anchors.CorneringStiffness) < 1E-9);
assert(abs(anchors.SteeringAxisStiffness - anchors.SteeringTrail*anchors.CorneringStiffness) < 1E-9);

%% TEST case: options change the anchors
figNum = 20003;
titleString = sprintf('TEST case: the sidewall''s rated load, a wet road, a fixed start of the drop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The sidewall's own load index 89: 5690 N
anchors = fcn_VD_tireAnchors(vehicleParameters, 5690, "front", RatedLoad=5690);
assert(abs(anchors.CorneringCoefficient - 0.8*cFront) < 1E-8);
% A wet road: the forces scale, the stiffnesses do not
anchorsWet = fcn_VD_tireAnchors(vehicleParameters, 4000, "front", FrictionSliding=0.4);
anchorsDry = fcn_VD_tireAnchors(vehicleParameters, 4000, "front");
assert(abs(anchorsWet.PeakForce/anchorsDry.PeakForce - 0.4/0.75) < 1E-12);
assert(anchorsWet.CorneringStiffness == anchorsDry.CorneringStiffness);
% The drop starting at zero load: at the rated load still 0.8
anchors = fcn_VD_tireAnchors(vehicleParameters, [ratedLoad/2; ratedLoad], "front", LoadSensitivityStart=0);
assert(abs(anchors(1).CorneringCoefficient - 0.9*cFront) < 1E-5);
assert(abs(anchors(2).CorneringCoefficient - 0.8*cFront) < 1E-8);
% A start at or above the rated load: no load sensitivity at all
anchors = fcn_VD_tireAnchors(vehicleParameters, 8000, "front", LoadSensitivityStart=7000);
assert(abs(anchors.CorneringCoefficient - cFront) < 1E-12);
% A vehicle without a tire size: D198's 22.9 for the longitudinal coefficient
noSizeVehicle = rmfield(vehicleParameters, 'TireSidewallMarkings');
anchors = fcn_VD_tireAnchors(noSizeVehicle, 4000, "rear");
assert(anchors.LongitudinalStiffnessCoefficient == 22.9);
% One number given for both axles
anchors = fcn_VD_tireAnchors(vehicleParameters, [4000; 3000], ["front"; "rear"], LongitudinalStiffnessCoefficient=18);
assert(all([anchors.LongitudinalStiffnessCoefficient] == 18));
% The moment's peak fraction
anchors = fcn_VD_tireAnchors(vehicleParameters, 4000, "front", MomentPeakFraction=0.3);
assert(abs(anchors.SlipAngleAtMomentPeak - 0.3*0.298) < 1E-12);


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

anchorsSlow = fcn_VD_tireAnchors(vehicleParameters, [2000; 4000; 6000], "rear", FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

anchorsFast = fcn_VD_tireAnchors(vehicleParameters, [2000; 4000; 6000], "rear", FigNum=-1);
assert(isequal(rmfield(anchorsFast, 'CorneringCoefficientOfLoad'), rmfield(anchorsSlow, 'CorneringCoefficientOfLoad')));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireAnchors(vehicleParameters, [2000; 4000; 6000], "rear", FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireAnchors(vehicleParameters, [2000; 4000; 6000], "rear", FigNum=-1);
end
fastTime = toc;
fprintf(1,'   Slow mode %.5f s per call, fast mode %.5f s per call\n', slowTime/Niterations, fastTime/Niterations);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG

%% Fail conditions
if 1==0
	%% A negative normal force
	fcn_VD_tireAnchors(vehicleParameters, -100, "front");

	%% An axle that is not front or rear
	fcn_VD_tireAnchors(vehicleParameters, 4000, "middle");

	%% One axle per tire, but the wrong number of them
	fcn_VD_tireAnchors(vehicleParameters, [4000; 3000; 2000], ["front"; "rear"]);

	%% A peak below the sliding force
	fcn_VD_tireAnchors(vehicleParameters, 4000, "front", PeakOverSliding=0.9);

	%% Not the parameter structure
	fcn_VD_tireAnchors(struct('Mass', 1380), 4000, "front");
end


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
