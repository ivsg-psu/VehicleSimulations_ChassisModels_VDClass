% script_test_fcn_VD_tireDefaultParameters.m
% tests fcn_VD_tireDefaultParameters.m
%
% Run from the repo root (the data is loaded as Data/...).

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireDefaultParameters
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireDefaultParameters
%   % * First write (card #2, Q024 A, D205 (b))
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireDefaultParameters
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireDefaultParameters
%   % * Follows the anchors of D209: cornering coefficients from the
%   %   file (8 and 11), rated load 5690 N, peak at 0.16 rad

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

%% DEMO case: the Prius's default front and rear tires
figNum = 10001;
titleString = sprintf('DEMO case: default tire parameters of the Prius');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% Input: the vehicle structure
[tireFront, tireRear] = fcn_VD_tireDefaultParameters(vehicleParameters);

% Check variable types and sizes: every field fcn_VD_tireModel's families read
assert(isstruct(tireFront) && isstruct(tireRear));
allNames = {};
for familyName = fcn_VD_tireModel('list')
	tireInfo = fcn_VD_tireModel(familyName{1});
	allNames = union(allNames, tireInfo.ParameterNames);
end
assert(all(isfield(tireFront, allNames)) && all(isfield(tireRear, allNames)));

% Check variable values: the vehicle's coefficients and trails; the
% static loads; the anchors of D198
assert(tireFront.CorneringCoefficient == vehicleParameters.TireFrontCorneringCoefficient);
assert(tireRear.CorneringCoefficient == vehicleParameters.TireRearCorneringCoefficient);
assert(tireFront.PneumaticTrail == vehicleParameters.TireFrontPneumaticTrail);
g = 9.81;
L = vehicleParameters.DistancesWheelbase;
b = vehicleParameters.DistancesCGFromRearAxle;
assert(abs(tireFront.LoadSensitivityStart - vehicleParameters.Mass*g*b/L/2) < 1E-9);
assert(abs(tireRear.LoadSensitivityStart - vehicleParameters.Mass*g*(L - b)/L/2) < 1E-9);
assert(tireFront.PeakOverSliding == 1.15 && tireFront.RatedLoad == 5690 && tireRear.SlipRatioAtPeak == 0.12);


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

%% TEST case: a vehicle without trail fields gets 0.030 m; the vehicle file holds the same values
figNum = 20001;
titleString = sprintf('TEST case: missing trails; the Prius file''s TireFront and TireRear');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
oldVehicle = rmfield(vehicleParameters, {'TireFrontPneumaticTrail', 'TireRearPneumaticTrail'});
[tireFront, tireRear] = fcn_VD_tireDefaultParameters(oldVehicle);
assert(tireFront.PneumaticTrail == 0.030 && tireRear.PneumaticTrail == 0.030);
% The Prius file was filled with these defaults (D205 (b))
[tireFront, tireRear] = fcn_VD_tireDefaultParameters(vehicleParameters);
assert(isequal(vehicleParameters.TireFront, tireFront) && isequal(vehicleParameters.TireRear, tireRear));
% And they work in the tire model
tireForces = fcn_VD_tireModel('magicFormula', [0.05 0; 0.05 0], [tireFront.LoadSensitivityStart; tireRear.LoadSensitivityStart], ...
	0.75, [vehicleParameters.TireFront; vehicleParameters.TireRear]);
assert(all(tireForces(:,2) < 0));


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

[frontSlow, rearSlow] = fcn_VD_tireDefaultParameters(vehicleParameters, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

[frontFast, rearFast] = fcn_VD_tireDefaultParameters(vehicleParameters, FigNum=-1);
assert(isequal(frontFast, frontSlow) && isequal(rearFast, rearSlow));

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
	fcn_VD_tireDefaultParameters(vehicleParameters, FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireDefaultParameters(vehicleParameters, FigNum=-1);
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
	%% A vehicle without its cornering coefficients
	fcn_VD_tireDefaultParameters(rmfield(vehicleParameters, 'TireFrontCorneringCoefficient'));

	%% An empty mass (a student vehicle not filled in yet)
	emptyVehicle = vehicleParameters; emptyVehicle.Mass = [];
	fcn_VD_tireDefaultParameters(emptyVehicle);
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
