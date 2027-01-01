% script_test_fcn_VD_tireLinear.m
% tests fcn_VD_tireLinear.m
%
% Run from the repo root (TEST case 20001 loads Data/...).

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireLinear
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireLinear
%   % * First write (card #2, D205 (c))
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireLinear
%   % * Section titles and header as in the IVSG template; same code (W189)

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

%% DEMO case: two tires, one cornering, one braking
figNum = 10001;
titleString = sprintf('DEMO case: linear tire, two tires');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Inputs: [slip angle (rad), slip ratio] for each tire; each tire's
% cornering stiffness [N/rad]; each tire's longitudinal stiffness [N];
% the pneumatic trail [m]; the figure
tireForces = fcn_VD_tireLinear([0.02 0; 0.01 -0.05], [41680; 38091], [93579; 61429], PneumaticTrails=0.03, FigNum=figNum);

% Check variable types and sizes
assert(isnumeric(tireForces) && isequal(size(tireForces), [2 3]));

% Check variable values (ISO: Fy = -C_alpha alpha; Mz = -t Fy)
assert(max(abs(tireForces(:,2) - [-41680*0.02; -38091*0.01])) < 1E-9);
assert(max(abs(tireForces(:,1) - [0; -93579*0.05*61429/93579])) < 1E-9);
assert(max(abs(tireForces(:,3) + 0.03*tireForces(:,2))) < 1E-12);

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

%% TEST case: the same lateral forces as st2dof's linear tire
figNum = 20001;
titleString = sprintf('TEST case: against fcn_VD_st2dofTireForcesLinear');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
slipAngles = [0.03 -0.02];
st2dofForces = fcn_VD_st2dofTireForcesLinear(slipAngles, vehicleParameters);
% st2dof lumps each axle: its stiffness is the coefficient times the axle load
L = vehicleParameters.DistancesWheelbase;
b = vehicleParameters.DistancesCGFromRearAxle;
axleLoads = vehicleParameters.Mass*9.81*[b; L - b]/L;
axleStiffnesses = [vehicleParameters.TireFrontCorneringCoefficient; vehicleParameters.TireRearCorneringCoefficient].*axleLoads;
tireForces = fcn_VD_tireLinear([slipAngles' [0; 0]], axleStiffnesses, 0);
assert(max(abs(tireForces(:,2) - st2dofForces')) < 1E-9);

%% TEST case: zero slip, odd symmetry, one stiffness for every tire
figNum = 20002;
titleString = sprintf('TEST case: zero, symmetry, scalars');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slips = [0 0; 0.05 0.1; -0.05 -0.1];
tireForces = fcn_VD_tireLinear(slips, 40000, 90000, PneumaticTrails=0.03);
assert(all(tireForces(1,:) == 0));
assert(max(abs(tireForces(2,:) + tireForces(3,:))) < 1E-9);
assert(isequal(size(tireForces), [3 3]));
% No trail given: no moment
tireForces = fcn_VD_tireLinear(slips, 40000, 90000);
assert(all(tireForces(:,3) == 0));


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

forcesSlow = fcn_VD_tireLinear([0.02 0; 0.01 -0.05], 40000, 90000, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

forcesFast = fcn_VD_tireLinear([0.02 0; 0.01 -0.05], 40000, 90000, FigNum=-1);
assert(isequal(forcesFast, forcesSlow));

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
	fcn_VD_tireLinear([0.02 0; 0.01 -0.05], 40000, 90000, FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireLinear([0.02 0; 0.01 -0.05], 40000, 90000, FigNum=-1);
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
	%% Slips with one column
	fcn_VD_tireLinear([0.02; 0.01], 40000, 90000);

	%% Stiffnesses for the wrong number of tires
	fcn_VD_tireLinear([0.02 0; 0.01 0], [1; 2; 3], 90000);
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
