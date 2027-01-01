% script_test_fcn_VD_brushModelParameters.m
% tests fcn_VD_brushModelParameters.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_brushModelParameters
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushModelParameters
%   % * First write (W036). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushModelParameters
%   % * contact_patch_length is checked to be the patch's full length
%   %   (B008, D119)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushModelParameters
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushModelParameters
%   % * Expected values moved with the cornering coefficients of D209
%   %   (8 front, 11 rear; Q252 A: the whole vehicle)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushModelParameters
%   % * dt7dof wheels in README C5's order FL RL RR FR (W018, D226)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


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

%% DEMO case: the 2013 Prius for the single-track (st5dof) model
figNum = 10001;
titleString = sprintf('DEMO case: 2013 Prius, st5dof values');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
[vehicle, tireGeometry] = fcn_VD_brushModelParameters(vehicleParameters, FigNum=figNum);

% Check variable types
assert(isstruct(vehicle));
assert(isstruct(tireGeometry));

% Check variable sizes: per axle
assert(isequal(size(vehicle.Ca), [2 1]));
assert(isequal(size(vehicle.Iw), [2 1]));

% Check variable values (README "Vehicle and road parameters" B and C)
fprintf(1,'   Ca %.0f / %.0f N/rad; Cx %.0f / %.0f N; Iw %.3f / %.3f kg-m^2; Re %.4f / %.4f m; h %.4f m\n', ...
	vehicle.Ca, vehicle.Cx, vehicle.Iw, vehicle.Re, vehicle.h_cg);
assert(max(abs(vehicle.Ca/2 - [32691; 29507])) < 10);              % per wheel, README B (8 and 11 per rad since D209)
assert(max(abs(vehicle.Cx./vehicle.Ca - 0.195./tireGeometry.ContactPatchLength)) < 1E-12);   % D054
assert(max(abs(vehicle.Iw/2 - 0.833)) < 0.001);                     % D048
assert(max(abs(vehicle.contact_patch_length - tireGeometry.ContactPatchLength)) < 1E-12);   % the FULL length (B008, D119)
assert(abs(vehicle.AeroDragFactor - 0.5*1.2*0.25*2.2) < 1E-12);
assert(abs(vehicle.a + vehicle.b - vehicle.L) < 1E-12);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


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

%% TEST case: double track is per wheel; single track is per axle (twice)
figNum = 20001;
titleString = sprintf('TEST case: dt7dof per wheel, st5dof per axle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
singleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof");
doubleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
assert(isequal(size(doubleTrack.Ca), [4 1]));
% Wheels in README C5's order [FL; RL; RR; FR]: front wheels 1 and 4, rear 2 and 3
front = [1 4]; rear = [2 3];
assert(max(abs(singleTrack.Ca - [sum(doubleTrack.Ca(front)); sum(doubleTrack.Ca(rear))])) < 1E-9);
assert(max(abs(singleTrack.Cx - [sum(doubleTrack.Cx(front)); sum(doubleTrack.Cx(rear))])) < 1E-9);
assert(max(abs(singleTrack.Iw - [sum(doubleTrack.Iw(front)); sum(doubleTrack.Iw(rear))])) < 1E-12);
assert(max(abs(singleTrack.Re - doubleTrack.Re([1 2]))) < 1E-12);
% Left and right wheels of one axle are the same tire
assert(isequal(doubleTrack.Ca(1), doubleTrack.Ca(4)) && isequal(doubleTrack.Ca(2), doubleTrack.Ca(3)));

%% TEST case: options change what they should
figNum = 20002;
titleString = sprintf('TEST case: options');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
defaults = fcn_VD_brushModelParameters(vehicleParameters);
heavierWheels = fcn_VD_brushModelParameters(vehicleParameters, WheelMass=2*16.56);
assert(max(abs(heavierWheels.Iw - 2*defaults.Iw)) < 1E-12);
noDrag = fcn_VD_brushModelParameters(vehicleParameters, DragCoefficient=0, RollingResistanceCoefficient=0);
assert(noDrag.AeroDragFactor==0 && noDrag.RollingResistanceCoefficient==0);
% Higher pressure: shorter patch, so a larger width/length and larger Cx
harderTires = fcn_VD_brushModelParameters(vehicleParameters, TirePressureFront=45*6894.76, TirePressureRear=45*6894.76);
assert(all(harderTires.Cx > defaults.Cx));
assert(max(abs(harderTires.Ca - defaults.Ca)) < 1E-9);

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
missingTire = rmfield(vehicleParameters, 'TireSidewallMarkings');
badCalls = { ...
	@() fcn_VD_brushModelParameters(missingTire); ...
	@() fcn_VD_brushModelParameters(1); ...
	@() fcn_VD_brushModelParameters(vehicleParameters, Model="st9dof")};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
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

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, FigNum=[]);
assert(isstruct(vehicle));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);
assert(isstruct(vehicle));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
Niterations = 50;
tic;
for ith_test = 1:Niterations
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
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
	% A structure without tire markings errors
	load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
	fcn_VD_brushModelParameters(rmfield(vehicleParameters, 'TireSidewallMarkings'));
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
