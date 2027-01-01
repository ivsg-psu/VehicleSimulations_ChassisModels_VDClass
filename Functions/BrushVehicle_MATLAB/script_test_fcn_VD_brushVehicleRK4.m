% script_test_fcn_VD_brushVehicleRK4.m
% tests fcn_VD_brushVehicleRK4.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushVehicleRK4
%   % * First write (W174, Q391 B)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushVehicleRK4
%   % * Section titles and header as in the IVSG template; same code (W189)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushVehicleRK4
%   % * Cases of the option TireSlipStates (W202, D383): one demo, 20004 to 20012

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

%% DEMO case: straight braking, with two and with four wheels
figNum = 10001;
titleString = sprintf('DEMO case: straight braking, with two and with four wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 0; 0.5 0 0; 0.6 0 -3000; 3 0 -3000];   % [t steering totalTorque]
[states2, t2, ~, results2] = fcn_VD_brushVehicleRK4('st5dof', [25 0 0 0 0 0], 0.01, [0 3], inputs, vehicleParameters, LoadTransfer="longitudinal", FigNum=figNum);
[states4, t4, ~, results4] = fcn_VD_brushVehicleRK4('dt7dof', [25 0 0 0 0 0], 0.01, [0 3], inputs, vehicleParameters, LoadTransfer="both", FigNum=figNum+1);
% The same car: without turning, the wheels of an axle do the same work
assert(isequal(t2, t4));
assert(size(states2,2)==8 && size(states4,2)==10);
assert(max(abs(states2(:,1) - states4(:,1))) < 1E-9);
assert(max(abs(results2.Acceleration(:,1) - results4.Acceleration(:,1))) < 1E-8);
assert(states2(end,1) < 25);

%% DEMO case: from rest, through a turn, and back to rest (TireSlipStates)
figNum = 10003;
titleString = sprintf('DEMO case: from rest, through a turn, and back to rest (TireSlipStates)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% [t steering totalTorque]: 1200 N-m for 2 s, 4 deg of steering, then the brakes
inputs = [0 0 1200; 0.5 0.07 1200; 2 0.07 1200; 2.01 0.07 0; 3 0.07 0; 3.01 0.07 -2000; 6 0.07 -2000];
[states, t, ~, results] = fcn_VD_brushVehicleRK4('dt7dof', [0 0 0 0 0 0], 0.01, [0 6], inputs, vehicleParameters, ...
	LoadTransfer="both", TireSlipStates="defaults", FigNum=figNum);
assert(numel(t)==601 && all(isfinite(states), 'all') && max(states(:,1)) > 4);
assert(results.FlagStopped && results.StopTime > 3 && results.StopTime < 5);
assert(norm(states(end,1:3)) < 1E-6);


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

%% TEST case: the two models are this solver with their own name
figNum = 20001;
titleString = sprintf('TEST case: the two models are this solver with their own name');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 0; 1 0.03 -500; 2 -0.02 -500];
defaults = {"longitudinal", "both"}; modelNames = {'st5dof', 'dt7dof'};
for ith_model = 1:2
	shared = cell(1,4); frontDoor = cell(1,4);
	[shared{:}] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [25 0 0 0 0 0], 0.01, [0 2], inputs, vehicleParameters, LoadTransfer=defaults{ith_model}, FigNum=-1);
	[frontDoor{:}] = feval(['fcn_VD_' modelNames{ith_model} 'RK4'], [25 0 0 0 0 0], 0.01, [0 2], inputs, vehicleParameters, FigNum=-1);
	assert(isequaln(shared, frontDoor));
end

%% TEST case: a wrong load transfer name stops with an error (B021)
figNum = 20002;
titleString = sprintf('TEST case: a wrong load transfer name stops with an error (B021)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 0; 1 0 0];
badNames = {'st5dof', "both"; 'st5dof', "sideways"; 'dt7dof', "boht"};
for ith_name = 1:size(badNames,1)
	for fastMode = {[], -1}
		errorID = '';
		try
			feval(['fcn_VD_' badNames{ith_name,1} 'RK4'], [25 0 0 0 0 0], 0.01, [0 1], inputs, vehicleParameters, LoadTransfer=badNames{ith_name,2}, FigNum=fastMode{1});
		catch thisError
			errorID = thisError.identifier;
		end
		assert(strcmp(errorID, ['fcn_VD_' badNames{ith_name,1} 'RK4:loadTransfer']));
	end
end

%% TEST case: an unknown model stops with an error
figNum = 20003;
titleString = sprintf('TEST case: an unknown model stops with an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

errorID = '';
try
	fcn_VD_brushVehicleRK4('st2dof', [25 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], struct, LoadTransfer="none");
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_brushVehicleRK4:modelName'));


%% TEST case: slip as a state: the same steady turn as with slip from the speeds
figNum = 20004;
titleString = sprintf('TEST case: slip as a state: the same steady turn as with slip from the speeds');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% (without drag and rolling resistance, to compare with hand calculations)
modelNames = {'st5dof', 'dt7dof'}; defaults = {"longitudinal", "both"};
for ith_model = 1:2
	vehicle = rmfield(fcn_VD_brushModelParameters(vehicleParameters, Model=modelNames{ith_model}, FigNum=-1), {'AeroDragFactor','RollingResistanceCoefficient'});
	inputs = [0 0.035 200; 6 0.035 200];
	usual = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [20 0 0 0 0 0], 0.01, [0 6], inputs, vehicle, LoadTransfer=defaults{ith_model}, FigNum=-1);
	[states, t, ~, results] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [20 0 0 0 0 0], 0.01, [0 6], inputs, vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", StopSpeed=0.5, FigNum=-1);
	assert(abs(states(end,1)/usual(end,1) - 1) < 1E-3);
	assert(abs(states(end,3)/usual(end,3) - 1) < 2E-3);
	assert(results.MaxSubsteps < 10);
end

%% TEST case: slip as a state: locked wheels on a slope near the friction limit
figNum = 20005;
titleString = sprintf('TEST case: slip as a state: locked wheels on a slope near the friction limit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Downhill 30%, friction 0.35: by hand, from 5 m/s it stops after 25/(2 g (0.35 cos - sin)) m, and then stays
% Downhill 40%: friction cannot hold the car, so it must not stop
load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% (without drag and rolling resistance, to compare with hand calculations)
modelNames = {'st5dof', 'dt7dof'}; defaults = {"longitudinal", "both"};
gravity = 9.81; friction = 0.35;
for ith_model = 1:2
	vehicle = rmfield(fcn_VD_brushModelParameters(vehicleParameters, Model=modelNames{ith_model}, FigNum=-1), {'AeroDragFactor','RollingResistanceCoefficient'});
	slope = atan(0.30);
	distanceByHand = 25/(2*gravity*(friction*cos(slope) - sin(slope)));
	[states, t, ~, results] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [5 0 0 0 0 0], 0.01, [0 16], [0 0 -6000; 16 0 -6000], vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", Grade=-slope, FrictionCoefficient=friction, FigNum=-1);
	assert(results.FlagStopped && abs(results.StopDistance - distanceByHand) < 0.1);
	assert(norm(states(end,1:2)) < 1E-6 && abs(states(end,6) - states(end-200,6)) < 1);
	holdingForce = sum(results.TireForcesLongitudinal(end,:));
	assert(abs(holdingForce/(-vehicle.m*gravity*sin(slope)) - 1) < 1E-3);   % uphill, that is backward
	slope = atan(0.40);
	[states, t, ~, results] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [5 0 0 0 0 0], 0.01, [0 8], [0 0 -6000; 8 0 -6000], vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", Grade=-slope, FrictionCoefficient=friction, FigNum=-1);
	speedByHand = 5 + 8*gravity*(sin(slope) - friction*cos(slope));
	assert(~results.FlagStopped && abs(states(end,1) - speedByHand) < 0.05);
end

%% TEST case: slip as a state: a sideways slide down a bank stops, and does not creep back
figNum = 20006;
titleString = sprintf('TEST case: slip as a state: a sideways slide down a bank stops, and does not creep back');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Bank 20%, friction 0.35, 3 m/s sideways, wheels locked. In the paper's equations the car creeps back up
load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% (without drag and rolling resistance, to compare with hand calculations)
modelNames = {'st5dof', 'dt7dof'}; defaults = {"longitudinal", "both"};
gravity = 9.81; friction = 0.35; bank = atan(0.20);
distanceByHand = 9/(2*gravity*(friction*cos(bank) - sin(bank)));
for ith_model = 1:2
	vehicle = rmfield(fcn_VD_brushModelParameters(vehicleParameters, Model=modelNames{ith_model}, FigNum=-1), {'AeroDragFactor','RollingResistanceCoefficient'});
	[states, t, ~, results] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [0 3 0 0 0 0], 0.01, [0 12], [0 0 -6000; 12 0 -6000], vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", BankAngle=bank, FrictionCoefficient=friction, FigNum=-1);
	sidewaysPlace = states(:,end-1);
	assert(abs(max(sidewaysPlace) - distanceByHand) < 0.05);
	assert(max(sidewaysPlace) - sidewaysPlace(end) < 0.1);
	assert(results.FlagStopped && norm(states(end,1:2)) < 1E-6);
end

%% TEST case: slip as a state: a parked car holds on a dry slope, and slides away on ice
figNum = 20007;
titleString = sprintf('TEST case: slip as a state: a parked car holds on a dry slope, and slides away on ice');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% 10% slope, brakes on: the damping must not hold the car on ice
load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% (without drag and rolling resistance, to compare with hand calculations)
modelNames = {'st5dof', 'dt7dof'}; defaults = {"longitudinal", "both"};
gravity = 9.81; slope = atan(0.10);
for ith_model = 1:2
	vehicle = rmfield(fcn_VD_brushModelParameters(vehicleParameters, Model=modelNames{ith_model}, FigNum=-1), {'AeroDragFactor','RollingResistanceCoefficient'});
	[states, t, ~, results] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [0 0 0 0 0 0], 0.01, [0 3], [0 0 -6000; 3 0 -6000], vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", Grade=-slope, FrictionCoefficient=0.9, FigNum=-1);
	assert(results.FlagStopped && norm(states(end,1:2)) < 1E-6 && abs(states(end,end-2)) < 0.01);
	[states, t, ~, results] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [0 0 0 0 0 0], 0.01, [0 3], [0 0 -6000; 3 0 -6000], vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", Grade=-slope, FrictionCoefficient=0.05, FigNum=-1);
	assert(abs(states(end,1)/(3*gravity*(sin(slope) - 0.05*cos(slope))) - 1) < 0.02);
end

%% TEST case: slip as a state: front wheels that spin on ice push the car as by hand
figNum = 20008;
titleString = sprintf('TEST case: slip as a state: front wheels that spin on ice push the car as by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Friction 0.1, 1000 N-m: force = friction x front load, and the front load falls as the car speeds up
load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% (without drag and rolling resistance, to compare with hand calculations)
modelNames = {'st5dof', 'dt7dof'}; defaults = {"longitudinal", "both"};
gravity = 9.81; friction = 0.1;
for ith_model = 1:2
	vehicle = rmfield(fcn_VD_brushModelParameters(vehicleParameters, Model=modelNames{ith_model}, FigNum=-1), {'AeroDragFactor','RollingResistanceCoefficient'});
	[states, t, ~, results] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [0 0 0 0 0 0], 0.01, [0 1], [0 0 1000; 1 0 1000], vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", FrictionCoefficient=friction, FigNum=-1);
	accelerationByHand = friction*gravity*vehicle.b/(vehicle.L + friction*vehicle.h_cg);
	assert(abs(states(end,1)/accelerationByHand - 1) < 0.02);
	treadSpeed = states(end,4)*vehicle.Re(1);
	assert(treadSpeed > 10*states(end,1));
end

%% TEST case: slip as a state: brakes off on a hill, the car rolls backward, and the brakes stop it
figNum = 20009;
titleString = sprintf('TEST case: slip as a state: brakes off on a hill, the car rolls backward, and the brakes stop it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% (without drag and rolling resistance, to compare with hand calculations)
modelNames = {'st5dof', 'dt7dof'}; defaults = {"longitudinal", "both"};
gravity = 9.81; slope = atan(0.10);
for ith_model = 1:2
	vehicle = rmfield(fcn_VD_brushModelParameters(vehicleParameters, Model=modelNames{ith_model}, FigNum=-1), {'AeroDragFactor','RollingResistanceCoefficient'});
	[states, t, ~, results] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [0 0 0 0 0 0], 0.01, [0 6], [0 0 -3000; 1 0 -3000; 1.01 0 0; 3 0 0; 3.01 0 -3000; 6 0 -3000], vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", Grade=slope, FigNum=-1);
	speedAt3 = states(301,1);
	massOfWheels = sum(vehicle.Iw(:).*ones(2*ith_model,1)./vehicle.Re(:).^2);   % kg, turning with the car
	assert(abs(speedAt3/(-2*gravity*sin(slope)*vehicle.m/(vehicle.m + massOfWheels)) - 1) < 0.02);
	assert(states(301,4) < 0 && results.FlagStopped && norm(states(end,1:2)) < 1E-6);
end

%% TEST case: slip as a state: smaller steps change the answer by less than 1 mm
figNum = 20010;
titleString = sprintf('TEST case: slip as a state: smaller steps change the answer by less than 1 mm');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% (without drag and rolling resistance, to compare with hand calculations)
modelNames = {'st5dof', 'dt7dof'}; defaults = {"longitudinal", "both"};
inputs = [0 0 1200; 0.5 0.07 1200; 2 0.07 1200; 2.01 0.07 0; 3 0.07 0; 3.01 0.07 -2000; 5 0.07 -2000];
for ith_model = 1:2
	vehicle = rmfield(fcn_VD_brushModelParameters(vehicleParameters, Model=modelNames{ith_model}, FigNum=-1), {'AeroDragFactor','RollingResistanceCoefficient'});
	[states, t, ~, results] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [0 0 0 0 0 0], 0.01, [0 5], inputs, vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", FrictionCoefficient=0.9, FigNum=-1);
	fine = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [0 0 0 0 0 0], 0.01, [0 5], inputs, vehicle, LoadTransfer=defaults{ith_model}, TireSlipStates="defaults", FrictionCoefficient=0.9, Substeps=4*results.MaxSubsteps, FigNum=-1);
	assert(max(hypot(states(:,end-2) - fine(:,end-2), states(:,end-1) - fine(:,end-1))) < 1E-3);
end

%% TEST case: slip as a state: options it does not work with stop with an error
figNum = 20011;
titleString = sprintf('TEST case: slip as a state: options it does not work with stop with an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
brakes = struct('Function', @fcn_VD_controllerSubsystemABSSlipThreshold, 'Parameters', fcn_VD_controllerSubsystemABSSlipThreshold("defaults"));
badPairs = {'TireRelaxationLength', 0.5; 'TirePeakOverSliding', 1.15; 'BrakeSubsystem', brakes};
for ith_pair = 1:size(badPairs,1)
	errorID = '';
	try
		fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters, 'TireSlipStates', "defaults", badPairs{ith_pair,:}, 'FigNum', -1);
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, 'fcn_VD_dt7dofRK4:tireSlipStates'));
end
% Without the option, a start from rest still stops with an error
errorID = '';
try
	fcn_VD_dt7dofRK4([0 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters);
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_dt7dofRK4:tooSlow'));

%% TEST case: slip as a state: a speed controller drives from rest to 10 m/s, and icy patches work
figNum = 20012;
titleString = sprintf('TEST case: slip as a state: a speed controller drives from rest to 10 m/s, and icy patches work');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
parameters = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", vehicleParameters);
parameters.TargetSpeed = 10;
speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportionalIntegral, 'Parameters', parameters);
[states, ~, ~, results] = fcn_VD_dt7dofRK4([0 0 0 0 0 0], 0.01, [0 20], [0 0 0; 20 0 0], vehicleParameters, TorqueController=speedController, ...
	RoadSurface=fcn_VD_fillStandardRoadSurface('icePatch'), TireSlipStates="defaults", FigNum=-1);
assert(all(isfinite(states), 'all') && abs(states(end,1) - 10) < 0.5);
assert(isequal(size(results.TireStretchLongitudinal), [2001 4]) && isequal(size(results.FrictionAtWheels), [2001 4]));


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



%% (fast mode is what the cases above run)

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
	% (none)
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
