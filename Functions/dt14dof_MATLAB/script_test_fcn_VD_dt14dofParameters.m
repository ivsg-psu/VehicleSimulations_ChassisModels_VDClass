% script_test_fcn_VD_dt14dofParameters.m
% tests fcn_VD_dt14dofParameters.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt14dofParameters
%   % * First write (W156)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt14dofParameters
%   % * Added the swing arms (W157)
%   % * Added the roll centers (W197)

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

%% DEMO case: the 2013 Prius on its suspension
figNum = 10001;
titleString = sprintf('DEMO case: the 2013 Prius on its suspension');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% 1. The standard vehicle structure (-1: load it without the menu)
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);

% The call, exactly as you would type it:
car = fcn_VD_dt14dofParameters(vehicleParameters);

fprintf(1,'Body %.0f kg, its center of mass %.3f m above the ground\n', car.Body.Mass, car.Body.HeightOfMassCenter);

% For automatic testing only: check the results
assert(abs(car.Body.Mass + sum(car.Corners.WheelMasses) - vehicleParameters.Mass) < 1E-9);
assert(all(isfield(car, {'Vehicle','Layout','Corners','Body'})));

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
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: the body balances on its springs, and body and wheels give the whole car's center of mass
figNum = 20001;
titleString = sprintf('TEST case: the body balances on its springs, and body and wheels give the whole car''s center of mass');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

restForces = car.Corners.SuspensionRestForces;
assert(abs(sum(restForces) - car.Body.Mass*9.81) < 1E-8);
assert(abs(sum(car.Layout.X.*restForces)) < 1E-8 && abs(sum(car.Layout.Y.*restForces)) < 1E-8);
assert(abs(sum(car.Corners.TireRestForces) - vehicleParameters.Mass*9.81) < 1E-8);
heightOfAll = (car.Body.Mass*car.Body.HeightOfMassCenter + sum(car.Corners.WheelMasses.*car.Corners.TireRadii))/vehicleParameters.Mass;
assert(abs(heightOfAll - vehicleParameters.DistancesCGAboveGround) < 1E-12);

%% TEST case: options reach their place; a brush-model structure works too
figNum = 20002;
titleString = sprintf('TEST case: options reach their place; a brush-model structure works too');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
assert(isequal(fcn_VD_dt14dofParameters(vehicle), car));
changed = fcn_VD_dt14dofParameters(vehicle, WheelMasses=[30; 25; 25; 30], RollInertia=400, PitchInertia=1600, NaturalFrequencies=2, ...
	AntiRollStiffnesses=[8000 4000], TireRadii=0.32, TravelLimits=[-0.1 0.09]);
assert(isequal(changed.Corners.WheelMasses, [30; 25; 25; 30]) && abs(changed.Body.Mass - (vehicle.m - 110)) < 1E-9);
assert(isequal([changed.Body.RollInertia changed.Body.PitchInertia changed.Body.AntiRollStiffnesses], [400 1600 8000 4000]));
assert(max(abs(changed.Corners.SpringRates - changed.Corners.BodyMasses*(4*pi)^2)) < 1E-8);
assert(all(changed.Corners.TireRadii == 0.32) && isequal(changed.Corners.TravelLimits(3,:), [-0.1 0.09]));

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20003;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

singleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
badCalls = { ...
	{3}, 'vehicleParameters'; ...
	{vehicle, 'RollInertia', 0}, 'inertia'; ...
	{vehicle, 'WheelMasses', [39 39]}, 'wheelMasses'; ...
	{vehicle, 'AntiRollStiffnesses', -1}, 'antiRollStiffnesses'; ...
	{vehicle, 'WheelMasses', 400}, 'bodyMass'; ...
	{vehicle, 'ArmPivots', [1 0.3]}, 'armPivots'; ...
	{vehicle, 'ArmPivots', [0 0.3; 1 0.6]}, 'armPivots'; ...
	{vehicle, 'ArmPivots', [1 NaN; 1 0.6]}, 'armPivots'; ...
	{vehicle, 'AxleKinds', "rigid"}, 'axleKinds'; ...
	{vehicle, 'RollCenterHeights', [0.1 0.1 0.1]}, 'rollCenterHeights'; ...
	{singleTrack}, 'model'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_dt14dofParameters(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_dt14dofParameters:' badCalls{ith_call,2}]), ...
		'Bad call %d gave "%s", expected "%s"', ith_call, foundIdentifier, badCalls{ith_call,2});
end

%% TEST case: from the arms' pivots to the ratios of each wheel
figNum = 20004;
titleString = sprintf('TEST case: from the arms'' pivots to the ratios of each wheel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Front: 1.5 m behind the axle and 0.45 m high, independent. Rear: 1.2 m ahead
% and 0.24 m high, on a solid axle. The order of the wheels is FL RL RR FR
pivots = [1.5 0.45; 1.2 0.24];
withArms = fcn_VD_dt14dofParameters(vehicle, ArmPivots=pivots, AxleKinds=["independent" "solid"]);
assert(max(abs(withArms.Arms.BrakingRatios - [0.3; 0.2; 0.2; 0.3])) < 1E-12);
frontDriving = (0.45 - vehicle.Re(1))/1.5;
assert(max(abs(withArms.Arms.DrivingRatios - [frontDriving; 0.2; 0.2; frontDriving])) < 1E-12);
% A row of NaN: no arms at that axle. None given: no arms at all
onlyRear = fcn_VD_dt14dofParameters(vehicle, ArmPivots=[NaN NaN; 1.2 0.24], AxleKinds="solid");
assert(isequal(onlyRear.Arms.BrakingRatios([1 4]), [0; 0]) && isequal(onlyRear.Arms.BrakingRatios, onlyRear.Arms.DrivingRatios));
assert(isequal(fcn_VD_dt14dofParameters(vehicle, RollCenterHeights=[0.1 0.2]).Arms.RollCenterHeights, [0.1; 0.2; 0.2; 0.1]));
assert(~any([car.Arms.BrakingRatios; car.Arms.DrivingRatios; car.Arms.RollCenterHeights]) && isequal(rmfield(withArms, 'Arms'), rmfield(car, 'Arms')));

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

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

assert(isequal(fcn_VD_dt14dofParameters(vehicleParameters, FigNum=-1), car));

% Make sure plot did NOT open up
assert(isempty(findall(groot, 'Type', 'figure')));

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

%% BUG
% (none yet)

%% Fail conditions
if 1==0

	%% Fails because the wheels weigh more than the car
	fcn_VD_dt14dofParameters(vehicleParameters, WheelMasses=400);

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
