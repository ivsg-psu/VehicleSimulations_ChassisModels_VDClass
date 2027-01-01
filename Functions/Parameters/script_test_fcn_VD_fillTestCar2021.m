% script_test_fcn_VD_fillTestCar2021.m
% tests fcn_VD_fillTestCar2021.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_fillTestCar2021
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillTestCar2021
%   % * First write (W154)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillTestCar2021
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

fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: the car for the four-wheel model
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: the 2021 test car for dt7dof (no plot)\n',figNum);

% Input: the model that will use the car, "dt7dof" or "st5dof"
vehicle = fcn_VD_fillTestCar2021("dt7dof");
disp(vehicle);

assert(isstruct(vehicle));
assert(isequal(size(vehicle.Ca), [4 1]));
assert(isequal(size(vehicle.Cx), [4 1]));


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

fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: the wheels are in README C5's order, FL RL RR FR
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: wheel order\n',figNum);
fourWheels = fcn_VD_fillTestCar2021("dt7dof");
assert(fourWheels.Ca(1) == fourWheels.Ca(4) && fourWheels.Ca(2) == fourWheels.Ca(3)); % left as right
assert(fourWheels.Ca(2) > fourWheels.Ca(1)); % the rear tires are the stiffer ones: the car understeers

%% TEST case: st5dof's axles are two wheels each, spin inertia included
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: an axle is two wheels\n',figNum);
twoAxles = fcn_VD_fillTestCar2021("st5dof");
assert(isequal(twoAxles.Ca, 2*fourWheels.Ca([1 2])));
assert(isequal(twoAxles.Cx, 2*fourWheels.Cx([1 2])));
assert(twoAxles.Iw == 2*fourWheels.Iw);
for fieldName = ["m" "Izz" "Re" "a" "b" "L" "d" "h_cg" "contact_patch_length" "friction_ratio"]
	assert(twoAxles.(fieldName) == fourWheels.(fieldName));
end
assert(abs(fourWheels.a + fourWheels.b - fourWheels.L) < 1E-12);

%% TEST case: the tires are normal ones (W154)
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: stiffnesses of normal tires\n',figNum);
% Twice as stiff lengthwise as sideways, and about as stiff for their load
% as the 2013 Prius's (cornering coefficients 8 and 11 per rad)
staticLoad = fourWheels.m*9.81/4; % N, the CG is midway between the axles
assert(isequal(fourWheels.Cx, 2*fourWheels.Ca));
assert(all(fourWheels.Ca/staticLoad > 6 & fourWheels.Ca/staticLoad < 12));

%% TEST case: at 25 m/s one Runge-Kutta step of 0.01 s can follow the wheels' spin
figNum = 20004;
fprintf(1,'Figure %.0f: TEST case: the wheels do not ring at 25 m/s\n',figNum);
rungeKuttaLimit = 2.785; % classic Runge-Kutta is stable up to rate x step = 2.785
for thisVehicle = [fourWheels twoAxles]
	spinRates = thisVehicle.Re^2*thisVehicle.Cx/(thisVehicle.Iw*25); % 1/s
	assert(all(spinRates*0.01 < rungeKuttaLimit));
end

%% TEST case: only numbers, so Simulink takes the structure as a parameter
figNum = 20005;
fprintf(1,'Figure %.0f: TEST case: every field is a number\n',figNum);
assert(all(structfun(@isnumeric, fourWheels)) && all(structfun(@isnumeric, twoAxles)));

%% TEST case: a wrong model name stops with a clear error
figNum = 20006;
fprintf(1,'Figure %.0f: TEST case: clear error\n',figNum);
errorID = '';
try
	fcn_VD_fillTestCar2021("st2dof");
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_fillTestCar2021:modelName'));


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
% Figures start with 8 (8XXXXXX: FAST cases)



%% Basic fast mode: the same answer
figNum = 80001;
fprintf(1,'Figure %.0f: FAST mode\n',figNum);
assert(isequal(fcn_VD_fillTestCar2021("st5dof", FigNum=-1), fcn_VD_fillTestCar2021("st5dof")));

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

%% BUG

%% Fail conditions
if 1==0
	% Not a model this car is for
	fcn_VD_fillTestCar2021("st2dof");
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
