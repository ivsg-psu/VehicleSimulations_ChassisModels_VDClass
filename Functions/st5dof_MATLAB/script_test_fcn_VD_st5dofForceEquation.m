% script_test_fcn_VD_st5dofForceEquation.m
% tests fcn_VD_st5dofForceEquation.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_st5dofForceEquation
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofForceEquation
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofForceEquation
%   % * Real cases (VDClass W001): Newton's laws by hand, flat road with
%   %   no forces, bank and grade, wheel spin-up, steered front force,
%   %   bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofForceEquation
%   % * Calls functions by their new names (W043, D066)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - The function reads an OLD-style vehicle structure (fields m, Izz, a,
%   b, Re, Iw) and a road structure (bank_angle, grade); the cases below
%   build them by hand (W006, W017). Note: fcn_VD_st5dofLateralDynamics names
%   the yaw inertia Iz, this function Izz.
% - No FigNum (old positional form): FAST cases wait for W007.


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

%% DEMO case: accelerations of a cornering vehicle on a flat road
figNum = 10001;
titleString = sprintf('DEMO case: cornering on a flat road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
wheelForces = [200 3000; 100 2500];   % rows front/rear; columns [along the wheel, sideways], N
wheelTorques = [100; 20];             % N-m
steeringAngles = [0.05; 0];           % rad
acceleration = fcn_VD_st5dofForceEquation(wheelForces, wheelTorques, steeringAngles, vehicle, road);

% Check variable types and sizes: [ax; ay; yaw accel; front and rear wheel spin accel]
assert(isnumeric(acceleration));
assert(isequal(size(acceleration), [5 1]));

% Check variable values, by hand
bodyForces = fcn_VD_st5dofWheel2BodyCoordinates(wheelForces, steeringAngles);
assert(abs(acceleration(1) - sum(bodyForces(:,1))/1500) < 1E-12);
assert(abs(acceleration(2) - sum(bodyForces(:,2))/1500) < 1E-12);
assert(abs(acceleration(3) - (1.2*bodyForces(1,2) - 1.4*bodyForces(2,2))/2500) < 1E-12);
assert(max(abs(acceleration(4:5) - ([100; 20] - 0.3*[200; 100])/1.2)) < 1E-12);


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: no forces on a flat road: no acceleration
figNum = 20001;
titleString = sprintf('TEST case: no forces, flat road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
assert(isequal(fcn_VD_st5dofForceEquation(zeros(2,2), [0; 0], [0; 0], vehicle, road), zeros(5,1)));

%% TEST case: bank and grade add gravity's components
figNum = 20002;
titleString = sprintf('TEST case: bank and grade');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
g = 9.81;
acceleration = fcn_VD_st5dofForceEquation(zeros(2,2), [0; 0], [0; 0], vehicle, struct('bank_angle', 0.1, 'grade', 0));
assert(abs(acceleration(1)) < 1E-12);
assert(abs(acceleration(2) - g*sin(0.1)) < 1E-12);
acceleration = fcn_VD_st5dofForceEquation(zeros(2,2), [0; 0], [0; 0], vehicle, struct('bank_angle', 0, 'grade', 0.05));
assert(abs(acceleration(1) - (-g*sin(0.05))) < 1E-12);   % uphill slows the vehicle
assert(abs(acceleration(2)) < 1E-12);

%% TEST case: a wheel with torque and no road force spins up at T/Iw
figNum = 20003;
titleString = sprintf('TEST case: wheel spin-up');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
acceleration = fcn_VD_st5dofForceEquation(zeros(2,2), [60; 0], [0; 0], vehicle, road);
assert(abs(acceleration(4) - 60/1.2) < 1E-12);
assert(acceleration(5)==0);
% A road force that balances the torque (T = Re*Fx): no spin-up
acceleration = fcn_VD_st5dofForceEquation([200 0; 0 0], [60; 0], [0; 0], vehicle, road);
assert(abs(acceleration(4)) < 1E-12);

%% TEST case: steering turns the front force; the wheel's spin uses the force along the wheel
figNum = 20004;
titleString = sprintf('TEST case: steered front force');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
% A pure sideways front tire force, steered 90 degrees, pushes the car backward
acceleration = fcn_VD_st5dofForceEquation([0 1500; 0 0], [0; 0], [pi/2; 0], vehicle, road);
assert(abs(acceleration(1) - (-1)) < 1E-12);
assert(abs(acceleration(2)) < 1E-12);
assert(abs(acceleration(3)) < 1E-12);
assert(isequal(acceleration(4:5), [0; 0]));

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
badCalls = { ...
	@() fcn_VD_st5dofForceEquation(zeros(3,2), [0; 0], [0; 0], vehicle, road); ...
	@() fcn_VD_st5dofForceEquation(zeros(2,2), [0; 0; 0], [0; 0], vehicle, road); ...
	@() fcn_VD_st5dofForceEquation(zeros(2,2), [0; 0], [0; 0; 0], vehicle, road); ...
	@() fcn_VD_st5dofForceEquation(zeros(2,2), [0; 0], [0; 0], vehicle)};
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

% (none: the function has no FigNum yet; see TO-DO)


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
	% A missing road structure errors
	fcn_VD_st5dofForceEquation(zeros(2,2), [0; 0], [0; 0], ...
		struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2));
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
