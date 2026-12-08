% script_test_fcn_VD_dt7dofTireForcesBrush.m
% tests fcn_VD_dt7dofTireForcesBrush.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtTireForceBrush
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtTireForceBrush
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtTireForceBrush
%   % * Real cases (VDClass W001): no slip, linear range (F = -Ca*alpha,
%   %   F = Cx*s), signs (ISO), full sliding at mu*Fz, never above mu*Fz,
%   %   bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofTireForcesBrush
%   % * Renamed from script_test_fcn_VD_dtTireForceBrush (W043, D066)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - OLD-style vehicle structure (Ca, Cx), built by hand here (W006,
%   W017). No FigNum: FAST cases (and a force-vs-slip plot) wait for W007.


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

%% DEMO case: tire forces while cornering and braking
figNum = 10001;
titleString = sprintf('DEMO case: cornering and braking');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);   % cornering and longitudinal stiffness, N/rad and N
slipAngles = [2; 2; 1; 1]*pi/180;
wheelSlips = [-0.02; -0.02; 0; 0];
normalForces = [4500; 4500; 3500; 3500];
friction = 0.9*ones(4,1);
tireForce = fcn_VD_dt7dofTireForcesBrush(slipAngles, wheelSlips, normalForces, friction, vehicle);

% Check variable types and sizes: rows FL FR RL RR, columns [Fx Fy]
assert(isnumeric(tireForce));
assert(isequal(size(tireForce), [4 2]));

% Check variable values: braking gives negative Fx at the front; a
% positive slip angle gives a negative (rightward) Fy (ISO); no force is
% bigger than friction allows
assert(all(tireForce(1:2,1) < 0) && all(tireForce(3:4,1)==0));
assert(all(tireForce(:,2) < 0));
assert(all(sqrt(sum(tireForce.^2, 2)) <= friction.*normalForces + 1E-9));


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

%% TEST case: no slip, no force
figNum = 20001;
titleString = sprintf('TEST case: no slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
tireForce = fcn_VD_dt7dofTireForcesBrush(zeros(4,1), zeros(4,1), 4000*ones(4,1), 0.9*ones(4,1), vehicle);
assert(max(abs(tireForce), [], 'all') < 1E-9);

%% TEST case: tiny slips: linear range, F = -Ca*alpha and F = Cx*s
figNum = 20002;
titleString = sprintf('TEST case: linear range');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
smallSlip = 1E-5;
tireForce = fcn_VD_dt7dofTireForcesBrush(smallSlip*[1; 0; 1; 0], smallSlip*[0; 1; 0; 1], 4000*ones(4,1), 0.9*ones(4,1), vehicle);
assert(max(abs(tireForce([1 3],2) - (-vehicle.Ca*smallSlip))) < 1E-3*vehicle.Ca*smallSlip);
assert(max(abs(tireForce([2 4],1) - vehicle.Cx*smallSlip/(1 + smallSlip))) < 1E-3*vehicle.Cx*smallSlip);

%% TEST case: full sliding: the force is exactly mu*Fz, along the slip
figNum = 20003;
titleString = sprintf('TEST case: full sliding');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
normalForces = 4000*ones(4,1);
friction = [0.3; 0.5; 0.9; 1.0];
tireForce = fcn_VD_dt7dofTireForcesBrush(0.5*ones(4,1), zeros(4,1), normalForces, friction, vehicle);
assert(max(abs(sqrt(sum(tireForce.^2, 2)) - friction.*normalForces)) < 1E-6);
assert(max(abs(tireForce(:,1))) < 1E-9);   % pure cornering slip: no Fx

%% TEST case: over a grid of slips the force never exceeds mu*Fz
figNum = 20004;
titleString = sprintf('TEST case: friction limit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
largestRatio = 0;
for slipAngle = linspace(-0.3, 0.3, 13)
	for wheelSlip = linspace(-0.5, 0.5, 11)
		tireForce = fcn_VD_dt7dofTireForcesBrush(slipAngle*ones(4,1), wheelSlip*ones(4,1), 4000*ones(4,1), 0.8*ones(4,1), vehicle);
		largestRatio = max(largestRatio, max(sqrt(sum(tireForce.^2, 2))/(0.8*4000)));
	end
end
fprintf(1,'   largest |F|/(mu*Fz): %.6f\n', largestRatio);
assert(largestRatio <= 1 + 1E-9);

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
badCalls = { ...
	@() fcn_VD_dt7dofTireForcesBrush(zeros(2,1), zeros(4,1), ones(4,1), ones(4,1), vehicle); ...
	@() fcn_VD_dt7dofTireForcesBrush(zeros(4,1), zeros(4,1), ones(3,1), ones(4,1), vehicle); ...
	@() fcn_VD_dt7dofTireForcesBrush(zeros(4,1), zeros(4,1), ones(4,1), ones(4,1))};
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
	% Two slip angles for four wheels errors
	fcn_VD_dt7dofTireForcesBrush(zeros(2,1), zeros(4,1), ones(4,1), ones(4,1), struct('Ca', 60000, 'Cx', 80000));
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
