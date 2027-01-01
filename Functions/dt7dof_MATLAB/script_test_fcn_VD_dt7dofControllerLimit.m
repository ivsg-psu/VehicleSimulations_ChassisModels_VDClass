% script_test_fcn_VD_dt7dofControllerLimit.m
% tests fcn_VD_dt7dofControllerLimit.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofControllerLimit
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofControllerLimit
%   % * First write (W135)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofControllerLimit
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

%% DEMO case: a controller with its own steering limit
fprintf(1,'Figure 10001: DEMO case: the controller''s own limit, or the default (no plot)\n');

% Inputs: the controller structure, and the name of the limit
controller = struct('look_ahead_distance', 20, 'steering_Pgain', 0.05, 'MaxSteeringAngle', 0.02);
steeringLimit = fcn_VD_dt7dofControllerLimit(controller, "MaxSteeringAngle");   % rad
driveLimit = fcn_VD_dt7dofControllerLimit(controller, "MaxDriveTorque");        % N-m, one wheel

assert(steeringLimit == 0.02);   % given
assert(driveLimit == 200);       % not given: the default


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

%% TEST case: the defaults are the limits of 2021
fprintf(1,'Figure 20001: TEST case: defaults (no plot)\n');
assert(fcn_VD_dt7dofControllerLimit(struct, "MaxSteeringAngle") == 30*pi/180);
assert(fcn_VD_dt7dofControllerLimit(struct, "MaxDriveTorque") == 200);
assert(fcn_VD_dt7dofControllerLimit(struct, "MaxBrakeTorque") == 400);

%% TEST case: MATLAB and Simulink stop at the same lower limits
fprintf(1,'Figure 20002: TEST case: lower limits, in both tools (no plot)\n');
limitedController = struct('MaxSteeringAngle', 0.02);   % rad; the drive needs 0.038
resultsMATLAB = fcn_VD_dt7dofPathFollowing("MATLAB", 4, Controller=limitedController);
resultsSimulink = fcn_VD_dt7dofPathFollowing("Simulink", 4, Controller=limitedController);
assert(max(abs(resultsMATLAB.Delta), [], 'all') == 0.02);
assert(max(abs(resultsSimulink.Delta), [], 'all') == 0.02);
for fieldName = ["Pose" "States" "Delta" "Alpha" "Kappa" "Fz" "Fx" "Fy"]
	assert(max(abs(resultsMATLAB.(fieldName) - resultsSimulink.(fieldName)), [], 'all') < fcn_VD_getTestTolerances('MATLABvsSimulink'));
end

%% TEST case: a wrong name or value stops with a clear error
fprintf(1,'Figure 20003: TEST case: clear errors (no plot)\n');
wrongCalls = {@() fcn_VD_dt7dofControllerLimit(struct, "MaxSpeed"), 'fcn_VD_dt7dofControllerLimit:limitName'; ...
	@() fcn_VD_dt7dofControllerLimit(struct('MaxDriveTorque', -5), "MaxDriveTorque"), 'fcn_VD_dt7dofControllerLimit:value'};
for ith_call = 1:size(wrongCalls,1)
	errorID = '';
	try
		wrongCalls{ith_call,1}();
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, wrongCalls{ith_call,2}));
end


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
fprintf(1,'Figure 80001: FAST mode\n');
assert(fcn_VD_dt7dofControllerLimit(controller, "MaxSteeringAngle", FigNum=-1) == 0.02);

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
	% Not a limit this function knows
	fcn_VD_dt7dofControllerLimit(struct, "MaxSpeed");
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

