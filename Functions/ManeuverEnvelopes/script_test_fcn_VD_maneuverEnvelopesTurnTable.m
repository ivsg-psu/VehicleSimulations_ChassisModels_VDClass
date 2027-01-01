% script_test_fcn_VD_maneuverEnvelopesTurnTable.m
% tests fcn_VD_maneuverEnvelopesTurnTable.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesTurnTable
%   % * First write (W159, D296, D297)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesTurnTable
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: a table for the 2013 Prius at 55 mph
figNum = 10001;
titleString = sprintf('DEMO case: a table at 55 mph');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);   % one speed, m/s
times = (0:0.01:2)';                                                              % how far ahead, s
fprintf(1,'Making a table of corrections (a few seconds)...\n');
turnTable = fcn_VD_maneuverEnvelopesTurnTable(capability, times, vehicleParameters, NumberOfPrimitives=11, FigNum=figNum);

% Check variable types
assert(isstruct(turnTable));

% Check variable sizes: 5 stored turns and straight ahead
assert(isequal(size(turnTable.Corrections), [201 3 11 6]));
assert(isequal(size(turnTable.StoredCurvatures), [1 6]));
assert(isequal(size(turnTable.BaseEnvelope.Poses), [201 3 11]));

% Check variable values
assert(all(turnTable.Corrections(:,:,:,1)==0, 'all'));       % straight: no correction
assert(all(abs(turnTable.Corrections(1,1:2,:,:)) < 1E-12, 'all'));   % the start does not move
firstSteps = turnTable.BaseEnvelope.Poses(2,1:2,6) + squeeze(turnTable.Corrections(2,1:2,6,:))';
assert(all(abs(atan2(firstSteps(:,2), firstSteps(:,1))) < 0.005));    % every turn starts out along the road (+X)
assert(abs(turnTable.StoredCurvatures(end) - 0.93*0.75*9.81/capability.Speed^2) < 1E-12);
% Even steps in steering, so shorter and shorter steps in curvature
steeringSteps = diff(turnTable.StoredSteering);
assert(max(steeringSteps) - min(steeringSteps) < 0.02*mean(steeringSteps));
assert(all(diff(diff(turnTable.StoredCurvatures)) < 0));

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

%% TEST case: base path plus correction is the path st5dof drives, at a stored turn
figNum = 20001;
titleString = sprintf('TEST case: a stored turn against st5dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

ith_turn = 4;
ith_maneuver = 3;
steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, capability.Speed, turnTable.StoredCurvatures(ith_turn));
steering = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=11, PresentSteering=steadyTurn.Steering);
states = fcn_VD_st5dofRK4(steadyTurn.InitialStates, 0.01, [0 2], ...
	[times steering(:,ith_maneuver) repmat([steadyTurn.FrontTorque 0], numel(times), 1)], vehicleParameters, FrictionCoefficient=0.75);
% The table starts with the car moving along +X, so turn the simulated path the same way
noseToRoad = atan2(steadyTurn.InitialStates(2), steadyTurn.InitialStates(1));
simulated = fcn_VD_maneuverEnvelopesTransform(states(:,6:8), [0 0 -noseToRoad]);
base = turnTable.BaseEnvelope.Poses(:,:,ith_maneuver);
correction = turnTable.Corrections(:,:,ith_maneuver,ith_turn);
rebuilt = [base(:,1) + cos(base(:,3)).*correction(:,1) - sin(base(:,3)).*correction(:,2), ...
	base(:,2) + sin(base(:,3)).*correction(:,1) + cos(base(:,3)).*correction(:,2), base(:,3) + correction(:,3)];
largestDifference = max(abs(rebuilt - simulated), [], 'all');
fprintf(1,'   largest difference %.3g\n', largestDifference);
assert(largestDifference < 1E-6);

%% TEST case: the base envelope has the form the other functions need
figNum = 20002;
titleString = sprintf('TEST case: the base envelope can be placed and checked');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

placed = fcn_VD_maneuverEnvelopesPlace(turnTable.BaseEnvelope, [10 20 0.3]);
assert(isequal(placed.PlacedAt, [10 20 0.3]));
grownBox = fcn_VD_maneuverEnvelopesGrowObstacle([20 -0.1; 20.2 -0.1; 20.2 0.1; 20 0.1]);
flagBlocked = fcn_VD_maneuverEnvelopesBlocked(turnTable.BaseEnvelope, grownBox);
assert(flagBlocked(6));      % the straight path hits a box straight ahead

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesTurnTable(struct('a',1), times, vehicleParameters), 'badCapability'; ...
	@() fcn_VD_maneuverEnvelopesTurnTable(capability, [0; 0.01; 0.03], vehicleParameters), 'badTimes'; ...
	@() fcn_VD_maneuverEnvelopesTurnTable(capability, times, 1), 'badVehicle'; ...
	@() fcn_VD_maneuverEnvelopesTurnTable(capability, times, vehicleParameters, NumberOfTurns=0), 'badNumberOfTurns'; ...
	@() fcn_VD_maneuverEnvelopesTurnTable(capability, times, vehicleParameters, GripShare=1), 'badGripShare'};
for ith_call = 1:size(badCalls,1)
	errorFound = '';
	try
		badCalls{ith_call,1}();
	catch thisError
		errorFound = thisError.identifier;
	end
	assert(endsWith(errorFound, badCalls{ith_call,2}), 'Bad call %d gave "%s".', ith_call, errorFound);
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

shortTimes = (0:0.01:0.5)';
smallTable = fcn_VD_maneuverEnvelopesTurnTable(capability, shortTimes, vehicleParameters, NumberOfPrimitives=3, NumberOfTurns=2, FigNum=[]);
assert(isequal(size(smallTable.Corrections), [51 3 3 3]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

fastTable = fcn_VD_maneuverEnvelopesTurnTable(capability, shortTimes, vehicleParameters, NumberOfPrimitives=3, NumberOfTurns=2, FigNum=-1);
assert(isequal(fastTable, smallTable));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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
	% Times in unequal steps
	fcn_VD_maneuverEnvelopesTurnTable(capability, [0; 0.01; 0.03], vehicleParameters);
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
