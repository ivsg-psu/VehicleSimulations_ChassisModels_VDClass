% script_test_fcn_VD_maneuverEnvelopesCorrectForCurve.m
% tests fcn_VD_maneuverEnvelopesCorrectForCurve.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesCorrectForCurve
%   % * First write (W159, D296, D297)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesCorrectForCurve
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

%% DEMO case: the envelope on a 150 m bend, without a new simulation
figNum = 10001;
titleString = sprintf('DEMO case: on a 150 m bend');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);   % one speed, m/s
times = (0:0.01:2)';                                                              % how far ahead, s
fprintf(1,'Making a table of corrections (a few seconds)...\n');
turnTable = fcn_VD_maneuverEnvelopesTurnTable(capability, times, vehicleParameters);
envelope = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 1/150, FigNum=figNum);   % 1/150: a left bend of 150 m radius

% Check variable types
assert(isstruct(envelope));

% Check variable sizes
assert(isequal(size(envelope.Poses), [201 3 21]));
assert(isequal(size(envelope.EndPoses), [21 3]));

% Check variable values
assert(1/150==envelope.Curvature);
assert(all(envelope.EndPoses(:,2) > turnTable.BaseEnvelope.EndPoses(:,2)));   % already turning left: every path ends further left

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

%% TEST case: looked up against simulated, at turns the table does not hold
% The design note's section 2.6 found at most 0.05 m at 55 mph
figNum = 20001;
titleString = sprintf('TEST case: looked up against st5dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

steeringMiddles = turnTable.StoredSteering(1:end-1) + diff(turnTable.StoredSteering)/2;    % the worst places: halfway
testCurvatures = interp1(turnTable.CurveSteering, turnTable.CurveCurvatures, steeringMiddles);
testCurvatures = [testCurvatures -testCurvatures(4)];                                      % and one right turn
largestCorrected = 0;
largestUncorrected = 0;
for ith_curve = 1:numel(testCurvatures)
	steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, capability.Speed, testCurvatures(ith_curve));
	steering = fcn_VD_maneuverEnvelopesPrimitives(capability, times, PresentSteering=steadyTurn.Steering);
	lookedUp = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, testCurvatures(ith_curve));
	for ith_maneuver = [1 6 11 16 21]
		states = fcn_VD_st5dofRK4(steadyTurn.InitialStates, 0.01, [0 2], ...
			[times steering(:,ith_maneuver) repmat([steadyTurn.FrontTorque 0], numel(times), 1)], vehicleParameters, FrictionCoefficient=0.75);
		% The table starts with the car moving along +X, so turn the simulated path the same way
		noseToRoad = atan2(steadyTurn.InitialStates(2), steadyTurn.InitialStates(1));
		simulated = fcn_VD_maneuverEnvelopesTransform(states(:,6:8), [0 0 -noseToRoad]);
		largestCorrected = max(largestCorrected, max(vecnorm(lookedUp.Poses(:,1:2,ith_maneuver) - simulated(:,1:2), 2, 2)));
		largestUncorrected = max(largestUncorrected, max(vecnorm(turnTable.BaseEnvelope.Poses(:,1:2,ith_maneuver) - simulated(:,1:2), 2, 2)));
	end
end
fprintf(1,'   largest position error: %.3f m looked up, %.3f m without the correction\n', largestCorrected, largestUncorrected);
assert(largestCorrected < 0.07);
assert(largestUncorrected > 1);

%% TEST case: straight ahead changes nothing
figNum = 20002;
titleString = sprintf('TEST case: straight ahead');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

straight = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 0);
assert(max(abs(straight.Poses - turnTable.BaseEnvelope.Poses), [], 'all') < 1E-12);
assert(abs(straight.SweptArea - turnTable.BaseEnvelope.SweptArea) < 1E-9);

%% TEST case: right turns mirror left turns, and the table's tightest turn is included
figNum = 20003;
titleString = sprintf('TEST case: right turns, and the end of the table');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

tightest = turnTable.StoredCurvatures(end);
left = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, tightest);
right = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, -tightest);
assert(max(abs(right.Poses - left.Poses(:,:,end:-1:1).*[1 -1 -1]), [], 'all') < 1E-9);

%% TEST case: a turn outside the table stops with an error, also in fast mode; so do bad inputs
figNum = 20004;
titleString = sprintf('TEST case: outside the table, and bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 1.01*tightest), 'outsideTable'; ...
	@() fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, -1.01*tightest, FigNum=-1), 'outsideTable'; ...
	@() fcn_VD_maneuverEnvelopesCorrectForCurve(struct('a',1), 0), 'badTable'; ...
	@() fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, [0 0]), 'badCurvature'};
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

envelope = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 1/150, FigNum=[]);
assert(1/150==envelope.Curvature);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

fastEnvelope = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 1/150, FigNum=-1);
assert(isequal(fastEnvelope, envelope));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds: looking up and placing, against one simulated path
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	placed = fcn_VD_maneuverEnvelopesPlace(fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 1/150, FigNum=-1), [1 2 3], FigNum=-1);
end
lookUpTime = toc/Niterations;
inputs = [times steering(:,1) repmat([steadyTurn.FrontTorque 0], numel(times), 1)];
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
tic;
for ith_test = 1:5
	fcn_VD_st5dofRK4(steadyTurn.InitialStates, 0.01, [0 2], inputs, vehicle, FrictionCoefficient=0.75, FigNum=-1);
end
onePathTime = toc/5;
fprintf(1,'   all 21 paths looked up and placed: %.2f ms; simulating ONE path: %.1f ms\n', 1000*lookUpTime, 1000*onePathTime);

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
	% A turn tighter than the table holds
	fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 1/20);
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
