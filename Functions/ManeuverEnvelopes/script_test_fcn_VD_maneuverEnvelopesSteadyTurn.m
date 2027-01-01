% script_test_fcn_VD_maneuverEnvelopesSteadyTurn.m
% tests fcn_VD_maneuverEnvelopesSteadyTurn.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesSteadyTurn
%   % * First write (W159, D296, D297)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesSteadyTurn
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

%% DEMO case: the steering that holds a turn, up to near the grip limit
figNum = 10001;
titleString = sprintf('DEMO case: steering that holds a turn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
speed = 55*0.44704;                     % m/s (55 mph)
curvatures = [0; 1/300; 1/150; 1/90];   % 1/m: straight, then three left turns
steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, curvatures, FrictionCoefficient=0.75, FigNum=figNum);

% Check variable types
assert(isstruct(steadyTurn));

% Check variable sizes
assert(isequal(size(steadyTurn.Steering), [4 1]));
assert(isequal(size(steadyTurn.FrontTorque), [4 1]));
assert(isequal(size(steadyTurn.InitialStates), [4 8]));

% Check variable values
assert(abs(steadyTurn.Steering(1)) < 1E-9);          % straight: no steering
assert(all(diff(steadyTurn.Steering) > 0));          % tighter: more steering
assert(all(diff(steadyTurn.FrontTorque) > 0));       % tighter: more drag to overcome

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

%% TEST case: a car started this way, left alone, stays on its circle and keeps its speed
figNum = 20001;
titleString = sprintf('TEST case: stays on its circle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

times = (0:0.01:2)';
for ith_turn = 2:4
	inputs = [times repmat([steadyTurn.Steering(ith_turn) steadyTurn.FrontTorque(ith_turn) 0], numel(times), 1)];
	states = fcn_VD_st5dofRK4(steadyTurn.InitialStates(ith_turn,:), 0.01, [0 2], inputs, vehicleParameters, FrictionCoefficient=0.75);
	% The circle's center is one radius to the left of the CG's velocity
	radius = 1/curvatures(ith_turn);
	slip = atan2(states(1,2), states(1,1));
	center = radius*[-sin(slip) cos(slip)];
	offCircle = max(abs(hypot(states(:,6)-center(1), states(:,7)-center(2)) - radius));
	fprintf(1,'   radius %.0f m: off the circle by at most %.4f m, speed changes %.4f m/s\n', radius, offCircle, states(end,1)-speed);
	assert(offCircle < 0.02);
	assert(abs(states(end,1) - speed) < 0.01);
end

%% TEST case: a right turn is the mirror image of the left turn
figNum = 20002;
titleString = sprintf('TEST case: right turn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

rightTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, -curvatures);
assert(max(abs(rightTurn.Steering + steadyTurn.Steering)) < 1E-9);
assert(max(abs(rightTurn.InitialStates(:,2:3) + steadyTurn.InitialStates(:,2:3)), [], 'all') < 1E-9);
assert(max(abs(rightTurn.FrontTorque - steadyTurn.FrontTorque)) < 1E-6);

%% TEST case: in a gentle turn the tires are nearly linear, so the textbook steering holds
% steering = L*curvature + understeer gradient*sideways acceleration
figNum = 20003;
titleString = sprintf('TEST case: textbook steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = fcn_VD_brushModelParameters(vehicleParameters);
gentleCurvature = 0.01*9.81/speed^2;     % 0.01 g
gentleTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, gentleCurvature);
understeerGradient = vehicle.m*(vehicle.b/vehicle.Ca(1) - vehicle.a/vehicle.Ca(2))/vehicle.L;
textbookSteering = (vehicle.L + understeerGradient*speed^2)*gentleCurvature;
fprintf(1,'   0.01 g: steering %.6f rad, textbook %.6f rad\n', gentleTurn.Steering, textbookSteering);
assert(abs(gentleTurn.Steering/textbookSteering - 1) < 0.03);

%% TEST case: a turn beyond the tires' grip, and bad inputs, stop with an error
figNum = 20004;
titleString = sprintf('TEST case: too tight, and bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, 1.05*0.75*9.81/speed^2), 'noSteadyTurn'; ...
	@() fcn_VD_maneuverEnvelopesSteadyTurn(1, speed, 0), 'badVehicle'; ...
	@() fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, 0, 0), 'badSpeed'; ...
	@() fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, [0 0.001]), 'badCurvatures'; ...
	@() fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, 0, FrictionCoefficient=0), 'badFriction'};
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

fastTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, curvatures, FigNum=[]);
assert(isequal(fastTurn, steadyTurn));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

fastTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, curvatures, FigNum=-1);
assert(isequal(fastTurn, steadyTurn));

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
	% A turn the tires cannot hold
	fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, 1/50);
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
