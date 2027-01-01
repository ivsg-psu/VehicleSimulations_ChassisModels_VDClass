% script_test_fcn_VD_maneuverEnvelopesPlace.m
% tests fcn_VD_maneuverEnvelopesPlace.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_maneuverEnvelopePlace
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopePlace
%   % * First write (W040 step 6)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesPlace
%   % * Renamed from script_test_fcn_VD_maneuverEnvelopePlace (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesPlace
%   % * Section titles and header as in the IVSG template; same code (W189)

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

%% DEMO case: one envelope placed at three poses around a bend
figNum = 10001;
titleString = sprintf('DEMO case: placed three times');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 20);
times = (0:0.01:1.5)';
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, fcn_VD_maneuverEnvelopesPrimitives(capability, times));
bendRadius = 100;
for bendAngle = [0 pi/6 pi/3]
	vehiclePose = [bendRadius*sin(bendAngle), bendRadius*(1-cos(bendAngle)), bendAngle];
	placed = fcn_VD_maneuverEnvelopesPlace(envelope, vehiclePose, FigNum=figNum);
end

% Check variable types
assert(isstruct(placed));

% Check variable sizes
assert(isequal(size(placed.Poses), size(envelope.Poses)));

% Check variable values
assert(isequal(placed.PlacedAt, vehiclePose));
assert(abs(placed.SweptArea - envelope.SweptArea) < 1E-12);
assert(abs(polyarea(placed.OutlinePath(:,1), placed.OutlinePath(:,2)) - envelope.SweptArea) < 1E-6);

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

%% TEST case: placing equals re-simulating from that pose (design note 5.2), kinematic
figNum = 20001;
titleString = sprintf('TEST case: same as re-simulation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times);
Nmaneuvers = size(steeringHistories,2);
vehiclePose = [123.4 -56.7 2.2];
placed = fcn_VD_maneuverEnvelopesPlace(envelope, vehiclePose);
derivativeFunction = @(t, poses, steering) fcn_VD_kinematicBicycleDerivatives(poses, steering, capability.Speed, capability.Wheelbase, -1);
resimulated = fcn_VD_simulateRungeKutta(derivativeFunction, repmat(vehiclePose', 1, Nmaneuvers), times, ...
	Inputs=reshape(steeringHistories, numel(times), 1, Nmaneuvers), MultipleRuns=true);
largestDifference = max(abs(resimulated - placed.Poses), [], 'all');
fprintf(1,'   kinematic: largest difference, placed vs re-simulated: %.3g\n', largestDifference);
assert(largestDifference < 1E-9);

%% TEST case: the same for st2dof starting at V = 0, r = 0 (D044)
figNum = 20002;
titleString = sprintf('TEST case: same as re-simulation, st2dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

chosenColumns = [1 6 11];
envelopeSt2dof = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories(:,chosenColumns), Model="st2dof", VehicleParameters=vehicleParameters);
placed = fcn_VD_maneuverEnvelopesPlace(envelopeSt2dof, vehiclePose);
largestDifference = 0;
for ith_maneuver = 1:numel(chosenColumns)
	oneRun = fcn_VD_st2dofRK4([0 0 vehiclePose], 0.01, [0 1.5], [times steeringHistories(:,chosenColumns(ith_maneuver))], ...
		vehicleParameters, capability.Speed, -1);
	largestDifference = max(largestDifference, max(abs(oneRun(:,3:5) - placed.Poses(:,:,ith_maneuver)), [], 'all'));
end
fprintf(1,'   st2dof: largest difference, placed vs re-simulated: %.3g\n', largestDifference);
assert(largestDifference < 1E-9);

%% TEST case: placing at the origin changes nothing
figNum = 20003;
titleString = sprintf('TEST case: origin');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

placed = fcn_VD_maneuverEnvelopesPlace(envelope, [0 0 0]);
assert(max(abs(placed.Poses - envelope.Poses), [], 'all') < 1E-15);

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesPlace(struct('a',1), [0 0 0]); ...
	@() fcn_VD_maneuverEnvelopesPlace(envelope, [0 0]); ...
	@() fcn_VD_maneuverEnvelopesPlace(placed, [0 0 0])};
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

placed = fcn_VD_maneuverEnvelopesPlace(envelope, [1 2 3], FigNum=[]);
assert(isequal(placed.PlacedAt, [1 2 3]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

placed = fcn_VD_maneuverEnvelopesPlace(envelope, [1 2 3], FigNum=-1);
assert(isequal(placed.PlacedAt, [1 2 3]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	placed = fcn_VD_maneuverEnvelopesPlace(envelope, [1 2 3], FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	placed = fcn_VD_maneuverEnvelopesPlace(envelope, [1 2 3], FigNum=-1);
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
	% Placing an envelope that is already placed
	fcn_VD_maneuverEnvelopesPlace(placed, [0 0 0]);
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
