% script_test_fcn_VD_maneuverEnvelopesSimulate.m
% tests fcn_VD_maneuverEnvelopesSimulate.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_maneuverEnvelope
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelope
%   % * First write (W040 step 5)
%   % * st2dof tests 20004, 20005 (W040 step 8)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesSimulate
%   % * Renamed from script_test_fcn_VD_maneuverEnvelope (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesSimulate
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesSimulate
%   % * Expected values moved with the cornering coefficients of D209
%   %   (8 front, 11 rear; Q252 A: the whole vehicle)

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

%% DEMO case: the Prius at 55 mph, 2 s ahead
figNum = 10001;
titleString = sprintf('DEMO case: Prius at 55 mph');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);
times = (0:0.01:2)';
steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times);
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories, FigNum=figNum);

% Check variable types
assert(isstruct(envelope));

% Check variable sizes
assert(isequal(size(envelope.Poses), [numel(times) 3 21]));
assert(isequal(size(envelope.EndPoses), [21 3]));
assert(size(envelope.OutlinePath,2)==2);

% Check variable values
assert(abs(envelope.EndPoses(11,1) - 55*0.44704*2) < 1E-9);           % the straight one: U t
assert(abs(envelope.EndPoses(11,2)) < 1E-12);
assert(max(abs(envelope.EndPoses(:,2) + flipud(envelope.EndPoses(:,2)))) < 1E-9);   % left-right mirror
assert(envelope.SweptArea > 0);
fprintf(1,'   end points span %.2f m sideways; swept area %.1f m^2\n', ...
	max(envelope.EndPoses(:,2)) - min(envelope.EndPoses(:,2)), envelope.SweptArea);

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

%% TEST case: constant arcs equal fcn_VD_forwardReachabilityTreeRK4 (one loop per arc)
figNum = 20001;
titleString = sprintf('TEST case: same as the reachability tree');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testVehicle = struct('L', 2.70, 'U', 10);
capability = fcn_VD_maneuverEnvelopesCapability(testVehicle, testVehicle.U);
deltaT = 0.01;
times = (0:deltaT:3)';
[steeringHistories, targetSteering] = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=9, Shape="constant");
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, steeringHistories);

treeTrajectories = fcn_VD_forwardReachabilityTreeRK4([0 0 0], deltaT, [0 3], targetSteering', testVehicle, 1, -1);
Ntimes = numel(times);
largestDifference = 0;
for ith_arc = 1:numel(targetSteering)
	rows = (ith_arc-1)*(Ntimes+1) + (1:Ntimes);     % each arc, then one NaN row
	largestDifference = max(largestDifference, max(abs(treeTrajectories(rows,:) - envelope.Poses(:,:,ith_arc)), [], 'all'));
end
fprintf(1,'   largest difference from the tree: %.3g\n', largestDifference);
assert(largestDifference < 1E-9);

%% TEST case: a constant arc ends where the circle says
figNum = 20002;
titleString = sprintf('TEST case: circle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Leftmost arc: radius R = L / tan(delta); after time t the heading is
% U t / R and the position is (R sin(heading), R (1 - cos(heading))).
radius = testVehicle.L/tan(targetSteering(end));
heading = testVehicle.U*times(end)/radius;
expectedEnd = [radius*sin(heading), radius*(1-cos(heading)), heading];
assert(max(abs(envelope.EndPoses(end,:) - expectedEnd)) < 1E-6);

%% TEST case: a slower steering rate shrinks the envelope
figNum = 20003;
titleString = sprintf('TEST case: 30 deg/s vs 3 deg/s at 55 mph');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

times = (0:0.01:2)';
speed55 = 55*0.44704;
capabilityFast = fcn_VD_maneuverEnvelopesCapability(testVehicle, speed55);
capabilitySlow = fcn_VD_maneuverEnvelopesCapability(testVehicle, speed55, MaxSteeringRate=3*pi/180);
envelopeFast = fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, fcn_VD_maneuverEnvelopesPrimitives(capabilityFast, times));
envelopeSlow = fcn_VD_maneuverEnvelopesSimulate(capabilitySlow, times, fcn_VD_maneuverEnvelopesPrimitives(capabilitySlow, times));
envelopeArcs = fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, fcn_VD_maneuverEnvelopesPrimitives(capabilityFast, times, Shape="constant"));
sidewaysFast = max(envelopeFast.EndPoses(:,2));
sidewaysSlow = max(envelopeSlow.EndPoses(:,2));
sidewaysArcs = max(envelopeArcs.EndPoses(:,2));
fprintf(1,'   sideways reach in 2 s: arcs %.2f m, 30 deg/s %.2f m, 3 deg/s %.2f m\n', sidewaysArcs, sidewaysFast, sidewaysSlow);
fprintf(1,'   swept area:            arcs %.1f m^2, 30 deg/s %.1f m^2, 3 deg/s %.1f m^2\n', envelopeArcs.SweptArea, envelopeFast.SweptArea, envelopeSlow.SweptArea);
assert(sidewaysArcs > sidewaysFast && sidewaysFast > sidewaysSlow);
assert(envelopeArcs.SweptArea > envelopeFast.SweptArea && envelopeFast.SweptArea > envelopeSlow.SweptArea);

%% TEST case: st2dof, starting at V = 0, r = 0, equals fcn_VD_st2dofRK4 one run at a time
figNum = 20004;
titleString = sprintf('TEST case: st2dof matches fcn_VD_st2dofRK4');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capabilityPrius = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speed55);
times = (0:0.01:2)';
steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capabilityPrius, times, NumberOfPrimitives=5);
envelopeSt2dof = fcn_VD_maneuverEnvelopesSimulate(capabilityPrius, times, steeringHistories, Model="st2dof", VehicleParameters=vehicleParameters);
assert(isequal(size(envelopeSt2dof.LateralStates), [numel(times) 2 5]));
largestDifference = 0;
for ith_maneuver = 1:5
	oneRun = fcn_VD_st2dofRK4([0 0 0 0 0], 0.01, [0 2], [times steeringHistories(:,ith_maneuver)], vehicleParameters, speed55, -1);
	largestDifference = max(largestDifference, max(abs(oneRun(:,3:5) - envelopeSt2dof.Poses(:,:,ith_maneuver)), [], 'all'));
	largestDifference = max(largestDifference, max(abs(oneRun(:,1:2) - envelopeSt2dof.LateralStates(:,:,ith_maneuver)), [], 'all'));
end
fprintf(1,'   largest difference from fcn_VD_st2dofRK4: %.3g\n', largestDifference);
assert(largestDifference < 1E-9);

%% TEST case: st2dof vs kinematic bicycle at 55 mph
figNum = 20005;
titleString = sprintf('TEST case: st2dof vs kinematic');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capabilityPrius, times);
envelopeKinematic = fcn_VD_maneuverEnvelopesSimulate(capabilityPrius, times, steeringHistories);
envelopeSt2dof = fcn_VD_maneuverEnvelopesSimulate(capabilityPrius, times, steeringHistories, Model="st2dof", VehicleParameters=vehicleParameters);
fprintf(1,'   sideways reach in 2 s: kinematic %.2f m, st2dof %.2f m; area %.1f vs %.1f m^2\n', ...
	max(envelopeKinematic.EndPoses(:,2)), max(envelopeSt2dof.EndPoses(:,2)), envelopeKinematic.SweptArea, envelopeSt2dof.SweptArea);
% Same straight maneuver; mirror image; the tires cut the reach, to between
% a third and all of the kinematic one (about 0.47 at 8 and 11 per rad, D209)
assert(abs(envelopeSt2dof.EndPoses(11,2)) < 1E-12);
assert(max(abs(envelopeSt2dof.EndPoses(:,2) + flipud(envelopeSt2dof.EndPoses(:,2)))) < 1E-9);
reachRatio = max(envelopeSt2dof.EndPoses(:,2))/max(envelopeKinematic.EndPoses(:,2));
assert(reachRatio > 1/3 && reachRatio <= 1);

%% TEST case: bad inputs stop with an error
figNum = 20006;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesSimulate(struct('a',1), times, zeros(numel(times),3)); ...
	@() fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times', zeros(numel(times),3)); ...
	@() fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, zeros(numel(times)-1,3)); ...
	@() fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, zeros(numel(times),3), Model="dt7dof"); ...
	@() fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, zeros(numel(times),3), Model="st2dof")};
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

steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capabilityFast, times);

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

envelope = fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, steeringHistories, FigNum=[]);
assert(isequal(size(envelope.EndPoses), [21 3]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

envelope = fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, steeringHistories, FigNum=-1);
assert(isequal(size(envelope.EndPoses), [21 3]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;
tic;
for ith_test = 1:Niterations
	envelope = fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, steeringHistories, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	envelope = fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, steeringHistories, FigNum=-1);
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
	% Steering with the wrong number of rows
	fcn_VD_maneuverEnvelopesSimulate(capabilityFast, times, zeros(numel(times)-1,3));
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
