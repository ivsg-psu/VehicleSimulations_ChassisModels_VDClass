% script_test_fcn_VD_maneuverEnvelopesSwerveTable.m
% tests fcn_VD_maneuverEnvelopesSwerveTable.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesSwerveTable
%   % * First write (W159, D299, D300)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesSwerveTable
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

%% DEMO case: a table of swerves up to 0.5 g, at 55 mph
figNum = 10001;
titleString = sprintf('DEMO case: a table of swerves');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);   % one speed, m/s
fprintf(1,'Making a small table of swerves (about 15 s)...\n');
swerveTable = fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, ...
	NumberOfTurns=2, Periods=[0.8 1.1 1.4 1.8 2.3 3], FigNum=figNum);   % a small one, to save time

% Check variable types
assert(isstruct(swerveTable));

% Check variable sizes: instants, [distance offset heading], periods, shares (with 0), turns (2 right, straight, 2 left)
assert(isequal(size(swerveTable.Paths), [71 3 6 5 5]));

% Check variable values
assert(isequal(swerveTable.AmplitudeShares, [0 0.25 0.5 0.75 1]));
assert(max(abs(swerveTable.Curvatures + fliplr(swerveTable.Curvatures))) < 1E-12);   % as many right turns as left
assert(all(diff(swerveTable.Paths(end,2,:,end,3)) > 0));                             % a longer period moves further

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

%% TEST case: within the limits, and at one of them
figNum = 20001;
titleString = sprintf('TEST case: acceleration and steering rate');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

steeringRates = 2*pi*swerveTable.FullAmplitudes./swerveTable.Periods';
assert(all(swerveTable.PeakAccelerations(:) <= 0.5 + 1E-9));
assert(all(steeringRates(:) <= capability.MaxSteeringRate + 1E-9));
atAcceleration = swerveTable.PeakAccelerations > 0.499;
atRate = steeringRates > capability.MaxSteeringRate - 1E-6;
assert(all(atAcceleration(:) | atRate(:)));
assert(any(atRate(:)));    % the shortest periods

%% TEST case: the swerve ends along the road again
figNum = 20002;
titleString = sprintf('TEST case: a true recovery');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Along the road: the last second's sideways movement is small
lastInstants = swerveTable.TimesAfter >= 0.5;
drift = range(swerveTable.Paths(lastInstants,2,:,:,:), 1)/(0.5*swerveTable.Speed);
fprintf(1,'   direction left over: at most %.4f rad\n', max(drift(:)));
assert(max(drift(:)) < 0.02);

%% TEST case: no swerve is no movement
figNum = 20003;
titleString = sprintf('TEST case: an amplitude share of 0');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(all(swerveTable.Paths(:,1:2,:,1,:)==0, 'all'));

%% TEST case: bad inputs
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesSwerveTable(struct('a',1), vehicleParameters), 'badCapability'; ...
	@() fcn_VD_maneuverEnvelopesSwerveTable(capability, struct('a',1)), 'badVehicle'; ...
	@() fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, AccelerationLimit=0.8), 'badAccelerationLimit'; ...
	@() fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, Periods=[2 1]), 'badPeriods'; ...
	@() fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, AmplitudeShares=[0.5 0.9]), 'badAmplitudeShares'; ...
	@() fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, NumberOfTurns=1.5), 'badNumberOfTurns'; ...
	@() fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, LargestTurn=1), 'badLargestTurn'};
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

tinyTable = fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, NumberOfTurns=1, Periods=[1 2], AmplitudeShares=1, FigNum=[]);
assert(isequal(size(tinyTable.Paths), [71 3 2 2 3]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

fastTable = fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, NumberOfTurns=1, Periods=[1 2], AmplitudeShares=1, FigNum=-1);
assert(isequal(fastTable, tinyTable));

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
	% A limit above the friction
	fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, AccelerationLimit=1);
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
