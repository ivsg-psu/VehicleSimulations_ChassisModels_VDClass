% script_test_fcn_VD_tireBrushStaticRatio.m
% tests fcn_VD_tireBrushStaticRatio.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireBrushStaticRatio
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushStaticRatio
%   % * First write (W138, D265)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushStaticRatio
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushStaticRatio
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

%% DEMO case: the static friction of one front tire of the Prius
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: the static friction of one front tire\n',figNum);

% Inputs: the tire's longitudinal stiffness over its sliding force; how far
% above the sliding force its braking peak should be
[staticRatio, speedScale, velocityExponent] = fcn_VD_tireBrushStaticRatio(73000/(0.75*4086), 1.15);

% Check the values: a static friction above the peak, and the two fixed numbers
assert(isscalar(staticRatio) && staticRatio > 1.15 && staticRatio < 1.3);
assert(speedScale == 0.5 && velocityExponent == 2);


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

%% TEST case: the braking force of the brush tire then peaks where asked
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: the peak, from the brush tire''s own force code\n',figNum);
slips = (-0.9:0.0005:0)';
noAngle = zeros(size(slips));
for stiffnessRatio = [15 24 45]
	for peakOverSliding = [1.05 1.15 1.3]
		[staticRatio, speedScale, velocityExponent] = fcn_VD_tireBrushStaticRatio(stiffnessRatio, peakOverSliding);
		% Sliding force 1 N: Cx = stiffnessRatio, mu Fz = 1
		frictions = 1 + (staticRatio - 1)*exp(-(abs(slips)/speedScale).^velocityExponent);
		forces = zeros(numel(slips), 1);
		for ith_slip = 1:2:numel(slips)-1
			rows = [ith_slip; ith_slip+1];
			pairForces = fcn_VD_tireBrushForces(noAngle(rows), slips(rows), [1; 1], frictions(rows), struct('Ca', [1; 1], 'Cx', stiffnessRatio*[1; 1]));
			forces(rows) = -pairForces(:,1);
		end
		assert(abs(max(forces) - peakOverSliding) < 1E-4);
	end
end

%% TEST case: no peak asked for; several tires at once
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: a peak of 1, and four tires\n',figNum);
assert(isequal(fcn_VD_tireBrushStaticRatio([20; 30], 1), [1; 1]));
fourRatios = fcn_VD_tireBrushStaticRatio([24; 45; 45; 24], 1.15);
assert(isequal(size(fourRatios), [4 1]) && fourRatios(1) == fourRatios(4) && fourRatios(2) == fourRatios(3) && fourRatios(1) ~= fourRatios(2));

%% TEST case: bad inputs stop with an error
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: bad inputs\n',figNum);
badCalls = {@() fcn_VD_tireBrushStaticRatio(-1, 1.15), 'badStiffness'; @() fcn_VD_tireBrushStaticRatio(24, 0.9), 'badPeak'; ...
	@() fcn_VD_tireBrushStaticRatio(1, 1.5), 'peakOutOfReach'};
for ith_bad = 1:size(badCalls, 1)
	stoppedWith = '';
	try
		badCalls{ith_bad,1}();
	catch badCall
		stoppedWith = badCall.identifier;
	end
	assert(strcmp(stoppedWith, ['fcn_VD_tireBrushStaticRatio:' badCalls{ith_bad,2}]));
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

%% Fast mode gives the same answer
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
assert(isequal(fcn_VD_tireBrushStaticRatio(24, 1.15, FigNum=-1), fcn_VD_tireBrushStaticRatio(24, 1.15)));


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
	%% A tire too soft for the peak asked for
	fcn_VD_tireBrushStaticRatio(1, 1.5);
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
