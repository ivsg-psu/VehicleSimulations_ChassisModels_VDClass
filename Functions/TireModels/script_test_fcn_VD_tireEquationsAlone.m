% script_test_fcn_VD_tireEquationsAlone.m
% tests fcn_VD_tireEquationsAlone.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireEquationsAlone
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireEquationsAlone
%   % * First write (W143)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireEquationsAlone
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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: the brush tire's equations, two slips at once
figNum = 10001;
titleString = sprintf('DEMO case: the brush tire''s equations alone');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');

% Inputs: the tire model; the load on the tire [N]; the road's friction;
% the tire's parameters; the figure
brushEquations = fcn_VD_tireEquationsAlone('brush', 4086, 0.75, vehicleParameters.TireFront, FigNum=figNum);

% Inputs: the slip angles [rad]; the slip ratios (braking is negative)
tireForces = brushEquations([0.05; 0.10], [0; -0.1]);

% Check variable types, sizes and signs (ISO)
assert(isa(brushEquations, 'function_handle'));
assert(isequal(size(tireForces), [2 3]));
assert(all(tireForces(:,2) < 0) && tireForces(1,1) == 0 && tireForces(2,1) < 0);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));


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

%% TEST case: the same forces and moment as the library, any slips, loads and frictions
figNum = 20001;
titleString = sprintf('TEST case: against fcn_VD_tireModel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% If this fails, one of the two copies of the equations was changed alone
randomStream = RandStream('mt19937ar', 'Seed', 143);
numberOfSlips = 300;
slipAngles = [0; 0; 0.1; 0.8*(rand(randomStream, numberOfSlips, 1) - 0.5)];
slipRatios = [0; -0.1; 0; -0.98 + 1.98*rand(randomStream, numberOfSlips, 1)];   % locked wheel to spinning
oneEach = ones(size(slipAngles));
for modelName = ["magicFormula" "brush"]
	for tireParameters = [vehicleParameters.TireFront vehicleParameters.TireRear]
		for normalForce = [2000 4086 6500]
			for friction = [0.3 0.75 1]
				equationsHere = fcn_VD_tireEquationsAlone(modelName, normalForce, friction, tireParameters);
				libraryForces = fcn_VD_tireModel(modelName, [slipAngles slipRatios], normalForce*oneEach, friction, tireParameters, FigNum=-1);
				largestGap = max(abs(equationsHere(slipAngles, slipRatios) - libraryForces), [], 'all');
				assert(largestGap < 1E-9*normalForce, '%s differs from the library by %.3g N at Fz %.0f N, friction %.2f', ...
					modelName, largestGap, normalForce, friction);
			end
		end
	end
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

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum and FigNum=-1\n',figNum);
figure(figNum); close(figNum);

slowEquations = fcn_VD_tireEquationsAlone('magicFormula', 4086, 0.75, vehicleParameters.TireFront, FigNum=[]);
fastEquations = fcn_VD_tireEquationsAlone('magicFormula', 4086, 0.75, vehicleParameters.TireFront, FigNum=-1);
assert(isequal(slowEquations(0.05, -0.05), fastEquations(0.05, -0.05)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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

% close all;

%% BUG

%% Fail conditions
if 1==0
	%% A model that is not one of the two
	fcn_VD_tireEquationsAlone('dugoff', 4086, 0.75, vehicleParameters.TireFront);

	%% No load
	fcn_VD_tireEquationsAlone('brush', 0, 0.75, vehicleParameters.TireFront);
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
