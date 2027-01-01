% script_test_fcn_VD_brushVehicleRK4.m
% tests fcn_VD_brushVehicleRK4.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushVehicleRK4
%   % * First write (W174, Q391 B)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushVehicleRK4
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

%% DEMO case: straight braking, with two and with four wheels
figNum = 10001;
titleString = sprintf('DEMO case: straight braking, with two and with four wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 0; 0.5 0 0; 0.6 0 -3000; 3 0 -3000];   % [t steering totalTorque]
[states2, t2, ~, results2] = fcn_VD_brushVehicleRK4('st5dof', [25 0 0 0 0 0], 0.01, [0 3], inputs, vehicleParameters, LoadTransfer="longitudinal", FigNum=figNum);
[states4, t4, ~, results4] = fcn_VD_brushVehicleRK4('dt7dof', [25 0 0 0 0 0], 0.01, [0 3], inputs, vehicleParameters, LoadTransfer="both", FigNum=figNum+1);
% The same car: without turning, the wheels of an axle do the same work
assert(isequal(t2, t4));
assert(size(states2,2)==8 && size(states4,2)==10);
assert(max(abs(states2(:,1) - states4(:,1))) < 1E-9);
assert(max(abs(results2.Acceleration(:,1) - results4.Acceleration(:,1))) < 1E-8);
assert(states2(end,1) < 25);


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

%% TEST case: the two models are this solver with their own name
figNum = 20001;
titleString = sprintf('TEST case: the two models are this solver with their own name');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 0; 1 0.03 -500; 2 -0.02 -500];
defaults = {"longitudinal", "both"}; modelNames = {'st5dof', 'dt7dof'};
for ith_model = 1:2
	shared = cell(1,4); frontDoor = cell(1,4);
	[shared{:}] = fcn_VD_brushVehicleRK4(modelNames{ith_model}, [25 0 0 0 0 0], 0.01, [0 2], inputs, vehicleParameters, LoadTransfer=defaults{ith_model}, FigNum=-1);
	[frontDoor{:}] = feval(['fcn_VD_' modelNames{ith_model} 'RK4'], [25 0 0 0 0 0], 0.01, [0 2], inputs, vehicleParameters, FigNum=-1);
	assert(isequaln(shared, frontDoor));
end

%% TEST case: a wrong load transfer name stops with an error (B021)
figNum = 20002;
titleString = sprintf('TEST case: a wrong load transfer name stops with an error (B021)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 0; 1 0 0];
badNames = {'st5dof', "both"; 'st5dof', "sideways"; 'dt7dof', "boht"};
for ith_name = 1:size(badNames,1)
	for fastMode = {[], -1}
		errorID = '';
		try
			feval(['fcn_VD_' badNames{ith_name,1} 'RK4'], [25 0 0 0 0 0], 0.01, [0 1], inputs, vehicleParameters, LoadTransfer=badNames{ith_name,2}, FigNum=fastMode{1});
		catch thisError
			errorID = thisError.identifier;
		end
		assert(strcmp(errorID, ['fcn_VD_' badNames{ith_name,1} 'RK4:loadTransfer']));
	end
end

%% TEST case: an unknown model stops with an error
figNum = 20003;
titleString = sprintf('TEST case: an unknown model stops with an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

errorID = '';
try
	fcn_VD_brushVehicleRK4('st2dof', [25 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], struct, LoadTransfer="none");
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_brushVehicleRK4:modelName'));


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



%% (fast mode is what the cases above run)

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
	% (none)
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
