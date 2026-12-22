% script_test_fcn_VD_dt7dofAligningMomentsBrush.m
% tests fcn_VD_dt7dofAligningMomentsBrush.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtAligningMomentBrush
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtAligningMomentBrush
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtAligningMomentBrush
%   % * Real cases (VDClass W001): no slip, linear range (Mz = l*Ca*alpha/3),
%   %   a value by hand, zero once saturated, rises then falls, bad
%   %   inputs. BUG case 90001: B001, not odd in the slip angle.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtAligningMomentBrush
%   % * B001 fixed (D055): BUG case 90001 replaced by TEST case 20005,
%   %   odd symmetry at 0.5, 2, 5 and 15 deg, and +54.9 N-m at 2 deg.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofAligningMomentsBrush
%   % * Renamed from script_test_fcn_VD_dtAligningMomentBrush (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofAligningMomentsBrush
%   % * TEST case 20006: a vehicle made by fcn_VD_brushModelParameters,
%   %   one patch length per wheel (B006)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofAligningMomentsBrush
%   % * B008 (D119): contact_patch_length is the full length and the
%   %   formula uses half of it; expected values by hand halved
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofAligningMomentsBrush
%   % * TEST case 20011: the moment with both slips against a sum over
%   %   the bristles, and against fcn_VD_tireBrush (W141)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - OLD-style vehicle structure (Ca, contact_patch_length, friction_ratio),
%   built by hand here (W006, W017). No FigNum: FAST cases wait for W007.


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

%% DEMO case: aligning moment of four cornering tires
figNum = 10001;
titleString = sprintf('DEMO case: aligning moment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
slipAngles = [2; 2; 1; 1]*pi/180;
aligningMoment = fcn_VD_dt7dofAligningMomentsBrush(slipAngles, [4500; 4500; 3500; 3500], 0.9*ones(4,1), vehicle);

% Check variable types and sizes
assert(isnumeric(aligningMoment));
assert(isequal(size(aligningMoment), [4 1]));

% Check variable values: positive slip angle, positive moment (it turns
% the wheel back toward its direction of travel), below the linear value
% (the trail at zero slip is a/3, a = contact_patch_length/2: B008, D119)
linearMoment = (vehicle.contact_patch_length/2)*vehicle.Ca*tan(slipAngles)/3;
assert(all(aligningMoment > 0));
assert(all(aligningMoment < linearMoment));


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: no slip, no moment; tiny slip: the linear value (l/2)*Ca*alpha/3
figNum = 20001;
titleString = sprintf('TEST case: no slip and linear range');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
assert(isequal(fcn_VD_dt7dofAligningMomentsBrush(zeros(4,1), 4000*ones(4,1), 0.9*ones(4,1), vehicle), zeros(4,1)));
smallSlip = 1E-5;
aligningMoment = fcn_VD_dt7dofAligningMomentsBrush(smallSlip*ones(4,1), 4000*ones(4,1), 0.9*ones(4,1), vehicle);
linearMoment = (vehicle.contact_patch_length/2)*vehicle.Ca*tan(smallSlip)/3;
assert(max(abs(aligningMoment - linearMoment)) < 1E-3*linearMoment);

%% TEST case: a value by hand, positive slip angle
figNum = 20002;
titleString = sprintf('TEST case: value by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
t = tan(2*pi/180); F = 0.9*4000;
a = 0.15/2;   % half the patch length (B008, D119)
Xi1 = a*60000*t/3; Xi2 = a*60000^2*t^2/3; Xi3 = (1/3)*a*60000^3*t^3/3; Xi4 = (1/27)*a*60000^4*t^4/3;
aligningMoment = fcn_VD_dt7dofAligningMomentsBrush(2*pi/180*ones(4,1), 4000*ones(4,1), 0.9*ones(4,1), vehicle);
assert(max(abs(aligningMoment - (Xi1 - Xi2/F + Xi3/F^2 - Xi4/F^3))) < 1E-9);

%% TEST case: the moment rises, peaks, and is zero once the whole patch slides
figNum = 20003;
titleString = sprintf('TEST case: rise, peak and saturation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
normalForce = 4000; friction = 0.9;
saturationSlip = atan(3*friction*normalForce/vehicle.Ca);   % whole patch slides here
slipGrid = linspace(0, 1.2*saturationSlip, 61)';
aligningMoment = nan(size(slipGrid));
for ith_slip = 1:numel(slipGrid)
	thisMoment = fcn_VD_dt7dofAligningMomentsBrush(slipGrid(ith_slip)*ones(4,1), normalForce*ones(4,1), friction*ones(4,1), vehicle);
	aligningMoment(ith_slip) = thisMoment(1);
end
[~, peakIndex] = max(aligningMoment);
assert(peakIndex > 1 && peakIndex < numel(slipGrid));
assert(all(aligningMoment(slipGrid >= saturationSlip)==0));

%% TEST case: the moment is odd in the slip angle (B001 fixed)
figNum = 20005;
titleString = sprintf('TEST case: odd in slip angle (B001)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Turning the other way only flips the sign of the moment, at every slip
% angle, below and above saturation (B001: before the fix, -2 deg gave
% -178.3 N-m instead of -54.9 N-m).
vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
for slipDeg = [0.5 2 5 15]
	positiveMoment = fcn_VD_dt7dofAligningMomentsBrush( slipDeg*pi/180*ones(4,1), 4000*ones(4,1), 0.9*ones(4,1), vehicle);
	negativeMoment = fcn_VD_dt7dofAligningMomentsBrush(-slipDeg*pi/180*ones(4,1), 4000*ones(4,1), 0.9*ones(4,1), vehicle);
	assert(max(abs(positiveMoment + negativeMoment)) < 1E-9);
end
positiveMoment = fcn_VD_dt7dofAligningMomentsBrush(2*pi/180*ones(4,1), 4000*ones(4,1), 0.9*ones(4,1), vehicle);
assert(abs(positiveMoment(1) - 54.9/2) < 0.05);   % 54.9 N-m before B008's fix halved a

%% TEST case: with wheel slip too, the moment is the sum over the bristles (W141)
figNum = 20011;
titleString = sprintf('TEST case: both slips, against a sum over the bristles (W141)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Each bristle of the patch is followed from the front edge to the rear: it
% grips until its force passes the static friction, then it slides. No
% formula from the function is used.
oneTire = ones(4,1);
bristleVehicle = struct('Ca', 32000, 'Cx', 73000, 'contact_patch_length', 0.18);
normalForce = 4000; friction = 0.8;
largestGap = 0;
for frictionRatio = [1 0.7]
	bristleVehicle.friction_ratio = frictionRatio;
	for slipAngle = [-0.15 -0.03 0.01 0.07 0.2]
		for wheelSlip = [-0.99 -0.3 -0.05 -0.01 0 0.03 0.2]
			moment = fcn_VD_dt7dofAligningMomentsBrush(slipAngle*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle, wheelSlip*oneTire);
			expected = fcn_INTERNAL_bristleMoment(slipAngle, wheelSlip, normalForce, friction, bristleVehicle);
			largestGap = max(largestGap, max(abs(moment - expected))/(normalForce*bristleVehicle.contact_patch_length));
			if frictionRatio==1   % the tire library's own code for the same equations
				libraryForces = fcn_VD_tireBrush([slipAngle wheelSlip], bristleVehicle.Ca, bristleVehicle.Cx, friction, normalForce, ...
					PatchLengths=bristleVehicle.contact_patch_length, FigNum=-1);
				assert(abs(moment(1) - libraryForces(3)) < 1E-9*normalForce);
			end
		end
	end
end
fprintf(1,'   largest gap to the bristle sum: %.1e of load x patch length\n', largestGap);
assert(largestGap < 1E-5);

% Zero wheel slip gives what leaving it out gives; a locked wheel slides, so no moment
pureMoment = fcn_VD_dt7dofAligningMomentsBrush(0.05*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle);
assert(max(abs(fcn_VD_dt7dofAligningMomentsBrush(0.05*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle, 0*oneTire) - pureMoment)) < 1E-9);
assert(all(fcn_VD_dt7dofAligningMomentsBrush(0.05*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle, -1*oneTire) == 0));
assert(all(fcn_VD_dt7dofAligningMomentsBrush(0*oneTire, normalForce*oneTire, friction*oneTire, bristleVehicle, 0*oneTire) == 0));

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
badCalls = { ...
	@() fcn_VD_dt7dofAligningMomentsBrush(zeros(2,1), ones(4,1), ones(4,1), vehicle); ...
	@() fcn_VD_dt7dofAligningMomentsBrush(zeros(4,1), ones(3,1), ones(4,1), vehicle); ...
	@() fcn_VD_dt7dofAligningMomentsBrush(zeros(4,1), ones(4,1), ones(4,1))};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end

%% TEST case: a vehicle from the parameter file (one patch length per wheel)
figNum = 20006;
titleString = sprintf('TEST case: a vehicle from fcn_VD_brushModelParameters (B006)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The builder gives one contact-patch length and stiffness per wheel
% (B006: the formula used to multiply as if the patch length were one
% number, and stopped with a size error)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
builtVehicle = fcn_VD_brushModelParameters(loadedVehicle.vehicleParameters, Model="dt7dof", FigNum=-1);
assert(numel(builtVehicle.contact_patch_length) == 4);
slipAngles = [2; -2; 1; -1]*pi/180;
normalForces = [4500; 4300; 3500; 3300];
aligningMoment = fcn_VD_dt7dofAligningMomentsBrush(slipAngles, normalForces, 0.9*ones(4,1), builtVehicle);
assert(isequal(size(aligningMoment), [4 1]) && all(isfinite(aligningMoment)));
% Each wheel gives what it gives alone, with its own patch length and stiffness
for ith_wheel = 1:4
	oneWheel = struct('Ca', builtVehicle.Ca(ith_wheel), 'friction_ratio', builtVehicle.friction_ratio, ...
		'contact_patch_length', builtVehicle.contact_patch_length(ith_wheel));
	oneMoment = fcn_VD_dt7dofAligningMomentsBrush(slipAngles(ith_wheel)*ones(4,1), normalForces(ith_wheel)*ones(4,1), ...
		0.9*ones(4,1), oneWheel);
	assert(abs(aligningMoment(ith_wheel) - oneMoment(1)) < 1E-9*max(1, abs(oneMoment(1))));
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

% (none: the function has no FigNum yet; see TO-DO)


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

% (B001, the moment not odd in the slip angle, was fixed 2026_12_04; its
% guard is now TEST case 20005.)

%% Fail conditions
if 1==0
	% Two slip angles for four wheels errors
	fcn_VD_dt7dofAligningMomentsBrush(zeros(2,1), ones(4,1), ones(4,1), ...
		struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1));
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

%% fcn_INTERNAL_bristleMoment
function moment = fcn_INTERNAL_bristleMoment(slipAngle, wheelSlip, normalForce, staticFriction, vehicle)
% The aligning moment of one tire, bristle by bristle (midpoint sum)
numberOfBristles = 20000;
a = vehicle.contact_patch_length/2;
x = a - (2*a/numberOfBristles)*((1:numberOfBristles)' - 0.5);   % front edge to rear edge
sigma = [wheelSlip tan(slipAngle)]/(1 + wheelSlip);
bristleStiffnesses = [vehicle.Cx vehicle.Ca]/(2*a^2);           % N/m^2
pressure = 3*normalForce/(4*a)*(1 - (x/a).^2);                  % N/m
elastic = (a - x).*(bristleStiffnesses.*sigma);                 % N/m, x and y
isSliding = cummax(sqrt(sum(elastic.^2, 2)) > staticFriction*pressure);
sliding = vehicle.friction_ratio*staticFriction*pressure.*(sigma/norm(sigma));
lateralForce = elastic(:,2);
lateralForce(isSliding) = sliding(isSliding, 2);
moment = -sum(x.*lateralForce)*(2*a/numberOfBristles);   % ISO: the ground's lateral force is negative for a positive slip angle
end % Ends fcn_INTERNAL_bristleMoment
