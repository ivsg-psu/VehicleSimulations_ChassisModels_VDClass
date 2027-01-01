function vehicle = fcn_VD_fillTestCar2021(modelName, options)
%% fcn_VD_fillTestCar2021
% The 2021 test car: the parameters that the tests, the MATLAB vs Simulink
% comparisons and the demo of st5dof and dt7dof share. A made-up 1600 kg
% car, first written into those scripts in 2021. This function is its one
% home. For a real car use fcn_VD_brushModelParameters (2013 Prius).
%
% The two models count their wheels differently:
%   "dt7dof": four wheels, each value per wheel, in README C5's order
%             [FL; RL; RR; FR]
%   "st5dof": one "wheel" per axle, [front; rear], standing for both of
%             that axle's wheels: stiffnesses AND spin inertia are two
%             wheels' worth
%
% Where the numbers come from (there is no measured data for this car):
%   m, Izz, Re, a, b, L, d, h_cg, Iw (per wheel), contact_patch_length and
%             friction_ratio: as written in 2021, no source recorded
%   Ca        ESTIMATED 2026-12-23 (D275, Q368 A): 30000 and 35000 N/rad
%             per wheel are 7.6 and 8.9 per newton of static load (3924 N
%             per wheel); the 2013 Prius anchors here are 8 and 11. The
%             values until then, 95000 and 110000, were about three times
%             too stiff. The front to rear ratio, which sets the car's
%             balance, is kept
%   Cx        ESTIMATED 2026-12-23: twice Ca, as on normal tires (Sean
%             Brennan, D275). Until then 65000 N, less than Ca
%
% A limit to know: these wheels follow the road speed at the rate
% Re^2 Cx/(Iw U), 239 1/s at the rear at 25 m/s. One Runge-Kutta step of
% 0.01 s follows up to about 278 1/s, so below about 21.5 m/s use a
% smaller step or the solvers' Substeps.
%
% FORMAT:
%
%      vehicle = fcn_VD_fillTestCar2021(modelName, (FigNum=...))
%
% INPUTS:
%
%      modelName: "dt7dof" or "st5dof".
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips input checks (fast mode). There is no plot.
%      Default [].
%
% OUTPUTS:
%
%      vehicle: a structure of numbers, SI units, with fields m, Izz, Iw,
%      Re, a, L, b, d, h_cg, Ca, Cx, contact_patch_length, friction_ratio.
%      No drag or rolling resistance fields: both are off.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_fillTestCar2021
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillTestCar2021
%   % * First write (W154, Q368 A): one home for the car that 32 files each
%   %   held a copy of, with new tire stiffnesses
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillTestCar2021
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	modelName (1,1) string
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if ~flag_max_speed
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
else
	flag_check_inputs = 0;
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_check_inputs && ~any(modelName == ["dt7dof" "st5dof"])
	error('fcn_VD_fillTestCar2021:modelName', 'modelName must be "dt7dof" or "st5dof".');
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
vehicle = struct;
vehicle.m    = 1600; % mass (kg)
vehicle.Izz  = 2500; % yaw moment of inertia (kg m^2)
vehicle.Iw   = 1.2;  % spin moment of inertia of one wheel (kg m^2)
vehicle.Re   = 0.32; % effective radius of a wheel (m)
vehicle.a    = 1.3;  % length from front axle to CG (m)
vehicle.L    = 2.6;  % wheelbase (m)
vehicle.b    = 1.3;  % length from rear axle to CG (m)
vehicle.d    = 1.5;  % track width (m)
vehicle.h_cg = 0.42; % height of the CG (m)

corneringStiffnesses    = [30000; 35000]; % one wheel, front and rear (N/rad), estimated
longitudinalStiffnesses = 2*corneringStiffnesses; % one wheel (N), estimated
if modelName == "dt7dof"
	wheelIsRear = [1; 2; 2; 1]; % FL RL RR FR
	vehicle.Ca = corneringStiffnesses(wheelIsRear);
	vehicle.Cx = longitudinalStiffnesses(wheelIsRear);
else
	% Two wheels on each axle
	vehicle.Iw = 2*vehicle.Iw;
	vehicle.Ca = 2*corneringStiffnesses;
	vehicle.Cx = 2*longitudinalStiffnesses;
end
vehicle.contact_patch_length = 0.15; % the contact patch's full length (m)
vehicle.friction_ratio = 1; % sliding over static friction (no units)

%% Plot the results (for debugging)?
% Nothing to plot

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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

