function [testCase, allCaseNames, allAmplitudesDegrees] = fcn_VD_fillStandardTestCase(caseName, options)
%% fcn_VD_fillStandardTestCase
% The ONE place where VDClass's standard simulation test cases are
% defined (README guideline D1). Every test that runs a vehicle model, and
% every MATLAB-vs-Simulink comparison, should get its inputs from here, so
% all models are tested on the same maneuvers.
%
% A standard test case is: a steering input over time, a forward speed, a
% vehicle (the 2013 Toyota Prius), a time step and a time span. The
% steering shapes come from fcn_VD_steeringFillTestCase; this function
% picks the standard settings for them and makes the random one (PRBS)
% repeatable.
%
% FORMAT:
%
%      [testCase, allCaseNames, allAmplitudesDegrees] = ...
%          fcn_VD_fillStandardTestCase(caseName, (AmplitudeDegrees=...), (FigNum=...))
%
% INPUTS:
%
%      caseName: one of the standard case names (text):
%          'zero'         : no steering at all (the vehicle drives straight)
%          'constant'     : a constant steering angle (a steady turn)
%          'singleSine'   : one period of a sine wave, starting at 1 s
%                           (like a lane change)
%          'repeatedSine' : a sine wave over the whole run
%          'PRBS'         : a pseudo-random binary sequence of steering
%                           steps between -Amplitude and +Amplitude. The
%                           random numbers are seeded, so every call gives
%                           the same sequence.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      AmplitudeDegrees: the steering amplitude, in degrees of road-wheel
%      angle. Default 3 (small, the linear range of the tires). The
%      standard amplitudes are 3, 20 and 25 degrees (allAmplitudesDegrees).
%      Ignored for 'zero'.
%
%      FigNum: a figure number to plot the steering input. -1 skips input
%      checks (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      testCase: a structure with fields
%          Name                 : e.g. 'singleSine, 3 deg'
%          CaseName             : the caseName given
%          AmplitudeDegrees     : the amplitude used
%          SteeringInputsVsTime : Nx2, [time in s, steering in rad]
%          U                    : forward speed, 20 m/s
%          DeltaT               : time step, 0.01 s
%          TimeInterval         : [0 4.5] s
%          VehicleParameters    : the 2013 Toyota Prius parameters
%
%      allCaseNames: 1x5 cell array of every standard case name, so a test
%      can loop over all of them.
%
%      allAmplitudesDegrees: [3 20 25], the standard amplitudes.
%
% DEPENDENCIES:
%
%      fcn_VD_steeringFillTestCase, fcn_VD_getStudentVehicle
%      Data/vehicleParameters_2013ToyotaPriusFour.mat (in the VDClass root)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_fillStandardTestCase
%     for a full test suite.
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardTestCase
%   % * First write (W055): the standard cases Sean listed on 2026-12-02
%   %   (zero, constant, single sine, repeated sine, PRBS; 3, 20 and 25
%   %   degrees; 20 m/s; the Prius), built on fcn_VD_steeringFillTestCase.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardTestCase
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - Add the standard PATHS for closed-loop tests (a corner at 10 m/s, a
%   lane change at 20 and 30 m/s), made with the Path library (W059, W050).

arguments
	caseName {mustBeTextScalar}
	options.AmplitudeDegrees (1,1) double = 3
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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EDIT HERE: the standard test cases (the one list, README D1)
allCaseNames = {'zero','constant','singleSine','repeatedSine','PRBS'};
allAmplitudesDegrees = [3 20 25];
standardSpeed = 20;            % forward speed U, in m/s
standardDeltaT = 0.01;         % time step, in s
standardTimeInterval = [0 4.5];% start and end time, in s
sineWavePeriod = 3;            % in s; a typical lane change takes 3 to 4 s
sineWaveStartTime = 1;         % in s, for singleSine
prbsMinDwell = 0.1;            % shortest time at one PRBS level, in s
prbsMaxDwell = 1;              % longest time at one PRBS level, in s
prbsSeed = 0;                  % so the PRBS sequence is always the same
vehicleFileName = 'vehicleParameters_2013ToyotaPriusFour.mat';
% End of EDIT HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

caseName = char(caseName);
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
if flag_check_inputs
	if ~any(strcmp(caseName, allCaseNames))
		error('fcn_VD_fillStandardTestCase:unknownCase', ...
			'Unknown caseName ''%s''. Expected one of: %s', caseName, strjoin(allCaseNames, ', '));
	end
	if ~isfinite(options.AmplitudeDegrees)
		error('fcn_VD_fillStandardTestCase:badAmplitude', 'AmplitudeDegrees must be a finite number.');
	end
end

flag_do_plots = ~isempty(options.FigNum) && ~flag_max_speed;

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
amplitude = options.AmplitudeDegrees;
simulationTimes = (standardTimeInterval(1):standardDeltaT:standardTimeInterval(2))';

switch caseName
	case 'zero'
		amplitude = 0;
		steeringInputsVsTime = fcn_VD_steeringFillTestCase(0, {0}, simulationTimes, -1);
	case 'constant'
		steeringInputsVsTime = fcn_VD_steeringFillTestCase(0, {amplitude}, simulationTimes, -1);
	case 'singleSine'
		steeringInputsVsTime = fcn_VD_steeringFillTestCase(1, {amplitude, sineWavePeriod, sineWaveStartTime}, simulationTimes, -1);
	case 'repeatedSine'
		steeringInputsVsTime = fcn_VD_steeringFillTestCase(3, {amplitude, sineWavePeriod}, simulationTimes, -1);
	case 'PRBS'
		% Seed the random numbers so the sequence repeats, then put the
		% caller's random-number state back (onCleanup runs even on error).
		oldRandomState = rng;
		cleanupObject = onCleanup(@() rng(oldRandomState)); %#ok<NASGU>
		rng(prbsSeed);
		steeringInputsVsTime = fcn_VD_steeringFillTestCase(2, {amplitude, -amplitude, prbsMinDwell, prbsMaxDwell}, simulationTimes, -1);
	otherwise
		error('fcn_VD_fillStandardTestCase:unknownCase', 'Unknown caseName ''%s''.', caseName);
end

% The vehicle: the Prius, from the Data folder of the VDClass root (two
% folders up from this file: Functions/VD_Utilities/..)
thisFolder = fileparts(mfilename('fullpath'));
rootFolder = fileparts(fileparts(thisFolder));
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(rootFolder,'Data',vehicleFileName), -1);

testCase = struct( ...
	'Name', sprintf('%s, %g deg', caseName, amplitude), ...
	'CaseName', caseName, ...
	'AmplitudeDegrees', amplitude, ...
	'SteeringInputsVsTime', steeringInputsVsTime, ...
	'U', standardSpeed, ...
	'DeltaT', standardDeltaT, ...
	'TimeInterval', standardTimeInterval, ...
	'VehicleParameters', vehicleParameters);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	axesHandle = gca(figHandle);
	hold(axesHandle, 'on');
	[xb, yb] = stairs(steeringInputsVsTime(:,1), steeringInputsVsTime(:,2)*180/pi);
	plot(axesHandle, xb, yb, '-', 'DisplayName', testCase.Name);
	legend(axesHandle, 'Interpreter','none');
	xlabel(axesHandle, 'Time [sec]');
	ylabel(axesHandle, 'Front steering input [deg]');
	grid(axesHandle, 'on');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n', st(1).name, st(1).file);
end

end % Ends main function
