function [wheelTorques, controllerStates, controllerOutputs] = fcn_VD_controllerSubsystemABSSlipThreshold(torqueCommands, wheelSlips, vehicleSpeed, controllerStates, parameters, deltaT, options)
%% fcn_VD_controllerSubsystemABSSlipThreshold
% Anti-lock brakes by SLIP THRESHOLDS, the rule of early ABS systems (Sean
% Brennan, D242). Each wheel on its own, once per sample:
%
%      slip above CutSlip                : CUT, the brake torque falls
%      slip between RestoreSlip and CutSlip: HOLD it
%      slip below RestoreSlip            : RESTORE, it rises, up to what the
%                                          driver asks for
%
% (slip as a size: 0 rolls freely, 1 is locked). Until a wheel's slip first
% passes CutSlip its brakes get exactly what the driver asks for, and again
% once the restored torque is back at the driver's. Drive torque is never
% touched. Below MinimumSpeed the ABS is off, so the car can stop.
%
% The brake torque it lets through is a state of its own, kept in
% controllerStates between calls: an opt-in subsystem between the brake
% command and the wheels, as the steering actuators are for the steering
% (D082, D083, W138). The solvers fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4 call
% it through their option BrakeSubsystem.
%
% The slip is given to it, and the solvers give the true one. A real ABS has
% to estimate it from the wheels' speeds (W139, W140).
%
% FORMAT:
%
%      [wheelTorques, controllerStates, controllerOutputs] = ...
%          fcn_VD_controllerSubsystemABSSlipThreshold(torqueCommands, wheelSlips, ...
%          vehicleSpeed, controllerStates, parameters, deltaT, (FigNum=...))
%
%      parameters = fcn_VD_controllerSubsystemABSSlipThreshold("defaults")
%
% INPUTS:
%
%      torqueCommands: N x 1, the torque asked for at each wheel (or axle)
%      [N-m]: negative brakes, positive drives. Or the word "defaults".
%
%      wheelSlips: N x 1, each wheel's slip ratio (R omega - V)/V: 0 rolls
%      freely, -1 is locked.
%
%      vehicleSpeed: the car's forward speed [m/s].
%
%      controllerStates: [] on the first call (every wheel then gets its
%      command), afterwards the structure the last call returned: BrakeTorque
%      (N x 1, N-m, its size) and FlagActive (N x 1).
%
%      parameters: a structure with
%          CutSlip      : slip size above which the torque is cut
%          RestoreSlip  : slip size below which it is restored
%          CutTime      : s, to take the whole command off at the cut rate
%          RestoreTime  : s, to put the whole command back
%          MinimumSpeed : m/s, no ABS below it
%          SampleTime   : s, how often the solvers call it
%
%      deltaT: the time since the last call [s].
%
%      THE "defaults" CALL gives (E: all estimates, set so that the Prius's
%      stops on dry and wet roads come out short with the friction peak of
%      the tire library; not from a real ABS):
%          CutSlip = 0.15, RestoreSlip = 0.08, CutTime = 0.05 s,
%          RestoreTime = 0.20 s, MinimumSpeed = 2 m/s, SampleTime = 0.001 s
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the torque asked for and the torque
%      let through, per wheel. If -1, skips input checks and plotting (fast
%      mode, as a solver calls it). Default [].
%
% OUTPUTS:
%
%      wheelTorques: N x 1, the torque let through at each wheel [N-m], with
%      the commands' signs.
%
%      controllerStates: for the next call.
%
%      controllerOutputs: a structure with Modes (N x 1): 0 off (the command
%      goes through), 1 restore, 2 hold, 3 cut.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      parameters = fcn_VD_controllerSubsystemABSSlipThreshold("defaults");
%      brakeSubsystem = struct('Function', @fcn_VD_controllerSubsystemABSSlipThreshold, 'Parameters', parameters);
%      % then: fcn_VD_dt7dofRK4(..., BrakeSubsystem=brakeSubsystem)
%
%     See the script: script_test_fcn_VD_controllerSubsystemABSSlipThreshold
%     for a full test suite.
%
% This function was written on 2026_12_22 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerSubsystemABSSlipThreshold
%   % * First write (W138, D242, D265)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerSubsystemABSSlipThreshold
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu
% - Slip estimated from simulated sensors (W140), then a PI controller on
%   % it (W139)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	torqueCommands
	wheelSlips = []
	vehicleSpeed = []
	controllerStates = []
	parameters = []
	deltaT = []
	options.FigNum = []
end

%% The "defaults" call
if ischar(torqueCommands) || isstring(torqueCommands)
	if ~strcmpi(string(torqueCommands), "defaults")
		error('fcn_VD_controllerSubsystemABSSlipThreshold:commands', 'torqueCommands must be numbers (N-m), or the word "defaults".');
	end
	wheelTorques = struct('CutSlip', 0.15, 'RestoreSlip', 0.08, 'CutTime', 0.05, 'RestoreTime', 0.20, 'MinimumSpeed', 2, 'SampleTime', 0.001);
	controllerStates = [];
	controllerOutputs = struct();
	return;
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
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
if flag_check_inputs
	if ~isnumeric(torqueCommands) || ~iscolumn(torqueCommands) || any(~isfinite(torqueCommands))
		error('fcn_VD_controllerSubsystemABSSlipThreshold:commands', 'torqueCommands must be an N x 1 column of finite numbers (N-m), or the word "defaults".');
	end
	if ~isnumeric(wheelSlips) || ~isequal(size(wheelSlips), size(torqueCommands)) || any(~isfinite(wheelSlips))
		error('fcn_VD_controllerSubsystemABSSlipThreshold:slips', 'wheelSlips must be N x 1, one per torque command.');
	end
	if ~isnumeric(vehicleSpeed) || ~isscalar(vehicleSpeed) || ~isfinite(vehicleSpeed)
		error('fcn_VD_controllerSubsystemABSSlipThreshold:speed', 'vehicleSpeed must be one finite number (m/s).');
	end
	requiredFields = {'CutSlip','RestoreSlip','CutTime','RestoreTime','MinimumSpeed'};
	if ~isstruct(parameters) || ~all(isfield(parameters, requiredFields))
		error('fcn_VD_controllerSubsystemABSSlipThreshold:parameters', 'parameters must be a structure with fields %s (the "defaults" call makes one).', strjoin(requiredFields, ', '));
	end
	if ~(parameters.RestoreSlip > 0) || ~(parameters.CutSlip > parameters.RestoreSlip) || ~(parameters.CutSlip < 1)
		error('fcn_VD_controllerSubsystemABSSlipThreshold:thresholds', 'The thresholds must be 0 < RestoreSlip < CutSlip < 1.');
	end
	if ~(parameters.CutTime > 0) || ~(parameters.RestoreTime > 0)
		error('fcn_VD_controllerSubsystemABSSlipThreshold:times', 'CutTime and RestoreTime must be more than 0 (s).');
	end
	if ~isnumeric(deltaT) || ~isscalar(deltaT) || ~(deltaT > 0)
		error('fcn_VD_controllerSubsystemABSSlipThreshold:deltaT', 'deltaT must be one number more than 0 (s).');
	end
	if ~isempty(controllerStates) && (~isstruct(controllerStates) || ~all(isfield(controllerStates, {'BrakeTorque','FlagActive'})))
		error('fcn_VD_controllerSubsystemABSSlipThreshold:states', 'controllerStates must be [] or the structure the last call returned.');
	end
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
commandSizes = max(-torqueCommands, 0);   % N-m, the braking asked for
slipSizes = max(-wheelSlips, 0);
if isempty(controllerStates)
	brakeTorques = commandSizes;
	flagsActive = false(size(commandSizes));
else
	brakeTorques = controllerStates.BrakeTorque;
	flagsActive = controllerStates.FlagActive;
end
brakeTorques(~flagsActive) = commandSizes(~flagsActive);   % an idle ABS lets the command through

% Which wheels the ABS works on: from the first cut until the torque is
% back at the command, the driver lets go, or the car is slow
flagsAllowed = commandSizes > 0 & vehicleSpeed > parameters.MinimumSpeed;
flagsActive = flagsAllowed & (flagsActive | slipSizes > parameters.CutSlip);

% The rule
modes = zeros(size(commandSizes));
modes(flagsActive) = 2;
modes(flagsActive & slipSizes < parameters.RestoreSlip) = 1;
modes(flagsActive & slipSizes > parameters.CutSlip) = 3;
isCut = modes == 3;
isRestore = modes == 1;
brakeTorques(isCut) = max(brakeTorques(isCut) - commandSizes(isCut)*deltaT/parameters.CutTime, 0);
brakeTorques(isRestore) = brakeTorques(isRestore) + commandSizes(isRestore)*deltaT/parameters.RestoreTime;

% Never more than the driver asks for; once back there, the ABS lets go
isBack = isRestore & brakeTorques >= commandSizes;
flagsActive(isBack) = false;
brakeTorques = min(brakeTorques, commandSizes);
brakeTorques(~flagsActive) = commandSizes(~flagsActive);

wheelTorques = torqueCommands;            % drive torque goes through
isBraking = commandSizes > 0;
wheelTorques(isBraking) = -brakeTorques(isBraking);
controllerStates = struct('BrakeTorque', brakeTorques, 'FlagActive', flagsActive);
controllerOutputs = struct('Modes', modes);

%% Plot the results (for debugging)?
flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	bar(axesHandle, [torqueCommands wheelTorques]);
	grid(axesHandle, 'on');
	xlabel(axesHandle, 'Wheel');
	ylabel(axesHandle, 'Torque [N-m]');
	legend(axesHandle, {'asked for', 'let through'}, 'Location', 'best');
	title(axesHandle, 'fcn\_VD\_controllerSubsystemABSSlipThreshold: one sample');
end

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
