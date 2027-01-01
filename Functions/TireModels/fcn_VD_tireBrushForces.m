function tireForces = fcn_VD_tireBrushForces(slipAngles, slipRatios, normalForces, frictionCoefficients, vehicle, options)
%% fcn_VD_tireBrushForces
% The brush tire's forces with both slips at once (J. Svendenius, Tire
% Models for Use in Braking Applications, 2003; the page numbers in the
% code are his). Part of the contact patch grips, the rest slides.
% Any number of tires, one row each.
%
% This is the code the vehicle models use. fcn_VD_tireBrush adds the
% friction peak and the aligning moment to it.
%
% FORMAT:
%
%      tireForces = fcn_VD_tireBrushForces( ...
%          slipAngles, slipRatios, normalForces, frictionCoefficients, vehicle, (FigNum=...))
%
% INPUTS:
%
%      slipAngles: N x 1 [rad].
%
%      slipRatios: N x 1, (R omega - V)/V.
%
%      normalForces: N x 1 [N].
%
%      frictionCoefficients: N x 1 [-].
%
%      vehicle: a structure with Ca [N/rad] and Cx [N], each one value or
%      one per tire, and optionally friction_ratio, the sliding friction
%      over the peak friction (1 without it).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips the input checks (fast mode). Nothing is plotted.
%      Default [].
%
% OUTPUTS:
%
%      tireForces: N x 2, [along the wheel, to its left] [N]. ISO signs: a
%      positive slip angle gives a force to the right.
%
% DEPENDENCIES:
%
%      fcn_VD_tireBrushCombinedSlips
%
% EXAMPLES:
%
%      tireForces = fcn_VD_tireBrushForces([0.05; 0.02], [-0.02; 0], [4000; 3500], [0.75; 0.75], ...
%          struct('Ca', 41680, 'Cx', 93579));
%
%     See the script: script_test_fcn_VD_tireBrushForces
%     for a full test suite.
%
% The formulas were written by Satya Prasad (2021).
% This function was written on 2026_12_23 by
% S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrushForces
%   % * First write (W171, Q391 B): one function in place of the twins
%   %   fcn_VD_st5dofTireForcesBrush and fcn_VD_dt7dofTireForcesBrush.
%   %   The formulas are theirs, unchanged
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrushForces
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	slipAngles
	slipRatios
	normalForces
	frictionCoefficients
	vehicle
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if flag_max_speed
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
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
	validateattributes(slipAngles, {'numeric'}, {'column','nonnan'}, mfilename, 'slipAngles');
	validateattributes(slipRatios, {'numeric'}, {'column','nonnan','numel',numel(slipAngles)}, mfilename, 'slipRatios');
	validateattributes(normalForces, {'numeric'}, {'column','nonnan','numel',numel(slipAngles)}, mfilename, 'normalForces');
	validateattributes(frictionCoefficients, {'numeric'}, {'column','nonnan','numel',numel(slipAngles)}, mfilename, 'frictionCoefficients');
	numberOfTires = numel(slipAngles);
	if ~isstruct(vehicle) || ~all(isfield(vehicle, {'Ca','Cx'})) || ~any(numel(vehicle.Ca)==[1 numberOfTires])
		error('fcn_VD_tireBrushForces:vehicle', 'vehicle must be a structure with %s, each one value or one per tire.', strjoin({'Ca','Cx'}, ', '));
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
combinedSlips = fcn_VD_tireBrushCombinedSlips(slipAngles, slipRatios, FigNum=-1); % [2003] (2.6a), p. 14
sigma_x = combinedSlips(:,1);
sigma_y = combinedSlips(:,2);
sigma   = sqrt(sigma_x.^2 + sigma_y.^2);
sigma(0==sigma) = eps; % To avoid division by zero

% The share of the patch that slides, with the peak friction
% [2003] (3.17), (3.18), p. 29
Psi = sqrt((vehicle.Cx(:).*sigma_x).^2 + (vehicle.Ca(:).*sigma_y).^2)./ ...
	abs(3*frictionCoefficients.*normalForces);
Psi(1<=Psi) = 1; % the whole patch slides

% The gripping part [2003] (3.20), p. 30
gripForceX = vehicle.Cx(:).*sigma_x.*((1-Psi).^2);
gripForceY = -vehicle.Ca(:).*sigma_y.*((1-Psi).^2);

% The sliding part [2003] (3.23), (3.24), pp. 31-32
slidingLoads = normalForces.*(Psi.^2).*(3-2*Psi);
if isfield(vehicle, 'friction_ratio')
	slidingFrictions = vehicle.friction_ratio(:).*frictionCoefficients;
else
	slidingFrictions = frictionCoefficients;
end
slidingForceX = (sigma_x./sigma).*slidingFrictions.*slidingLoads;
slidingForceY = -(sigma_y./sigma).*slidingFrictions.*slidingLoads;

tireForces = [gripForceX + slidingForceX, gripForceY + slidingForceY]; % [2003] (3.36), p. 35

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Nothing more is plotted here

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
