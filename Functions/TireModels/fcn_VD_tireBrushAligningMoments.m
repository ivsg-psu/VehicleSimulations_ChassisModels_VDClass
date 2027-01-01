function aligningMoments = fcn_VD_tireBrushAligningMoments(slipAngles, normalForces, frictionCoefficients, vehicle, slipRatios, options)
%% fcn_VD_tireBrushAligningMoments
% The brush tire's aligning moment, with or without wheel slip (Svendenius
% 2003; the page numbers in the code are his). It turns the wheel back
% toward the way it moves.
% Any number of tires, one row each.
%
% FORMAT:
%
%      aligningMoments = fcn_VD_tireBrushAligningMoments( ...
%          slipAngles, normalForces, frictionCoefficients, vehicle, slipRatios, (FigNum=...))
%
% INPUTS:
%
%      slipAngles: N x 1 [rad].
%
%      normalForces: N x 1 [N].
%
%      frictionCoefficients: N x 1 [-].
%
%      vehicle: a structure with Ca [N/rad], contact_patch_length (the
%      patch's full length [m]), friction_ratio and, with slipRatios, Cx [N];
%      each one value or one per tire.
%
%      slipRatios: N x 1, (R omega - V)/V. Leave it out, or [], for a wheel
%      that rolls freely.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips the input checks (fast mode). Nothing is plotted.
%      Default [].
%
% OUTPUTS:
%
%      aligningMoments: N x 1 [N-m], positive for a positive slip angle.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      aligningMoments = fcn_VD_tireBrushAligningMoments([0.05; 0.02], [4000; 3500], [0.75; 0.75], ...
%          struct('Ca', 41680, 'contact_patch_length', 0.18, 'friction_ratio', 1));
%
%     See the script: script_test_fcn_VD_tireBrushAligningMoments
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
% - In fcn_VD_tireBrushAligningMoments
%   % * First write (W171, Q391 B): one function in place of the twins
%   %   fcn_VD_st5dofAligningMomentsBrush and
%   %   fcn_VD_dt7dofAligningMomentsBrush.
%   %   The formulas are theirs, unchanged
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireBrushAligningMoments
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	slipAngles
	normalForces
	frictionCoefficients
	vehicle
	slipRatios = []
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
	validateattributes(normalForces, {'numeric'}, {'column','nonnan','numel',numel(slipAngles)}, mfilename, 'normalForces');
	validateattributes(frictionCoefficients, {'numeric'}, {'column','nonnan','numel',numel(slipAngles)}, mfilename, 'frictionCoefficients');
	if ~isempty(slipRatios)
		validateattributes(slipRatios, {'numeric'}, {'column','nonnan','numel',numel(slipAngles)}, mfilename, 'slipRatios');
	end
	numberOfTires = numel(slipAngles);
	if ~isstruct(vehicle) || ~all(isfield(vehicle, {'Ca','contact_patch_length','friction_ratio'})) || ~any(numel(vehicle.Ca)==[1 numberOfTires])
		error('fcn_VD_tireBrushAligningMoments:vehicle', 'vehicle must be a structure with %s, each one value or one per tire.', strjoin({'Ca','contact_patch_length','friction_ratio'}, ', '));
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
tanAbsSlip = tan(abs(slipAngles));
halfPatchLength = vehicle.contact_patch_length(:)/2;
cornering = vehicle.Ca(:);
frictionRatio = vehicle.friction_ratio(:);
if isempty(slipRatios)
	% No wheel slip: all of the force, and of the sliding, is sideways
	elasticForce = cornering.*tanAbsSlip;
	gripShare    = 1;
	slideShare   = 1;
else
	denominator = slipRatios + 1;
	denominator(0==denominator) = eps; % to avoid division by zero
	sigma_x = slipRatios./denominator;  % [2003] (2.6a), p. 14
	sigma_y = tanAbsSlip./denominator;
	elasticForce = sqrt((vehicle.Cx(:).*sigma_x).^2 + (cornering.*sigma_y).^2); % 3 mu Fz psi, [2003] (3.18), p. 29
	gripShare  = cornering.*sigma_y./max(elasticForce, eps);
	slideShare = sigma_y./max(sqrt(sigma_x.^2 + sigma_y.^2), eps);
end

% The moment is a cubic in (elastic force)/(friction force)
Xi1 = gripShare.*halfPatchLength.*elasticForce/3;
Xi2 = (2*gripShare-frictionRatio.*slideShare).*halfPatchLength.*(elasticForce.^2)/3;
Xi3 = (gripShare-2*frictionRatio.*slideShare/3).*halfPatchLength.*(elasticForce.^3)/3;
Xi4 = (4*gripShare/27-frictionRatio.*slideShare/9).*halfPatchLength.*(elasticForce.^4)/3;

frictionForces = frictionCoefficients.*normalForces;
aligningMoments = sign(slipAngles).*(Xi1 - Xi2./frictionForces + Xi3./(frictionForces.^2) - Xi4./(frictionForces.^3));
aligningMoments(elasticForce>=3*frictionForces) = 0; % the whole patch slides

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
