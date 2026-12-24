function varargout = fcn_VD_stSlipAngle(varargin)
% fcn_VD_stSlipAngle: OLD NAME, kept so old code still runs.
% Renamed to fcn_VD_st5dofSlipAngles on 2026-12-05 (W043, D066); see
% (fcn_VD_wheelsSlipAngles since 2026-12-23, W017)
% Documents/Documentation_VDClass_Renames.md. Change your code to the new
% name: this wrapper will be removed in a later release.
% To silence: warning('off', 'VDClass:deprecatedName')
persistent flagWarned
if isempty(flagWarned)
	warning('VDClass:deprecatedName', ...
		'fcn_VD_stSlipAngle is now fcn_VD_wheelsSlipAngles (Documents/Documentation_VDClass_Renames.md). Please change your code.');
	flagWarned = true;
end
[varargout{1:nargout}] = fcn_VD_wheelsSlipAngles(varargin{:});
end
