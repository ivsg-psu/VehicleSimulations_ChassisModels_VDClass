function varargout = fcn_VD_dt7dofWheelVelocities(varargin)
% fcn_VD_dt7dofWheelVelocities: OLD NAME, kept so old code still runs.
% Its work is done by fcn_VD_wheelsVelocities since 2026-12-23, one
% function for the single-track and the double-track car (W017); see
% Documents/Documentation_VDClass_Renames.md. Change your code to the new
% name: this wrapper will be removed in a later release.
% To silence: warning('off', 'VDClass:deprecatedName')
persistent flagWarned
if isempty(flagWarned)
	warning('VDClass:deprecatedName', ...
		'fcn_VD_dt7dofWheelVelocities is now fcn_VD_wheelsVelocities (Documents/Documentation_VDClass_Renames.md). Please change your code.');
	flagWarned = true;
end
[varargout{1:nargout}] = fcn_VD_wheelsVelocities(varargin{1:3}, 4, varargin{4:end});
end
