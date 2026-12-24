function varargout = fcn_VD_dtWheelVelocity(varargin)
% fcn_VD_dtWheelVelocity: OLD NAME, kept so old code still runs.
% Renamed to fcn_VD_dt7dofWheelVelocities on 2026-12-05 (W043, D066); see
% (fcn_VD_wheelsVelocities since 2026-12-23, W017)
% Documents/Documentation_VDClass_Renames.md. Change your code to the new
% name: this wrapper will be removed in a later release.
% To silence: warning('off', 'VDClass:deprecatedName')
persistent flagWarned
if isempty(flagWarned)
	warning('VDClass:deprecatedName', ...
		'fcn_VD_dtWheelVelocity is now fcn_VD_wheelsVelocities (Documents/Documentation_VDClass_Renames.md). Please change your code.');
	flagWarned = true;
end
[varargout{1:nargout}] = fcn_VD_wheelsVelocities(varargin{1:3}, 4, varargin{4:end});
end
