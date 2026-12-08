function varargout = fcn_VD_7dofStateEquation(varargin)
% fcn_VD_7dofStateEquation: OLD NAME, kept so old code still runs.
% Renamed to fcn_VD_dt7dofStateEquation on 2026-12-05 (W043, D066); see
% Documents/Documentation_VDClass_Renames.md. Change your code to the new
% name: this wrapper will be removed in a later release.
% To silence: warning('off', 'VDClass:deprecatedName')
persistent flagWarned
if isempty(flagWarned)
	warning('VDClass:deprecatedName', ...
		'fcn_VD_7dofStateEquation was renamed fcn_VD_dt7dofStateEquation (Documents/Documentation_VDClass_Renames.md). Please change your code.');
	flagWarned = true;
end
[varargout{1:nargout}] = fcn_VD_dt7dofStateEquation(varargin{:});
end
