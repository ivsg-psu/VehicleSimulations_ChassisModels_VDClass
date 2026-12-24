function varargout = fcn_VD_dtWheel2BodyCoordinates(varargin)
% fcn_VD_dtWheel2BodyCoordinates: OLD NAME, kept so old code still runs.
% Renamed to fcn_VD_dt7dofWheel2BodyCoordinates on 2026-12-05 (W043, D066); see
% (fcn_VD_wheelsForcesToBody since 2026-12-23, W017)
% Documents/Documentation_VDClass_Renames.md. Change your code to the new
% name: this wrapper will be removed in a later release.
% To silence: warning('off', 'VDClass:deprecatedName')
persistent flagWarned
if isempty(flagWarned)
	warning('VDClass:deprecatedName', ...
		'fcn_VD_dtWheel2BodyCoordinates is now fcn_VD_wheelsForcesToBody (Documents/Documentation_VDClass_Renames.md). Please change your code.');
	flagWarned = true;
end
[varargout{1:nargout}] = fcn_VD_wheelsForcesToBody(varargin{:});
end
