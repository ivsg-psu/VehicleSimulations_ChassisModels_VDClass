function varargout = fcn_VD_stEstimateFrictionCoefficient(varargin)
% fcn_VD_stEstimateFrictionCoefficient: OLD NAME, kept so old code still runs.
% Renamed to fcn_VD_st5dofEstimateFrictionCoefficient on 2026-12-05 (W043, D066); see
% (fcn_VD_tireBrushFrictionFromMoment since 2026-12-23, W017)
% Documents/Documentation_VDClass_Renames.md. Change your code to the new
% name: this wrapper will be removed in a later release.
% To silence: warning('off', 'VDClass:deprecatedName')
persistent flagWarned
if isempty(flagWarned)
	warning('VDClass:deprecatedName', ...
		'fcn_VD_stEstimateFrictionCoefficient is now fcn_VD_tireBrushFrictionFromMoment (Documents/Documentation_VDClass_Renames.md). Please change your code.');
	flagWarned = true;
end
if numel(varargin) < 5, varargin{5} = []; end   % no wheel slip given
[varargout{1:nargout}] = fcn_VD_tireBrushFrictionFromMoment(varargin{1:3}, varargin{5}, varargin{4});
end
