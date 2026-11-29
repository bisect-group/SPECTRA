function body = buildMultiTissueModel(model, tissues, pools, environment, varargin)
% Replicates a reference model (or joins per-tissue models) across interconnected tissue pools.
%
% USAGE:
%   body = buildMultiTissueModel(model, tissues, pools, environment, varargin)
%
% INPUTS:
%   model:           Single reference COBRA model replicated across all tissues,
%                    or cell array of one COBRA model per tissue in order.
%   tissues:         Cell array of unique tissue names (used as '__<tissue>' tags).
%   pools:           Struct array with fields name and units specifying which
%                    tissues connect to each shared pool (e.g. blood, lumen).
%   environment:     Cell array of pool names carrying boundary exchange reactions.
%
% OPTIONAL INPUTS:
%   anchorReactions: Anchor reaction ID(s) for tissue coupling: a single char
%                    applied to every tissue or a cell array matching tissues
%                    (Default: each model's single objective reaction, or biomass*).
%   varargin:        Additional name/value pairs forwarded to buildCommunityModel.
%
% OUTPUTS:
%   body:            Community structure describing the joined multi-tissue model.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%
% .. See also: buildCommunityModel, communityDecompose

if nargin < 4
    error('buildMultiTissueModel:tooFewArguments', ...
        ['model, tissues, pools and environment must all be given. A pool ' ...
         'that merely links two tissues has to stay closed, so which of ' ...
         'them reaches the environment cannot be guessed.']);
end
if isempty(tissues) || ~iscell(tissues)
    error('buildMultiTissueModel:noTissues', ...
        'tissues must be a non-empty cell array of names.');
end
tissues = tissues(:);

% One model per tissue, or the same model handed over once per tissue. The
% builder reads its inputs and never modifies them, so handing it the same
% structure several times costs nothing.
if iscell(model)
    copies = model(:);
    if numel(copies) ~= numel(tissues)
        error('buildMultiTissueModel:modelCountMismatch', ...
            ['Got %d models for %d tissues. Pass one model per tissue, in ' ...
             'the same order, or a single model for every tissue to be a ' ...
             'copy of.'], numel(copies), numel(tissues));
    end
else
    copies = repmat({model}, numel(tissues), 1);
end

[anchors, passThrough] = takeAnchors(varargin, tissues);

body = buildCommunityModel(copies, tissues, 'pools', pools, ...
    'environment', environment, 'biomassReactions', anchors, passThrough{:});
end


function [anchors, rest] = takeAnchors(args, tissues)
% Pulls anchorReactions out of the arguments, leaving the rest alone.
anchors = {};
rest = args;

at = find(strcmpi(args(1:2:end), 'anchorReactions'), 1);
if isempty(at)
    return
end
at = 2 * at - 1;
given = args{at + 1};
rest = args([1:at-1, at+2:end]);

if isempty(given)
    return
end
if ischar(given)
    % The usual case when every tissue is a copy of one reconstruction:
    % they all gate on the same reaction of it.
    anchors = repmat({given}, numel(tissues), 1);
    return
end
if ~iscell(given)
    error('buildMultiTissueModel:badAnchors', ...
        ['anchorReactions must be a reaction name, or a cell array of one ' ...
         'per tissue in the order of tissues.']);
end
if numel(given) ~= numel(tissues)
    error('buildMultiTissueModel:anchorCountMismatch', ...
        'Got %d anchorReactions for %d tissues.', numel(given), numel(tissues));
end
anchors = given(:);
end
