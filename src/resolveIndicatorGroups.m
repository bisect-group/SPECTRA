function [groupOf,nGroups,ungoverned] = resolveIndicatorGroups(indicatorGroups,dir0,n)
% Maps free reactions onto MILP binary indicator groups.
%
% USAGE:
%   [groupOf, nGroups, ungoverned] = resolveIndicatorGroups(indicatorGroups, dir0, n)
%
% INPUTS:
%   indicatorGroups: Cell array of reaction index vectors sharing a single binary,
%                    or {} to assign one binary per free reaction.
%   dir0:            Logical vector (n x 1) marking free (undirected) reactions.
%   n:               Total number of reactions in the model.
%
% OUTPUTS:
%   groupOf:         Group index (1..nGroups) for each reaction, or 0 if ungoverned.
%   nGroups:         Total number of binary indicator variables.
%   ungoverned:      Logical vector (n x 1) marking free reactions outside all
%                    groups (retained unconditionally).
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%
% .. See also: minNet, tradeOff, minimalReactome

groupOf = zeros(n,1);

if isempty(indicatorGroups)
    free = find(dir0);
    groupOf(free) = 1:numel(free);
    nGroups = numel(free);
    ungoverned = false(n,1);
    return
end

if ~iscell(indicatorGroups)
    error('resolveIndicatorGroups:badIndicatorGroups', ...
        'indicatorGroups must be a cell array of reaction index vectors.');
end
nGroups = numel(indicatorGroups);
for g = 1:nGroups
    members = indicatorGroups{g}(:);
    if isempty(members)
        error('resolveIndicatorGroups:emptyIndicatorGroup', ...
            ['Indicator group %d is empty, so its binary would govern ' ...
             'nothing while still being counted.'], g);
    end
    if any(members < 1 | members > n | members ~= round(members))
        error('resolveIndicatorGroups:badIndicatorGroup', ...
            'Indicator group %d names something that is not a reaction index.', g);
    end
    if any(~dir0(members))
        error('resolveIndicatorGroups:directedIndicatorGroup', ...
            ['Indicator group %d names a reaction that has been given a ' ...
             'direction. Such a reaction is already forced in and cannot ' ...
             'also be selected over.'], g);
    end
    clash = members(groupOf(members) > 0);
    if ~isempty(clash)
        error('resolveIndicatorGroups:overlappingIndicatorGroups', ...
            ['Reaction %d is in both group %d and group %d, so which binary ' ...
             'governs it is ambiguous. Every reaction belongs to at most ' ...
             'one.'], clash(1), groupOf(clash(1)), g);
    end
    groupOf(members) = g;
end
ungoverned = dir0 & groupOf == 0;
end
