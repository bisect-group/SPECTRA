function export_umodel_ec(umodelMatPath, outTsvPath)
% Export ConsUmodel.rxns and ConsUmodel.rxnECNumbers to a clean TSV on fir.
    S = load(umodelMatPath, 'ConsUmodel');
    U = S.ConsUmodel;
    fid = fopen(outTsvPath, 'w');
    if fid == -1
        error('Cannot open %s for writing', outTsvPath);
    end
    fprintf(fid, 'idx\trxn_id\tec_numbers\n');
    hasEC = isfield(U, 'rxnECNumbers') && numel(U.rxnECNumbers) == numel(U.rxns);
    for i = 1:numel(U.rxns)
        ecStr = '';
        if hasEC && ~isempty(U.rxnECNumbers{i})
            if iscell(U.rxnECNumbers{i})
                ecStr = strjoin(U.rxnECNumbers{i}, ',');
            else
                ecStr = char(U.rxnECNumbers{i});
            end
        end
        ecStr = strrep(strrep(strrep(ecStr, sprintf('\t'), ' '), sprintf('\n'), ' '), sprintf('\r'), ' ');
        fprintf(fid, '%d\t%s\t%s\n', i, U.rxns{i}, strtrim(ecStr));
    end
    fclose(fid);
    fprintf('Exported %d reactions from ConsUmodel to %s\n', numel(U.rxns), outTsvPath);
end
