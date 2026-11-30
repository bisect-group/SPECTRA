function varargout = call_spectra_retry(fn)
% Retries transient Gurobi license-server contention (error 10009: 4096 token limit)
% on fir without modifying any SPECTRA function inputs or behavior.
nOut = nargout;
for att = 1:30
    try
        if nOut == 0
            fn();
            return;
        else
            [varargout{1:nOut}] = fn();
            return;
        end
    catch ME
        if att < 30 && (contains(ME.message, '10009') || contains(lower(ME.message), 'token'))
            fprintf('  [Gurobi 10009 token retry %d/30] waiting 15s...\n', att);
            pause(15);
        else
            rethrow(ME);
        end
    end
end
end
