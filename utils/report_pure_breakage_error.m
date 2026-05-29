function report_pure_breakage_error(ME, stageName)
%REPORT_PURE_BREAKAGE_ERROR Print a concise workflow failure report.

if nargin < 2 || isempty(stageName)
    stageName = 'workflow';
end

fprintf(2, '\nPure-breakage %s failed.\n', stageName);
fprintf(2, 'Reason: %s\n', ME.message);

if ~isempty(ME.stack)
    fprintf(2, 'Location:\n');
    maxFrames = min(numel(ME.stack), 5);
    for i = 1:maxFrames
        fprintf(2, '  %s, line %d\n', ME.stack(i).file, ME.stack(i).line);
    end
end
fprintf(2, '\n');
end
