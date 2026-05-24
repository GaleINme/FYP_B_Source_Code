function plot_pure_breakage_results(resultFile, figureDir, doExport)
%PLOT_PURE_BREAKAGE_RESULTS Compatibility wrapper for paper-style plotting.
%
% New workflows should call plot_pure_breakage_results_paper directly.

if nargin < 1 || isempty(resultFile)
    resultFile = fullfile('results', 'stls_pbe_breakage_results.mat');
end
if nargin < 2 || isempty(figureDir)
    rootDir = pwd;
else
    rootDir = fileparts(figureDir);
    if isempty(rootDir)
        rootDir = pwd;
    end
end
if nargin < 3 || isempty(doExport)
    doExport = true;
end

plot_pure_breakage_results_paper( ...
    resultFile, fullfile(rootDir, 'plot fig'), fullfile(rootDir, 'plot png'), [], doExport);
end
