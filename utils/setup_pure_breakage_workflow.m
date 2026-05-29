function cfg = setup_pure_breakage_workflow(cfg, createOutputFolders)
%SETUP_PURE_BREAKAGE_WORKFLOW Set path, working folder, and output folders.

if nargin < 1 || isempty(cfg)
    cfg = setting();
end
if nargin < 2 || isempty(createOutputFolders)
    createOutputFolders = true;
end

if ~isfield(cfg, 'rootDir') || isempty(cfg.rootDir)
    cfg.rootDir = fileparts(fileparts(mfilename('fullpath')));
end

cd(cfg.rootDir);

if createOutputFolders && isfield(cfg, 'dirs')
    folderFields = {'data', 'results', 'figures', 'plotFig', 'plotPng'};
    for i = 1:numel(folderFields)
        fieldName = folderFields{i};
        if isfield(cfg.dirs, fieldName) && ~isempty(cfg.dirs.(fieldName)) ...
                && ~isfolder(cfg.dirs.(fieldName))
            mkdir(cfg.dirs.(fieldName));
        end
    end
end

if isfield(cfg, 'dirs') && isfield(cfg.dirs, 'utils') && isfolder(cfg.dirs.utils)
    addpath(cfg.dirs.utils);
end
if isfield(cfg, 'dirs') && isfield(cfg.dirs, 'data') && isfolder(cfg.dirs.data)
    addpath(cfg.dirs.data);
end
if isfield(cfg, 'dirs') && isfield(cfg.dirs, 'results') && isfolder(cfg.dirs.results)
    addpath(cfg.dirs.results);
end

end
