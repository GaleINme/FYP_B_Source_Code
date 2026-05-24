function cfg = setting()
%SETTING Central settings for the pure-breakage SPOT workflow.
%
% Edit this file to change the data generator, library, STLS, plotting,
% and post-processing settings used by main.m and the run_*.m scripts.

rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end

cfg = struct();
cfg.rootDir = rootDir;

%% Folders and files
cfg.dirs.data = fullfile(rootDir, 'data files');
cfg.dirs.results = fullfile(rootDir, 'results');
cfg.dirs.figures = fullfile(rootDir, 'figures');
cfg.dirs.plotFig = fullfile(rootDir, 'plot fig');
cfg.dirs.plotPng = fullfile(rootDir, 'plot png');
cfg.dirs.utils = fullfile(rootDir, 'utils');

cfg.files.data = fullfile(cfg.dirs.data, 'pure_breakage_data.mat');
cfg.files.library = fullfile(cfg.dirs.data, 'pure_breakage_library.mat');
cfg.files.result = fullfile(cfg.dirs.results, 'stls_pbe_breakage_results.mat');

%% Data generation
cfg.data.forceRegenerate = true;
cfg.data.kernelMode = 'siva2022';       % 'lit1' or 'powerlaw' or 'powerlaw2' or 'siva2022'
cfg.data.gridMode = 'uniform';
cfg.data.daughterMode = 'uniform';

cfg.data.opts = struct();
cfg.data.opts.N = 2000;
cfg.data.opts.Nt = 100;
cfg.data.opts.tEnd = 5;          % [] uses min(0.02, 2/max(Gamma)); set a number to choose tEnd
cfg.data.opts.xmax = 2500e-6;
%cfg.data.opts.xmax = 1;
%cfg.data.opts.initialPosition = 0.75 * cfg.data.opts.xmax;
%cfg.data.opts.initialWidth = 0.08 * cfg.data.opts.xmax;
%cfg.data.opts.initialNumberDensity = 1 / (sqrt(2*pi) * cfg.data.opts.initialWidth);
cfg.data.opts.initialPosition = 0.75 * cfg.data.opts.xmax;
cfg.data.opts.initialWidth = 0.08 * cfg.data.opts.xmax;
cfg.data.opts.initialNumberDensity = 16000;
cfg.data.opts.makePlots = true;
cfg.data.opts.saveFileName = cfg.files.data;

%% Library construction and STLS
cfg.library.pows = (-10:0.1:10).';
cfg.library.utMode = 'exact';       % 'exact' or 'fd'
cfg.library.snapshotStride = 1;
cfg.library.operatorMode = 'analytic';

cfg.stls.lambda = 0.5;

%% Output, plotting, and post-processing
cfg.output.kernelPrintThreshold = 1;
cfg.plot.enabled = true;
cfg.plot.export = true;

cfg.postprocess.enabled = true;
cfg.postprocess.resimulatePBE = true;
cfg.postprocess.nFit = 10000;
cfg.postprocess.export = true;
end
