function cfg = setting()
%SETTING User-editable settings for the pure-breakage SPOT workflow.
%
% Edit this file when you want to change a run. The scripts and utilities
% read from this struct, so avoid hard-coding run parameters elsewhere.
%
% Common edits:
%   - Change cfg.data.kernelMode to choose the true kernel.
%   - Change cfg.data.opts.N, Nt, tEnd, xmax for the simulation grid.
%   - Change cfg.library.pows to change candidate powers.
%   - Change cfg.stls.lambda to make STLS sparser or denser.
%   - Change cfg.stls.normalizationModes to run normalized, non-normalized,
%     or both versions of STLS.
%   - Change cfg.validation.* thresholds from Inf to a number when you want
%     the workflow to fail if the identified result is too poor.

rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end

cfg = struct();
cfg.rootDir = rootDir;

%% Workflow switches
cfg.workflow.validateConfig = true;       % true: check settings before running.
cfg.workflow.stopOnError = true;          % true: stop when a stage fails.
cfg.workflow.continueOnCaseError = true;  % true: run_all_cases keeps going after a failed case.
cfg.workflow.closeFiguresAtStart = true;  % true: scripts close old figures before running.

%% Folders and files
cfg.dirs.data = fullfile(rootDir, 'data files');
cfg.dirs.results = fullfile(rootDir, 'results');
cfg.dirs.figures = fullfile(rootDir, 'figures');
cfg.dirs.plotFig = fullfile(rootDir, 'plot fig');
cfg.dirs.plotPng = fullfile(rootDir, 'plot png');
cfg.dirs.cases = fullfile(rootDir, 'Cases');
cfg.dirs.utils = fullfile(rootDir, 'utils');

cfg.files.data = fullfile(cfg.dirs.data, 'pure_breakage_data.mat');
cfg.files.library = fullfile(cfg.dirs.data, 'pure_breakage_library.mat');
cfg.files.resultNormalized = fullfile(cfg.dirs.results, 'stls_pbe_breakage_results.mat');
cfg.files.resultNoNorm = fullfile(cfg.dirs.results, 'stls_pbe_breakage_results_no_normalization.mat');
cfg.files.result = cfg.files.resultNormalized;  % Backward-compatible alias used by older scripts.
cfg.files.normComparison = fullfile(cfg.dirs.results, 'stls_norm_comparison.mat');

%% Data generation
cfg.data.forceRegenerate = false;     % true: always rebuild data; false: rebuild only when settings changed.
cfg.data.kernelMode = 'siva2022';     % 'powerlaw', 'powerlaw2', 'lit1', or 'siva2022'.
cfg.data.gridMode = 'uniform';        % 'uniform' or 'geometric'.
cfg.data.daughterMode = 'uniform';    % 'uniform' or 'equalbinary'.

cfg.data.opts = struct();
cfg.data.opts.N = 2000;               % Number of pivot cells.
cfg.data.opts.Nt = 100;               % Number of saved time snapshots.
cfg.data.opts.tEnd = 5;               % [] uses min(0.02, 2/max(Gamma)).
cfg.data.opts.xmax = 2500e-6;         % Maximum particle size in metres.
cfg.data.opts.s = 1.05;               % Geometric-grid ratio, used only when gridMode='geometric'.
cfg.data.opts.initialPosition = 0.75 * cfg.data.opts.xmax;
cfg.data.opts.initialWidth = 0.08 * cfg.data.opts.xmax;
cfg.data.opts.initialNumberDensity = 16000;
cfg.data.opts.makePlots = true;       % Generator-only diagnostic figures.
cfg.data.opts.RelTol = 1e-10;         % ODE relative tolerance.
cfg.data.opts.AbsTol = 1e-12;         % ODE absolute tolerance.
cfg.data.opts.saveFileName = cfg.files.data;

% Siva/CNC kernel options. Change paperCase or override kernelParams fields
% if you want to test another fitted literature parameter set.
cfg.data.opts.paperCase = 'ol10';
cfg.data.opts.kernelParams = struct();

%% Library construction
cfg.library.pows = (-10:0.1:10).';    % Candidate Gamma basis: (x/xmax)^p.
cfg.library.utMode = 'exact';         % 'exact' uses saved dN/dt; 'fd' finite-differences snapshots.
cfg.library.snapshotStride = 1;       % Use every k-th snapshot when building STLS rows.
cfg.library.operatorMode = 'analytic';% 'analytic', 'pbe', or 'fixedpivot'.

%% STLS identification
cfg.stls.lambda = 0.5;                % Larger lambda gives fewer active terms.

% Run modes for STLS:
%   {'normalized'} runs column-normalized STLS only.
%   {'none'} runs the non-normalized version only.
%   {'normalized','none'} runs both and saves separate result files.
cfg.stls.normalizationModes = {'normalized', 'none'};

%% Validation thresholds
cfg.validation.maxStlsKernelRelError = Inf;       % Example: 0.10 to fail above 10%.
cfg.validation.maxStlsTrajectoryRelError = Inf;   % Example: 0.05 to fail above 5%.
cfg.validation.maxPostKernelRelError = Inf;
cfg.validation.maxPostTrajectoryRelError = Inf;
cfg.validation.odeRelTol = 1e-10;                 % Re-simulation ODE relative tolerance.
cfg.validation.odeAbsTol = 1e-12;                 % Re-simulation ODE absolute tolerance.

%% Output, plotting, and post-processing
cfg.output.kernelPrintThreshold = 0;  % Only print coefficients with abs(Xi) above this value.
cfg.output.saveNormalizationComparison = true;

cfg.plot.enabled = true;
cfg.plot.export = true;

cfg.postprocess.enabled = true;
cfg.postprocess.resimulatePBE = true;
cfg.postprocess.nFit = 10000;
cfg.postprocess.export = true;

%% Post-processed kernel extrapolation script
cfg.extrapolate.resultMode = 'normalized';        % 'normalized' or 'none'.
cfg.extrapolate.extrapolateFactor = 2.0;          % Used when extrapolateToX is [].
cfg.extrapolate.extrapolateToX = 5000e-6;         % [] to use extrapolateFactor * max(x).
cfg.extrapolate.nPlot = 4000;
cfg.extrapolate.plotScale = 'linear';             % 'linear' or 'log'.
cfg.extrapolate.export = true;
cfg.extrapolate.outputFile = fullfile(cfg.dirs.figures, '09_postprocess_extrapolation.png');

%% Built-in benchmark cases used by run_all_cases.m
cfg.allCases.forceRegenerate = true;
cfg.allCases.items = default_case_settings();
end

function cases = default_case_settings()
cases = make_case('powerlaw', ...
    'Case 1: fractional power-law kernel', 0.1, 1, 0.5, 0.04, 16000);

cases(2) = make_case('powerlaw2', ...
    'Case 2: quadratic power-law kernel', 10, 1, 0.5, 0.04, 16000);

cases(3) = make_case('lit1', ...
    'Case 3: Martinez-Bazan turbulent breakage kernel', [], 2500e-6, 0.75, 0.08, 16000);

cases(4) = make_case('siva2022', ...
    'Case 4: Siva et al. droplet breakage kernel', 5, 2500e-6, 0.75, 0.08, 16000);
end

function item = make_case(mode, label, tEnd, xmax, initialPositionFactor, initialWidthFactor, initialNumberDensity)
item = struct();
item.mode = mode;
item.label = label;
item.tEnd = tEnd;
item.xmax = xmax;
item.initialPositionFactor = initialPositionFactor;
item.initialWidthFactor = initialWidthFactor;
item.initialNumberDensity = initialNumberDensity;
end
