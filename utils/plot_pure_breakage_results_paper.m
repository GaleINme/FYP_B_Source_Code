function plot_pure_breakage_results_paper(resultFile, plotFigRoot, plotPngRoot, caseName, doExport)
%PLOT_PURE_BREAKAGE_RESULTS_PAPER Create paper-style pure-breakage plots.
%
% Saves editable MATLAB .fig files under:
%   plot fig/<caseName>/
% and high-resolution PNG files under:
%   plot png/<caseName>/

if nargin < 1 || isempty(resultFile)
    resultFile = fullfile('results', 'stls_pbe_breakage_results.mat');
end
if nargin < 2 || isempty(plotFigRoot)
    plotFigRoot = fullfile(pwd, 'plot fig');
end
if nargin < 3 || isempty(plotPngRoot)
    plotPngRoot = fullfile(pwd, 'plot png');
end
if nargin < 4
    caseName = '';
end
if nargin < 5 || isempty(doExport)
    doExport = true;
end

if ~isfile(resultFile)
    error('Result file "%s" not found.', resultFile);
end

S = load(resultFile);
requiredFields = {'x','tspan','N_num','N_stls','Gamma_true','Gamma_stls','validRows'};
for i = 1:numel(requiredFields)
    if ~isfield(S, requiredFields{i})
        error('Missing "%s" in "%s".', requiredFields{i}, resultFile);
    end
end

if isempty(caseName)
    caseName = derive_case_name(S, resultFile);
end
caseName = sanitize_folder_name(caseName);

figDir = fullfile(plotFigRoot, caseName);
pngDir = fullfile(plotPngRoot, caseName);
if doExport
    ensure_folder(figDir);
    ensure_folder(pngDir);
end

paper = paper_style();

x = S.x(:);
tspan = S.tspan(:).';
N_num = S.N_num;
N_stls = S.N_stls;
Gamma_true = S.Gamma_true(:);
Gamma_stls = S.Gamma_stls(:);
validRows = S.validRows(:);
validRows = validRows(validRows >= 1 & validRows <= numel(x));
if isempty(validRows)
    validRows = (1:numel(x)).';
end

hasPost = isfield(S, 'Gamma_post') && isfield(S, 'N_post');
hasCoefficients = isfield(S, 'pows') && isfield(S, 'Xi');

if isfield(S, 'Delta')
    Delta = S.Delta(:);
else
    Delta = estimate_cell_widths(x);
end

u_true = N_num ./ Delta;
u_stls = N_stls ./ Delta;
if hasPost
    Gamma_post = S.Gamma_post(:);
    u_post = S.N_post ./ Delta;
end

[xPlot, xLabel, xMin] = scaled_x_axis(x, caseName);
snapIdx = unique(round(linspace(1, numel(tspan), 6)));

fig = new_paper_figure('01 Kernel Comparison', paper);
plot(xPlot, Gamma_true, '-', 'Color', paper.colors.true, 'LineWidth', paper.lineMain); hold on;
plot(xPlot, Gamma_stls, ':', 'Color', paper.colors.stls, 'LineWidth', paper.lineModel);
labels = {'Fixed-pivot kernel', 'STLS kernel'};
if hasPost
    plot(xPlot, Gamma_post, '--', 'Color', paper.colors.post, 'LineWidth', paper.lineModel);
    labels{end+1} = 'Post-processed kernel';
end
format_paper_axes(gca, paper);
xlabel(xLabel);
ylabel('Breakage rate, \Gamma(x) (rate/s)');
legend(labels, 'Location', 'best');
save_paper_figure(fig, figDir, pngDir, '01_kernel_comparison', doExport);

if hasPost
    fig = plot_density_overlay(xPlot, xLabel, tspan, snapIdx, u_true, u_stls, u_post, ...
        '02 Number Density Distribution', xMin, paper);
else
    fig = plot_density_overlay(xPlot, xLabel, tspan, snapIdx, u_true, u_stls, [], ...
        '02 Number Density Distribution', xMin, paper);
end
save_paper_figure(fig, figDir, pngDir, '02_number_density_distribution', doExport);

if hasPost
    fig = plot_density_subplots(xPlot, xLabel, tspan, snapIdx, u_true, u_stls, u_post, ...
        '03 Number Density Distribution Subplots', xMin, paper);
else
    fig = plot_density_subplots(xPlot, xLabel, tspan, snapIdx, u_true, u_stls, [], ...
        '03 Number Density Distribution Subplots', xMin, paper);
end
save_paper_figure(fig, figDir, pngDir, '03_number_density_distribution_subplots', doExport);

if isfield(S, 'mass_true') && isfield(S, 'mass_stls')
    fig = new_paper_figure('04 Normalized First Moment Error', paper);
    m0 = max(abs(S.mass_true(1)), eps);
    errTrue = abs((S.mass_true - S.mass_true(1)) ./ m0);
    errStls = abs((S.mass_stls - S.mass_stls(1)) ./ m0);
    semilogy(tspan, max(errTrue, realmin), '-', ...
        'Color', paper.colors.true, 'LineWidth', paper.lineMain); hold on;
    semilogy(tspan, max(errStls, realmin), ':', ...
        'Color', paper.colors.stls, 'LineWidth', paper.lineModel);
    labels = {'Data', 'STLS'};
    if isfield(S, 'mass_post')
        errPost = abs((S.mass_post - S.mass_post(1)) ./ m0);
        semilogy(tspan, max(errPost, realmin), '--', ...
            'Color', paper.colors.post, 'LineWidth', paper.lineModel);
        labels{end+1} = 'Post';
    end
    format_paper_axes(gca, paper);
    xlabel('Time (s)');
    ylabel('Normalized first moment error');
    ylim([1e-20, 1e-10]);
    legend(labels, 'Location', 'best');
    save_paper_figure(fig, figDir, pngDir, '04_normalized_first_moment_error', doExport);
end

if isfield(S, 'relErr_traj_stls')
    fig = new_paper_figure('05 Trajectory Error', paper);
    semilogy(tspan, max(S.relErr_traj_stls, 1e-10), ':', ...
        'Color', paper.colors.stls, 'LineWidth', paper.lineMain); hold on;
    labels = {'STLS kernel'};
    if isfield(S, 'relErr_traj_post')
        semilogy(tspan, max(S.relErr_traj_post, 1e-10), '--', ...
            'Color', paper.colors.post, 'LineWidth', paper.lineModel);
        labels{end+1} = 'Post-processed kernel';
    end
    format_paper_axes(gca, paper);
    xlabel('Time (s)');
    ylabel('Relative L_2 error');
    ylim([1e-10, 1]);
    legend(labels, 'Location', 'best');
    save_paper_figure(fig, figDir, pngDir, '05_trajectory_error', doExport);
end

if hasCoefficients
    fig = plot_stls_coefficients(S.pows(:), S.Xi(:), paper);
    save_paper_figure(fig, figDir, pngDir, '06_stls_power_coefficients', doExport);
else
    fprintf('Coefficient fields pows and Xi not found. Skipped figure 06.\n');
end

fprintf('Paper plots generated from "%s".\n', resultFile);
if doExport
    fprintf('Saved .fig files to "%s".\n', figDir);
    fprintf('Saved .png files to "%s".\n', pngDir);
end
end

function paper = paper_style()
paper.fontName = 'Arial';
paper.fontSize = 6;
paper.axesLineWidth = 0.7;
paper.lineMain = 1.5;
paper.lineModel = 1.2;
paper.lineThin = 1;
paper.markerSize = 2.5;
paper.columnWidthIn = 3.5;
paper.pageWidthIn = 7.16;
paper.columnHeightIn = 2.55;
paper.pageHeightIn = 4.25;
paper.screenDpi = 96;
paper.figurePosition = [100, 100, ...
    paper.columnWidthIn * paper.screenDpi, paper.columnHeightIn * paper.screenDpi];
paper.exportResolution = 600;
paper.colors.true = [0.0000, 0.0000, 0.0000];
paper.colors.stls = [0.0000, 0.4470, 0.7410];
paper.colors.post = [0.8500, 0.3250, 0.0980];
paper.colors.domain = [0.4940, 0.1840, 0.5560];
paper.colors.grid = [0.82, 0.82, 0.82];
paper.colors.snapshots = [ ...
    0.0000, 0.4470, 0.7410;
    0.8500, 0.3250, 0.0980;
    0.9290, 0.6940, 0.1250;
    0.4940, 0.1840, 0.5560;
    0.4660, 0.6740, 0.1880;
    0.3010, 0.7450, 0.9330];
end

function fig = new_paper_figure(figName, paper)
fig = figure('Name', figName, 'Color', 'w', 'Position', paper.figurePosition);
disable_axes_toolbar(fig);
end

function format_paper_axes(ax, paper)
grid(ax, 'off');
box(ax, 'on');
ax.Color = 'w';
ax.XColor = 'k';
ax.YColor = 'k';
ax.FontName = paper.fontName;
ax.FontSize = paper.fontSize;
ax.LineWidth = paper.axesLineWidth;
ax.XMinorGrid = 'off';
ax.YMinorGrid = 'off';
ax.XMinorTick = 'on';
ax.YMinorTick = 'on';
ax.TickDir = 'in';
ax.Layer = 'top';
disable_axes_toolbar(ancestor(ax, 'figure'));
end

function fig = plot_density_overlay(xPlot, xLabel, tspan, snapIdx, uRef, uStls, uPost, figName, ...
    xMin, paper)
fig = new_paper_figure(figName, paper);
ax = axes(fig);
hold on;
for q = 1:numel(snapIdx)
    k = snapIdx(q);
    c = paper.colors.snapshots(mod(q - 1, size(paper.colors.snapshots, 1)) + 1, :);
    plot(xPlot, uRef(:, k), '-', ...
        'Color', c, 'LineWidth', paper.lineMain);
    plot(xPlot, uStls(:, k), ':', ...
        'Color', c, 'LineWidth', paper.lineModel);
    if ~isempty(uPost)
        plot(xPlot, uPost(:, k), '--', ...
            'Color', c, 'LineWidth', paper.lineModel);
    end
end
styleHandles = gobjects(2 + ~isempty(uPost), 1);
styleLabels = {'Data', 'STLS'};
styleHandles(1) = plot(nan, nan, '-', 'Color', 'k', 'LineWidth', paper.lineMain);
styleHandles(2) = plot(nan, nan, ':', 'Color', 'k', 'LineWidth', paper.lineModel);
if ~isempty(uPost)
    styleHandles(3) = plot(nan, nan, '--', 'Color', 'k', 'LineWidth', paper.lineModel);
    styleLabels{3} = 'Post';
end
timeHandles = gobjects(numel(snapIdx), 1);
timeLabels = strings(numel(snapIdx), 1);
for q = 1:numel(snapIdx)
    c = paper.colors.snapshots(mod(q - 1, size(paper.colors.snapshots, 1)) + 1, :);
    timeHandles(q) = plot(nan, nan, '-', 'Color', c, 'LineWidth', paper.lineMain);
    timeLabels(q) = sprintf('t = %.3g sec', tspan(snapIdx(q)));
end
format_paper_axes(ax, paper);
grid(ax, 'off');
xlabel(xLabel);
ylabel('Number of Particles');
legend([styleHandles; timeHandles], [styleLabels(:); cellstr(timeLabels)], ...
    'Location', 'best', 'FontSize', paper.fontSize);
xlim([min(xPlot), xPlot(end)]);
yTop = max(max([uRef(:, snapIdx); uStls(:, snapIdx); optional_matrix(uPost, snapIdx)]));
ylim([0, yTop * 1.1]);
end

function fig = plot_density_subplots(xPlot, xLabel, tspan, snapIdx, uRef, uStls, uPost, figName, ...
    xMin, paper)
fig = new_paper_figure(figName, paper);
tl = tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
panelLetters = 'abcdefghijklmnopqrstuvwxyz';
xLimits = [min(xPlot), xPlot(end)];
yTop = max(max([uRef(:, snapIdx); uStls(:, snapIdx); optional_matrix(uPost, snapIdx)]));
yLimits = [0, yTop * 1.15];
for q = 1:numel(snapIdx)
    k = snapIdx(q);
    ax = nexttile(tl);
    plot(xPlot, uRef(:, k), '-', ...
        'Color', paper.colors.true, 'LineWidth', paper.lineMain); hold on;
    plot(xPlot, uStls(:, k), ':', ...
        'Color', paper.colors.stls, 'LineWidth', paper.lineModel);
    legendNames = {'Data', 'STLS'};
    if ~isempty(uPost)
        plot(xPlot, uPost(:, k), '--', ...
            'Color', paper.colors.post, 'LineWidth', paper.lineModel);
        legendNames{end+1} = 'Post';
    end
    format_paper_axes(ax, paper);
    grid(ax, 'off');
    xlabel(xLabel);
    ylabel('Number of Particles');
    title(sprintf('(%c) t = %.3g sec', panelLetters(q), tspan(k)), ...
        'FontWeight', 'bold', 'Color', 'k');
    if q == 1
        legend(legendNames, 'Location', 'best', 'FontSize', max(paper.fontSize - 2, 6));
    end
    xlim(xLimits);
    ylim(yLimits);
end
disable_axes_toolbar(fig);
end

function M = optional_matrix(A, cols)
if isempty(A)
    M = [];
else
    M = A(:, cols);
end
end

function fig = plot_stls_coefficients(pows, Xi, paper)
fig = new_paper_figure('06 STLS Power Coefficients', paper);
stem(pows, Xi, 'filled', ...
    'Color', paper.colors.stls, ...
    'MarkerFaceColor', paper.colors.stls, ...
    'MarkerEdgeColor', paper.colors.stls, ...
    'LineWidth', paper.lineModel, ...
    'MarkerSize', paper.markerSize);
format_paper_axes(gca, paper);
xlabel('Power, p');
ylabel('Coefficient, \Xi_p');
xlim([min(pows), max(pows)]);
end

function [xPlot, xLabel, xMin] = scaled_x_axis(x, caseName)
xmax = max(abs(x));
if xmax < 1e-2
    xPlot = 1e6 * x;
    xLabel = 'Particle size, x (\mum)';
elseif strcmpi(caseName, 'powerlaw')
    xPlot = x;
    xLabel = 'Particle size, x (mm)';
else
    xPlot = x;
    xLabel = 'Particle size, x';
end
xMin = max(xPlot(2), eps);
end

function save_paper_figure(fig, figDir, pngDir, baseName, doExport)
if ~doExport
    return;
end
apply_ieee_size(fig, baseName);
style_legends(fig);
disable_axes_toolbar(fig);
drawnow;
apply_midpoint_minor_ticks(fig);
drawnow;
savefig(fig, fullfile(figDir, [baseName, '.fig']));
pngFile = fullfile(pngDir, [baseName, '.png']);
try
    print(fig, pngFile, '-dpng', sprintf('-r%d', paper_style().exportResolution));
catch
    exportgraphics(fig, pngFile, 'Resolution', paper_style().exportResolution);
end
end

function apply_ieee_size(fig, baseName)
paper = paper_style();
if startsWith(baseName, '02_') || startsWith(baseName, '03_')
    widthIn = paper.pageWidthIn;
    heightIn = paper.pageHeightIn;
else
    widthIn = paper.columnWidthIn;
    heightIn = paper.columnHeightIn;
end
try
    fig.Units = 'inches';
    fig.Position = [1, 1, widthIn, heightIn];
    fig.PaperUnits = 'inches';
    fig.PaperPosition = [0, 0, widthIn, heightIn];
    fig.PaperSize = [widthIn, heightIn];
catch
end
end

function style_legends(fig)
try
    legends = findall(fig, 'Type', 'Legend');
    for i = 1:numel(legends)
        legends(i).Color = 'w';
        legends(i).TextColor = 'k';
        legends(i).Box = 'off';
    end
catch
end
end

function apply_midpoint_minor_ticks(fig)
try
    axesList = findall(fig, 'Type', 'axes');
    for i = 1:numel(axesList)
        ax = axesList(i);
        set_midpoint_minor_ticks(ax, 'X');
        set_midpoint_minor_ticks(ax, 'Y');
    end
catch
end
end

function set_midpoint_minor_ticks(ax, axisName)
try
    ticks = ax.([axisName, 'Tick']);
    ticks = ticks(isfinite(ticks));
    if numel(ticks) < 2
        return;
    end
    scale = ax.([axisName, 'Scale']);
    if strcmpi(scale, 'log')
        minorTicks = sqrt(ticks(1:end-1) .* ticks(2:end));
    else
        minorTicks = 0.5 .* (ticks(1:end-1) + ticks(2:end));
    end
    ruler = ax.([axisName, 'Axis']);
    ruler.MinorTickValues = minorTicks;
catch
end
end

function Delta = estimate_cell_widths(x)
x = x(:);
N = numel(x);
xh = zeros(N+1, 1);
xh(1) = 0;
for i = 2:N
    xh(i) = 0.5 * (x(i-1) + x(i));
end
xh(N+1) = x(N) + 0.5 * (x(N) - x(N-1));
Delta = diff(xh);
end

function caseName = derive_case_name(S, resultFile)
if isfield(S, 'kernelMode') && ~isempty(S.kernelMode)
    caseName = char(string(S.kernelMode));
    return;
end
[resultDir, stem] = fileparts(resultFile);
[~, parent] = fileparts(fileparts(resultDir));
if ~isempty(parent) && ~strcmpi(parent, 'Cases')
    caseName = parent;
else
    caseName = stem;
end
end

function cleanName = sanitize_folder_name(name)
cleanName = char(string(name));
cleanName = regexprep(cleanName, '[<>:"/\\|?*]', '_');
cleanName = strtrim(cleanName);
if isempty(cleanName)
    cleanName = 'case';
end
end

function ensure_folder(folderName)
if ~isfolder(folderName)
    mkdir(folderName);
end
end

function disable_axes_toolbar(fig)
try
    axesList = findall(fig, 'Type', 'axes');
    for i = 1:numel(axesList)
        ax = axesList(i);
        if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
            ax.Toolbar.Visible = 'off';
        end
    end
catch
end
end
