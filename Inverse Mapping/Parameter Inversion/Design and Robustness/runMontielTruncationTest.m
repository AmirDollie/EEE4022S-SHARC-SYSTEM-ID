%% runMontielTruncationTest.m
% F1 validation, diagnostic: are the remaining differences from Montiel et al. (2013) explained by the accuracy
% of HIS solution? (compareMontielValidation, 3 Dec 2026: 18/24 curves within 5 %; the failures are A11 at low
% frequency and A21, all within 0.005 of the incident amplitude; the 10 mm A21 notch is 0.083 Hz below his.)
%
% WHY. Montiel's model is the same as ours (thin plate, free edge, draught d, Gegenbauer corner functions), but
% solved to "an accuracy of at least two decimal places (for a unit incident wave amplitude)" (Part 1, sec. 3.1),
% i.e. +-0.005, and "two to three significant digit accuracy" (Part 2, sec. 2). Ours is converged to ~3e-5
% (testMontielValidation check 9). His truncation is not published. If his residual truncation error explains
% the differences, then OUR model, cut to a coarse truncation that is accurate to two decimals, should show
% differences of the same kind: absolute, ~1e-3, and visible only in the small modes; and the shallow 10 mm A21
% notch, whose position depends on a tiny residual, should move by several hundredths of a Hz.
%
% METHOD. A ladder of coarse truncations, M = Mo in {4, 8, 16, 32, 64} x P in {2, 4, 10} with M > P (12 settings;
% more corner functions than plate modes is ill-posed) (M plate evanescent
% modes, Mo open-water modes, P Gegenbauer corner functions; the production setting is [800 10 20000]). For
% each: the 8 modal RAOs of the three discs on f = 0.5:0.0125:1.5 Hz (81 points, which contain the 41 of the
% production sweep), and the A21 and heave notches refined by golden-section search.
%
% PREDICTIONS (fixed here, before the run)
%   P1  some truncations are "two-decimal": max |RAO - production| <= 0.005 over all modes, discs, frequencies.
%   P2  among the two-decimal truncations, the 10 mm A21 notch moves by >= 0.04 Hz from the production notch
%       (half the observed 0.083 Hz). Supported if yes; REJECTED if every two-decimal truncation moves it by
%       < 0.01 Hz (then his accuracy cannot explain it and another cause must be found); otherwise partial.
%   P3  (direction) the movements go TOWARDS Montiel's notches (upwards in frequency), and the A11 offsets
%       towards his A11 values; reported for every truncation.
%   Not a fit: E, rho, H are never changed; the truncation ladder is fixed above and reported in full.
%
% PRECONDITIONS. runMontielValidation and compareMontielValidation have run; no uncommitted .m files.
% COST. 15 truncations x 3 discs x 81 frequencies (~3600 coarse solves) + notch searches: about 10-15 min.
% OUTPUT. Results/F1/MontielTruncation/.
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/.   (F1, 2026-12-03)

ALLOW_DIRTY = false;     % true: run with uncommitted .m files (provenance is then NOT the logged commit)
Mlad = [4 8 16 32 64];   % M = Mo
Plad = [2 4 10];
fG = 0.5:0.0125:1.5;     % contains the production sweep's 0.5:0.025:1.5
TWO_DEC = 0.005;         % "accuracy of at least two decimal places" (Montiel Part 1, sec. 3.1)
P2_YES = 0.04; P2_NO = 0.01;   % Hz, prediction P2 thresholds

P = setupStudyPaths();
cfg = defineStudyScenarios();
T = montielTools(); Tm = m1Tools();
C = cfg.montiel;
run = startStudy('MontielTruncation', 'Does the accuracy of Montiel''s solution explain the residual differences?', ...
    fullfile(P.results, 'F1'));

try
%% ---- 0  provenance ---------------------------------------------------------------------------------------------------
[st0, gitOut] = system(sprintf('git -C "%s" status --porcelain', P.root));
if st0 ~= 0
    fprintf('  WARNING: git status failed (%s); the code state cannot be checked.\n', strtrim(gitOut));
else
    [clean, dirty] = Tm.cleanTree(gitOut);
    if ~clean
        fprintf('  uncommitted .m files:\n'); fprintf('    %s\n', dirty{:});
        if ~ALLOW_DIRTY && C.requireCleanTree
            error('MontielTrunc:dirtyTree', '%d uncommitted .m file(s): commit first (or set ALLOW_DIRTY = true).', numel(dirty));
        end
        fprintf('  *** ALLOW_DIRTY: this run is NOT reproducible from commit %s ***\n', run.commit);
    else
        fprintf('  working tree clean (.m files): the code that runs is commit %s\n', run.commit);
    end
end

%% ---- 1  inputs: production sweep, production notches, Montiel's curves -----------------------------------------------
R = loadLatest(fullfile(P.results, 'F1', 'Montiel'), 'Montiel_2*.mat');
Cmp = loadLatest(fullfile(P.results, 'F1', 'MontielCompare'), 'MontielCompare_2*.mat');
D = R.discs; L = R.modes; names = R.modeNames; fP = R.f(:).';
nD = numel(D); nM = size(L, 1); nG = numel(fG);
tags = arrayfun(@(k) sprintf('A%d%d', L(k, 1), L(k, 2)), 1:nM, 'UniformOutput', false);
iP = arrayfun(@(x) find(abs(fG - x) < 1e-9, 1), fP);          % production frequencies inside the fine grid
if numel(iP) ~= numel(fP), error('MontielTrunc:grid', 'fG must contain the production frequencies.'); end
digDir = fullfile(P.root, C.digitisedDir);
His = nan(nD, numel(fP), nM);
for i = 1:nD
    for k = 1:nM
        M = readmatrix(fullfile(digDir, sprintf('%s_%s_model.csv', tags{k}, D(i).name)), 'NumHeaderLines', 1);
        [~, iu] = unique(M(:, 1)); His(i, :, k) = interpLog(M(iu, :), fP, 0.015);
    end
end
% the notches to follow: those of the production comparison (refined), with Montiel's positions
nb = Cmp.notches;
fprintf('\nStep 1: production sweep %s, comparison %s\n', R.tools, Cmp.sweepFile);
fprintf('  notches followed (production refined / Montiel):\n');
for z = 1:numel(nb), fprintf('    %-5s %-10s %.4f / %.3f Hz\n', nb(z).disc, nb(z).mode, nb(z).fOurs, nb(z).fHis); end
fprintf('  ladder: M = Mo in %s, P in %s, on %d frequencies (%.4f Hz steps)\n', mat2str(Mlad), mat2str(Plad), nG, fG(2) - fG(1));

%% ---- 2  the ladder -------------------------------------------------------------------------------------------------
B = T.basis(L, D(1).Rn, C.nu);
[MM, PP] = ndgrid(Mlad, Plad); trs = [MM(:), PP(:)];
trs = trs(trs(:, 1) > trs(:, 2), :);                         % more corner functions than plate modes is ill-posed
nT = size(trs, 1);
RAOt = nan(nT, nD, nG, nM);
NotchT = nan(nT, numel(nb));
fprintf('\nStep 2: %d truncations x %d discs x %d frequencies\n', nT, nD, nG);
fprintf('  %4s %3s %8s %10s %10s %10s | notch shifts from production (Hz):', 'M=Mo', 'P', 'time', 'max|d| all', 'large', 'A11,A21');
fprintf(' %s', strjoin(arrayfun(@(b) sprintf('%s-%s', b.disc, strtok(b.mode)), nb, 'UniformOutput', false), ' ')); fprintf('\n');
large = ~ismember(tags, {'A11', 'A21'});
stats = struct('M', {}, 'P', {}, 'maxAll', {}, 'maxLarge', {}, 'maxSmall', {}, 'twoDec', {}, 'shift', {}, ...
    'hisSmall', {}, 'hisLarge', {}, 'seconds', {});
for t = 1:nT
    tr = [trs(t, 1), trs(t, 2), 4, trs(t, 1)];                   % [M P N Mo], N = 4 as in montielTools.solve
    tt = tic;
    for i = 1:nD
        for q = 1:nG
            RAOt(t, i, q, :) = raoAt(fG(q), D(i), B, L, T, C, tr);
        end
    end
    for z = 1:numel(nb)
        i = find(strcmp({D.name}, nb(z).disc)); k = find(strcmp(names, nb(z).mode));
        y = squeeze(RAOt(t, i, :, k)).';
        q0 = deepestInteriorMin(y);
        if ~isnan(q0), NotchT(t, z) = refineNotch(fG(q0), fG(2) - fG(1), D(i), k, B, L, T, C, tr); end
    end
    d = abs(squeeze(RAOt(t, :, iP, :)) - R.RAO);                % vs production, nD x 41 x nM
    dh = abs(squeeze(RAOt(t, :, iP, :)) - His);                 % vs Montiel
    sh = NotchT(t, :) - [nb.fOurs];
    stats(t) = struct('M', trs(t, 1), 'P', trs(t, 2), 'maxAll', max(d(:)), ...
        'maxLarge', max(reshape(d(:, :, large), 1, [])), 'maxSmall', max(reshape(d(:, :, ~large), 1, [])), ...
        'twoDec', max(d(:)) <= TWO_DEC, 'shift', sh, ...
        'hisSmall', max(reshape(dh(:, :, ~large), 1, []), [], 'omitnan'), ...
        'hisLarge', max(reshape(dh(:, :, large), 1, []), [], 'omitnan'), 'seconds', toc(tt));
    s = stats(t);
    fprintf('  %4d %3d %7.0fs %10.5f %10.5f %10.5f |%s%s\n', s.M, s.P, s.seconds, s.maxAll, s.maxLarge, s.maxSmall, ...
        sprintf(' %+8.4f', sh), ternary(s.twoDec, '   two-decimal', ''));
end

%% ---- 3  predictions ------------------------------------------------------------------------------------------------
z10 = find(strcmp({nb.disc}, '10mm') & strcmp({nb.mode}, names{strcmp(tags, 'A21')}), 1);
two = find([stats.twoDec]);
fprintf('\nStep 3: predictions (fixed in the header before the run)\n');
fprintf('  P1  two-decimal truncations (max |d| <= %.3f vs production): %d of %d  -> %s\n', TWO_DEC, numel(two), nT, ...
    ternary(~isempty(two), 'SUPPORTED', 'NOT SUPPORTED (no truncation in the ladder is two-decimal)'));
if isempty(two) || isempty(z10)
    v2 = 'NOT TESTABLE'; sh10 = [];
else
    sh10 = arrayfun(@(s) s.shift(z10), stats(two));
    if max(abs(sh10)) >= P2_YES
        v2 = 'SUPPORTED';
    elseif max(abs(sh10)) < P2_NO
        v2 = 'REJECTED';
    else
        v2 = 'PARTIAL';
    end
end
fprintf('  P2  10 mm A21 notch shift among the two-decimal truncations: %s Hz (max |shift| %.4f; observed 0.083)  -> %s\n', ...
    mat2str(sh10, 3), maxOrNaN(abs(sh10)), v2);
obs = [nb.fHis] - [nb.fOurs];                                   % Montiel minus ours
toward = nan(nT, numel(nb));
for t = 1:nT, toward(t, :) = double(sign(stats(t).shift) == sign(obs) & stats(t).shift ~= 0); end
toward(isnan(NotchT) | isnan(repmat(obs, nT, 1))) = NaN;      % notch lost at that truncation, or no Montiel notch
fprintf('  P3  direction: fraction of (truncation, notch) shifts towards Montiel''s notch: %.0f%% (all), %.0f%% (two-decimal)\n', ...
    100 * mean(toward(:), 'omitnan'), 100 * mean(reshape(toward(two, :), 1, []), 'omitnan'));
[~, best] = min([stats.hisSmall]);
fprintf(['      closest to Montiel''s A11/A21: M = %d, P = %d: max |ours - his| in A11, A21 %.5f (production %.5f); ' ...
    'large modes %.5f (production %.5f)\n'], stats(best).M, stats(best).P, stats(best).hisSmall, ...
    max(reshape(abs(R.RAO(:, :, ~large) - His(:, :, ~large)), 1, []), [], 'omitnan'), stats(best).hisLarge, ...
    max(reshape(abs(R.RAO(:, :, large) - His(:, :, large)), 1, []), [], 'omitnan'));

%% ---- 4  figures and tables -----------------------------------------------------------------------------------------
plotCurves(fG, RAOt, trs, R, His, fP, D, names, tags, 'A21', Plad, run, 1);
plotCurves(fG, RAOt, trs, R, His, fP, D, names, tags, 'A11', Plad, run, 2);
plotNotches(stats, nb, Mlad, Plad, run);
plotError(stats, Mlad, Plad, TWO_DEC, run);
rows = cell(nT, 7 + numel(nb));
for t = 1:nT
    s = stats(t);
    rows(t, :) = [{s.M, s.P, s.maxAll, s.maxLarge, s.maxSmall, s.twoDec, s.hisSmall}, num2cell(NotchT(t, :))];
end
writeStudyCsv(run, 'ladder', [{'M_eq_Mo', 'P', 'maxabs_vs_production', 'maxabs_large_modes', 'maxabs_A11_A21', ...
    'two_decimal', 'maxabs_A11_A21_vs_montiel'}, arrayfun(@(b) sprintf('notch_%s_%s_Hz', b.disc, strtok(b.mode)), ...
    nb, 'UniformOutput', false)], rows);

results = struct('ladder', trs, 'fGrid', fG, 'RAO', RAOt, 'notches', NotchT, 'followed', nb, 'stats', stats, ...
    'P2', v2, 'twoDecimal', TWO_DEC);
sm = {sprintf('Truncation ladder M = Mo %s x P %s; production [800 10 20000] (sweep %s).', mat2str(Mlad), ...
        mat2str(Plad), R.tools), ...
    sprintf('P1: %d of %d truncations are two-decimal (max |RAO - production| <= %.3f).', numel(two), nT, TWO_DEC), ...
    sprintf('P2: 10 mm A21 notch shift among two-decimal truncations, max %.4f Hz (observed 0.083) -> %s.', ...
        maxOrNaN(abs(sh10)), v2), ...
    sprintf('P3: %.0f%% of notch shifts point towards Montiel''s notches (two-decimal truncations).', ...
        100 * mean(reshape(toward(two, :), 1, []), 'omitnan')), ...
    sprintf('Closest to his A11/A21: M = %d, P = %d, max |ours - his| %.5f in A11/A21.', stats(best).M, ...
        stats(best).P, stats(best).hisSmall)};
run = finishStudy(run, results, cfg, sm);
catch err
    diary('off');
    rethrow(err);
end

%% ================================================================================================
function S = loadLatest(d, pattern)
F = dir(fullfile(d, pattern));
if isempty(F), error('MontielTrunc:missing', 'No %s in %s: run the earlier step first.', pattern, d); end
nm = sort({F.name});
L = load(fullfile(d, nm{end}), 'results');
S = L.results;
end

function r = raoAt(fq, disc, B, L, T, C, tr)
dat = T.solve(T.alphaOf(fq, disc), disc, tr);
r = T.rao(T.amplitudes(@(rr) T.radialField(dat, rr), B, C.nq), L, dat.k0);
end

function q0 = deepestInteriorMin(y)
q = find(y(2:end - 1) < y(1:end - 2) & y(2:end - 1) < y(3:end)) + 1;
if isempty(q), q0 = NaN; return; end
[~, j] = min(y(q)); q0 = q(j);
end

function fBest = refineNotch(f0, h, disc, k, B, L, T, C, tr)
g = (sqrt(5) - 1) / 2; a = f0 - h; b = f0 + h;
x1 = b - g * (b - a); x2 = a + g * (b - a);
r1 = raoAt(x1, disc, B, L, T, C, tr); r2 = raoAt(x2, disc, B, L, T, C, tr);
while b - a > 1e-4
    if r1(k) < r2(k)
        b = x2; x2 = x1; r2 = r1; x1 = b - g * (b - a); r1 = raoAt(x1, disc, B, L, T, C, tr);
    else
        a = x1; x1 = x2; r1 = r2; x2 = a + g * (b - a); r2 = raoAt(x2, disc, B, L, T, C, tr);
    end
end
if r1(k) < r2(k), fBest = x1; else, fBest = x2; end
end

function y = interpLog(M, fq, maxGap)
fm = M(:, 1); rm = M(:, 2); y = nan(size(fq));
for q = 1:numel(fq)
    j = find(fm <= fq(q) + 1e-9, 1, 'last');
    if isempty(j), continue; end
    if abs(fm(j) - fq(q)) < 1e-9, y(q) = rm(j); continue; end
    if j == numel(fm) || fm(j + 1) - fm(j) > maxGap, continue; end
    t = (fq(q) - fm(j)) / (fm(j + 1) - fm(j));
    y(q) = exp((1 - t) * log(rm(j)) + t * log(rm(j + 1)));
end
end

function plotCurves(fG, RAOt, trs, R, His, fP, D, names, tags, tag, Plad, run, num)
% one panel per disc: the mode at every M of the ladder (P = middle value), production, Montiel
k = find(strcmp(tags, tag));
Pm = Plad(ceil(numel(Plad) / 2));
sel = find(trs(:, 2) == Pm);
cm = parula(numel(sel) + 1);
fig = figure('Color', 'w', 'Position', [60 60 1350 430]);
tl = tiledlayout(fig, 1, numel(D), 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s: coarse truncations (P = %d, colours by M = Mo), production (black), Montiel et al. (dashed)', ...
    names{k}, Pm));
for i = 1:numel(D)
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on'); set(ax, 'YScale', 'log');
    for j = 1:numel(sel)
        plot(ax, fG, squeeze(RAOt(sel(j), i, :, k)), '-', 'Color', cm(j, :), 'LineWidth', 1.1, ...
            'DisplayName', sprintf('M = Mo = %d', trs(sel(j), 1)));
    end
    plot(ax, fP, squeeze(R.RAO(i, :, k)), 'k-', 'LineWidth', 2, 'DisplayName', 'production [800 10 20000]');
    plot(ax, fP, squeeze(His(i, :, k)), 'k--', 'LineWidth', 1.4, 'DisplayName', 'Montiel et al. (2013)');
    xlim(ax, [0.5 1.5]); xlabel(ax, 'f (Hz)'); ylabel(ax, 'RAO'); title(ax, sprintf('%s disc', D(i).name));
    if i == 1, legend(ax, 'Location', 'best'); end
end
saveSharcFigure(fig, run, num, sprintf('%s_ladder', tag));
end

function plotNotches(stats, nb, Mlad, Plad, run)
% notch frequency against M for each P; production (solid) and Montiel +- his half-width (band)
fig = figure('Color', 'w', 'Position', [60 60 1350 430]);
tl = tiledlayout(fig, 1, numel(nb), 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Notch frequency vs truncation (lines: P). Black: production. Grey band: Montiel et al. (2013) \pm reading width');
mk = {'o-', 's-', 'd-'};
for z = 1:numel(nb)
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on'); set(ax, 'XScale', 'log');
    if ~isnan(nb(z).fHis)
        patch(ax, [Mlad(1) / 1.5, 1200, 1200, Mlad(1) / 1.5], nb(z).fHis + nb(z).hisHalf * [-1 -1 1 1], ...
            [0.6 0.6 0.6], 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    for p = 1:numel(Plad)
        sel = [stats.P] == Plad(p);
        fz = arrayfun(@(s) s.shift(z), stats(sel)) + nb(z).fOurs;
        plot(ax, [stats(sel).M], fz, mk{p}, 'LineWidth', 1.2, 'DisplayName', sprintf('P = %d', Plad(p)));
    end
    plot(ax, 800, nb(z).fOurs, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'k', 'DisplayName', 'production');
    yline(ax, nb(z).fOurs, 'k-', 'HandleVisibility', 'off');
    xlim(ax, [Mlad(1) / 1.5, 1200]); xlabel(ax, 'M = Mo'); ylabel(ax, 'notch f (Hz)');
    title(ax, sprintf('%s %s', nb(z).disc, nb(z).mode));
    if z == 1, legend(ax, 'Location', 'best'); end
end
saveSharcFigure(fig, run, 3, 'notch_vs_truncation');
end

function plotError(stats, Mlad, Plad, twoDec, run)
fig = figure('Color', 'w', 'Position', [60 60 900 420]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'max |RAO - production| over discs and frequencies. Red: two decimal places (Montiel''s stated accuracy)');
lab = {'large modes (heave, pitch, A20, A30, A40, A01)', 'small modes (A11, A21)'};
fld = {'maxLarge', 'maxSmall'};
mk = {'o-', 's-', 'd-'};
for c = 1:2
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on'); set(ax, 'XScale', 'log', 'YScale', 'log');
    for p = 1:numel(Plad)
        sel = [stats.P] == Plad(p);
        plot(ax, [stats(sel).M], [stats(sel).(fld{c})], mk{p}, 'LineWidth', 1.2, 'DisplayName', sprintf('P = %d', Plad(p)));
    end
    yline(ax, twoDec, 'r-', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xlim(ax, [Mlad(1) / 1.5, Mlad(end) * 1.5]); xlabel(ax, 'M = Mo'); ylabel(ax, 'max |difference|'); title(ax, lab{c});
    legend(ax, 'Location', 'best');
end
saveSharcFigure(fig, run, 4, 'error_vs_truncation');
end

function m = maxOrNaN(v)
if isempty(v), m = NaN; else, m = max(v); end
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
