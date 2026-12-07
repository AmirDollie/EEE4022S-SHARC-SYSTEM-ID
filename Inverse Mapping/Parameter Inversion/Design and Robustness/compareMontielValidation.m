%% compareMontielValidation.m
% F1 external validation, plan step 5: our EMM modal RAOs (runMontielValidation) against Montiel et al. (2013,
% Part 2, Figs 2-3): his model curves and his basin measurements, extracted from the vector PDF
% (docs/montiel_digitised, plan step 4).
%
% WHAT IT DOES
%   1  loads the latest runMontielValidation .mat (our RAOs, 3 discs x 41 frequencies x 8 modes) and the 48
%      digitised CSVs (his model curve and his measurements with error bars, per mode and disc)
%   2  notches: refines each of our notches by a golden-section search on the EMM (about 16 solves per notch;
%      REFINE_NOTCHES = false skips it) and locates his (a gap where his curve leaves the axes, or a local
%      minimum); compares the frequencies against cfg.montiel.accept.notchHz
%   3  ours vs his MODEL at our 41 frequencies (his curve interpolated linearly in log RAO): relative and
%      absolute differences; verdict against cfg.montiel.accept.modelRel, excluding +-notchExclHz around the
%      notches; the same statistics without exclusion and, post hoc, where his RAO >= 0.05
%   4  ours (and his model) vs the MEASUREMENTS at 0.6..1.3 Hz: relative differences, how often we fall inside
%      the error bar; reported, not judged (plan section 5)
%   5  figures (plain MATLAB, not the SHARC style):
%        fig1  rigid modes, his Fig 2 layout: ours, his model, his measurements
%        fig2  flexural modes, his Fig 3 layout
%        fig3  |relative difference| from his model vs f (criterion band, notch zones shaded)
%        fig4  |absolute difference| from his model vs f
%        fig5  predicted vs measured, ours and his model
%   6  tables (CSV) and summary
%
% PRECONDITIONS. runMontielValidation has run; docs/montiel_digitised holds the CSVs; no uncommitted .m files.
% COST. Seconds without notch refinement; about 2 min with it (the 10 mm solves are the slowest).
% OUTPUT. Results/F1/MontielCompare/.
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/.   (F1, 2026-12-03)

ALLOW_DIRTY = false;     % true: run with uncommitted .m files (provenance is then NOT the logged commit)
REFINE_NOTCHES = true;   % false: use the parabolic notch estimates of the sweep (0.025 Hz grid), no EMM solves

P = setupStudyPaths();
cfg = defineStudyScenarios();
T = montielTools(); Tm = m1Tools();
C = cfg.montiel; acc = C.accept;
run = startStudy('MontielCompare', 'Comparison with Montiel et al. (2013): model curves and measurements', ...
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
            error('MontielCompare:dirtyTree', '%d uncommitted .m file(s): commit first (or set ALLOW_DIRTY = true).', numel(dirty));
        end
        fprintf('  *** ALLOW_DIRTY: this run is NOT reproducible from commit %s ***\n', run.commit);
    else
        fprintf('  working tree clean (.m files): the code that runs is commit %s\n', run.commit);
    end
end

%% ---- 1  inputs -------------------------------------------------------------------------------------------------------
sweepDir = fullfile(P.results, 'F1', 'Montiel');
S = dir(fullfile(sweepDir, 'Montiel_2*.mat'));
if isempty(S), error('MontielCompare:noSweep', 'No runMontielValidation results in %s: run it first.', sweepDir); end
sweepNames = sort({S.name});
sweepFile = fullfile(sweepDir, sweepNames{end});
Ls = load(sweepFile, 'results', 'runInfo');
R = Ls.results;
sweepCommit = '?'; if isfield(Ls, 'runInfo') && isfield(Ls.runInfo, 'commit'), sweepCommit = Ls.runInfo.commit; end
D = R.discs; L = R.modes; names = R.modeNames; f = R.f(:).';
nD = numel(D); nM = size(L, 1); nF = numel(f);
tags = arrayfun(@(k) sprintf('A%d%d', L(k, 1), L(k, 2)), 1:nM, 'UniformOutput', false);
tr = R.truncation;
fprintf('\nStep 1: inputs\n  our sweep: %s (code commit %s), truncation %s, %d discs x %d frequencies x %d modes\n', ...
    sweepNames{end}, sweepCommit, mat2str(tr), nD, nF, nM);

digDir = fullfile(P.root, C.digitisedDir);
Mm = cell(nD, nM); Ex = cell(nD, nM);      % his model curve [f RAO]; his measurements [f RAO lo hi]
for i = 1:nD
    for k = 1:nM
        Mm{i, k} = readDigitised(digDir, tags{k}, D(i).name, 'model');
        Ex{i, k} = readDigitised(digDir, tags{k}, D(i).name, 'exp');
    end
end
fprintf('  digitised: %s (48 CSVs: model curve and measurements per mode and disc)\n', digDir);
MAXGAP = 0.015;     % Hz: his curves are sampled every ~0.01 Hz; a larger gap is where the curve left the axes

%% ---- 2  notches ------------------------------------------------------------------------------------------------------
fprintf('\nStep 2: notches (ours: %s; Montiel: gap where his curve leaves the axes, or local minimum)\n', ...
    ternary(REFINE_NOTCHES, 'golden-section search on the EMM', 'parabolic estimate on the sweep grid'));
B = T.basis(L, D(1).Rn, C.nu);
extra = cell(1, nD);                       % extra (f, RAO all modes) from the refinement, merged into the plots
nb = struct('disc', {}, 'k', {}, 'mode', {}, 'fOurs', {}, 'fHis', {}, 'hisHalf', {}, 'hisType', {}, 'df', {}, 'verdict', {});
for z = 1:numel(R.notches)
    nz = R.notches(z);
    i = find(strcmp({D.name}, nz.disc)); k = find(strcmp(names, nz.mode));
    fz = nz.fHz;
    if REFINE_NOTCHES
        tN = tic;
        [fz, ev] = refineNotch(fz, f(2) - f(1), D(i), k, B, L, T, C, tr);
        extra{i} = [extra{i}; ev];
        fprintf('  %-5s %-10s ours: %.4f Hz (grid estimate %.3f; %d solves, %.0f s)\n', nz.disc, nz.mode, fz, ...
            nz.fHz, size(ev, 1), toc(tN));
    end
    hn = montielNotches(Mm{i, k}, MAXGAP);
    if isempty(hn)
        nb(end + 1) = struct('disc', nz.disc, 'k', k, 'mode', nz.mode, 'fOurs', fz, 'fHis', NaN, 'hisHalf', NaN, ...
            'hisType', 'none', 'df', NaN, 'verdict', 'NO MONTIEL NOTCH'); %#ok<SAGROW>
        continue;
    end
    [~, j] = min(abs([hn.f] - fz)); h = hn(j);
    df = fz - h.f;
    if h.half > acc.notchHz && abs(df) <= h.half
        v = 'INDETERMINATE (his notch is off the axes over a wider band than the tolerance; ours inside it)';
    elseif abs(df) <= acc.notchHz
        v = 'PASS';
    else
        v = 'FAIL';
    end
    nb(end + 1) = struct('disc', nz.disc, 'k', k, 'mode', nz.mode, 'fOurs', fz, 'fHis', h.f, 'hisHalf', h.half, ...
        'hisType', h.type, 'df', df, 'verdict', v); %#ok<SAGROW>
end
fprintf('\n  %-5s %-10s %9s %16s %9s  %s\n', 'disc', 'mode', 'ours (Hz)', 'Montiel (Hz)', 'diff', ...
    sprintf('verdict (|diff| <= %.2f Hz)', acc.notchHz));
for z = 1:numel(nb)
    fprintf('  %-5s %-10s %9.4f %9.3f +-%.3f %+9.4f  %s (%s)\n', nb(z).disc, nb(z).mode, nb(z).fOurs, nb(z).fHis, ...
        nb(z).hisHalf, nb(z).df, nb(z).verdict, nb(z).hisType);
end

%% ---- 3  ours vs his model --------------------------------------------------------------------------------------------
fprintf('\nStep 3: ours vs Montiel''s model at our %d frequencies (his curve interpolated in log RAO)\n', nF);
fprintf('  criterion: |ours / his - 1| <= %.0f%% outside +-%.2f Hz of the notches (notch zone defined 3 Dec, see cfg)\n', ...
    100 * acc.modelRel, acc.notchExclHz);
His = nan(nD, nF, nM); Excl = false(nD, nF, nM);
ms = struct('disc', {}, 'mode', {}, 'n', {}, 'nCrit', {}, 'medRel', {}, 'maxRel', {}, 'maxRelCrit', {}, ...
    'fWorst', {}, 'maxAbs', {}, 'medAbs', {}, 'maxRelBig', {}, 'verdict', {});
fprintf('  %-5s %-10s %3s %3s %8s %8s %9s %7s %9s %9s %9s  %s\n', 'disc', 'mode', 'n', 'nC', 'med rel', 'max rel', ...
    'max (C)', 'at f', 'max abs', 'med abs', 'his>=.05', 'verdict');
for i = 1:nD
    for k = 1:nM
        his = interpLog(Mm{i, k}, f, MAXGAP);
        His(i, :, k) = his;
        fn = [[nb(strcmp({nb.disc}, D(i).name) & [nb.k] == k).fOurs], ...
              [nb(strcmp({nb.disc}, D(i).name) & [nb.k] == k).fHis]];
        hn = montielNotches(Mm{i, k}, MAXGAP);
        fn = [fn, [hn.f]]; fn = fn(~isnan(fn)); %#ok<AGROW>
        ex = false(1, nF);
        for q = 1:numel(fn), ex = ex | abs(f - fn(q)) < acc.notchExclHz; end
        Excl(i, :, k) = ex;
        ours = reshape(R.RAO(i, :, k), 1, []);
        ok = ~isnan(his);
        rel = abs(ours ./ his - 1); ab = abs(ours - his);
        crit = ok & ~ex; big = ok & his >= 0.05;
        [mc, w] = max(rel .* crit); fw = f(w);
        if ~any(crit), mc = NaN; fw = NaN; end
        v = 'PASS'; if any(crit) && mc > acc.modelRel, v = 'FAIL'; end
        ms(end + 1) = struct('disc', D(i).name, 'mode', names{k}, 'n', nnz(ok), 'nCrit', nnz(crit), ...
            'medRel', median(rel(ok)), 'maxRel', max(rel(ok)), 'maxRelCrit', mc, 'fWorst', fw, ...
            'maxAbs', max(ab(ok)), 'medAbs', median(ab(ok)), 'maxRelBig', maxOrNaN(rel(big)), 'verdict', v); %#ok<SAGROW>
        s = ms(end);
        fprintf('  %-5s %-10s %3d %3d %7.2f%% %7.2f%% %8.2f%% %7.3f %9.5f %9.5f %8.2f%%  %s\n', s.disc, s.mode, s.n, ...
            s.nCrit, 100 * s.medRel, 100 * s.maxRel, 100 * s.maxRelCrit, s.fWorst, s.maxAbs, s.medAbs, ...
            100 * s.maxRelBig, s.verdict);
    end
end
nPassM = nnz(strcmp({ms.verdict}, 'PASS'));
allAbs = [ms.maxAbs];
fprintf('  -> %d of %d curves pass; largest absolute difference anywhere %.5f (units of incident amplitude)\n', ...
    nPassM, numel(ms), max(allAbs));
fprintf('     (columns: n = frequencies where his curve exists; nC = of those, outside the notch zones (criterion);\n');
fprintf('      his>=.05 = max relative difference where his RAO >= 0.05, a post hoc view, not the criterion)\n');

%% ---- 4  ours vs the measurements -------------------------------------------------------------------------------------
fprintf('\nStep 4: ours and Montiel''s model vs the measurements (reported, not judged)\n');
fprintf('  rel = predicted / measured - 1; "in bar" = ours inside the +-1 std error bar; Montiel ignores RAO < 0.01\n');
xs = struct('disc', {}, 'mode', {}, 'n', {}, 'medRelOurs', {}, 'medRelHis', {}, 'medAbsRelOurs', {}, ...
    'inBar', {}, 'nSmall', {});
xp = cell(0, 8);
fprintf('  %-5s %-10s %2s %10s %10s %10s %7s %8s\n', 'disc', 'mode', 'n', 'med ours', 'med his', 'med |ours|', ...
    'in bar', 'n<0.01');
for i = 1:nD
    for k = 1:nM
        e = Ex{i, k};
        if isempty(e), continue; end
        fNom = round(e(:, 1).' * 10) / 10;                      % digitised to 0.004 Hz: the test frequencies
        ours = zeros(size(fNom)); his = interpLog(Mm{i, k}, fNom, MAXGAP);
        for q = 1:numel(fNom), ours(q) = R.RAO(i, abs(f - fNom(q)) < 1e-9, k); end
        meas = e(:, 2).'; lo = e(:, 3).'; hi = e(:, 4).';
        ro = ours ./ meas - 1; rh = his ./ meas - 1;
        use = meas >= 0.01;
        xs(end + 1) = struct('disc', D(i).name, 'mode', names{k}, 'n', numel(meas), 'medRelOurs', median(ro(use)), ...
            'medRelHis', median(rh(use & ~isnan(rh))), 'medAbsRelOurs', median(abs(ro(use))), ...
            'inBar', mean(ours >= lo & ours <= hi), 'nSmall', nnz(~use)); %#ok<SAGROW>
        s = xs(end);
        fprintf('  %-5s %-10s %2d %+9.1f%% %+9.1f%% %9.1f%% %6.0f%% %8d\n', s.disc, s.mode, s.n, 100 * s.medRelOurs, ...
            100 * s.medRelHis, 100 * s.medAbsRelOurs, 100 * s.inBar, s.nSmall);
        for q = 1:numel(meas)
            xp(end + 1, :) = {D(i).name, names{k}, fNom(q), meas(q), lo(q), hi(q), ours(q), his(q)}; %#ok<SAGROW>
        end
    end
end
rigid = ismember({xs.mode}, names(1:2));
xpRigid = ismember(xp(:, 2), names(1:2)).'; xpUse = cell2mat(xp(:, 4)).' >= 0.01;
relAll = cell2mat(xp(:, 7)).' ./ cell2mat(xp(:, 4)).' - 1;
fprintf(['  -> rigid modes: median |ours/measured - 1| = %.0f%% (Montiel: 5-20%%); flexural: median ours/measured - 1 = ' ...
    '%+.0f%% (Montiel: over-predicted by 30-70%%), measured RAO >= 0.01\n'], 100 * median(abs(relAll(xpRigid & xpUse))), ...
    100 * median(relAll(~xpRigid & xpUse)));

%% ---- 5  figures ------------------------------------------------------------------------------------------------------
[fPlot, RAOplot] = mergeCurves(f, R.RAO, extra);
cols = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19];    % 3 / 5 / 10 mm
mk = {'x', 'o', 's'};
plotRigid(fPlot, RAOplot, Mm, Ex, D, names, cols, mk, MAXGAP, run);
plotFlexural(fPlot, RAOplot, Mm, Ex, D, names, cols, mk, MAXGAP, run);
plotDiff(f, R.RAO, His, Excl, D, names, cols, acc, run, 'rel');
plotDiff(f, R.RAO, His, Excl, D, names, cols, acc, run, 'abs');
plotScatter(xp, names, run);

%% ---- 6  tables and summary -------------------------------------------------------------------------------------------
writeStudyCsv(run, 'notches', {'disc', 'mode', 'f_ours_Hz', 'f_montiel_Hz', 'montiel_halfwidth_Hz', 'montiel_type', ...
    'diff_Hz', 'verdict'}, [{nb.disc}', {nb.mode}', {nb.fOurs}', {nb.fHis}', {nb.hisHalf}', {nb.hisType}', ...
    {nb.df}', {nb.verdict}']);
writeStudyCsv(run, 'model_stats', {'disc', 'mode', 'n', 'n_criterion', 'median_rel', 'max_rel', ...
    'max_rel_criterion', 'f_worst_Hz', 'max_abs', 'median_abs', 'max_rel_his_ge_0.05', 'verdict'}, ...
    [{ms.disc}', {ms.mode}', {ms.n}', {ms.nCrit}', {ms.medRel}', {ms.maxRel}', {ms.maxRelCrit}', {ms.fWorst}', ...
    {ms.maxAbs}', {ms.medAbs}', {ms.maxRelBig}', {ms.verdict}']);
writeStudyCsv(run, 'exp_stats', {'disc', 'mode', 'n', 'median_rel_ours', 'median_rel_montiel', ...
    'median_absrel_ours', 'frac_in_errorbar', 'n_below_0.01'}, [{xs.disc}', {xs.mode}', {xs.n}', ...
    {xs.medRelOurs}', {xs.medRelHis}', {xs.medAbsRelOurs}', {xs.inBar}', {xs.nSmall}']);
writeStudyCsv(run, 'exp_points', {'disc', 'mode', 'f_Hz', 'measured', 'measured_lo', 'measured_hi', 'ours', ...
    'montiel_model'}, xp);

passN = nnz(strcmp({nb.verdict}, 'PASS'));
crit = [ms.maxRelCrit]; crit = crit(~isnan(crit));
results = struct('sweepFile', sweepFile, 'sweepCommit', sweepCommit, 'f', f, 'montielModelAtF', His, ...
    'notchZone', Excl, 'notches', nb, 'modelStats', ms, 'expStats', xs, 'expPoints', {xp}, ...
    'refined', {extra}, 'maxGapHz', MAXGAP, 'refineNotches', REFINE_NOTCHES);
s = {sprintf('Our sweep %s (commit %s) vs Montiel et al. (2013) Part 2 Figs 2-3 (docs/montiel_digitised).', ...
        sweepNames{end}, sweepCommit), ...
    sprintf(['Ours vs his model: %d of %d curves within %.0f%% outside +-%.2f Hz of the notches (zone defined ' ...
        '3 Dec, after the first look). Max relative difference outside the zones %.1f%%; median over curves %.2f%%.'], ...
        nPassM, numel(ms), 100 * acc.modelRel, acc.notchExclHz, 100 * max(crit), 100 * median(crit)), ...
    sprintf('Largest absolute difference anywhere: %.4f of the incident amplitude (pitch: per k0 A).', max(allAbs)), ...
    sprintf('Notches: %d of %d within %.2f Hz (%s).', passN, numel(nb), acc.notchHz, ...
        strjoin(arrayfun(@(b) sprintf('%s %s %+.3f Hz %s', b.disc, strtok(b.mode), b.df, b.verdict), nb, ...
        'UniformOutput', false), '; '))};
for z = find(strcmp({ms.verdict}, 'FAIL'))
    s{end + 1} = sprintf('  FAIL %s %s: max %.1f%% at %.3f Hz (absolute %.4f; his RAO there %.4f)', ms(z).disc, ...
        ms(z).mode, 100 * ms(z).maxRelCrit, ms(z).fWorst, ms(z).maxAbs, ...
        His(strcmp({D.name}, ms(z).disc), f == ms(z).fWorst, strcmp(names, ms(z).mode))); %#ok<SAGROW>
end
s{end + 1} = sprintf(['Measurements (reported only, RAO >= 0.01): rigid median |ours/measured - 1| = %.0f%% ' ...
    '(Montiel: 5-20%%); flexural median ours/measured - 1 = %+.0f%% (Montiel: +30-70%%).'], ...
    100 * median(abs(relAll(xpRigid & xpUse))), 100 * median(relAll(~xpRigid & xpUse)));
run = finishStudy(run, results, cfg, s);
catch err
    diary('off');
    rethrow(err);
end

%% ================================================================================================
function M = readDigitised(dirName, tag, disc, kind)
file = fullfile(dirName, sprintf('%s_%s_%s.csv', tag, disc, kind));
if ~exist(file, 'file'), error('MontielCompare:missing', 'Missing digitised file %s (plan step 4).', file); end
M = readmatrix(file, 'NumHeaderLines', 1);
[~, iu] = unique(M(:, 1)); M = M(iu, :);              % sorted, no repeated frequencies (path joins)
end

function y = interpLog(M, fq, maxGap)
% his curve at fq, linear in log RAO; NaN outside his curve or across a gap (where his curve left the axes)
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

function hn = montielNotches(M, maxGap)
% his notches: (a) a gap where the curve left the bottom of the axes: it falls into the gap, rises out of it,
% and one end is at the curve's lowest level (the axis floor); centre and half-width of the gap;
% (b) a deep interior local minimum: parabola in log RAO
fm = M(:, 1); rm = M(:, 2); lowest = min(rm);
hn = struct('f', {}, 'half', {}, 'type', {});
for j = 2:numel(fm) - 2
    if fm(j + 1) - fm(j) > maxGap && rm(j) < rm(j - 1) && rm(j + 1) < rm(j + 2) ...
            && min(rm(j), rm(j + 1)) < 1.5 * lowest
        hn(end + 1) = struct('f', (fm(j) + fm(j + 1)) / 2, 'half', (fm(j + 1) - fm(j)) / 2, 'type', 'gap'); %#ok<AGROW>
    end
end
for j = 4:numel(fm) - 3
    if rm(j) < rm(j - 1) && rm(j) < rm(j + 1) && rm(j) < 0.5 * max(rm(j - 3), rm(j + 3)) ...
            && fm(j + 1) - fm(j) <= maxGap && fm(j) - fm(j - 1) <= maxGap
        c = polyfit(fm(j - 1:j + 1), log(rm(j - 1:j + 1)), 2);
        fv = -c(2) / (2 * c(1));
        if fv < fm(j - 1) || fv > fm(j + 1), fv = fm(j); end
        hn(end + 1) = struct('f', fv, 'half', max(diff(fm(j - 1:j + 1))) / 2, 'type', 'minimum'); %#ok<AGROW>
    end
end
end

function [fBest, ev] = refineNotch(f0, h, disc, k, B, L, T, C, tr)
% golden-section search for the minimum of RAO_k on [f0 - h, f0 + h]; ev = every evaluation [f, RAO(1..nM)]
g = (sqrt(5) - 1) / 2;
a = f0 - h; b = f0 + h;
x1 = b - g * (b - a); x2 = a + g * (b - a);
r1 = raoAt(x1, disc, B, L, T, C, tr); r2 = raoAt(x2, disc, B, L, T, C, tr);
ev = [x1, r1.'; x2, r2.'];
while b - a > 1e-4                                   % ~16 solves from a 0.05 Hz bracket
    if r1(k) < r2(k)
        b = x2; x2 = x1; r2 = r1; x1 = b - g * (b - a);
        r1 = raoAt(x1, disc, B, L, T, C, tr); ev(end + 1, :) = [x1, r1.']; %#ok<AGROW>
    else
        a = x1; x1 = x2; r1 = r2; x2 = a + g * (b - a);
        r2 = raoAt(x2, disc, B, L, T, C, tr); ev(end + 1, :) = [x2, r2.']; %#ok<AGROW>
    end
end
[~, j] = min(ev(:, 1 + k)); fBest = ev(j, 1);
end

function r = raoAt(fq, disc, B, L, T, C, tr)
% the 8 modal RAOs at one frequency (column), as in runMontielValidation
dat = T.solve(T.alphaOf(fq, disc), disc, tr);
r = T.rao(T.amplitudes(@(rr) T.radialField(dat, rr), B, C.nq), L, dat.k0);
end

function [fP, RP] = mergeCurves(f, RAO, extra)
% our curves on the sweep grid plus the notch-refinement points (sharper notches in the plots)
nD = size(RAO, 1); fP = cell(1, nD); RP = cell(1, nD);
for i = 1:nD
    ff = f(:); rr = squeeze(RAO(i, :, :));
    if ~isempty(extra{i}), ff = [ff; extra{i}(:, 1)]; rr = [rr; extra{i}(:, 2:end)]; end %#ok<AGROW>
    [ff, o] = sort(ff); fP{i} = ff; RP{i} = rr(o, :);
end
end

function [x, y] = withGaps(M, maxGap)
% his curve with NaN inserted where it left the axes, so the line breaks there
x = M(:, 1); y = M(:, 2);
j = find(diff(x) > maxGap);
for q = numel(j):-1:1
    x = [x(1:j(q)); NaN; x(j(q) + 1:end)]; y = [y(1:j(q)); NaN; y(j(q) + 1:end)];
end
end

function plotRigid(fP, RP, Mm, Ex, D, names, cols, mk, maxGap, run)
fig = figure('Color', 'w', 'Position', [60 60 1250 700]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Rigid-body RAOs: this work vs Montiel et al. (2013), Part 2 Fig. 2');
for k = 1:2
    for i = 1:numel(D)
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on'); set(ax, 'YScale', 'log');
        [xh, yh] = withGaps(Mm{i, k}, maxGap);
        h1 = plot(ax, fP{i}, RP{i}(:, k), '-', 'Color', cols(i, :), 'LineWidth', 1.8);
        h2 = plot(ax, xh, yh, '--k', 'LineWidth', 1.1);
        e = Ex{i, k};
        h3 = errorbar(ax, e(:, 1), e(:, 2), e(:, 2) - e(:, 3), e(:, 4) - e(:, 2), mk{i}, 'Color', 'k', ...
            'MarkerSize', 7, 'LineWidth', 1, 'LineStyle', 'none');
        setLogLimits(ax, [RP{i}(:, k); Mm{i, k}(:, 2); e(:, 3)]);
        xlim(ax, [0.5 1.5]); xlabel(ax, 'f (Hz)'); ylabel(ax, 'RAO');
        title(ax, sprintf('%s, %s disc', names{k}, D(i).name));
        if k == 1 && i == 1
            legend(ax, [h1 h2 h3], {'EMM, this work', 'Montiel et al. model', 'Montiel et al. measured (\pm1 std)'}, ...
                'Location', 'southwest');
        end
    end
end
saveSharcFigure(fig, run, 1, 'rigid_overlay');
end

function plotFlexural(fP, RP, Mm, Ex, D, names, cols, mk, maxGap, run)
fig = figure('Color', 'w', 'Position', [60 60 1300 720]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Flexural-mode RAOs: this work (solid) vs Montiel et al. (2013) model (dashed) and measurements (markers), Part 2 Fig. 3');
for k = 3:numel(names)
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on'); set(ax, 'YScale', 'log');
    vals = [];
    for i = 1:numel(D)
        [xh, yh] = withGaps(Mm{i, k}, maxGap);
        plot(ax, fP{i}, RP{i}(:, k), '-', 'Color', cols(i, :), 'LineWidth', 1.8);
        plot(ax, xh, yh, '--', 'Color', cols(i, :) * 0.7, 'LineWidth', 1.1);
        e = Ex{i, k};
        errorbar(ax, e(:, 1), e(:, 2), e(:, 2) - e(:, 3), e(:, 4) - e(:, 2), mk{i}, 'Color', cols(i, :), ...
            'MarkerSize', 6, 'LineWidth', 1, 'LineStyle', 'none');
        vals = [vals; RP{i}(:, k); Mm{i, k}(:, 2); e(:, 3)]; %#ok<AGROW>
    end
    setLogLimits(ax, vals);
    xlim(ax, [0.5 1.5]); xlabel(ax, 'f (Hz)'); ylabel(ax, 'RAO'); title(ax, names{k});
end
% legend: colours = discs, line styles = source
ax = nexttile(tl, 1); hs = gobjects(1, 6);
for i = 1:numel(D), hs(i) = plot(ax, NaN, NaN, '-', 'Color', cols(i, :), 'LineWidth', 1.8); end
hs(4) = plot(ax, NaN, NaN, '-k', 'LineWidth', 1.8); hs(5) = plot(ax, NaN, NaN, '--k', 'LineWidth', 1.1);
hs(6) = plot(ax, NaN, NaN, 'xk', 'MarkerSize', 7);
lg = legend(ax, hs, [strcat({D.name}, ' disc'), {'EMM, this work', 'Montiel et al. model', ...
    'measured: x 3, o 5, squares 10 mm'}]);
lg.Layout.Tile = 'east';
saveSharcFigure(fig, run, 2, 'flexural_overlay');
end

function plotDiff(f, RAO, His, Excl, D, names, cols, acc, run, kind)
fig = figure('Color', 'w', 'Position', [60 60 1350 640]);
tl = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
if strcmp(kind, 'rel')
    title(tl, sprintf(['|ours / Montiel model - 1| (log scale). Red line: %.0f%% criterion. Shaded: within %.2f Hz ' ...
        'of a notch (excluded). Line breaks: his curve off the axes.'], 100 * acc.modelRel, acc.notchExclHz));
else
    title(tl, ['|ours - Montiel model| in units of the incident amplitude (pitch: per k_0A). Dashed: 5\times10^{-3}, ' ...
        'Montiel''s stated accuracy ("at least two decimal places", Part 2 \S3.1). Dotted: 10^{-3}.']);   % 2026-12-07: was 1e-3 only
end
for k = 1:numel(names)
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on'); set(ax, 'YScale', 'log');
    for i = 1:numel(D)
        ours = squeeze(RAO(i, :, k)); his = squeeze(His(i, :, k)); ex = squeeze(Excl(i, :, k));
        if strcmp(kind, 'rel'), y = abs(ours ./ his - 1); else, y = abs(ours - his); end
        y(y == 0) = NaN;
        shadeZones(ax, f, ex, cols(i, :));
        plot(ax, f, y, '.-', 'Color', cols(i, :), 'LineWidth', 1.3, 'MarkerSize', 9, 'DisplayName', D(i).name);
    end
    if strcmp(kind, 'rel')
        yline(ax, acc.modelRel, 'r-', 'LineWidth', 1.2, 'HandleVisibility', 'off'); ylim(ax, [1e-4 3]);
    else
        yline(ax, 5e-3, 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');   % his stated accuracy, +-0.005
        yline(ax, 1e-3, 'k:', 'LineWidth', 0.8, 'HandleVisibility', 'off'); ylim(ax, [1e-6 2e-2]);
    end
    xlim(ax, [0.5 1.5]); xlabel(ax, 'f (Hz)'); title(ax, names{k});
    if k == 1, legend(ax, 'Location', 'northeast'); end
end
if strcmp(kind, 'rel'), saveSharcFigure(fig, run, 3, 'rel_difference'); else, saveSharcFigure(fig, run, 4, 'abs_difference'); end
end

function shadeZones(ax, f, ex, col)
% shade runs of excluded frequencies (notch zones)
d = diff([false ex false]); s = find(d == 1); e = find(d == -1) - 1;
h = f(2) - f(1);
for q = 1:numel(s)
    x0 = f(s(q)) - h / 2; x1 = f(e(q)) + h / 2;
    patch(ax, [x0 x1 x1 x0], [1e-8 1e-8 1e2 1e2], col, 'FaceAlpha', 0.10, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
end
end

function plotScatter(xp, names, run)
fig = figure('Color', 'w', 'Position', [60 60 760 700]);
ax = axes(fig); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on'); set(ax, 'XScale', 'log', 'YScale', 'log');
meas = cell2mat(xp(:, 4)); ours = cell2mat(xp(:, 7)); his = cell2mat(xp(:, 8));
rig = ismember(xp(:, 2), names(1:2));
patch(ax, [1e-4 1e-2 1e-2 1e-4], [1e-4 1e-4 1e1 1e1], [0.6 0.6 0.6], 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
    'DisplayName', 'measured < 0.01 (Montiel: below resolution)');
x = [1e-4 1e1];
plot(ax, x, x, 'k-', 'DisplayName', 'predicted = measured');
plot(ax, x, 1.3 * x, 'k--', 'DisplayName', '\pm30%'); plot(ax, x, x / 1.3, 'k--', 'HandleVisibility', 'off');
plot(ax, x, 2 * x, 'k:', 'DisplayName', '\times2, \div2'); plot(ax, x, x / 2, 'k:', 'HandleVisibility', 'off');
plot(ax, meas(rig), ours(rig), 'o', 'MarkerFaceColor', [0 0.45 0.74], 'MarkerEdgeColor', 'none', 'MarkerSize', 7, ...
    'DisplayName', 'ours, rigid (heave, pitch)');
plot(ax, meas(~rig), ours(~rig), 's', 'MarkerFaceColor', [0.85 0.33 0.10], 'MarkerEdgeColor', 'none', ...
    'MarkerSize', 6, 'DisplayName', 'ours, flexural');
plot(ax, meas, his, 'ko', 'MarkerSize', 9, 'LineWidth', 0.8, 'DisplayName', 'Montiel et al. model');
xlim(ax, [3e-4 3]); ylim(ax, [3e-4 3]); axis(ax, 'square');
xlabel(ax, 'measured RAO (Montiel et al. 2013, Part 2)'); ylabel(ax, 'predicted RAO');
title(ax, 'Predicted vs measured, all modes, discs and test frequencies');
legend(ax, 'Location', 'southeast');
saveSharcFigure(fig, run, 5, 'pred_vs_measured');
end

function setLogLimits(ax, v)
v = v(isfinite(v) & v > 0);
lo = 10^floor(log10(max(min(v), 1e-4))); hi = 10^ceil(log10(max(v)));
ylim(ax, [lo hi]);
end

function m = maxOrNaN(v)
if isempty(v), m = NaN; else, m = max(v); end
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
