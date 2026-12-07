%% runF2FreshSeedRecords.m
% Paper plan F2, step 2: is the M1 bias excess real or chance?  1000 fresh records per M1 case.
%
% WHY. M1 (run 20261205_160302) measured the mean linearised offset above the engine's Welch-expected bias in
% all 4 cases (ln-beta gaps +0.44, +0.95, +1.24, +2.01 SE; mean +1.16, i.e. ~2.3 sigma). The O(1/n) ratio term
% does not explain it (runF2WelchRatioCheck: ~1% of it). M1's seeds are fixed, so its October run drew the same
% records and is no independent evidence. This run draws NEW records.
%
% WHAT. For each M1 case: the same analytic target (m1Tools.context -> evaluateScenario, frozen engine), the same
% record synthesis and estimator (m1Tools.estimateRecord: synthesiseTwinRecords, G3 Welch segments, corrected
% features, linearised estimate with the analytic J, Sigma, F), 1000 records with seeds disjoint from M1
% (cfg.F2.fresh.seedBase 900000: seeds 910001..941000, noise seeds + 1e6). No nonlinear stage.
%
% PRE-STATED (cfg.F2.fresh and cfg.meta.changes, 2026-12-07, before any fresh record). Statistic: the mean
% over the 4 cases of the ln-beta gap g = (mean offset - Welch-expected) / SE; its SE is 0.5.
%   REAL          mean g >= +1.5 (3 sigma)        if the M1 excess were real at its size, expect ~ +3
%   CHANCE        mean g <= +0.5 (1 sigma)
%   INCONCLUSIVE  otherwise
% Reported, not judged: per-case gaps (ln beta, ln R), emp/pred sigma and 95% coverage at n = 1000, and the
% excess pooled over M1 + fresh records (inverse-variance) as a fraction of the Welch bias.
%
% RUN TIME. About 0.2-0.5 s per record: roughly 15-30 min for the 4000 records. Checkpoints every 50 records
% in Results/F2/checkpoints/ (resumed automatically if the settings and target are unchanged).
%
% OUTPUT. Results/F2/ (log, .mat with every per-record estimate, summary, F2_fresh.csv).
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/.

ONLY = {};              % e.g. {'R1_p0_lsm6dsv16x'} to run one case (the decision needs all 4)

P = setupStudyPaths();
cfg = defineStudyScenarios();
Fz = cfg.F2.fresh;
T = m1Tools();
run = startStudy('F2', 'Fresh-seed records: is the M1 bias excess real?', P.results);
ckDir = fullfile(run.dir, 'checkpoints');

% the M1 machinery with the fresh seed schedule and record count (nothing else changes)
cfgF = cfg;
cfgF.M1.seedBase = Fz.seedBase; cfgF.M1.seedStride = Fz.seedStride;
cfgF.M1.nRecords = Fz.nRecords; cfgF.M1.nRecordsExtended = Fz.nRecords;
if Fz.seedBase + Fz.seedStride * 4 + Fz.nRecords >= cfg.M1.seedBase && Fz.seedBase <= cfg.M1.seedBase + ...
        cfg.M1.seedStride * 4 + cfg.M1.nRecordsExtended
    error('F2:seeds', 'Fresh seeds overlap the M1 seeds.');
end

try
%% ---- the saved M1 run (for the pooled excess) -------------------------------------------------------------------
Lst = dir(fullfile(P.results, 'M1', 'M1_20*.mat'));
if isempty(Lst), error('F2:noM1', 'No M1 results in %s', fullfile(P.results, 'M1')); end
[~, k] = max([Lst.datenum]); m1File = fullfile(Lst(k).folder, Lst(k).name);
M1 = load(m1File); M1 = M1.results;
fprintf('  M1 run for pooling: %s\n', m1File);

cases = resolveM1Scenarios(cfg, P, false);
sel = 1:numel(cases);
if ~isempty(ONLY), sel = find(ismember({cases.name}, ONLY)); end
fprintf('\n%d case(s), %d fresh records each (seeds %d + %d x case + record)\n', numel(sel), Fz.nRecords, ...
    Fz.seedBase, Fz.seedStride);

res = struct([]); rows = cell(numel(sel), 21); state = cell(1, numel(cases)); nr = 0;
for q = sel
    ctx = T.context(cases(q), cfg);
    t = ctx.tgt;
    file = fullfile(ckDir, sprintf('F2_ckpt_%s.mat', cases(q).name));
    [st, ok, msg] = T.loadCheckpoint(file, T.checkpointKey(ctx, cfgF));
    if ~ok, st = T.newState(ctx, cfgF); end
    st.commits{end + 1} = run.commit;
    fprintf('\n  %d %s: target sigma [%.4f%% %.4f%%], Welch [%+.4f%% %+.4f%%]; %s\n', q, cases(q).name, ...
        100 * t.sigma, 100 * t.dthetaW, msg);
    ck = struct('file', file, 'every', Fz.checkpointEvery, 'verbose', true, 'cfg', cfgF);
    st = T.mcBatch(ctx, st, Fz.nRecords, ck);
    T.saveCheckpoint(file, st);
    state{q} = st;
    sm = T.summarise(st, t, cfgF);

    % gaps on the fresh records
    r = struct('name', cases(q).name, 'n', sm.n, 'mean', sm.mean, 'se', sm.se, 'welch', t.dthetaW(:), ...
        'gap', (sm.mean - t.dthetaW(:)) ./ sm.se, 'empPred', sm.empPred, 'cov95', sm.coverage(2), ...
        'nRej', sm.nRecordsWithRejectedBins);
    % pooled with M1 (independent seeds): inverse-variance mean of the excess
    j = find(strcmp(M1.names, cases(q).name));
    m = M1.summary{j};
    w1 = 1 ./ m.se.^2; w2 = 1 ./ sm.se.^2;
    exM1 = m.mean - t.dthetaW(:); exF = sm.mean - t.dthetaW(:);
    r.excessM1 = exM1; r.excessFresh = exF;
    r.excessPooled = (w1 .* exM1 + w2 .* exF) ./ (w1 + w2);
    r.excessPooledSE = 1 ./ sqrt(w1 + w2);
    r.excessFrac = r.excessPooled ./ t.dthetaW(:);            % of the Welch bias
    r.agreeM1 = (exF - exM1) ./ sqrt(m.se.^2 + sm.se.^2);    % fresh vs M1 excess, in combined SE
    res = [res, r]; %#ok<AGROW>
    fprintf(['      %d records: mean offset [%+.4f%% %+.4f%%] +- [%.4f%% %.4f%%] -> gap [%+.2f %+.2f] SE\n' ...
        '      emp/pred [%.3f %.3f], coverage 95%% %.3f; records with rejected bins %d\n' ...
        '      excess fresh [%+.4f%% %+.4f%%] vs M1 [%+.4f%% %+.4f%%] (differ by [%+.2f %+.2f] SE); pooled [%+.4f%% %+.4f%%] ' ...
        '+- [%.4f%% %.4f%%] = [%.0f%% %.0f%%] of the Welch bias\n'], r.n, 100 * r.mean, 100 * r.se, r.gap, ...
        r.empPred, r.cov95, r.nRej, 100 * exF, 100 * exM1, r.agreeM1, 100 * r.excessPooled, ...
        100 * r.excessPooledSE, 100 * r.excessFrac);
    nr = nr + 1;
    rows(nr, :) = {r.name, r.n, 100 * r.mean(1), 100 * r.se(1), 100 * r.welch(1), r.gap(1), ...
        100 * r.mean(2), 100 * r.se(2), 100 * r.welch(2), r.gap(2), r.empPred(1), r.empPred(2), r.cov95, r.nRej, ...
        100 * exM1(1), 100 * exF(1), r.agreeM1(1), 100 * r.excessPooled(1), 100 * r.excessPooledSE(1), ...
        r.excessFrac(1), r.excessFrac(2)};
end

%% ---- decision -------------------------------------------------------------------------------------------------
G = [res.gap];
mg = mean(G(1, :)); mgSE = 1 / sqrt(numel(res));
if numel(res) < numel(cases)
    verdict = sprintf('NOT DECIDED (%d of %d cases run)', numel(res), numel(cases));
elseif mg >= Fz.realMinSE
    verdict = 'REAL';
elseif mg <= Fz.chanceMaxSE
    verdict = 'CHANCE';
else
    verdict = 'INCONCLUSIVE';
end
L = {};
L{end + 1} = sprintf('M1 run pooled: %s', m1File);
L{end + 1} = sprintf(['Pre-stated (cfg.F2.fresh): mean over the 4 cases of the ln-beta gap (offset - Welch) / SE; ' ...
    'REAL if >= %+.1f, CHANCE if <= %+.1f.'], Fz.realMinSE, Fz.chanceMaxSE);
L{end + 1} = '';
L{end + 1} = sprintf('%-18s %6s %16s %16s %14s %18s', 'case', 'n', 'gap ln beta (SE)', 'gap ln R (SE)', ...
    'emp/pred', 'pooled excess / W');
for q = 1:numel(res)
    L{end + 1} = sprintf('%-18s %6d %+16.2f %+16.2f %7.3f %6.3f %17.0f%%', res(q).name, res(q).n, res(q).gap, ...
        res(q).empPred, 100 * res(q).excessFrac(1)); %#ok<SAGROW>
end
L{end + 1} = sprintf('%-18s %6s %+16.2f %+16.2f', 'mean', '', mg, mean(G(2, :)));
L{end + 1} = '';
L{end + 1} = sprintf('Mean ln-beta gap %+.2f +- %.2f SE  =>  %s', mg, mgSE, verdict);

writeStudyCsv(run, 'fresh', {'case', 'n_records', 'offset_lnbeta_pct', 'se_lnbeta_pct', 'welch_lnbeta_pct', ...
    'gap_lnbeta_se', 'offset_lnR_pct', 'se_lnR_pct', 'welch_lnR_pct', 'gap_lnR_se', 'emp_pred_beta', 'emp_pred_R', ...
    'coverage95', 'records_with_rejected_bins', 'excess_M1_lnbeta_pct', 'excess_fresh_lnbeta_pct', ...
    'fresh_vs_M1_se', 'excess_pooled_lnbeta_pct', 'excess_pooled_se_pct', 'excess_frac_of_welch_lnbeta', ...
    'excess_frac_of_welch_lnR'}, rows);
results = struct('cases', res, 'state', {state(sel)}, 'names', {{cases(sel).name}}, 'meanGap', mg, ...
    'meanGapSE', mgSE, 'verdict', verdict, 'm1File', m1File, 'settings', Fz);
finishStudy(run, results, cfg, L);
catch err
    diary('off');
    rethrow(err);
end
