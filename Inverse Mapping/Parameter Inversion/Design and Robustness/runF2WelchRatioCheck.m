%% runF2WelchRatioCheck.m
% Paper plan F2: does the O(1/n) ratio term close the gap between the Welch-expected bias and the mean
% offsets M1 measured?  No new records and no nonlinear solves: 4 engine evaluations (seconds each, cached
% fields) plus the saved M1 run. About a minute.
%
% QUESTION. M1 (run 20261205_160302) measured the mean linearised offset of 100-200 records per case. It sat
% ABOVE the engine's Welch-expected bias in all 4 cases (ln beta by +0.5, +1.0, +1.2, +2.0 SE). The engine's
% Welch bias is the ratio of expectations (window leakage). Engine/welchRatioBias.m adds the O(1/n) bias of
% the ratio estimator itself, T S_rr Snn / (n Den^2), projected through the same J, Sigma, F.
%
% PRE-STATED (cfg.F2, logged 2026-12-07 before this script was first run):
%   S  sign: the ratio term is positive in ln beta in all 4 cases (the direction of the excess)
%   C  closure (PRIMARY): with the term added, the mean over the 4 cases of the standardised ln-beta gap
%      (offset - predicted) / SE is within +-cfg.F2.meanGapMaxSE (1.0 = 2 SE of a mean of 4; frozen engine +1.17),
%      and every case is within +-cfg.F2.caseGapMaxSE (3)
%   Reported, not judged: the same for ln R; the share of the measured excess the term explains; d_W and the
%   accuracy class with and without the term.
% If C fails the term is still correct to O(1/n) (testWelchRatioBias) but is not the explanation of the excess;
% the next candidates are the per-record bin rejection (R2) and O(1/n^2) terms.
%
% The engine default is unchanged (cfg.welch.ratioBias = false): the term is evaluated here alongside it.
%
% OUTPUT. Results/F2/ (log, .mat, summary, F2_cases.csv).
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/.

P = setupStudyPaths();
cfg = defineStudyScenarios();
A = cfg.F2;
run = startStudy('F2', 'Welch ratio-bias term against the M1 offsets', P.results);

try
%% ---- 1  the saved M1 run ---------------------------------------------------------------------------------------
if isempty(A.m1Run)
    Lst = dir(fullfile(P.results, 'M1', 'M1_20*.mat'));
    if isempty(Lst), error('F2:noM1', 'No M1 results in %s', fullfile(P.results, 'M1')); end
    [~, k] = max([Lst.datenum]); m1File = fullfile(Lst(k).folder, Lst(k).name);
else
    m1File = fullfile(P.results, 'M1', A.m1Run);
end
R = load(m1File); M1 = R.results;
fprintf('  M1 run: %s (%d cases)\n', m1File, numel(M1.names));

%% ---- 2  engine: frozen Welch bias and the ratio term, per case -------------------------------------------------
cases = resolveM1Scenarios(cfg, P, false);
nC = numel(M1.names);
rows = cell(nC, 1); res = struct([]);
for q = 1:nC
    i = find(strcmp({cases.name}, M1.names{q}));
    o = evaluateScenario(cases(i).scn, cfg);
    sm = M1.summary{q};
    r = struct('name', M1.names{q}, 'n', sm.n, 'mean', sm.mean, 'se', sm.se, ...
        'welch', o.dthetaW, 'ratio', o.dthetaWratio, 'welchSaved', sm.dthetaW, ...
        'dW', o.dW, 'sigma', o.sigma, 'nRej', sm.nRecordsWithRejectedBins);
    % frozen engine must reproduce what M1 compared against
    r.engineMatchesM1 = max(abs(r.welch - r.welchSaved) ./ abs(r.welchSaved)) < 1e-9;
    r.gapOld = (r.mean - r.welch) ./ r.se;
    r.gapNew = (r.mean - r.welch - r.ratio) ./ r.se;
    r.excess = r.mean - r.welch;
    r.explained = r.ratio ./ r.excess;                       % share of the measured excess
    % d_W and accuracy class with the term included
    cfg1 = cfg; cfg1.welch.ratioBias = true;
    o1 = evaluateScenario(cases(i).scn, cfg1);
    r.dWnew = o1.dW;
    r.classOld = identifiabilityClass(o, cfg, 'accuracy');
    r.classNew = identifiabilityClass(o1, cfg, 'accuracy');
    res = [res, r]; %#ok<AGROW>
    fprintf(['\n  %s (n = %d)\n      measured offset [%+.4f%% %+.4f%%] +- [%.4f%% %.4f%%]\n' ...
        '      Welch (frozen) [%+.4f%% %+.4f%%]  -> gap [%+.2f %+.2f] SE   (engine = M1 target: %s)\n' ...
        '      ratio term     [%+.4f%% %+.4f%%]  -> gap [%+.2f %+.2f] SE   explains [%.0f%% %.0f%%] of the excess\n' ...
        '      d_W %.3f -> %.3f; accuracy class %s -> %s; records with rejected bins %d\n'], ...
        r.name, r.n, 100 * r.mean, 100 * r.se, 100 * r.welch, r.gapOld, tern(r.engineMatchesM1, 'yes', 'NO'), ...
        100 * r.ratio, r.gapNew, 100 * r.explained, r.dW, r.dWnew, r.classOld, r.classNew, r.nRej);
    rows{q} = {r.name, r.n, 100 * r.mean(1), 100 * r.se(1), 100 * r.welch(1), 100 * r.ratio(1), r.gapOld(1), ...
        r.gapNew(1), 100 * r.mean(2), 100 * r.se(2), 100 * r.welch(2), 100 * r.ratio(2), r.gapOld(2), r.gapNew(2), ...
        r.dW, r.dWnew, r.classOld, r.classNew, r.nRej};
end

%% ---- 3  pre-stated criteria ------------------------------------------------------------------------------------
G0 = [res.gapOld]; G1 = [res.gapNew];                        % 2 x nC
okEngine = all([res.engineMatchesM1]);
ratioB = arrayfun(@(r) r.ratio(1), res);
passS = all(sign(ratioB) == A.signPrediction);
mOld = mean(G0(1, :)); mNew = mean(G1(1, :));
passC = abs(mNew) <= A.meanGapMaxSE && all(abs(G1(1, :)) <= A.caseGapMaxSE);
shareB = sum(ratioB) / sum(arrayfun(@(r) r.excess(1), res));

L = {};
L{end + 1} = sprintf('M1 run %s; engine reproduces every M1 Welch target: %s', run_name(m1File), tern(okEngine, 'yes', 'NO'));
L{end + 1} = sprintf('Pre-stated (cfg.F2): S sign +, C |mean ln-beta gap| <= %.1f SE and every case <= %.0f SE.', ...
    A.meanGapMaxSE, A.caseGapMaxSE);
L{end + 1} = '';
L{end + 1} = sprintf('%-18s %22s %22s %16s', 'case', 'ln beta gap (SE)', 'ln R gap (SE)', 'ratio / excess');
L{end + 1} = sprintf('%-18s %10s %11s %10s %11s %16s', '', 'frozen', 'with term', 'frozen', 'with term', 'ln beta');
for q = 1:nC
    L{end + 1} = sprintf('%-18s %+10.2f %+11.2f %+10.2f %+11.2f %15.0f%%', res(q).name, G0(1, q), G1(1, q), ...
        G0(2, q), G1(2, q), 100 * res(q).explained(1)); %#ok<SAGROW>
end
L{end + 1} = sprintf('%-18s %+10.2f %+11.2f %+10.2f %+11.2f %15.0f%%', 'mean', mOld, mNew, mean(G0(2, :)), ...
    mean(G1(2, :)), 100 * shareB);
L{end + 1} = '';
L{end + 1} = sprintf('S  ratio term positive in ln beta in all %d cases: %s', nC, tern(passS, 'PASS', 'FAIL'));
L{end + 1} = sprintf('C  mean ln-beta gap %+.2f -> %+.2f SE (limit %.1f), worst case %.2f SE (limit %.0f): %s', mOld, mNew, ...
    A.meanGapMaxSE, max(abs(G1(1, :))), A.caseGapMaxSE, tern(passC, 'PASS (F2 closed)', 'FAIL (excess not explained)'));
L{end + 1} = sprintf('   classes (accuracy rule) changed by the term: %d of %d', ...
    nnz(~strcmp({res.classOld}, {res.classNew})), nC);

writeStudyCsv(run, 'cases', {'case', 'n_records', 'offset_lnbeta_pct', 'se_lnbeta_pct', 'welch_lnbeta_pct', ...
    'ratio_lnbeta_pct', 'gap_frozen_lnbeta_se', 'gap_with_term_lnbeta_se', 'offset_lnR_pct', 'se_lnR_pct', ...
    'welch_lnR_pct', 'ratio_lnR_pct', 'gap_frozen_lnR_se', 'gap_with_term_lnR_se', 'dW_frozen', 'dW_with_term', ...
    'class_frozen', 'class_with_term', 'records_with_rejected_bins'}, vertcat(rows{:}));   % one row per case
results = struct('cases', res, 'm1File', m1File, 'passSign', passS, 'passClosure', passC, ...
    'meanGapOld', mOld, 'meanGapNew', mNew, 'shareExplained', shareB, 'engineMatchesM1', okEngine);
finishStudy(run, results, cfg, L);
catch err
    diary('off');
    rethrow(err);
end

%% ================================================================================================
function s = tern(c, a, b)
if c, s = a; else, s = b; end
end

function s = run_name(f)
[~, s] = fileparts(f);
end
