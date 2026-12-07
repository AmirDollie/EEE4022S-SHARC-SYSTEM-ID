%% testWelchRatioBias.m
% Checks of Engine/welchRatioBias (paper plan F2, 2026-12-07): the O(1/n) bias of the corrected Welch
% transmissibility T_hat = S_jr_hat / (S_rr_hat - Snn). About 1-2 min (simulation) plus one engine evaluation.
%   1  algebra: welchRatioBias on analyticTransmissibilityCovariance output = T * S_rr * Snn / (n Den^2) by hand,
%      with S_rr the TOTAL reference spectrum and n = nEff - 1 (the covariance's nDof)
%   2  no reference noise: the term is exactly zero, and the simulated mean of T_hat is unbiased (3 SE)
%   3  direct complex-Gaussian simulation (Wishart with n dof, the covariance model) at noise fractions
%      c = Snn / S_rr = 0.1, 0.3, 0.5 and n = 30, 60 (the engine runs at n ~ 59): along T, the simulated
%      relative bias matches the formula within 3 SE + 1.5 x the analytic O(1/n^2) term
%         E[T_hat]/T - 1 = c / (n (1-c)^2) + c (3/(1-c)^4 - 2/(1-c)^3) / n^2 + ...
%   4  the term is a real multiple of T: the simulated phase bias Im(E[T_hat]/T) is zero within 3 SE
%   5  1/n scaling: simulated bias at n = 30 over n = 60 is 2 within its propagated 3 SE (+ the O(1/n^2) shift)
%   6  engine: with cfg.welch.ratioBias = false (default) evaluateScenario reproduces the saved M1 target
%      dthetaW of the R1 case exactly; with true, dthetaW = frozen dthetaW + dthetaWratio (linear projection)
%
% The simulation applies the estimator's rejection rule (Den_hat > 0.1 S_rr_hat) and reports the rejected
% fraction; at these n and c it is far too rare to matter.
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/Unit Tests/.

thisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisDir, '..'));
P = setupStudyPaths();
cfg = defineStudyScenarios();
nPass = 0; nFail = 0;
fprintf('\n==== testWelchRatioBias (F2) ====\n');

% a 3-sensor signal spectral matrix: reference r = 1, two others with complex transmissibilities
h = [1; 0.8 * exp(1i * 0.7); 1.3 * exp(-1i * 1.9)];
Ssig = h * h';                                   % rank-1 signal (one wave), unit reference signal power
ref = 1; others = [2 3];
noiseOthers = 0.05;                              % small noise on the other channels (does not enter the term)

%% 1  algebra through analyticTransmissibilityCovariance
c = 0.3; n = 58.7;
SnnR = c / (1 - c);                              % Snn / (Ssig_rr + Snn) = c
Snn = [SnnR; noiseOthers; noiseOthers];
cv = analyticTransmissibilityCovariance(Ssig, [], Snn, ref, n + 1);
b = welchRatioBias(cv, SnnR);
Srr = 1 + SnnR; Den = 1; Tm = h(others) / Den;   % S_jr = h_j conj(h_r) = h_j
bHand = Tm * Srr * SnnR / (n * Den^2);
[nPass, nFail] = check(cv.nDof == n && max(abs(b - bHand)) < 1e-14 && abs(cv.Srr - Srr) < 1e-14, ...
    sprintf('1  algebra: welchRatioBias = T S_rr Snn / (n Den^2) with S_rr total, n = nDof = %.1f (max diff %.1e)', ...
    n, max(abs(b - bHand))), nPass, nFail);

%% 2-5  simulation
rng(20261207);
D = 200000; chunk = 20000;
cs = [0 0.1 0.3 0.5]; ns = [30 60];
sim = struct('c', {}, 'n', {}, 'rel', {}, 'relSE', {}, 'ph', {}, 'phSE', {}, 'pred', {}, 'pred2', {}, 'rej', {});
for n = ns
    for c = cs
        SnnR = c / (1 - c);
        S = Ssig + diag([SnnR; noiseOthers; noiseOthers]);
        T = (Ssig(others, ref)) / (S(ref, ref) - SnnR);          % true corrected transmissibility (= h_j)
        L = chol(S, 'lower');
        rat = zeros(numel(others), 0); nRej = 0;
        for k = 1:ceil(D / chunk)
            Z = (randn(3, n * chunk) + 1i * randn(3, n * chunk)) / sqrt(2);
            Y = reshape(L * Z, 3, n, chunk);
            Srh = squeeze(mean(abs(Y(ref, :, :)).^2, 2)).';                       % 1 x chunk
            Sjh = reshape(mean(Y(others, :, :) .* conj(Y(ref, :, :)), 2), numel(others), chunk);
            den = Srh - SnnR;
            ok = den > 0.1 * Srh;                                                  % the estimator's rule
            nRej = nRej + nnz(~ok);
            rat = [rat, (Sjh(:, ok) ./ den(ok)) ./ T]; %#ok<AGROW>                  % T_hat / T
        end
        g = c / (n * (1 - c)^2);
        g2 = c * (3 / (1 - c)^4 - 2 / (1 - c)^3) / n^2;
        sim(end + 1) = struct('c', c, 'n', n, 'rel', mean(real(rat), 2) - 1, ...
            'relSE', std(real(rat), 0, 2) / sqrt(size(rat, 2)), 'ph', mean(imag(rat), 2), ...
            'phSE', std(imag(rat), 0, 2) / sqrt(size(rat, 2)), 'pred', g, 'pred2', g2, 'rej', nRej / D); %#ok<SAGROW>
    end
end
for s = sim
    fprintf('  c %.1f, n %2d: simulated E[T_hat]/T - 1 = [%+.5f %+.5f] +- %.5f; formula %+.5f (+ O(1/n^2) %+.5f); rejected %.4f%%\n', ...
        s.c, s.n, s.rel, max(s.relSE), s.pred, s.pred2, 100 * s.rej);
end

% 2  no noise
s0 = sim([sim.c] == 0);
ok2 = all(arrayfun(@(s) all(abs(s.rel) < 3 * s.relSE), s0));
b0 = welchRatioBias(analyticTransmissibilityCovariance(Ssig, [], [0; noiseOthers; noiseOthers], ref, 60), 0);
[nPass, nFail] = check(ok2 && all(b0 == 0), sprintf(['2  no reference noise: term exactly 0; simulated bias within 3 SE ' ...
    '(n = 30: %+.1e, n = 60: %+.1e)'], max(abs(s0(1).rel)), max(abs(s0(2).rel))), nPass, nFail);

% 3  magnitude along T
s3 = sim([sim.c] > 0);
tol = arrayfun(@(s) 3 * max(s.relSE) + 1.5 * abs(s.pred2), s3);
err = arrayfun(@(s) max(abs(s.rel - s.pred)), s3);
[nPass, nFail] = check(all(err <= tol), sprintf(['3  simulated bias along T = c/(n(1-c)^2) within 3 SE + 1.5 x O(1/n^2) ' ...
    'at %d (c, n) pairs (worst error / tolerance %.2f; at n = 60, c = 0.3: formula %.4f, simulated %.4f)'], numel(s3), ...
    max(err ./ tol), s3([s3.n] == 60 & [s3.c] == 0.3).pred, mean(s3([s3.n] == 60 & [s3.c] == 0.3).rel)), nPass, nFail);

% 4  no phase bias
okPh = all(arrayfun(@(s) all(abs(s.ph) < 3 * s.phSE), sim));
[nPass, nFail] = check(okPh, sprintf('4  no phase bias: Im(E[T_hat]/T) within 3 SE at all %d (c, n) pairs', numel(sim)), ...
    nPass, nFail);

% 5  1/n scaling
okN = true; worst = 0;
for c = cs(cs > 0)
    a = sim([sim.c] == c & [sim.n] == 30); bq = sim([sim.c] == c & [sim.n] == 60);
    r = mean(a.rel) / mean(bq.rel);
    rSE = abs(r) * sqrt((max(a.relSE) / mean(a.rel))^2 + (max(bq.relSE) / mean(bq.rel))^2);
    rExp = (a.pred + a.pred2) / (bq.pred + bq.pred2);            % 2 plus the O(1/n^2) shift
    okN = okN && abs(r - rExp) < 3 * rSE + 0.05; worst = max(worst, abs(r - rExp));
    fprintf('     c %.1f: bias(n=30) / bias(n=60) = %.3f +- %.3f (expected %.3f)\n', c, r, rSE, rExp);
end
[nPass, nFail] = check(okN, sprintf('5  1/n scaling: ratio n = 30 / n = 60 as expected (worst deviation %.3f)', worst), ...
    nPass, nFail);

%% 6  engine: frozen by default, linear when switched on
M = dir(fullfile(P.results, 'M1', 'M1_20*.mat'));
if isempty(M)
    [nPass, nFail] = check(false, '6  engine: no saved M1 run to compare against', nPass, nFail);
else
    [~, k] = max([M.datenum]); R = load(fullfile(M(k).folder, M(k).name));
    q = find(strcmp(R.results.names, 'R1_p0_lsm6dsv16x'));
    cases = resolveM1Scenarios(cfg, P, false);
    scn = cases(strcmp({cases.name}, 'R1_p0_lsm6dsv16x')).scn;
    o0 = evaluateScenario(scn, cfg);
    cfg1 = cfg; cfg1.welch.ratioBias = true;
    o1 = evaluateScenario(scn, cfg1);
    saved = R.results.targets{q}.dthetaW(:);
    e0 = max(abs(o0.dthetaW - saved) ./ abs(saved));
    e1 = max(abs(o1.dthetaW - (o0.dthetaW + o0.dthetaWratio)) ./ abs(o0.dthetaW));
    [nPass, nFail] = check(e0 < 1e-9 && e1 < 1e-12 && isequal(o0.sigma, o1.sigma), sprintf(['6  engine (R1 case): ' ...
        'default reproduces the saved M1 dthetaW (rel. %.1e); switched on, dthetaW = frozen + dthetaWratio (rel. %.1e), ' ...
        'sigma unchanged; ratio term [%+.4f%% %+.4f%%] vs Welch [%+.4f%% %+.4f%%]'], e0, e1, 100 * o0.dthetaWratio, ...
        100 * o0.dthetaW), nPass, nFail);
end

fprintf('\ntestWelchRatioBias: %d passed, %d failed\n', nPass, nFail);

%% ================================================================================================
function [nPass, nFail] = check(ok, label, nPass, nFail)
if ok
    fprintf('  PASS  %s\n', label); nPass = nPass + 1;
else
    fprintf('  FAIL  %s\n', label); nFail = nFail + 1;
end
end
