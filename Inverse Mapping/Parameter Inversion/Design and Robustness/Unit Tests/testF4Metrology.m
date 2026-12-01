%% testF4Metrology.m
% Checks of f4Tools before any F4 run (design note docs/F4_metrology_design.tex, section 6).
%   1  zero error: the F4 features reproduce v1Tools.welchFeatures and the engine (f0 + b_W); every model at x = 0
%      gives b = 0 exactly
%   2  gain: a reference-only gain g scales every T by 1/(1+g); an equal gain on every sensor gives b = 0
%   3  timing: a pure phase rotation of the exact T (|T| unchanged); the Welch magnitude barely moves
%   4  drift: delta = 0 gives c = 1; c matches the Dirichlet closed form; on simulated records with a truly drifting
%      clock (within-segment drift included) the segment phases and the Welch estimate follow the segment model
%   5  tilt: linear at small angles; slope converged in the finite-difference step; size ~ theta (about 1.7%/deg)
%   6  the bias projected here = the same bias through evaluateScenario's sysBias path
%   7  sign patterns: 2 / 6 / 16 for the reference / one non-reference / all cases (Level 2C)
% Cost: the p0 field is cached; the two slope fields (16 points each) are solved once (minutes), then cached.
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/Unit Tests/.

thisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisDir, '..'));
P = setupStudyPaths();
cfg = defineStudyScenarios();
T = f4Tools(); V = v1Tools();
nPass = 0; nFail = 0;

fprintf('  ... p0 field (cached) and the slope fields at steps %g and %g (solved the first time: minutes)\n', ...
    cfg.F4.slopeStep, cfg.F4.slopeStepCheck);
out0 = evaluateScenario(struct('cacheDir', P.cache), cfg);
ctx = T.context(out0, cfg, P.cache, cfg.F4.slopeStep);
ctx2 = T.context(out0, cfg, P.cache, cfg.F4.slopeStepCheck);
nL = ctx.nL; o1 = ctx.others(1); rel = @(a, b) max(abs(a(:) - b(:))) / max(abs(b(:)));

%% 1  zero error
fV1 = V.welchFeatures(V.truthModel(V.base(out0), 'none', [], cfg), out0, P.cache);
e1 = rel(ctx.fW0, fV1); e2 = rel(ctx.fW0, out0.f0(:) + out0.bW(:));
z = zeros(1, numel(cfg.F4.models));
for m = 1:numel(cfg.F4.models)
    r0 = T.evaluateCase(ctx, out0, cfg.F4.models{m}, 'all', 0, cfg);
    z(m) = max(r0.dSys);
end
[nPass, nFail] = check(e1 < 1e-12 && e2 < 1e-10 && all(z == 0), sprintf(['1  zero error: F4 features = v1Tools ' ...
    '(%.1e) = engine f0 + b_W (%.1e); d_sys at x = 0 for %s: %s'], e1, e2, strjoin(cfg.F4.models, '/'), mat2str(z)), ...
    nPass, nFail);

%% 2  gain
g = 0.01;
e = T.noError(nL); e.gain(ctx.ref) = g;
eRef = rel(T.features(ctx, e), ctx.fW0 / (1 + g));
e = T.noError(nL); e.gain(:) = 0.03;
eAll = max(abs(T.features(ctx, e) - ctx.fW0)) / max(abs(ctx.fW0));
[nPass, nFail] = check(eRef < 1e-12 && eAll < 1e-12, sprintf(['2  gain: reference-only 1%% scales T by 1/(1+g) ' ...
    '(rel. err %.1e); equal 3%% gain on all sensors leaves T unchanged (%.1e)'], eRef, eAll), nPass, nFail);

%% 3  timing
tau = 0.05;
e = T.noError(nL); e.tau(o1) = tau;
Tx0 = T.exactT(ctx, T.noError(nL)); Tx = T.exactT(ctx, e);
k1 = find(ctx.others == o1);
ePh = rel(Tx(k1, :), Tx0(k1, :) .* exp(-1i * ctx.omega * tau));
eMag = rel(abs(Tx), abs(Tx0));
eOther = rel(Tx(setdiff(1:end, k1), :), Tx0(setdiff(1:end, k1), :));
e = T.noError(nL); e.tau(o1) = 1e-3;
TW = unstackTransmissibility(T.features(ctx, e), numel(ctx.others));
TW0 = unstackTransmissibility(ctx.fW0, numel(ctx.others));
eW = max(abs(abs(TW(:)) - abs(TW0(:))) ./ abs(TW0(:)));
[nPass, nFail] = check(ePh < 1e-12 && eMag < 1e-12 && eOther == 0 && eW < 1e-4, sprintf(['3  timing: exact T rotated by ' ...
    'e^{-i w tau} (%.1e), |T| unchanged (%.1e), other channels untouched; Welch |T| moves %.1e at tau = 1 ms'], ...
    ePh, eMag, eW), nPass, nFail);

%% 4  drift
c0 = T.driftFactor(ctx.wq, 0, ctx.tk);
dd = 40e-6; w = linspace(3, 8.5, 50);
c = T.driftFactor(w, dd, ctx.tk);
step = ctx.tk(2) - ctx.tk(1); Kseg = numel(ctx.tk); ph = w * dd * step;
cClosed = abs(sin(Kseg * ph / 2) ./ (Kseg * sin(ph / 2)));
eClosed = max(abs(abs(c) - cClosed));
eMean = max(abs(angle(c) + w * dd * mean(ctx.tk)));
% simulated records: x(t) a dense sum of sinusoids; y(t) = x(t - dd t), a truly drifting clock (no approximation)
N = out0.scn.N; dt = out0.scn.dt; L = out0.scn.L; t = (0:N - 1) * dt;
rng(30112026); nC = 1500;
wc = 3.2 + (8.3 - 3.2) * rand(1, nC); phc = 2 * pi * rand(1, nC);
x = zeros(1, N); y = zeros(1, N);
for m = 1:nC
    x = x + cos(wc(m) * t + phc(m));
    y = y + cos(wc(m) * (t - dd * t) + phc(m));
end
hw = 0.5 - 0.5 * cos(2 * pi * (0:L - 1) / L);
starts = round((ctx.tk / dt) - L / 2);
wb = 2 * pi * (0:L / 2) / (L * dt); bins = find(wb >= 3.5 & wb <= 8);
Sxx = zeros(1, numel(bins)); Syx = Sxx; pred = Sxx; phErr = zeros(Kseg, numel(bins)); wt = phErr;
for k = 1:Kseg
    idx = starts(k) + (1:L);
    X = fft(hw .* x(idx)); Y = fft(hw .* y(idx));
    X = X(bins); Y = Y(bins);
    Pk = abs(X).^2;
    Sxx = Sxx + Pk; Syx = Syx + Y .* conj(X);
    pred = pred + Pk .* exp(-1i * wb(bins) * dd * ctx.tk(k));
    phErr(k, :) = angle(Y .* conj(X) .* exp(1i * wb(bins) * dd * ctx.tk(k))); wt(k, :) = Pk;
end
eSeg = sum(abs(phErr(:)) .* wt(:)) / sum(wt(:));
eWelch = max(abs(Syx ./ Sxx - pred ./ Sxx));
[nPass, nFail] = check(all(c0(:) == 1) && eClosed < 1e-12 && eMean < 1e-9 && eSeg < 0.02 && eWelch < 0.02, ...
    sprintf(['4  drift: c = 1 at delta = 0; |c| = Dirichlet form (%.1e), mean phase w delta tbar (%.1e); simulated ' ...
    'drifting clock at 40 ppm: segment phase error %.4f rad (power-weighted), Welch T vs segment model %.4f'], ...
    eClosed, eMean, eSeg, eWelch), nPass, nFail);

%% 5  tilt
th = [0.01 0.02 0.04] * pi / 180; ds = zeros(size(th));
for i = 1:numel(th)
    e = T.noError(nL); e.tilt(o1) = th(i);
    ds(i) = V.project(out0, T.features(ctx, e) - ctx.fW0).d;
end
lin = max(abs(ds ./ th / (ds(1) / th(1)) - 1));
% step convergence, both slopes measured against the RADIAL slope scale: the Level 2C sensors lie on the incidence
% axis, where the tangential slope vanishes by mirror symmetry, so dHt is round-off and a relative test on it alone
% compares noise with noise
sc = max(abs(ctx2.dHr(:)));
eStep = max(max(abs(ctx.dHr(:) - ctx2.dHr(:))), max(abs(ctx.dHt(:) - ctx2.dHt(:)))) / sc;
tanRatio = max(abs(ctx.dHt(:))) / max(abs(ctx.dHr(:)));
th1 = pi / 180;
sz = max(abs((cfg.physics.g * sin(th1) ./ (ctx.Hd * ctx.wq.^2)) .* ctx.dHr(o1, :)) ./ abs(ctx.Hq(o1, :)));
szMed = median(abs((cfg.physics.g * sin(th1) ./ (ctx.Hd * ctx.wq.^2)) .* ctx.dHr(o1, :)) ./ abs(ctx.Hq(o1, :)));
[nPass, nFail] = check(lin < 0.01 && eStep < 0.01 && szMed > 0.003 && szMed < 0.1, sprintf(['5  tilt: d_sys / theta ' ...
    'constant to %.2e over 0.01-0.04 deg; slope step %g vs %g differ by %.1e of the radial slope; tangential / radial ' ...
    'slope %.1e (on-axis sensors); size at 1 deg (radial, sensor %d): median %.2f%%, max %.2f%% of |a|'], lin, ...
    cfg.F4.slopeStep, cfg.F4.slopeStepCheck, eStep, tanRatio, out0.scn.layout(o1), 100 * szMed, 100 * sz), nPass, nFail);

%% 6  consistency with evaluateScenario's sysBias path
e = T.noError(nL); e.gain(o1) = 0.01;
b = T.features(ctx, e) - ctx.fW0;
qs = V.project(out0, b); qt = V.project(out0, out0.bW(:) + b);
oS = evaluateScenario(struct('cacheDir', P.cache, 'sysBias', b), cfg);
eS = abs(oS.dSys - qs.d) / qs.d; eT = abs(oS.dTot - qt.d) / qt.d;
[nPass, nFail] = check(eS < 1e-10 && eT < 1e-10, sprintf(['6  1%% gain on one sensor: d_sys %.4f, d_tot %.4f here; ' ...
    'through evaluateScenario rel. diff %.1e, %.1e'], qs.d, qt.d, eS, eT), nPass, nFail);

%% 7  patterns
nP = cellfun(@(c) size(T.patterns(c, nL, ctx.ref), 1), cfg.F4.cases);
rA = T.evaluateCase(ctx, out0, 'gain', 'all', 0.01, cfg);
[nPass, nFail] = check(isequal(nP, [2 2 * (nL - 1) 2^nL]) && min(rA.dSys) < 1e-9 && rA.worstDSys > 0, ...
    sprintf(['7  patterns per case %s for n_s = %d; gain "all" includes the equal-gain patterns (min d_sys %.1e) ' ...
    'and a worst one (d_sys %.3f, e_beta %.3f%%)'], mat2str(nP), nL, min(rA.dSys), rA.worstDSys, 100 * rA.worstEBeta), ...
    nPass, nFail);

fprintf('\n%d passed, %d failed\n', nPass, nFail);
if nFail > 0, error('testF4Metrology:failed', '%d check(s) failed: do not run runF4Metrology.', nFail); end

function [nPass, nFail] = check(ok, label, nPass, nFail)
if ok
    fprintf('  PASS  %s\n', label); nPass = nPass + 1;
else
    fprintf('  FAIL  %s\n', label); nFail = nFail + 1;
end
end
