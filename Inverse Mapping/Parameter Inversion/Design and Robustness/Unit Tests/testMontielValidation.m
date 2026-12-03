%% testMontielValidation.m
% Checks of montielTools before runMontielValidation (plan docs/montiel_validation_plan.tex, steps 1-2).
%   1  inputs: the 5 mm disc in EMM units is p0 (beta, gamma, R)
%   2  dry spectrum: natural frequencies of all three discs vs Montiel's thesis Table 6.1 (n = 0..4, j = 0..3)
%   3  mode norms: heave pi R^2 and pitch pi R^4 / 4 (thesis eq. 6.8); Gauss-Legendre reproduces the norms;
%      raw modes at the same n are orthogonal
%   4  projection of a synthetic field: known amplitudes recovered, other modes and orders ignored
%   5  the real EMM field: radialField = alpha * evaluateDeflection; amplitudes = the existing (independently
%      tested) projectEMMOntoPlateModes after rescaling to Montiel's mode norms
%   6  symmetry: W_-n = W_n (response symmetric about the wave direction, so cos(n theta) modes suffice)
%   7  long-wave limits (f = 0.05 Hz): heave RAO -> 1 and pitch RAO -> 1 for all three discs
%   8  radial quadrature: nq vs 2 nq
%   9  truncation: production [800 10 25 20000] vs the truth [1600 10 25 40000] at 0.6, 1.0 and 1.4 Hz
% Cost: about 15 EMM solves, the three truth solves the slowest (minutes in all).
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/Unit Tests/.

thisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisDir, '..'));
P = setupStudyPaths();
cfg = defineStudyScenarios();
T = montielTools();
C = cfg.montiel; acc = C.accept;
D = T.discs(cfg); [L, names] = T.modes(cfg);
tr = studyTruncation();
nPass = 0; nFail = 0;
B = T.basis(L, D(1).Rn, C.nu);
d5 = D(strcmp({D.name}, '5mm'));

%% 1  inputs
e1 = max(abs([d5.beta d5.gamma d5.Rn] ./ cfg.p0.vec - 1));
[nPass, nFail] = check(e1 < 1e-3, sprintf(['1  the 5 mm disc is p0: beta %.4e, gamma %.4e, R %.4f (EMM units); ' ...
    'max rel. diff from cfg.p0 %.1e'], d5.beta, d5.gamma, d5.Rn, e1), nPass, nFail);

%% 2  dry spectrum vs thesis Table 6.1
tab = T.thesisTable61();
eDry = zeros(1, numel(D)); worst = '';
for i = 1:numel(D)
    ft = tab.f(:, :, abs(tab.h - D(i).h) < 1e-9);
    for n = 0:4
        for j = 0:3
            if ft(n + 1, j + 1) == 0, continue; end              % rigid-body modes
            m = circularPlateMode(n, j, D(i).R, C.nu);
            fm = T.naturalFrequency(m.lambda, D(i));
            % the table is rounded to 0.01 Hz: allow that on top of the relative tolerance
            e = max(abs(fm - ft(n + 1, j + 1)) - 0.005, 0) / ft(n + 1, j + 1);
            if e > eDry(i), eDry(i) = e; worst = sprintf('%s n%d j%d: %.2f vs %.2f Hz', D(i).name, n, j, fm, ...
                    ft(n + 1, j + 1)); end
        end
    end
end
[nPass, nFail] = check(all(eDry < acc.dryRel), sprintf(['2  dry natural frequencies vs thesis Table 6.1 ' ...
    '(18 flexural modes per disc): max rel. error %s (3/5/10 mm) beyond the 0.005 Hz rounding; worst %s'], ...
    mat2str(eDry, 2), worst), nPass, nFail);

%% 3  mode norms and orthogonality
Rn = D(1).Rn;
eHeave = abs(B(1).norm2 / (pi * Rn^2) - 1); ePitch = abs(B(2).norm2 / (pi * Rn^4 / 4) - 1);
[rq, wq] = T.gaussLegendre(C.nq, 0, Rn);
eGL = max(arrayfun(@(b) abs(sum(wq .* b.raw(rq).^2 .* rq) / b.radNorm - 1), B));
eOrth = 0;
for k1 = 1:numel(B)
    for k2 = k1 + 1:numel(B)
        if B(k1).n ~= B(k2).n, continue; end
        ip = sum(wq .* B(k1).raw(rq) .* B(k2).raw(rq) .* rq) / sqrt(B(k1).radNorm * B(k2).radNorm);
        eOrth = max(eOrth, abs(ip));
    end
end
[nPass, nFail] = check(eHeave < 1e-12 && ePitch < 1e-12 && eGL < 1e-10 && eOrth < 1e-8, sprintf(['3  norms: ' ...
    'heave = pi R^2 (%.1e), pitch = pi R^4/4 (%.1e); Gauss-Legendre (nq = %d) reproduces every norm to %.1e; ' ...
    'raw modes at equal n orthogonal to %.1e'], eHeave, ePitch, C.nq, eGL, eOrth), nPass, nFail);

%% 4  synthetic field
rng(3122026);
c = randn(numel(B), 1) + 1i * randn(numel(B), 1);
Nsyn = 5;
extra = circularPlateMode(2, 2, Rn, C.nu);                       % a mode not in the list (n = 2, j = 2)
Wsyn = @(r) synthField(r, B, c, Nsyn, extra);
Arec = T.amplitudes(Wsyn, B, C.nq);
eSyn = max(abs(Arec - c)) / max(abs(c));
[nPass, nFail] = check(eSyn < 1e-9, sprintf(['4  synthetic field (8 known amplitudes + an n = 2, j = 2 mode + an ' ...
    'n = 5 order): amplitudes recovered to %.1e'], eSyn), nPass, nFail);

%% 5  real EMM field vs the existing projector (cheap truncation; the projection, not the truncation, is tested)
trC = [100 10 25 1000];
aC = T.alphaOf(1.0, d5);
dataC = T.solve(aC, d5, trC);
rr = Rn * rand(1, 50); th = 2 * pi * rand(1, 50);
W = T.radialField(dataC, rr);
eta = alphaSum(W, th, dataC.N);
eEval = max(abs(eta - aC * evaluateDeflection(dataC, rr, th))) / max(abs(eta));
Aours = T.amplitudes(@(r) T.radialField(dataC, r), B, C.nq);
wFun = @(r, t) aC * evaluateDeflection(dataC, r, t);
% the field holds orders |n| <= 4 only, so 32 angular points integrate cos(n theta) eta exactly
Aproj = projectEMMOntoPlateModes(wFun, L, Rn, C.nu, 'NTheta', 32);   % unit-norm modes: <eta, w / |w|>
Aconv = Aproj ./ sqrt([B.norm2].');                              % -> <eta, w> / <w, w>
eProj = max(abs(Aours - Aconv)) / max(abs(Aours));
[nPass, nFail] = check(eEval < 1e-12 && eProj < 1e-5, sprintf(['5  real EMM field (5 mm, 1.0 Hz, truncation %s): ' ...
    'radialField = alpha * evaluateDeflection (%.1e); amplitudes = projectEMMOntoPlateModes rescaled (%.1e)'], ...
    mat2str(trC), eEval, eProj), nPass, nFail);

%% 6  symmetry
Wq = T.radialField(dataC, rq);
N = dataC.N;
eSym = max(max(abs(Wq(N + 1 + (1:N), :) - Wq(N + 1 - (1:N), :)))) / max(abs(Wq(:)));
[nPass, nFail] = check(eSym < 1e-10, sprintf('6  symmetry: max |W_n - W_-n| / max |W| = %.1e', eSym), nPass, nFail);

%% 7  long-wave limits
fLow = 0.05; lw = zeros(numel(D), 2);
for i = 1:numel(D)
    a = T.alphaOf(fLow, D(i));
    dat = T.solve(a, D(i), tr);
    r7 = T.rao(T.amplitudes(@(r) T.radialField(dat, r), B, C.nq), L, dat.k0);
    lw(i, :) = r7(1:2).';
end
[nPass, nFail] = check(all(abs(lw(:) - 1) < 0.02), sprintf(['7  long waves (f = %.2f Hz, production truncation): ' ...
    'heave RAO %s, pitch RAO %s (3/5/10 mm), both -> 1'], fLow, mat2str(lw(:, 1).', 5), mat2str(lw(:, 2).', 5)), ...
    nPass, nFail);

%% 8  radial quadrature
a8 = T.alphaOf(1.3, d5);
dat8 = T.solve(a8, d5, tr);
A1 = T.rao(T.amplitudes(@(r) T.radialField(dat8, r), B, C.nq), L, dat8.k0);
A2 = T.rao(T.amplitudes(@(r) T.radialField(dat8, r), B, 2 * C.nq), L, dat8.k0);
eQ = max(abs(A1 - A2) ./ max(A2, 1e-2));
[nPass, nFail] = check(eQ < 1e-6, sprintf('8  radial quadrature (5 mm, 1.3 Hz): nq = %d vs %d differ by %.1e', ...
    C.nq, 2 * C.nq, eQ), nPass, nFail);

%% 9  truncation
f9 = [0.6 1.0 1.4]; e9 = zeros(size(f9)); w9 = cell(size(f9));
fprintf('  ... truncation check: three solves at %s (slow)\n', mat2str(C.truthTruncation));
for i = 1:numel(f9)
    a = T.alphaOf(f9(i), d5);
    dp = T.solve(a, d5, tr); dt = T.solve(a, d5, C.truthTruncation);
    rp = T.rao(T.amplitudes(@(r) T.radialField(dp, r), B, C.nq), L, dp.k0);
    rt = T.rao(T.amplitudes(@(r) T.radialField(dt, r), B, C.nq), L, dt.k0);
    rel = abs(rp - rt) ./ max(rt, 1e-2);
    [e9(i), k] = max(rel); w9{i} = names{k};
end
[nPass, nFail] = check(all(e9 < acc.truncRel), sprintf(['9  truncation (5 mm): production vs truth, max rel. RAO ' ...
    'difference %s at %s Hz (worst modes %s)'], mat2str(e9, 2), mat2str(f9), strjoin(w9, ', ')), nPass, nFail);

fprintf('\n%d passed, %d failed\n', nPass, nFail);
if nFail > 0, error('testMontielValidation:failed', '%d check(s) failed: do not run runMontielValidation.', nFail); end

%% ------------------------------------------------------------------------------------------------
function W = synthField(r, B, c, N, extra)
% angular components of sum_k c_k w_k + extra (n = 2, j = 2) + an n = 5 term, split evenly over +-n
r = r(:).';
W = zeros(2 * N + 1, numel(r));
for k = 1:numel(B)
    n = B(k).n; v = c(k) * B(k).raw(r);
    if n == 0, W(N + 1, :) = W(N + 1, :) + v;
    else, W(N + 1 + n, :) = W(N + 1 + n, :) + v / 2; W(N + 1 - n, :) = W(N + 1 - n, :) + v / 2;
    end
end
v = 0.7 * extra.radial(r);
W(N + 3, :) = W(N + 3, :) + v / 2; W(N - 1, :) = W(N - 1, :) + v / 2;
W(N + 6, :) = W(N + 6, :) + besselj(5, 9 * r); W(1, :) = W(1, :) + besselj(5, 9 * r);
end

function eta = alphaSum(W, th, N)
eta = zeros(1, size(W, 2));
for nIdx = 1:2 * N + 1
    eta = eta + W(nIdx, :) .* exp(1i * (nIdx - N - 1) * th);
end
end

function [nPass, nFail] = check(ok, label, nPass, nFail)
if ok
    fprintf('  PASS  %s\n', label); nPass = nPass + 1;
else
    fprintf('  FAIL  %s\n', label); nFail = nFail + 1;
end
end
