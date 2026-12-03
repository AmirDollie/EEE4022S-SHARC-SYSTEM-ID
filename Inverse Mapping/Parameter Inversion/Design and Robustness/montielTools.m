function T = montielTools()
%MONTIELTOOLS  Reproduce the modal RAOs of Montiel et al. (2013, Part 2) with the EMM forward model.
%   (Paper plan F1, external validation; plan docs/montiel_validation_plan.tex, 3 Dec 2026.)
%
%   T = montielTools();
%   D = T.discs(cfg)                       the three PVC discs (Part 1 Table 1, measured E and rho) in EMM units
%   [L, names] = T.modes(cfg)              Montiel's 8 dominant modes [n j] (Part 2 Figs 2-3) and labels
%   B = T.basis(L, Rn, nu)                 Montiel's (UNnormalised) mode shapes and their norms
%   [x, w] = T.gaussLegendre(nq, a, b)     Gauss-Legendre nodes and weights on [a, b]
%   data = T.solve(alpha, disc, tr)        EMM solve (split solver, truncation tr = [M P N Mo]) for |n| <= max n
%   W = T.radialField(data, r)             unit-amplitude deflection components W_n(r), n = -N..N (rows)
%   A = T.amplitudes(Wfun, B, nq)          Montiel modal amplitudes A_{n,j} = <eta, w> / <w, w>
%   rao = T.rao(A, L, k0)                  |A| per unit incident amplitude; pitch divided by k0 (Montiel)
%   a = T.alphaOf(f, disc)                 alpha = H (2 pi f)^2 / g
%   k = T.k0(alpha)                        open-water wavenumber |k0| (EMM units, k0 H)
%   f = T.naturalFrequency(lambda, disc)   dry natural frequency (Hz), thesis eq. 6.4
%   tab = T.thesisTable61()                Montiel (2012) thesis Table 6.1 (Hz), n = 0..4, j = 0..3, h = 3/5/10 mm
%
% DEFINITIONS (Montiel 2012 thesis, eqs 6.3-6.8; Part 2 section 3.1)
%   Mode shapes: heave w00 = 1, pitch w10 = r cos(theta), bending w_nj = [J_n(K r/R) + C I_n(K r/R)] cos(n theta).
%   These are NOT unit-norm: circularPlateMode returns the unit-norm versions; the raw shapes are rebuilt here
%   from its lambda (= K) and C, so A_{n,j} = <eta, w_nj> / <w_nj, w_nj> exactly as Montiel defines it.
%   Inner product <f, g> = int_0^2pi int_0^R f g r dr dtheta. Lengths in EMM units (scaled by H); every RAO is a
%   ratio, so the units cancel (pitch: A_10 and k0 both carry 1/length).
%   eta: the EMM's evaluateDeflection is the response to an incident wave of amplitude 1/alpha (amendment of
%   2026-10-08), so the unit-amplitude field is alpha * eta. With eta = sum_n W_n(r) e^{i n theta}:
%       n = 0:   A_{0,j} = int R_0j W_0 r dr / int R_0j^2 r dr
%       n >= 1:  A_{n,j} = int R_nj (W_n + W_-n) r dr / int R_nj^2 r dr
%   (the theta integral is exact by Fourier orthogonality, so no angular quadrature is needed).
%   The angular truncation N of studyTruncation() only sets how many orders a FIELD needs; each order is solved
%   independently, so solving |n| <= 4 gives the 8 modal amplitudes exactly as a solve with N = 25 would.
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/.
T.discs = @discs;
T.modes = @modes;
T.basis = @basis;
T.gaussLegendre = @gaussLegendre;
T.solve = @solve;
T.radialField = @radialField;
T.amplitudes = @amplitudes;
T.rao = @rao;
T.alphaOf = @alphaOf;
T.k0 = @k0abs;
T.naturalFrequency = @naturalFrequency;
T.thesisTable61 = @thesisTable61;
T.version = 'montielTools 2026-12-03';
end

%% ================================================================================================
function D = discs(cfg)
c = cfg.montiel;
D = c.discs;
for i = 1:numel(D)
    D(i).nu = c.nu; D(i).R = c.R; D(i).H = c.H; D(i).g = c.g; D(i).rhoW = c.rhoW;
    D(i).D = D(i).E * D(i).h^3 / (12 * (1 - c.nu^2));            % flexural rigidity (N m)
    D(i).m = D(i).rho * D(i).h;                                   % mass per area (kg m^-2)
    D(i).beta = D(i).D / (c.rhoW * c.g * c.H^4);                  % EMM rigidity
    D(i).gamma = D(i).m / (c.rhoW * c.H);                         % EMM draught (Archimedes)
    D(i).Rn = c.R / c.H;                                          % EMM radius
end
end

function [L, names] = modes(cfg)
L = cfg.montiel.modes;
names = cell(1, size(L, 1));
for k = 1:size(L, 1)
    if isequal(L(k, :), [0 0]), names{k} = 'heave A00';
    elseif isequal(L(k, :), [1 0]), names{k} = 'pitch A10';
    else, names{k} = sprintf('A%d%d', L(k, 1), L(k, 2));
    end
end
end

function B = basis(L, Rn, nu)
% Montiel's raw mode shapes R_nj(r) (radial part) and their norms, in EMM units
B = struct('n', {}, 'j', {}, 'lambda', {}, 'C', {}, 'isRigid', {}, 'raw', {}, 'radNorm', {}, 'norm2', {}, 'Rn', {});
for k = 1:size(L, 1)
    n = L(k, 1); j = L(k, 2);
    m = circularPlateMode(n, j, Rn, nu);
    if m.isRigidBody
        if n == 0, raw = @(r) ones(size(r)); else, raw = @(r) r; end
    else
        lam = m.lambda; C = m.C;
        raw = @(r) besselj(n, lam * r / Rn) + C * besseli(n, lam * r / Rn);
    end
    radNorm = integral(@(r) raw(r).^2 .* r, 0, Rn, 'RelTol', 1e-13, 'AbsTol', 0);
    angular = 2 * pi; if n > 0, angular = pi; end
    B(k) = struct('n', n, 'j', j, 'lambda', m.lambda, 'C', m.C, 'isRigid', m.isRigidBody, 'raw', raw, ...
        'radNorm', radNorm, 'norm2', angular * radNorm, 'Rn', Rn);   % norm2 = <w, w> (thesis eq. 6.8)
end
end

function [x, w] = gaussLegendre(nq, a, b)
% Golub-Welsch
k = 1:nq - 1;
beta = k ./ sqrt(4 * k.^2 - 1);
[V, Dg] = eig(diag(beta, 1) + diag(beta, -1));
[x, i] = sort(diag(Dg));
w = 2 * V(1, i).'.^2;
x = (b - a) / 2 * x + (a + b) / 2;
w = (b - a) / 2 * w;
x = x.'; w = w.';
end

function data = solve(alpha, disc, tr, nMax)
% EMM solve for angular orders |n| <= nMax (default 4, the highest Montiel mode order)
if nargin < 4, nMax = 4; end
data = precomputeDeflectionDataSplit(alpha, disc.beta, disc.gamma, disc.Rn, disc.nu, tr(1), tr(2), nMax, tr(4));
data.k0 = k0abs(alpha);
data.truncationUsed = [tr(1) tr(2) nMax tr(4)];
end

function W = radialField(data, r)
% W(nIdx, :) = W_n(r), n = nIdx - N - 1: alpha * eta = sum_n W_n(r) e^{i n theta}, unit incident amplitude.
% Same sum as evaluateDeflection (which divides by 1i alpha), times alpha.
r = r(:).';
N = data.N; kap = data.kappa(:);
W = zeros(2 * N + 1, numel(r));
for nIdx = 1:2 * N + 1
    n = nIdx - N - 1;
    Ihat = besselIRatio(n, kap * r, kap * data.R);           % numModes x numel(r)
    W(nIdx, :) = ((data.dphiFull(:) .* data.AfullMat(:, nIdx)).' * Ihat) / 1i;
end
end

function A = amplitudes(Wfun, B, nq)
% Montiel modal amplitudes from the angular components; Wfun(r) returns (2N+1) x numel(r)
[rq, wq] = gaussLegendre(nq, 0, B(1).Rn);
Wr = Wfun(rq);
N = (size(Wr, 1) - 1) / 2;
A = zeros(numel(B), 1);
for k = 1:numel(B)
    n = B(k).n;
    if n > N, error('montielTools:order', 'Mode n = %d needs angular orders up to %d (field has %d).', n, n, N); end
    if n == 0, c = Wr(N + 1, :); else, c = Wr(N + 1 + n, :) + Wr(N + 1 - n, :); end
    A(k) = sum(wq .* B(k).raw(rq) .* c .* rq) / B(k).radNorm;
end
end

function v = rao(A, L, k0)
v = abs(A(:));
pitch = L(:, 1) == 1 & L(:, 2) == 0;
v(pitch) = v(pitch) / k0;
end

function a = alphaOf(f, disc)
a = disc.H * (2 * pi * f).^2 / disc.g;
end

function k = k0abs(alpha)
kk = dispersionRoots(alpha, 0, 0, 1);
k = abs(kk(1));
end

function f = naturalFrequency(lambda, disc)
f = lambda.^2 / (2 * pi * disc.R^2) * sqrt(disc.D / disc.m);
end

function tab = thesisTable61()
% Montiel (2012) thesis Table 6.1: dry natural frequencies (Hz), rows n = 0..4, columns j = 0..3
tab.h = [0.003 0.005 0.010];
tab.f = cat(3, ...
    [0 2.91 12.43 28.37; 0 6.62 19.33 38.45; 1.73 11.40 27.27 49.56; 4.02 17.13 36.19 61.64; 7.06 23.77 46.04 74.68], ...
    [0 4.01 17.12 39.09; 0 9.12 26.64 52.99; 2.39 15.71 37.58 68.29; 5.54 23.61 49.87 84.94; 9.73 32.76 63.45 102.91], ...
    [0 8.09 34.55 78.87; 0 18.40 53.76 106.91; 4.82 31.69 75.83 137.79; 11.18 47.64 100.61 171.39; 19.62 66.10 128.01 207.64]);
end
