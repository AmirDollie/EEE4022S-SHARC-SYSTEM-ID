function T = f4Tools()
%F4TOOLS  The numerical core of study F4 (sensor metrology errors), shared by runF4Metrology and testF4Metrology
%   so the tester exercises exactly the code the run uses.     T = f4Tools();
%
%   QUESTION. The nominal floe is measured by IMPERFECT sensors; the inverse is the frozen nominal one (the V1
%   machinery: nominal J, Sigma, F, accepted bins). How large may each instrument error be? (design note
%   docs/F4_metrology_design.tex; cfg.F4)
%
%   ERROR MODELS (sensor j of the layout records y_j instead of its vertical acceleration a_j)
%     gain    g_j      y_j = (1 + g_j) a_j
%     timing  tau_j    y_j(t) = a_j(t - tau_j)                         -> H_j e^{-i omega tau_j}
%     drift   delta_j  y_j(t) = a_j(t - delta_j t)   (clock rate error; synchronised at t = 0). Within one Welch
%                      segment the extra delay is < 10 ms (204.8 s x 40 ppm) and is neglected; segment k is
%                      delayed by delta_j t_k (t_k its centre), so the cross-spectrum gains the factor
%                      c_j(w) = mean_k exp(-i w (delta_j - delta_ref) t_k); auto-spectra are unchanged
%     tilt    theta_j  sensor axis tilted by theta_j from the floe normal, toward azimuth az_j (0 radial,
%                      pi/2 tangential): y_j = cos(theta_j) a_j - g sin(theta_j) phi_j(t), phi_j the surface slope
%                      along the tilt, from the EMM displacement w = a / (-omega^2) by central differences. The
%                      thin-plate EMM has no horizontal motion, so the term theta a_h is NOT modelled.
%   All four are applied to the FINE-GRID FRF inside the Welch expectation (the formula of
%   welchExpectedTransmissibility, reproduced exactly at zero error), so the features are exact for any size of
%   error, not linearised. Order: tilt (physical), then gain and timing (the electronics), then drift.
%
%   FUNCTIONS
%   ctx  = T.context(out, cfg, cacheDir, slopeStep)   record statistics, Welch kernel, slope FRFs, nominal fW0
%   e    = T.noError(nL)                              error struct of zeros (fields gain, tau, drift, tilt, az)
%   fW   = T.features(ctx, e)                         Welch-expected features of the imperfect measurement
%   Tx   = T.exactT(ctx, e)                           exact (no Welch) transmissibility, gain and timing only
%   c    = T.driftFactor(w, dDelta, tk)               the drift cross-spectrum factor
%   tk   = T.segmentCentres(N, L, overlap, dt)        Welch segment centres (s), as the estimator segments
%   S    = T.patterns(caseName, nL, ref)              sign patterns: rows = patterns, columns = layout sensors
%   rec  = T.evaluateCase(ctx, out, model, caseName, x, cfg)   one magnitude x: every pattern (and tilt azimuth),
%                                                     projected; worst pattern per criterion; both classes
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/.   (F4, 2026-11-30)
T.context = @context;
T.noError = @noError;
T.features = @features;
T.exactT = @exactT;
T.driftFactor = @driftFactor;
T.segmentCentres = @segmentCentres;
T.patterns = @patterns;
T.evaluateCase = @evaluateCase;
T.fieldOf = @fieldOf;
T.version = 'f4Tools 2026-11-30';
end

%% ================================================================================================
function ctx = context(out, cfg, cacheDir, slopeStep)
scn = out.scn;
lay = scn.layout; nL = numel(lay);
ctx = struct();
ctx.nL = nL; ctx.ref = scn.ref; ctx.others = setdiff(1:nL, scn.ref);
ctx.omega = out.omega(:).';
sa = seaArgs(scn.sea);
[~, ~, info] = synthesiseTwinRecords(out.field.twin, scn.N, scn.dt, 'Seed', 1, sa{:});   % as evaluateScenario
ctx.wq = info.omega(:).';
ctx.G = reshape(info.inputPSD .* info.taper.^2, 1, []);
ctx.Hq = info.H(lay, :);
U = 3 * scn.L / 8;
ctx.K = abs(hannDTFT((ctx.omega(:) - ctx.wq) * info.dt, scn.L)).^2 / (info.N * U);
ctx.tk = segmentCentres(info.N, scn.L, scn.overlap, info.dt);
ctx.g = cfg.physics.g;
ctx.Hd = depthOf(scn.frfOptions);
ctx.Hbins = out.field.H(ctx.omega); ctx.Hbins = ctx.Hbins(lay, :);
ctx.V = v1Tools();
ctx.slopeStep = slopeStep;
ctx.dHr = []; ctx.dHt = [];
if ~isempty(slopeStep) && slopeStep > 0
    s = slopeStep;
    rt = scn.sensors(lay, :);
    if any(rt(:, 1) < 2 * s), error('f4Tools:centre', 'Slope by central differences needs r > 2 x step at every sensor.'); end
    if any(rt(:, 1) + s >= scn.p(3)), error('f4Tools:edge', 'A slope point would lie off the floe.'); end
    pts = zeros(4 * nL, 2);
    for j = 1:nL
        r = rt(j, 1); th = rt(j, 2);
        pts(4 * j - 3:4 * j, :) = [r + s, th; r - s, th; r, th + s / r; r, th - s / r];
    end
    args = {'ThetaIdx', [], 'NodeSpacing', scn.nodeSpacing, 'FRFOptions', scn.frfOptions, 'CacheDir', cacheDir};
    if ~isempty(scn.frf), args = [args, {'FRF', scn.frf}]; end
    fs = emmField(scn.p, pts, args{:});
    Ho = fs.H(ctx.wq);
    ctx.dHr = (Ho(1:4:end, :) - Ho(2:4:end, :)) / (2 * s);     % d(acceleration FRF) / d(radial length), EMM units
    ctx.dHt = (Ho(3:4:end, :) - Ho(4:4:end, :)) / (2 * s);     % ... / d(arc length)
end
ctx.fW0 = features(ctx, noError(nL));
end

function e = noError(nL)
z = zeros(nL, 1);
e = struct('gain', z, 'tau', z, 'drift', z, 'tilt', z, 'az', z);
end

function f = features(ctx, e)
H = ctx.Hq;
if any(e.tilt)
    if isempty(ctx.dHr), error('f4Tools:noSlope', 'Tilt needs the slope FRFs: build the context with slopeStep > 0.'); end
    dn = cos(e.az(:)) .* ctx.dHr + sin(e.az(:)) .* ctx.dHt;
    % y = cos(theta) a - g sin(theta) phi, phi = d w / d n (physical), w = a / (-omega^2), d/dn_phys = d/dn_EMM / H
    H = cos(e.tilt(:)) .* H + (ctx.g * sin(e.tilt(:)) ./ (ctx.Hd * ctx.wq.^2)) .* dn;
end
if any(e.gain), H = H .* (1 + e.gain(:)); end
if any(e.tau), H = H .* exp(-1i * e.tau(:) .* ctx.wq); end
r = ctx.ref; o = ctx.others;
Srr = ctx.K * (ctx.G .* abs(H(r, :)).^2).';
X = ctx.G .* H(o, :) .* conj(H(r, :));
if any(e.drift)
    X = X .* driftFactor(ctx.wq, e.drift(o) - e.drift(r), ctx.tk);
end
Sjr = ctx.K * X.';
TW = (Sjr ./ Srr).';
f = stackTransmissibility(TW);
f = f(:);
end

function Tx = exactT(ctx, e)
if any(e.drift) || any(e.tilt), error('f4Tools:exactT', 'exactT covers gain and timing only.'); end
H = ctx.Hbins .* (1 + e.gain(:)) .* exp(-1i * e.tau(:) .* ctx.omega);
Tx = H(ctx.others, :) ./ H(ctx.ref, :);
end

function c = driftFactor(w, dDelta, tk)
c = zeros(numel(dDelta), numel(w));
ph = dDelta(:) * w(:).';
for k = 1:numel(tk), c = c + exp(-1i * ph * tk(k)); end
c = c / numel(tk);
end

function tk = segmentCentres(N, L, overlap, dt)
step = round(L * (1 - overlap));
starts = 0:step:(N - L);
tk = (starts + L / 2) * dt;
end

function S = patterns(caseName, nL, ref)
switch caseName
    case 'ref'
        S = zeros(2, nL); S(1, ref) = 1; S(2, ref) = -1;
    case 'oneNonRef'
        o = setdiff(1:nL, ref); S = zeros(2 * numel(o), nL);
        for i = 1:numel(o), S(2 * i - 1, o(i)) = 1; S(2 * i, o(i)) = -1; end
    case 'all'
        S = 1 - 2 * (dec2bin(0:2^nL - 1, nL) - '0');
    otherwise
        error('f4Tools:case', 'Unknown case ''%s''.', caseName);
end
end

function fn = fieldOf(model)
switch model
    case 'gain', fn = 'gain';
    case 'timing', fn = 'tau';
    case 'drift', fn = 'drift';
    case 'tilt', fn = 'tilt';
    otherwise, error('f4Tools:model', 'Unknown model ''%s''.', model);
end
end

function rec = evaluateCase(ctx, out, model, caseName, x, cfg)
S = patterns(caseName, ctx.nL, ctx.ref);
azs = 0; if strcmp(model, 'tilt'), azs = cfg.F4.tiltAzimuth; end
fn = fieldOf(model);
nP = size(S, 1) * numel(azs);
rec = struct('model', model, 'case', caseName, 'x', x, 'nPatterns', nP, 'signs', [], 'az', zeros(1, nP), ...
    'dSys', zeros(1, nP), 'dthetaSys', zeros(2, nP), 'dTot', zeros(1, nP), 'dthetaTot', zeros(2, nP), ...
    'eBeta', zeros(1, nP), 'betaPct', zeros(1, nP), 'codeThesis', zeros(1, nP), 'codeAccuracy', zeros(1, nP));
rec.signs = repmat(S, numel(azs), 1);
p = 0;
for a = azs
    for i = 1:size(S, 1)
        p = p + 1;
        e = noError(ctx.nL);
        e.(fn) = x * S(i, :).';
        e.az(:) = a;
        b = features(ctx, e) - ctx.fW0;
        qs = ctx.V.project(out, b);
        qt = ctx.V.project(out, out.bW(:) + b);
        raw = struct('sigma', out.sigma, 'singular', out.singular, 'condF', out.condF, 'sMax', out.sMax, ...
            'dTot', qt.d, 'dthetaTot', qt.dtheta);
        [~, cT] = identifiabilityClass(raw, cfg, 'thesis');
        [~, cA, ia] = identifiabilityClass(raw, cfg, 'accuracy');
        rec.az(p) = a;
        rec.dSys(p) = qs.d; rec.dthetaSys(:, p) = qs.dtheta;
        rec.dTot(p) = qt.d; rec.dthetaTot(:, p) = qt.dtheta;
        rec.eBeta(p) = ia.eBeta; rec.betaPct(p) = 100 * (exp(qs.dtheta(1)) - 1);
        rec.codeThesis(p) = cT; rec.codeAccuracy(p) = cA;
    end
end
[rec.worstEBeta, iE] = max(rec.eBeta);
[rec.worstDSys, iD] = max(rec.dSys);
rec.worstDTot = max(rec.dTot);
rec.worstAbsBetaPct = max(abs(rec.betaPct));
rec.iWorstE = iE; rec.iWorstD = iD;
rec.worstThesis = cfg.class.names{max(rec.codeThesis)};
rec.worstAccuracy = cfg.class.names{max(rec.codeAccuracy)};
end

%% ================================================================================================
function W = hannDTFT(nu, L)
% identical to welchExpectedTransmissibility (so the zero-error features reproduce the engine bit for bit)
W = 0.5 * dirichletSum(nu, L) - 0.25 * dirichletSum(nu - 2 * pi / L, L) - 0.25 * dirichletSum(nu + 2 * pi / L, L);
end

function D = dirichletSum(x, L)
den = 1 - exp(-1i * x);
D = (1 - exp(-1i * x * L)) ./ den;
small = abs(den) < 1e-9;
D(small) = L;
end

function H = depthOf(opts)
H = 1.88;                                                   % computeSensorFRF default WaterDepth
k = find(strcmpi(opts(1:2:end), 'WaterDepth'), 1);
if ~isempty(k), H = opts{2 * k}; end
end

function a = seaArgs(sea)
if isa(sea, 'function_handle')
    a = {'Spectrum', sea};
else
    a = {'Spectrum', 'jonswap', 'Hs', sea.Hs, 'PeakFrequency', sea.omegaP, 'PeakEnhancement', sea.gammaJ};
end
end
