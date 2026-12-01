%% runF4Metrology.m
% F4: sensor metrology errors. The nominal floe is measured by imperfect sensors (gain, timing offset, clock drift,
% mounting tilt); the inverse is the frozen nominal one. How large may each error be before beta is off by
% 1 / 5 / 20 % (accuracy rule), or before d_sys reaches 0.5 / 1 (thesis rule)?
%
% METHOD (design note docs/F4_metrology_design.tex; cfg.F4, logged 2026-11-30 before any run)
%   b = f_W(imperfect) - f_W(nominal), every error applied EXACTLY to the Welch expectation (f4Tools);
%   dtheta = F^-1 J' Sigma^-1 b with the nominal J, Sigma, F (the V1 projector); d_tot adds the Welch bias.
%   Cases: the reference only | the worst single non-reference sensor | all sensors (worst sign pattern; drift:
%   independent clocks at +-delta). Tilt: worst of radial / tangential tilt. Every pattern is evaluated and the
%   worst one is reported per criterion.
%   Tolerances: first crossing on the registered grid, refined by bisection in log10 |error| (r1Boundary).
%   Designs: p0 Level 2C (E1 default) and the D1 two-sensor optimum s6 + s18 (cfg.M1.D1), LSM6DSV16X.
%
% PRECONDITIONS. testF4Metrology passes; no uncommitted .m files.
% COST. No EMM solve except the slope fields (16 points for Level 2C, 8 for D1; cached by the tester for p0).
%   Each evaluation is a few Welch sums, so the whole study runs in minutes.
% OUTPUT. Results/F4/ (log, .mat with every evaluated point, summary, F4_grid.csv, F4_tolerances.csv,
%   F4_anchors.csv, figures/F4_fig1_metrology).
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/.   (F4, 2026-11-30)

ALLOW_DIRTY = false;    % true: run with uncommitted .m files (provenance is then NOT the logged commit)

P = setupStudyPaths();
cfg = defineStudyScenarios();
T = f4Tools(); Tm = m1Tools();
F = cfg.F4;
run = startStudy('F4', 'Sensor metrology errors', P.results);

try
%% ---- 0  provenance ---------------------------------------------------------------------------------------------------
[st0, gitOut] = system(sprintf('git -C "%s" status --porcelain', P.root));
if st0 ~= 0
    fprintf('  WARNING: git status failed (%s); the code state cannot be checked.\n', strtrim(gitOut));
else
    [clean, dirty] = Tm.cleanTree(gitOut);
    if ~clean
        fprintf('  uncommitted .m files:\n'); fprintf('    %s\n', dirty{:});
        if ~ALLOW_DIRTY
            error('F4:dirtyTree', '%d uncommitted .m file(s): commit first (or set ALLOW_DIRTY = true).', numel(dirty));
        end
        fprintf('  *** ALLOW_DIRTY: this run is NOT reproducible from commit %s ***\n', run.commit);
    else
        fprintf('  working tree clean (.m files): the code that runs is commit %s\n', run.commit);
    end
end

%% ---- 1  designs ---------------------------------------------------------------------------------------------------------
D = cfg.M1.D1;
Td1 = d1LayoutTools();
geom = Td1.buildGeometry(cfg, cfg.p0.vec);
lay = sort(D.layout);
scnD1 = struct('p', cfg.p0.vec, 'sensors', geom.sensorsND, 'layout', lay, 'ref', find(lay == D.ref), ...
    'Snn', cfg.noise.(D.noiseCase), 'cacheDir', P.cache);
designs = struct('name', F.designs, 'label', {'p0, Level 2C (s2 s6 s14 s26), reference s26', ...
    sprintf('p0, D1 n_s = 2 optimum %s, reference %s', strjoin(geom.names(lay), ' + '), geom.names{D.ref})}, ...
    'scn', {struct('cacheDir', P.cache), scnD1});
fprintf('\nStep 1: %d designs, LSM6DSV16X, setting F, truncation %s\n', numel(designs), mat2str(studyTruncation()));
for dz = 1:numel(designs)
    tc = tic;
    out = evaluateScenario(designs(dz).scn, cfg);
    ctx = T.context(out, cfg, P.cache, F.slopeStep);
    designs(dz).out = out; designs(dz).ctx = ctx;
    fprintf('  %-12s %s: sigma [%.4f%% %.4f%%], d_W %.3f, %s; %d layout sensors, %d patterns max (%.0f s)\n', ...
        designs(dz).name, designs(dz).label, 100 * out.sigma, out.dW, out.class, ctx.nL, 2^ctx.nL, toc(tc));
end

%% ---- 2  grids --------------------------------------------------------------------------------------------------------------
GR = struct('design', {}, 'model', {}, 'case', {}, 'x', {}, 'rec', {});
caches = cell(1, numel(designs));
for dz = 1:numel(designs)
    caches{dz} = containers.Map('KeyType', 'char', 'ValueType', 'any');
end
evalAt = @(dz, model, cs, x) cachedCase(caches{dz}, T, designs(dz).ctx, designs(dz).out, model, cs, x, cfg);
for dz = 1:numel(designs)
    fprintf('\nStep 2 (%s): worst pattern per magnitude (e_beta = total error in ln beta; |dbeta| = systematic only)\n', ...
        designs(dz).name);
    for m = 1:numel(F.models)
        md = F.models{m}; u = F.unit.(md);
        for c = 1:numel(F.cases)
            cs = F.cases{c};
            fprintf('  %-6s %-9s  %8s %-3s %9s %9s %9s %9s  %-16s %-16s\n', md, cs, 'x', u.name, 'e_beta', '|dbeta|', ...
                'd_sys', 'd_tot', 'thesis', 'accuracy');
            for x = F.grid.(md)
                r = evalAt(dz, md, cs, x);
                GR(end + 1) = struct('design', designs(dz).name, 'model', md, 'case', cs, 'x', x, 'rec', r); %#ok<SAGROW>
                fprintf('  %-6s %-9s  %8.4g %-3s %8.3f%% %8.3f%% %9.3f %9.3f  %-16s %-16s\n', '', '', u.scale * x, ...
                    u.name, 100 * r.worstEBeta, r.worstAbsBetaPct, r.worstDSys, r.worstDTot, r.worstThesis, r.worstAccuracy);
            end
        end
    end
end

%% ---- 3  tolerances ------------------------------------------------------------------------------------------------------
fprintf('\nStep 3: tolerances (first crossing on the grid, bisection in log10 x to %.3g decade)\n', F.toleranceTolDecades);
TOL = struct('design', {}, 'model', {}, 'case', {}, 'criterion', {}, 'threshold', {}, 'status', {}, 'x', {}, ...
    'nEval', {}, 'note', {});
for dz = 1:numel(designs)
    fprintf('  %s\n', designs(dz).name);
    fprintf('    %-6s %-9s', 'error', 'case');
    for k = 1:numel(F.criteria), fprintf(' %13s', critLabel(F.criteria(k))); end
    fprintf('\n');
    for m = 1:numel(F.models)
        md = F.models{m}; u = F.unit.(md); xs = F.grid.(md);
        for c = 1:numel(F.cases)
            cs = F.cases{c};
            fprintf('    %-6s %-9s', md, cs);
            for k = 1:numel(F.criteria)
                cr = F.criteria(k);
                met = @(x) worstOf(evalAt(dz, md, cs, x), cr.field);
                vals = arrayfun(met, xs);
                t = struct('design', designs(dz).name, 'model', md, 'case', cs, 'criterion', cr.name, ...
                    'threshold', cr.threshold, 'status', '', 'x', NaN, 'nEval', 0, 'note', '');
                j = find(vals(1:end - 1) < cr.threshold & vals(2:end) >= cr.threshold, 1);
                if vals(1) >= cr.threshold
                    t.status = 'below_grid'; t.x = xs(1);
                    t.note = sprintf('< %.3g %s', u.scale * xs(1), u.name);
                elseif isempty(j)
                    t.status = 'not_reached'; t.x = Inf;
                    t.note = sprintf('> %.3g %s', u.scale * xs(end), u.name);
                else
                    [ub, info] = r1Boundary(@(v) met(10^v), cr.threshold, log10(xs([j j + 1])), F.toleranceTolDecades);
                    t.status = 'exact'; t.x = 10^ub; t.nEval = info.nEval;
                    t.note = sprintf('%.3g %s', u.scale * t.x, u.name);
                end
                TOL(end + 1) = t; %#ok<SAGROW>
                fprintf(' %13s', t.note);
            end
            fprintf('\n');
        end
    end
end

%% ---- 4  physical anchors ---------------------------------------------------------------------------------------------------
fprintf('\nStep 4: physical anchors (reported, not used to set anything)\n');
AN = struct('design', {}, 'model', {}, 'case', {}, 'anchor', {}, 'x', {}, 'eBeta', {}, 'absBetaPct', {}, 'dSys', {}, ...
    'thesis', {}, 'accuracy', {});
anch = {'timing', F.anchors.timing, F.anchors.timingNames; 'drift', F.anchors.drift, F.anchors.driftNames; ...
    'tilt', F.anchors.tilt, F.anchors.tiltNames};
for dz = 1:numel(designs)
    for a = 1:size(anch, 1)
        md = anch{a, 1}; u = F.unit.(md);
        for i = 1:numel(anch{a, 2})
            for cs = {'oneNonRef', 'all'}
                r = evalAt(dz, md, cs{1}, anch{a, 2}(i));
                AN(end + 1) = struct('design', designs(dz).name, 'model', md, 'case', cs{1}, 'anchor', anch{a, 3}{i}, ...
                    'x', anch{a, 2}(i), 'eBeta', r.worstEBeta, 'absBetaPct', r.worstAbsBetaPct, 'dSys', r.worstDSys, ...
                    'thesis', r.worstThesis, 'accuracy', r.worstAccuracy); %#ok<SAGROW>
                fprintf('  %-12s %-6s %-20s %8.4g %-3s %-9s e_beta %8.3f%%  |dbeta| %8.3f%%  d_sys %9.3f  %-16s %s\n', ...
                    designs(dz).name, md, anch{a, 3}{i}, u.scale * anch{a, 2}(i), u.name, cs{1}, 100 * r.worstEBeta, ...
                    r.worstAbsBetaPct, r.worstDSys, r.worstThesis, r.worstAccuracy);
            end
        end
    end
end

%% ---- 5  tables, figure, summary ------------------------------------------------------------------------------------------
rowsG = arrayfun(@(g) {g.design, g.model, g.case, g.x, F.unit.(g.model).scale * g.x, F.unit.(g.model).name, ...
    g.rec.worstEBeta, g.rec.worstAbsBetaPct, g.rec.worstDSys, g.rec.worstDTot, g.rec.worstThesis, g.rec.worstAccuracy}, ...
    GR, 'UniformOutput', false);
writeStudyCsv(run, 'grid', {'design', 'model', 'case', 'x_SI', 'x', 'unit', 'eBeta_worst', 'absBetaPct_worst', ...
    'dSys_worst', 'dTot_worst', 'thesis_worst', 'accuracy_worst'}, vertcat(rowsG{:}));
rowsT = arrayfun(@(t) {t.design, t.model, t.case, t.criterion, t.threshold, t.status, t.x, ...
    F.unit.(t.model).scale * t.x, F.unit.(t.model).name, t.nEval, t.note}, TOL, 'UniformOutput', false);
writeStudyCsv(run, 'tolerances', {'design', 'model', 'case', 'criterion', 'threshold', 'status', 'x_SI', 'x', 'unit', ...
    'nEval', 'note'}, vertcat(rowsT{:}));
rowsA = arrayfun(@(a) {a.design, a.model, a.case, a.anchor, a.x, a.eBeta, a.absBetaPct, a.dSys, a.thesis, a.accuracy}, ...
    AN, 'UniformOutput', false);
writeStudyCsv(run, 'anchors', {'design', 'model', 'case', 'anchor', 'x_SI', 'eBeta_worst', 'absBetaPct_worst', ...
    'dSys_worst', 'thesis_worst', 'accuracy_worst'}, vertcat(rowsA{:}));
plotF4(GR, F, designs(1).name, run);

Ls = {sprintf('Designs: %s; LSM6DSV16X, setting F, truncation %s.', strjoin(arrayfun(@(d) sprintf('%s (%s)', d.name, ...
    d.label), designs, 'UniformOutput', false), '; '), mat2str(studyTruncation())), ...
    'Tolerances (worst pattern; e_beta = total error in ln beta incl. sigma and the Welch bias):'};
for t = TOL
    Ls{end + 1} = sprintf('  %-11s %-6s %-9s %-13s %s', t.design, t.model, t.case, critLabel(struct('name', t.criterion, ...
        'threshold', t.threshold)), t.note); %#ok<SAGROW>
end
Ls{end + 1} = 'Tilt omits horizontal floe acceleration (not in the thin-plate EMM): its tolerances are upper bounds on the allowed tilt.';
% every evaluated point (grid and bisection), all patterns, for any later class rule
keysAll = {}; recsAll = {};
for dz = 1:numel(designs)
    k = keys(caches{dz}); v = values(caches{dz});
    keysAll = [keysAll, strcat(designs(dz).name, '|', k)]; recsAll = [recsAll, v]; %#ok<AGROW>
end
results = struct('designs', {arrayfun(@(d) struct('name', d.name, 'label', d.label, 'raw', rawOf(d.out), ...
    'layout', d.out.scn.layout, 'ref', d.out.scn.ref), designs, 'UniformOutput', false)}, 'grid', GR, ...
    'tolerances', TOL, 'anchors', AN, 'evaluated', struct('keys', {keysAll}, 'records', {recsAll}), ...
    'tools', T.version);
finishStudy(run, results, cfg, Ls);
catch err
    diary('off');
    rethrow(err);
end

%% ================================================================================================
function r = cachedCase(cache, T, ctx, out, model, cs, x, cfg)
key = sprintf('%s_%s_%.12e', model, cs, x);
if isKey(cache, key), r = cache(key); return; end
r = T.evaluateCase(ctx, out, model, cs, x, cfg);
cache(key) = r; %#ok<NASGU>   containers.Map is a handle
end

function v = worstOf(r, field)
switch field
    case 'eBeta', v = r.worstEBeta;
    case 'dSys', v = r.worstDSys;
    otherwise, error('F4:criterion', 'Unknown criterion field %s.', field);
end
end

function s = critLabel(c)
if strcmp(c.name, 'e_beta'), s = sprintf('e_beta<=%g%%', 100 * c.threshold); else, s = sprintf('d_sys<=%g', c.threshold); end
end

function plotF4(GR, F, design, run)
% e_beta (worst pattern) against error size, one panel per error, one line per case; 1/5/20% and anchors marked
[fig, ax] = sharcFigure('full', [2 2]);
cols = lines(numel(F.cases));
for m = 1:numel(F.models)
    md = F.models{m}; u = F.unit.(md); a = ax(m);
    for c = 1:numel(F.cases)
        g = GR(strcmp({GR.design}, design) & strcmp({GR.model}, md) & strcmp({GR.case}, F.cases{c}));
        loglog(a, u.scale * [g.x], 100 * arrayfun(@(q) q.rec.worstEBeta, g), '-o', 'Color', cols(c, :), ...
            'MarkerSize', 3, 'DisplayName', F.cases{c});
    end
    set(a, 'XScale', 'log', 'YScale', 'log');
    for t = 100 * [0.01 0.05 0.20], yline(a, t, ':', sprintf('%g%%', t), 'HandleVisibility', 'off'); end
    if isfield(F.anchors, md)
        for i = 1:numel(F.anchors.(md))
            xline(a, u.scale * F.anchors.(md)(i), '--', F.anchors.([md 'Names']){i}, 'HandleVisibility', 'off');
        end
    end
    xlabel(a, sprintf('%s error (%s)', md, u.name)); ylabel(a, 'e_\beta (%)');
    sharcPanel(a, char('a' + m - 1));
end
legend(ax(1), 'Location', 'northwest');
saveSharcFigure(fig, run, 1, 'metrology');
close(fig);
end
