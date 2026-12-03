%% runMontielValidation.m
% F1 external validation: the EMM forward model reproduces the modal RAOs of Montiel et al. (2013, J. Fluid
% Mech. 723, Part 2, Figs 2-3) for the three PVC discs of the Ecole Centrale de Nantes basin tests.
%
% METHOD (plan docs/montiel_validation_plan.tex; cfg.montiel, logged 2026-12-03 before any run)
%   For each disc (Part 1 Table 1, measured E and rho) and each frequency in cfg.montiel.f (0.5-1.5 Hz, 41
%   points, the 8 experimental frequencies included): one EMM solve at the production truncation (angular
%   orders |n| <= 4), the unit-amplitude deflection alpha * eta, projected onto Montiel's 8 dominant dry modes
%   with his (unnormalised) mode shapes; RAO = |A| / A, pitch |A_10| / (k0 A) (montielTools).
%   This run produces OUR curves only. The comparison with Montiel's digitised curves and measurements is a
%   separate step (plan step 5), so the curves exist before anything is read off his figures.
%
% PRECONDITIONS. testMontielValidation passes; no uncommitted .m files.
% COST. 3 discs x 41 frequencies = 123 EMM solves (9 angular orders each).
% OUTPUT. Results/F1/Montiel/ (log, .mat with complex amplitudes, summary, Montiel_RAO.csv,
%   Montiel_notches.csv, figures/Montiel_fig1_raos).
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/.   (F1, 2026-12-03)

ALLOW_DIRTY = false;    % true: run with uncommitted .m files (provenance is then NOT the logged commit)

P = setupStudyPaths();
cfg = defineStudyScenarios();
T = montielTools(); Tm = m1Tools();
C = cfg.montiel;
run = startStudy('Montiel', 'Validation against Montiel et al. (2013) modal RAOs', fullfile(P.results, 'F1'));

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
            error('Montiel:dirtyTree', '%d uncommitted .m file(s): commit first (or set ALLOW_DIRTY = true).', numel(dirty));
        end
        fprintf('  *** ALLOW_DIRTY: this run is NOT reproducible from commit %s ***\n', run.commit);
    else
        fprintf('  working tree clean (.m files): the code that runs is commit %s\n', run.commit);
    end
end

%% ---- 1  inputs -------------------------------------------------------------------------------------------------------
D = T.discs(cfg); [L, names] = T.modes(cfg);
tr = studyTruncation();
B = T.basis(L, D(1).Rn, C.nu);
nF = numel(C.f); nD = numel(D); nM = size(L, 1);
fprintf('\nStep 1: %d discs, %d frequencies (%.2f-%.2f Hz), %d modes, truncation [M P Mo] = [%d %d %d], |n| <= 4, nq = %d\n', ...
    nD, nF, C.f(1), C.f(end), nM, tr(1), tr(2), tr(4), C.nq);
fprintf('  %-5s %8s %6s %6s %9s %11s %11s %7s\n', 'disc', 'E (MPa)', 'rho', 'D (Nm)', 'rho h', 'beta', 'gamma', 'R/H');
for i = 1:nD
    fprintf('  %-5s %8.0f %6.0f %6.2f %9.3f %11.4e %11.4e %7.4f\n', D(i).name, D(i).E / 1e6, D(i).rho, D(i).D, ...
        D(i).m, D(i).beta, D(i).gamma, D(i).Rn);
end

%% ---- 2  sweep --------------------------------------------------------------------------------------------------------
A = complex(zeros(nD, nF, nM)); RAO = zeros(nD, nF, nM); alpha = zeros(nD, nF); k0 = zeros(nD, nF);
fprintf('\nStep 2: sweep (RAO per unit incident amplitude; pitch / k0 A)\n');
for i = 1:nD
    fprintf('  %s disc\n  %6s %7s', D(i).name, 'f (Hz)', 'alpha'); fprintf(' %9s', names{:}); fprintf('\n');
    tD = tic;
    for q = 1:nF
        alpha(i, q) = T.alphaOf(C.f(q), D(i));
        dat = T.solve(alpha(i, q), D(i), tr);
        k0(i, q) = dat.k0;
        A(i, q, :) = T.amplitudes(@(r) T.radialField(dat, r), B, C.nq);
        RAO(i, q, :) = T.rao(squeeze(A(i, q, :)), L, dat.k0);
        fprintf('  %6.3f %7.3f', C.f(q), alpha(i, q)); fprintf(' %9.4f', RAO(i, q, :)); fprintf('\n');
    end
    fprintf('  (%s: %.0f s)\n', D(i).name, toc(tD));
end

%% ---- 3  notches (phase changes) -------------------------------------------------------------------------------------
% local minima of each RAO inside the band, refined by a parabola in log(RAO) through the three grid points
fprintf('\nStep 3: notches (interior local minima, parabolic refinement)\n');
notch = struct('disc', {}, 'mode', {}, 'fHz', {}, 'rao', {});
for i = 1:nD
    for k = 1:nM
        y = log(squeeze(RAO(i, :, k)));
        for q = 2:nF - 1
            if y(q) < y(q - 1) && y(q) < y(q + 1)
                h = C.f(2) - C.f(1); den = y(q - 1) - 2 * y(q) + y(q + 1);
                dq = 0.5 * (y(q - 1) - y(q + 1)) / den;
                notch(end + 1) = struct('disc', D(i).name, 'mode', names{k}, 'fHz', C.f(q) + dq * h, ...
                    'rao', exp(y(q) - 0.25 * (y(q - 1) - y(q + 1)) * dq)); %#ok<SAGROW>
                fprintf('  %-5s %-10s f = %.3f Hz, RAO = %.4f\n', D(i).name, names{k}, notch(end).fHz, notch(end).rao);
            end
        end
    end
end
if isempty(notch), fprintf('  none in the band\n'); end

%% ---- 4  tables and figure ----------------------------------------------------------------------------------------------
rows = cell(nD * nF, 4 + nM);
for i = 1:nD
    for q = 1:nF
        rows((i - 1) * nF + q, :) = [{D(i).name, C.f(q), alpha(i, q), k0(i, q)}, num2cell(squeeze(RAO(i, q, :)).')];
    end
end
writeStudyCsv(run, 'RAO', [{'disc', 'f_Hz', 'alpha', 'k0H'}, strrep(names, ' ', '_')], rows);
writeStudyCsv(run, 'notches', {'disc', 'mode', 'f_Hz', 'RAO'}, ...
    [{notch.disc}', {notch.mode}', {notch.fHz}', {notch.rao}']);
plotMontiel(C.f, RAO, D, names, run);

%% ---- 5  summary ------------------------------------------------------------------------------------------------------
results = struct('f', C.f, 'discs', D, 'modes', L, 'modeNames', {names}, 'alpha', alpha, 'k0', k0, 'A', A, ...
    'RAO', RAO, 'notches', notch, 'truncation', tr, 'nq', C.nq, 'tools', T.version);
s = {sprintf('Discs: %s (Part 1 Table 1, measured E, rho; nu = %.1f; R = %.2f m; H = %.2f m). Truncation %s, |n| <= 4.', ...
    strjoin({D.name}, ', '), C.nu, C.R, C.H, mat2str(tr)), ...
    'RAO at the experimental frequencies (per unit incident amplitude; pitch / k0 A):'};
iExp = arrayfun(@(fe) find(abs(C.f - fe) < 1e-9, 1), C.fExp);
for i = 1:nD
    for k = 1:nM
        s{end + 1} = sprintf('  %-5s %-10s %s', D(i).name, names{k}, sprintf('%8.4f', RAO(i, iExp, k))); %#ok<SAGROW>
    end
end
s{end + 1} = sprintf('  (frequencies %s Hz)', mat2str(C.fExp));
for z = 1:numel(notch)
    s{end + 1} = sprintf('Notch: %s %s at %.3f Hz (RAO %.4f)', notch(z).disc, notch(z).mode, notch(z).fHz, notch(z).rao); %#ok<SAGROW>
end
s{end + 1} = 'Next: digitise Montiel Part 2 Figs 2-3 (plan step 4), then compare (step 5) against cfg.montiel.accept.';
run = finishStudy(run, results, cfg, s);
catch err
    diary('off');
    rethrow(err);
end

%% ------------------------------------------------------------------------------------------------
function plotMontiel(f, RAO, D, names, run)
% one panel per mode, one line per disc, log RAO axis (as Montiel Part 2 Figs 2-3)
[fig, ax] = sharcFigure('full', [2 4]);
cols = lines(numel(D));
for k = 1:numel(names)
    a = ax(k);
    for i = 1:numel(D)
        semilogy(a, f, squeeze(RAO(i, :, k)), '-', 'Color', cols(i, :), 'DisplayName', D(i).name); hold(a, 'on');
    end
    set(a, 'YScale', 'log'); xlim(a, [f(1) f(end)]);
    xlabel(a, 'f (Hz)'); ylabel(a, names{k});
    sharcPanel(a, char('a' + k - 1));
end
legend(ax(1), 'Location', 'southwest');
saveSharcFigure(fig, run, 1, 'raos');
close(fig);
end
