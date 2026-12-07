function b = welchRatioBias(cv, SnnRef)
%WELCHRATIOBIAS  O(1/n) finite-sample bias of the corrected Welch transmissibility (paper plan F2).
%   b = welchRatioBias(cv, SnnRef)
%
%   cv      output of analyticTransmissibilityCovariance (fields T, Srr, Den, nDof; m x nF / 1 x nF)
%   SnnRef  noise PSD of the reference sensor (the one subtracted in the denominator)
%   b       m x nF complex: E[T_hat] - T to first order in 1/n, per transmissibility and bin
%
%   WHY. welchExpectedTransmissibility gives E[S_jr] / (E[S_rr] - Snn), the ratio of the expectations:
%   the spectral-window (leakage) bias, which does not shrink with averaging. The estimator is a RATIO
%   of random spectra, T_hat = S_jr_hat / (S_rr_hat - Snn), and E[ratio] ~= ratio of E. Expanding to
%   second order in the fluctuations a = dS_jr, b = dS_rr (real), with Den = S_rr - Snn:
%       T_hat = T + (a - T b) / Den - (a - T b) b / Den^2 + O(d^3)
%   and the complex-Wishart moments already used by analyticTransmissibilityCovariance,
%       E[dS_jr dS_rr] = S_jr S_rr / n,   E[dS_rr^2] = S_rr^2 / n,
%   the first-order term has zero mean and
%       E[T_hat] - T = -(S_jr S_rr - T S_rr^2) / (n Den^2) = T * S_rr * Snn / (n * Den^2).
%   PROPERTIES: zero without reference noise (then T_hat is the regression coefficient, unbiased);
%   real and positive multiple of T (magnitude up, phase unchanged); largest where the reference SNR is
%   low (Den small). S_rr is the TOTAL reference auto-spectrum (signal + noise), as in cv.Srr.
%
%   n = cv.nDof, the same degrees of freedom as the covariance (nEff - 1 with 'FiniteSample'); n and
%   nEff differ only at O(1/n^2). Not modelled: O(1/n^2) terms and the per-record rejection of bins
%   (the estimator's denominator rule), which only matter near the rejection threshold.
%   Validated against direct complex-Gaussian simulation by Unit Tests/testWelchRatioBias.m.
%
% Lives in Inverse Mapping/Parameter Inversion/Design and Robustness/Engine/.
g = cv.Srr .* SnnRef ./ (cv.nDof .* cv.Den.^2);   % 1 x nF, real, >= 0
b = cv.T .* g;                                   % m x nF (implicit expansion over rows)
end
