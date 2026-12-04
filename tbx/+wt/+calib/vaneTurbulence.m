function [rmsDeg, TI, sigmaV, inDomain] = vaneTurbulence(A, V, opts)
% VANETURBULENCE Smoothed surface: flow-angle intensity produced by the gust vanes playing the von Karman turbulence.
%
%   rmsDeg = wt.calib.vaneTurbulence(A, V)
%   [rmsDeg, TI, sigmaV, inDomain] = wt.calib.vaneTurbulence(A, V)
%   ... = wt.calib.vaneTurbulence(A, V, 'Excess', true)     vane-driven part only (tunnel / probe baseline removed)
%
%   A   amplitude [deg]: the PEAK of the baked, unit-peak-normalised turbulence profile, i.e. command = A * profile (0 - 25)
%   V   tunnel speed [m/s] (15 - 40)
%
%   rmsDeg   rms flow angle seen by a probe 1.3 m downstream of the vane axes in the 0.1 - 30 Hz band over the 50 s
%            playback [deg]; by default this includes the tunnel / probe baseline (0.33 - 0.45 deg, from the
%            A = 0 runs) in quadrature
%   TI       lateral turbulence intensity  sigma_v / V = tan(rmsDeg)  (fraction; x100 for %)
%   sigmaV   rms lateral gust velocity V * TI [m/s]
%   inDomain true where the inputs lie inside the tested range
%
%   The vane-driven part is ~0.058 deg per deg of A, almost independent of tunnel speed, so TI is ~0.1 % per deg of A
%   and sigmaV grows in proportion to V. The response is linear in A up to ~20 deg; stall bursts appear from A = 25
%   (mostly at 15 m/s) and are not in the rms model. Outside the tested range the outputs are NaN.
%   Fitted by wt.calib.fitGustVaneModels (total rms error 0.04 deg, ~4 %).
%
%   Example:
%       [rms, TI, sv] = wt.calib.vaneTurbulence(15, 20);   % 15 deg amplitude at 20 m/s -> 1.0 deg, 1.75 %, 0.35 m/s
%
% Author:   Fintan Healy
% Email:    fintan.healy@bristol.ac.uk
% Date:     04/12/2026

arguments
    A double
    V double
    opts.Excess (1,1) logical = false
end
persistent M
if isempty(M)
    s = load(fullfile(fileparts(mfilename('fullpath')), 'gustVaneModels.mat'));  M = s.M.turb;
end
z = A + 0*V;  A = A + 0*z;  V = V + 0*z;
x = A(:)/25;  v = (V(:)-27.5)/12.5;
X = ones(numel(A), size(M.terms,1));
for k = 1:size(M.terms,1), X(:,k) = x.^M.terms(k,1) .* v.^M.terms(k,2); end
excess = max(X*M.coefExcess, 0);
base = polyval(M.baseCoef, v);
if opts.Excess, rms = excess; else, rms = sqrt(base.^2 + excess.^2); end
rmsDeg = reshape(rms, size(A));
TI = tand(rmsDeg);
sigmaV = V .* TI;
inDomain = A >= M.domain.A(1) & A <= M.domain.A(2) & V >= M.domain.V(1) & V <= M.domain.V(2);
rmsDeg(~inDomain) = NaN;  TI(~inDomain) = NaN;  sigmaV(~inDomain) = NaN;
end
