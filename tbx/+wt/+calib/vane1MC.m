function [peak, fitAmp, r2, inDomain] = vane1MC(f, A, V, opts)
% VANE1MC Smoothed surface: flow-angle response of the lateral gust vanes to a one-minus-cosine gust.
%
%   peak = wt.calib.vane1MC(f, A, V)
%   [peak, fitAmp, r2, inDomain] = wt.calib.vane1MC(f, A, V)
%
%   f   gust frequency [Hz]                                   (0.5 - 15)
%   A   vane amplitude [deg], the peak of the 1MC command
%       theta = A/2 (1 - cos(2 pi f t))                       (5 - Amax(f))
%   V   tunnel speed [m/s]                                    (15 - 40)
%   Arguments may be scalars or arrays (implicit expansion).
%
%   peak     peak flow angle of the gust seen by a probe 1.3 m downstream of the vane axes, in the gust's own
%            direction, low-passed at max(3 f, 5 Hz) [deg]. Positive = same sense as a positive vane angle (the
%            Cobra probe yaw reading has the opposite sign).
%   fitAmp   amplitude of the best-fit ideal 1MC [deg] (lower than peak where the vanes stall)
%   r2       how 1MC the response is: fraction of variance explained by the ideal 1MC shape (0 - 1)
%   inDomain true where the inputs lie inside the tested range
%
%   Outside the tested range the outputs are NaN unless 'Extrapolate',true. The surface is a degree-3 polynomial
%   in (log10 f, A/30, (V-27.5)/12.5) fitted by wt.calib.fitGustVaneModels to the means of the repeats of 307
%   conditions; its accuracy is ~11 % rms on peak (leave-one-out) and ~0.07 on r2.
%   The rig's amplitude x frequency envelope is Amax = 30 (f <= 5 Hz), 20 (<= 9), 15 (<= 13), 10 (<= 15) deg.
%   Noise floor: the measured peak includes ~0.3 deg rms of tunnel / probe noise, so for A <~ 5 deg the peak
%   over-reads the true gust. Stall: below ~3 Hz and above ~25 deg amplitude the response is no longer a 1MC
%   (r2 < 0.6) and saturates; use r2 to see where.
%
%   Data: Cobra probe at the virtual centre of the 7x5 ft tunnel, September 2026 (see README.md in this folder).
%
%   Example:
%       peak = wt.calib.vane1MC(5, 20, 20);   % 5 Hz, 20 deg vane amplitude, 20 m/s  ->  ~4.4 deg
%
% Author:   Fintan Healy
% Email:    fintan.healy@bristol.ac.uk
% Date:     04/12/2026

arguments
    f double
    A double
    V double
    opts.Extrapolate (1,1) logical = false
end
persistent M
if isempty(M)
    s = load(fullfile(fileparts(mfilename('fullpath')), 'gustVaneModels.mat'));  M = s.M.m1MC;
end
z = f + 0*A + 0*V;  f = f + 0*z;  A = A + 0*z;  V = V + 0*z;
x = {log10(f(:)), A(:)/30, (V(:)-27.5)/12.5};
X = ones(numel(f), size(M.terms,1));
for k = 1:size(M.terms,1)
    for v = 1:3, X(:,k) = X(:,k) .* x{v}.^M.terms(k,v); end
end
peak   = reshape(exp(X*M.coef.logPeak) .* A(:), size(f));
fitAmp = reshape(exp(X*M.coef.logFit)  .* A(:), size(f));
r2     = reshape(min(max(X*M.coef.r2, 0), 1), size(f));

Amax = nan(size(f));
for k = numel(M.domain.AmaxEdges):-1:1, Amax(f <= M.domain.AmaxEdges(k)) = M.domain.AmaxValues(k); end
inDomain = V >= M.domain.V(1) & V <= M.domain.V(2) & f >= M.domain.f(1) & f <= M.domain.f(2) ...
         & A >= M.domain.Amin & A <= Amax;
if ~opts.Extrapolate
    peak(~inDomain) = NaN;  fitAmp(~inDomain) = NaN;  r2(~inDomain) = NaN;
end
end
