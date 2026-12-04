function M = fitGustVaneModels()
% FITGUSTVANEMODELS Refit the smoothed gust-vane surfaces from the measurement data and save gustVaneModels.mat.
%
%   M = wt.calib.fitGustVaneModels()
%
% Reads data/gustvane_1mc_conditions.csv and data/gustvane_turbulence_runs.csv (in this folder) and writes
% gustVaneModels.mat (in this folder), which wt.calib.vane1MC and wt.calib.vaneTurbulence load.
%
% 1MC (per condition: mean of the repeats; 307 conditions, 15-40 m/s)
%   degree-3 polynomial in x1 = log10(f), x2 = A/30, x3 = (V-27.5)/12.5 (20 terms) fitted by least squares to
%     log(peak/A)    peak = largest excursion of the low-passed flow angle in the gust's own direction  [deg]
%     log(|fit|/A)   amplitude of the best-fit ideal 1MC                                                [deg]
%     R2             fraction of variance the ideal 1MC shape explains (1 = perfect)
%   Degree 3 because leave-one-out error is ~11 % in the peak, the same as the repeat-to-repeat scatter of single
%   runs; degrees 4-5 do no better and extrapolate badly between speeds.
%   Domain: V 15-40 m/s, f 0.5-15 Hz, A 5-Amax(f) with Amax = 30 (f<=5 Hz), 20 (<=9), 15 (<=13), 10 (<=15) deg.
%
% Turbulence (per run, A = 5-25 deg; A = 30 exists only at 15 m/s and is outside the domain)
%   vane-driven rms flow angle = sum c_ij A^i V^j, i >= 1, i+j <= 3 (zero at A = 0), where for each run
%   excess = sqrt(rms^2 - baseline(V)^2) and the baseline is the mean square of the A = 0 runs at that speed;
%   the tunnel / probe baseline s0(V) (quadratic in V, from the A = 0 runs) is added back in quadrature:
%   rms = sqrt(s0^2 + excess^2).
%
% Author:   Fintan Healy
% Email:    fintan.healy@bristol.ac.uk
% Date:     04/12/2026

here = fileparts(mfilename('fullpath'));
deg = 3;

% ------------------------------------------------------------------ 1MC
C = readtable(fullfile(here,'data','gustvane_1mc_conditions.csv'));
terms = polyTerms(deg, 3);
X = polyDesign(terms, log10(C.Freq_Hz), C.Amplitude_deg/30, (C.Speed_ms-27.5)/12.5);
targets = struct('logPeak', log(C.Peak_deg ./ C.Amplitude_deg), 'logFit', log(C.FitAmp_deg ./ C.Amplitude_deg), 'r2', C.R2);
m1 = struct('degree',deg, 'terms',terms, 'nCond',height(C));
H = X/(X'*X)*X';
for nm = string(fieldnames(targets))'
    y = targets.(nm);  b = X\y;  res = y - X*b;  loo = res./(1-diag(H));
    m1.coef.(nm) = b;  m1.rms.(nm) = sqrt(mean(res.^2));  m1.rmsLOO.(nm) = sqrt(mean(loo.^2));
end
m1.domain = struct('V',[15 40], 'f',[0.5 15], 'Amin',5, 'AmaxEdges',[5 9 13 15], 'AmaxValues',[30 20 15 10]);
m1.description = "degree-3 polynomial in (log10 f, A/30, (V-27.5)/12.5); outputs log(peak/A), log(|fit|/A), R2";
fprintf('1MC peak: %d conditions, rms error %.1f %% (LOO %.1f %%)\n', height(C), 100*m1.rms.logPeak, 100*m1.rmsLOO.logPeak);
fprintf('1MC fit amplitude: rms %.1f %% (LOO %.1f %%);  fidelity R2: rms %.3f (LOO %.3f)\n', 100*m1.rms.logFit, 100*m1.rmsLOO.logFit, m1.rms.r2, m1.rmsLOO.r2);

% ------------------------------------------------------------------ turbulence
T = readtable(fullfile(here,'data','gustvane_turbulence_runs.csv'));
excess = nan(height(T),1);
for s = unique(T.Speed_ms)'
    k = T.Speed_ms == s;
    base2 = mean(T.RMSband_deg(k & T.Amplitude_deg == 0).^2);
    excess(k) = sqrt(max(T.RMSband_deg(k).^2 - base2, 0));
end
use = T.Amplitude_deg >= 5 & T.Amplitude_deg <= 25;
tt = polyTerms(3, 2);  tt = tt(tt(:,1) >= 1, :);                  % A^i V^j with i >= 1
Xt = polyDesign(tt, T.Amplitude_deg(use)/25, (T.Speed_ms(use)-27.5)/12.5);
y = excess(use);  c = Xt\y;  resT = y - Xt*c;
Ht = Xt/(Xt'*Xt)*Xt';  looT = resT./(1-diag(Ht));
base = T.Amplitude_deg == 0;
pb = polyfit((T.Speed_ms(base)-27.5)/12.5, T.RMSband_deg(base), 2);
mt = struct('terms',tt, 'coefExcess',c, 'baseCoef',pb, 'domain',struct('V',[15 40],'A',[0 25]));
mt.rmsExcess = sqrt(mean(resT.^2));  mt.rmsLOO = sqrt(mean(looT.^2));
mt.description = "excess rms = sum c_ij (A/25)^i ((V-27.5)/12.5)^j; baseline quadratic in (V-27.5)/12.5; total = sqrt(base^2 + excess^2)";
tot = sqrt(polyval(pb,(T.Speed_ms(use)-27.5)/12.5).^2 + (Xt*c).^2);
mt.rmsTotal = sqrt(mean((tot - T.RMSband_deg(use)).^2));
fprintf('Turbulence: excess rms error %.3f deg (LOO %.3f), total rms error %.3f deg (mean total %.2f deg, so %.1f %%)\n', ...
    mt.rmsExcess, mt.rmsLOO, mt.rmsTotal, mean(T.RMSband_deg(use)), 100*mt.rmsTotal/mean(T.RMSband_deg(use)));

M = struct('m1MC', m1, 'turb', mt, 'created', datetime('now'));
save(fullfile(here,'gustVaneModels.mat'), 'M');
fprintf('Saved %s\n', fullfile(here,'gustVaneModels.mat'));
end

function terms = polyTerms(deg, nvar)
% all exponent vectors with total degree <= deg
terms = [];
if nvar == 3
    for i = 0:deg, for j = 0:deg-i, for k = 0:deg-i-j, terms(end+1,:) = [i j k]; end, end, end %#ok<AGROW>
else
    for i = 0:deg, for j = 0:deg-i, terms(end+1,:) = [i j]; end, end %#ok<AGROW>
end
end

function X = polyDesign(terms, varargin)
X = ones(numel(varargin{1}), size(terms,1));
for k = 1:size(terms,1)
    for v = 1:numel(varargin), X(:,k) = X(:,k) .* varargin{v}(:).^terms(k,v); end
end
end
