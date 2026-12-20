function [f, P] = spectrum(x, fs)
%SPECTRUM Welch power spectrum of a signal sampled at fs Hz.
%   Windows of 1 s with 50 % overlap, Hann taper (signal processing toolbox).
%   The paper used multitaper (Chronux, 5 tapers, 1 s windows); Welch is our choice.
%   Errors on NaN or Inf.

x = x(:);
if any(~isfinite(x))
    error('net:spectrum', 'Signal contains NaN or Inf; no spectrum computed.');
end
nWin = min(numel(x), round(fs));
[P, f] = pwelch(x, hann(nWin), round(nWin / 2), nWin, fs);
end
