function A = D3RP_lockin(t, signal, frequency_Hz, periods)
% Complex amplitude A of signal ~ offset + drift*t + real(A*exp(i*2*pi*f*t))
% over the last periods (default 2) of the time series (least squares).
if nargin < 4
    periods = 2;
end
t = t(:);
signal = signal(:);
window = t >= t(end) - periods/frequency_Hz;
tw = t(window);
omega = 2*pi*frequency_Hz;
basis = [ones(numel(tw), 1), tw - tw(1), cos(omega*tw), sin(omega*tw)];
coefficients = basis\signal(window);
A = coefficients(3) - 1i*coefficients(4);
end
