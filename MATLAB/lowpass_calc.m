%% LC Low-Pass Ladder Filter Designer

clear; clc; close all;

%%  USER INPUTS 
order      = 7;           % filter order (5 or 7 typical; any n >= 1 works)
response   = 'chebyshev'; % 'butterworth' or 'chebyshev'
fc         = 2200e6;        % cutoff frequency in Hz (-3 dB for Butterworth,
                          %   ripple bandwidth edge for Chebyshev)
R0         = 50;          % source impedance in ohms
ripple_dB  = 0.1;         % passband ripple in dB (Chebyshev only)
firstElem  = 'C';         % 'C' = shunt-C first, 'L' = series-L first
useE12     = false;       % true = also show nearest E12 standard values

n  = order;
wc = 2*pi*fc;

%% Step 1: Normalized prototype g-values (g0 = 1, wc = 1 rad/s)
k = (1:n).';
switch lower(response)
    case 'butterworth'
        g = 2*sin((2*k-1)*pi/(2*n));
        gLoad = 1;                      % load = source for all orders

    case 'chebyshev'
        beta  = log(coth(ripple_dB/17.37));
        gamma = sinh(beta/(2*n));
        a = sin((2*k-1)*pi/(2*n));
        b = gamma^2 + sin(k*pi/n).^2;

        g = zeros(n,1);
        g(1) = 2*a(1)/gamma;
        for i = 2:n
            g(i) = 4*a(i-1)*a(i) / (b(i-1)*g(i-1));
        end
        if mod(n,2) == 1
            gLoad = 1;                  % odd order: equal terminations
        else
            gLoad = coth(beta/4)^2;     % even order: unequal load
            warning(['Even-order Chebyshev needs a load of %.3f ohms ' ...
                     '(not equal to R0).'], gLoad*R0);
        end
    otherwise
        error('response must be ''butterworth'' or ''chebyshev''.');
end

%% Step 2: Denormalize (impedance scale R0, frequency scale wc)
isShuntC = false(n,1);
if upper(firstElem) == 'C'
    isShuntC(1:2:end) = true;   % odd positions are shunt capacitors
else
    isShuntC(2:2:end) = true;   % even positions are shunt capacitors
end

val = zeros(n,1);
for i = 1:n
    if isShuntC(i)
        val(i) = g(i) / (R0*wc);     % capacitor (F)
    else
        val(i) = g(i) * R0 / wc;     % inductor (H)
    end
end
RL = gLoad*R0;

%% Step 3: Print results
fprintf('\n=== %d-order %s LC low-pass filter ===\n', n, response);
fprintf('fc = %.4g MHz, R0 = %g ohm, RL = %.4g ohm', fc/1e6, R0, RL);
if strcmpi(response,'chebyshev'), fprintf(', ripple = %.3g dB', ripple_dB); end
fprintf('\n\n%-6s %-10s %-12s %-14s', 'Elem', 'Type', 'g-value', 'Value');
if useE12, fprintf(' %-14s', 'Nearest E12'); end
fprintf('\n');

cnt = struct('L',0,'C',0);
for i = 1:n
    if isShuntC(i)
        cnt.C = cnt.C + 1;  name = sprintf('C%d', cnt.C);
        fprintf('%-6s %-10s %-12.5f %-14s', name, 'shunt C', g(i), eng(val(i),'F'));
        if useE12, fprintf(' %-14s', eng(nearestE12(val(i)),'F')); end
    else
        cnt.L = cnt.L + 1;  name = sprintf('L%d', cnt.L);
        fprintf('%-6s %-10s %-12.5f %-14s', name, 'series L', g(i), eng(val(i),'H'));
        if useE12, fprintf(' %-14s', eng(nearestE12(val(i)),'H')); end
    end
    fprintf('\n');
end
fprintf('\n');

%% Step 4: Frequency response via ABCD (chain) matrices
vals = val;
if useE12
    vals = arrayfun(@nearestE12, val);   % response with standard values
end

f  = logspace(log10(fc/100), log10(fc*10), 2000);
w  = 2*pi*f;
S21 = zeros(size(f));

for m = 1:numel(f)
    T = eye(2);
    for i = 1:n
        if isShuntC(i)
            Y = 1j*w(m)*vals(i);
            T = T * [1 0; Y 1];
        else
            Z = 1j*w(m)*vals(i);
            T = T * [1 Z; 0 1];
        end
    end
    A = T(1,1); B = T(1,2); C = T(2,1); D = T(2,2);
    H = RL / (A*RL + B + R0*C*RL + R0*D);     % Vout/Vsource
    S21(m) = 2*H*sqrt(R0/RL);
end
S21dB = 20*log10(abs(S21));

%% Step 5: Plot
figure('Color','w');
semilogx(f/1e6, S21dB, 'LineWidth', 1.8); grid on; hold on;
xline(fc/1e6, '--r', sprintf('f_c = %.3g MHz', fc/1e6));
yline(-3, ':k');
xlabel('Frequency (MHz)'); ylabel('|S_{21}| (dB)');
title(sprintf('%d-order %s low-pass LC filter', n, response));
ylim([-100 5]);

figure('Color','w');
plot(f/1e6, S21dB, 'LineWidth', 1.8); grid on;
xlim([0 2*fc/1e6]); ylim([-60 2]);
xlabel('Frequency (MHz)'); ylabel('|S_{21}| (dB)');
title('Linear frequency axis (passband detail)');

%%  Helper functions 
function s = eng(x, unit)
% Format a number with an engineering prefix, e.g. 1.59e-7,'H' -> '159.2 nH'
    prefixes = {'f','p','n','u','m','','k','M','G'};
    exp3 = floor(log10(abs(x))/3);
    exp3 = max(min(exp3, 3), -5);
    s = sprintf('%.4g %s%s', x / 10^(3*exp3), prefixes{exp3+6}, unit);
end

function y = nearestE12(x)
% Round to the nearest E12 standard value (log-nearest)
    e12  = [1.0 1.2 1.5 1.8 2.2 2.7 3.3 3.9 4.7 5.6 6.8 8.2 10];
    dec  = floor(log10(x));
    mant = x / 10^dec;
    [~, idx] = min(abs(log(e12) - log(mant)));
    y = e12(idx) * 10^dec;
end