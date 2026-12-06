
%% Square Microstrip Patch Antenna Design
% Calculates square patch dimensions for a desired resonant frequency.
% Uses the fundamental TM10/TM01 mode approximation.

clear;
clc;

%% Design Specifications
f0 = 1575.42e6;       % Desired resonant frequency (Hz)
er = 20;              % Substrate relative permittivity
h = 1.6e-3;           % Substrate thickness (m)
c = 299792458;        % Speed of light (m/s)

%% Resonance Calculation
% For a square patch: W = L
%
% f0 = c / (2*Leff*sqrt(e_eff))
%
% Leff = L + 2*dL
%
% e_eff and dL are functions of L.

% Define resonance equation as a function of L
resonance = @(L) calculate_frequency(L, er, h, c) - f0;

% Initial guess (m)
L_guess = c/(2*f0*sqrt(er));

% Numerically solve for L
L = fzero(resonance, [0.5*L_guess, 2*L_guess]);

% Square geometry
W = L;

%% Calculate Final Parameters
e_eff = (er+1)/2 + ...
    ((er-1)/2)*(1 + 12*h/W)^(-0.5);

dL = 0.412*h * ...
    ((e_eff+0.3)*(W/h+0.264)) / ...
    ((e_eff-0.258)*(W/h+0.8));

Leff = L + 2*dL;

f_calculated = c/(2*Leff*sqrt(e_eff));

%% Display Results
fprintf('\n===== Square Patch Antenna =====\n');
fprintf('Target frequency:       %.3f MHz\n', f0/1e6);
fprintf('Calculated frequency:   %.3f MHz\n', f_calculated/1e6);
fprintf('Patch length (L):       %.3f mm\n', L*1e3);
fprintf('Patch width (W):        %.3f mm\n', W*1e3);
fprintf('Effective length:       %.3f mm\n', Leff*1e3);
fprintf('Effective permittivity: %.4f\n', e_eff);
fprintf('Length extension:       %.3f mm\n', dL*1e3);

fprintf('================================\n');

%% Local Function
function f = calculate_frequency(L, er, h, c)

    W = L;

    e_eff = (er+1)/2 + ...
        ((er-1)/2)*(1 + 12*h/W)^(-0.5);

    dL = 0.412*h * ...
        ((e_eff+0.3)*(W/h+0.264)) / ...
        ((e_eff-0.258)*(W/h+0.8));

    Leff = L + 2*dL;

    f = c/(2*Leff*sqrt(e_eff));

end
