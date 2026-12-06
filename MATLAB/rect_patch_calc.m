clear; clc;

% test design parameters
fr    = 1.575e9;       % Resonant frequency 
eps_r = 20;       % Relative permittivity of the substrate
h     = 0.5e-3;    % Substrate thickness in meters (e.g., 1.6 mm = 1.6e-3)

% constants
mu0   = 4 * pi * 1e-7;
eps0  = 8.854187817e-12;
c     = 1 / sqrt(mu0 * eps0); % Speed of light in vacuum (~2.998e8 m/s)

fprintf('--- Antenna Design Parameters ---\n');
fprintf('Frequency: %.2f GHz\n', fr / 1e9);
fprintf('Epsilon_r: %.2f\n', eps_r);
fprintf('Substrate Height (h): %.2f mm\n\n', h * 1000);

% width (W) of the patch
W = (c / (2 * fr)) * sqrt(2 / (eps_r + 1));

% Effective Dielectric Constant (eps_reff)
eps_reff = ((eps_r + 1) / 2) + ((eps_r - 1) / 2) * (1 + 12 * (h / W))^(-0.5);

% Length Extension (Delta L / h) 
delta_L_over_h = 0.412 * ((eps_reff + 0.3) * ((W / h) + 0.264)) / ...
                          ((eps_reff - 0.258) * ((W / h) + 0.8));
delta_L = delta_L_over_h * h;

% actual length (L) of the Patch 
L = (c / (2 * fr * sqrt(eps_reff))) - (2 * delta_L);

% 5. Input Resistance at y = 0 (R_in0)
R_in0 = 90 * (eps_r^2 / (eps_r - 1)) * (L / W);

% 6. Inset Feedline Position (y0) for 50-ohm Matching (Formula 6)
R_target = 50; % Target input resistance in ohms
y0 = (L / pi) * acos(sqrt(R_target / R_in0));

% results
fprintf('--- Calculated Results ---\n');
fprintf('Patch Width (W)              = %.4f mm\n', W * 1000);
fprintf('Effective Permittivity (reff)= %.4f\n', eps_reff);
fprintf('Length Extension (Delta L)   = %.4f mm\n', delta_L * 1000);
fprintf('Patch Length (L)             = %.4f mm\n', L * 1000);
fprintf('Input Resistance at y=0      = %.2f Ohms\n', R_in0);
fprintf('Inset Feed Position (y0)     = %.4f mm from edge\n', y0 * 1000);
