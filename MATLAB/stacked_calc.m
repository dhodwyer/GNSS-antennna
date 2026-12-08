
%% STACKED PATCH ANTENNA DESIGN
% Two- or three-resonator electromagnetic coupling model
%
% Calculates:
% 1. Uncoupled resonant frequencies
% 2. Coupled resonant frequencies
% 3. Required patch dimensions
% 4. Effective dielectric constants
% 5. Modal participation of each patch
%
% Uses a simplified coupled-oscillator model.
% Coupling coefficients must be supplied or extracted from HFSS.

clear; clc; close all;

%% CONSTANTS
c = 299792458;               % Speed of light (m/s)

%% USER INPUTS

N = input('Number of resonators (2 or 3): ');

if ~ismember(N,[2 3])
    error('Select either 2 or 3 resonators.');
end

geometry = input('Geometry ("square" or "rectangular"): ','s');

if ~ismember(geometry,{'square','rectangular'})
    error('Invalid geometry.');
end

fprintf('\nEnter desired COUPLED resonant frequencies:\n');

f_target = zeros(N,1);

for i = 1:N
    f_target(i) = input(sprintf('Resonator %d frequency (MHz): ',i))*1e6;
end

fprintf('\nEnter dielectric properties for each patch:\n');

er = zeros(N,1);
h = zeros(N,1);

for i = 1:N
    er(i) = input(sprintf('Patch %d relative permittivity: ',i));
    h(i) = input(sprintf('Patch %d substrate thickness (mm): ',i))*1e-3;
end

%% COUPLING MATRIX

% Kappa is dimensionless.
% Enter pairwise coupling coefficients.
% Use zero for negligible coupling.

Kappa = zeros(N,N);

fprintf('\nEnter electromagnetic coupling coefficients:\n');

for i = 1:N
    for j = i+1:N

        k = input(sprintf('kappa(%d,%d): ',i,j));

        Kappa(i,j) = k;
        Kappa(j,i) = k;

    end
end

%% INVERSE DESIGN
% Find uncoupled frequencies that produce the desired
% coupled eigenfrequencies.

% Optimization variables are logarithms of frequencies.
x0 = log(f_target);

options = optimset('Display','iter', ...
                   'TolX',1e-10, ...
                   'TolFun',1e-12, ...
                   'MaxIter',5000);

objective = @(x) frequencyError(x,Kappa,f_target);

x_opt = fminsearch(objective,x0,options);

f_uncoupled = exp(x_opt);

%% CALCULATE COUPLED MODES

omega = 2*pi*f_uncoupled;

M = zeros(N,N);

for i = 1:N
    M(i,i) = omega(i)^2;

    for j = 1:N
        if i ~= j
            M(i,j) = Kappa(i,j)*omega(i)*omega(j);
        end
    end
end

% Eigenvalue solution
[V,D] = eig(M);

lambda = diag(D);

if any(lambda <= 0)
    error('Nonphysical coupled model: matrix has nonpositive eigenvalues.');
end

[f_coupled,idx] = sort(sqrt(lambda)/(2*pi));

V = V(:,idx);

%% CALCULATE PATCH DIMENSIONS

L = zeros(N,1);
W = zeros(N,1);
eeff = zeros(N,1);
deltaL = zeros(N,1);

for i = 1:N

    f = f_uncoupled(i);

    if strcmp(geometry,'square')

        % Solve for square patch: W = L
        freqError = @(length) ...
            squarePatchFrequency(length,er(i),h(i),c)-f;

        L(i) = fzero(freqError,[1e-5 0.5]);
        W(i) = L(i);

        [eeff(i),deltaL(i)] = ...
            patchDielectric(L(i),W(i),er(i),h(i));

    else

        % Conventional rectangular patch width
        W(i) = c/(2*f)*sqrt(2/(er(i)+1));

        [eeff(i),deltaL(i)] = ...
            patchDielectric( ...
            NaN,W(i),er(i),h(i));

        Leff = c/(2*f*sqrt(eeff(i)));

        L(i) = Leff-2*deltaL(i);

    end

end

%% DISPLAY RESULTS

fprintf('\n========================================\n');
fprintf('         DESIGN RESULTS\n');
fprintf('========================================\n');

fprintf('\nPATCH DIMENSIONS\n');

for i = 1:N

    fprintf('\nPatch %d:\n',i);
    fprintf('Target coupled mode: %.4f MHz\n',f_target(i)/1e6);
    fprintf('Uncoupled frequency: %.4f MHz\n',f_uncoupled(i)/1e6);
    fprintf('Length: %.4f mm\n',L(i)*1e3);
    fprintf('Width:  %.4f mm\n',W(i)*1e3);
    fprintf('Effective epsilon: %.4f\n',eeff(i));
    fprintf('Length extension: %.4f mm\n',deltaL(i)*1e3);

end

fprintf('\nCOUPLED RESONANT MODES\n');

for i = 1:N
    fprintf('Mode %d: %.4f MHz\n',i,f_coupled(i)/1e6);
end

fprintf('\nCOUPLING MATRIX\n');
disp(Kappa);

fprintf('MODAL PARTICIPATION (squared eigenvector components)\n');

participation = abs(V).^2;

disp(participation);

%% PLOTS

figure;

subplot(2,1,1);

stem(1:N,f_uncoupled/1e6,'filled','LineWidth',1.5);
hold on;

stem(1:N,f_coupled/1e6,'filled','LineWidth',1.5);

xlabel('Resonator / Mode Index');
ylabel('Frequency (MHz)');
title('Uncoupled and Coupled Resonances');
legend('Uncoupled','Coupled');
grid on;

subplot(2,1,2);

bar(participation','stacked');

xlabel('Coupled Mode');
ylabel('Modal Participation');
title('Contribution of Each Physical Patch');
legend(arrayfun(@(i) sprintf('Patch %d',i), ...
    1:N,'UniformOutput',false));
grid on;


%% LOCAL FUNCTIONS

function errorValue = frequencyError(x,Kappa,f_target)

    N = length(x);

    f = exp(x);
    omega = 2*pi*f;

    M = diag(omega.^2);

    for i = 1:N
        for j = i+1:N

            M(i,j) = Kappa(i,j)*omega(i)*omega(j);
            M(j,i) = M(i,j);

        end
    end

    lambda = eig(M);

    if any(lambda <= 0)
        errorValue = 1e10;
        return;
    end

    f_modes = sort(sqrt(lambda)/(2*pi));

    f_desired = sort(f_target);

    % Relative frequency error
    errorValue = sum(((f_modes-f_desired)./f_desired).^2);

end


function f = squarePatchFrequency(L,er,h,c)

    W = L;

    [eeff,deltaL] = patchDielectric(L,W,er,h);

    Leff = L+2*deltaL;

    f = c/(2*Leff*sqrt(eeff));

end


function [eeff,deltaL] = patchDielectric(L,W,er,h)

    % Effective dielectric constant

    eeff = (er+1)/2 + ...
        (er-1)/2/sqrt(1+12*h/W);

    % Fringing-field extension

    deltaL = 0.412*h* ...
        ((eeff+0.3)*(W/h+0.264))/ ...
        ((eeff-0.258)*(W/h+0.8));

end
