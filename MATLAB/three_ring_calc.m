%% GPS MULTIBAND PATCH: CENTRAL L1 DISK + SURROUNDING ANNULAR RINGS (L2 / L5)

clear; clc; close all;

%%  USER INPUTS 
mergeL2L5 = true;      % true: one ring covering L2+L5; false: separate L2, L5 rings

erRing  = 3.66;        % permittivity under the rings (e.g. RO4350B)
erDisk  = 10.2;        % permittivity under the central L1 disk (e.g. RO3010 / ceramic)
h       = 1.524e-3;    % substrate thickness [m]
fringeK = 0.5;         % ring fringing extension dl = fringeK*h
wInit   = 4e-3;        % starting ring width [m]
wMin    = 1e-3;        % smallest acceptable ring width [m]
gapMin  = 1e-3;        % minimum radial gap (disk-ring and ring-ring) [m]

c0 = 299792458;
dl = fringeK * h;

fL1 = 1575.42e6;  fL2 = 1227.60e6;  fL5 = 1176.45e6;
if mergeL2L5
    ringNames = {'L2/L5'};
    fRing     = mean([fL2, fL5]);
else
    ringNames = {'L2', 'L5'};
    fRing     = [fL2, fL5];
end
nR = numel(fRing);                   % rings ordered inner -> outer

%% cetner disk
rDisk = diskRadius(fL1, erDisk, h, c0);

%% ring nesting (iterative)
w = wInit * ones(1, nR);
feasible = true;
for it = 1:300
    [a, b] = ringSizes(fRing, w, erRing, h, dl, c0);
    gaps = [a(1) - rDisk, a(2:end) - b(1:end-1)];   % disk->ring1, ring->ring...
    bad  = find(gaps < gapMin);
    if isempty(bad), break; end

    progress = false;
    for j = bad
        deficit = gapMin - gaps(j);
        if j == 1
            idxs = 1;  amount = 2*deficit;      % disk is fixed: only ring 1 can shrink
        else
            idxs = [j-1, j];  amount = deficit; % shrink both neighbouring rings
        end
        for idx = idxs
            newW = max(w(idx) - amount, wMin);
            if newW < w(idx) - 1e-12
                w(idx) = newW;  progress = true;
            end
        end
    end
    if ~progress, feasible = false; break; end
end
[a, b] = ringSizes(fRing, w, erRing, h, dl, c0);
gaps = [a(1) - rDisk, a(2:end) - b(1:end-1)];

%% results
fprintf('\nh = %.3f mm | er(ring) = %.2f | er(disk) = %.2f | min gap = %.2f mm\n\n', ...
        h*1e3, erRing, erDisk, gapMin*1e3);
fprintf('%-12s %-9s %-12s %-12s %-10s\n', 'Element', 'f (MHz)', 'r_inner(mm)', 'r_outer(mm)', 'width(mm)');
fprintf('%s\n', repmat('-', 1, 60));
fprintf('%-12s %-9.2f %-12.3f %-12.3f %-10s\n', 'L1 (disk)', fL1/1e6, 0, rDisk*1e3, '-');
for i = 1:nR
    fprintf('%-12s %-9.2f %-12.3f %-12.3f %-10.3f\n', [ringNames{i} ' ring'], ...
            fRing(i)/1e6, a(i)*1e3, b(i)*1e3, w(i)*1e3);
end
fprintf('\nGap disk -> %s ring : %.3f mm\n', ringNames{1}, gaps(1)*1e3);
for j = 2:nR
    fprintf('Gap %s -> %s ring : %.3f mm\n', ringNames{j-1}, ringNames{j}, gaps(j)*1e3);
end
gndR = b(end) + max(6*h, 0.25*c0/min([fL1 fRing]));
fprintf('Suggested ground plane radius: %.1f mm\n', gndR*1e3);

if ~feasible || any(gaps < gapMin - 1e-9)
    warning(['Elements cannot be separated by gapMin on a single layer. ', ...
             'The L1 disk is too large for the rings to surround it. ', ...
             'Increase erDisk (higher-permittivity disk region), stack the ', ...
             'elements on separate layers, or relax gapMin / wMin.']);
end

%% plots
figure('Name', 'Disk + ring GPS patch', 'Color', 'w'); hold on; axis equal; grid on;
th   = linspace(0, 2*pi, 500);
cols = lines(nR + 1);
patch(rDisk*cos(th)*1e3, rDisk*sin(th)*1e3, cols(1,:), 'FaceAlpha', 0.6, 'EdgeColor', 'k');
for i = 1:nR
    X = [b(i)*cos(th), a(i)*cos(fliplr(th))] * 1e3;
    Y = [b(i)*sin(th), a(i)*sin(fliplr(th))] * 1e3;
    patch(X, Y, cols(i+1,:), 'FaceAlpha', 0.6, 'EdgeColor', 'k');
end
xlabel('x (mm)'); ylabel('y (mm)');
title('L1 disk with surrounding annular ring(s)');
legend(['L1 disk', strcat(ringNames, ' ring')], 'Location', 'bestoutside');

%% local functions
function a = diskRadius(f, er, h, c0)
% Physical radius of a TM11 circular patch (Balanis closed form)
    F = 1.8412 * c0 / (2*pi*f*sqrt(er));
    a = F / sqrt(1 + (2*h/(pi*er*F)) * (log(pi*F/(2*h)) + 1.7726));
end

function [a, b] = ringSizes(f, w, er, h, dl, c0)
% Inner/outer radius of each ring of width w resonating at f (TM11)
    n = numel(f); a = zeros(1, n); b = zeros(1, n);
    opts = optimset('TolX', 1e-12, 'Display', 'off');
    for i = 1:n
        k0 = 2*pi*f(i)*sqrt(er)/c0;
        b0 = 1/k0 + w(i)/2;                       % narrow-ring estimate
        g  = @(bb) charEq(bb, w(i), h, er, f(i), dl, c0);
        b(i) = fzero(g, b0, opts);
        a(i) = b(i) - w(i);
    end
end

function e = effEps(w, h, er)
% Hammerstad effective permittivity
    if w/h >= 1
        e = (er+1)/2 + (er-1)/2 * (1 + 12*h/w)^(-0.5);
    else
        e = (er+1)/2 + (er-1)/2 * ((1 + 12*h/w)^(-0.5) + 0.04*(1 - w/h)^2);
    end
end

function val = charEq(b, w, h, er, f, dl, c0)
% Annular ring TM11 characteristic equation with fringing-corrected radii
    a  = b - w;
    k  = 2*pi*f*sqrt(effEps(w, h, er))/c0;
    ae = a - dl;  be = b + dl;
    J1p = @(x) besselj(0, x) - besselj(1, x)./x;
    Y1p = @(x) bessely(0, x) - bessely(1, x)./x;
    val = J1p(k*be)*Y1p(k*ae) - J1p(k*ae)*Y1p(k*be);
end
