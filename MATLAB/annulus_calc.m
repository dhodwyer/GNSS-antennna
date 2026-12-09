%% NON-OVERLAPPING CONCENTRIC ANNULAR PATCH DESIGN - GPS L1 / L2 / L5
% Each band gets its own TM11 ring (inner radius a, outer radius b). The rings
% share one centre and one substrate, so they must be nested with a minimum
% radial gap. Ring widths are shrunk automatically until the gaps are met.
%
% IMPORTANT PHYSICS: a ring's resonance is set mainly by its MEAN radius,
% (a+b)/2 ~ 1/k, not by its width. L2 (1227.6 MHz) and L5 (1176.45 MHz) are
% only ~4% apart in frequency, so their mean radii differ by only ~1 mm. Two
% separate rings on one layer therefore cannot both be reasonably wide and
% keep a gap. Set mergeL2L5 = true to use a single ring centred between
% L2 and L5 (the usual solution), or keep false to see the feasibility check.

clear; clc; close all;

%% inputs
mergeL2L5 = true;      % true: L1 ring + one L2/L5 ring; false: three rings

er      = 20;        % substrate permittivity (e.g. RO4350B)
h       = 1.6e-3;    % substrate thickness [m]
fringeK = 0.5;         % fringing extension dl = fringeK*h
wInit   = 4e-3;        % starting ring width [m]
wMin    = 1e-3;        % smallest acceptable ring width [m]
gapMin  = 1e-3;        % minimum radial gap between neighbouring rings [m]

c0 = 299792458;
dl = fringeK * h;

if mergeL2L5
    names = {'L1', 'L2/L5'};
    f     = [1575.42, mean([1227.60, 1176.45])] * 1e6;
else
    names = {'L1', 'L2', 'L5'};
    f     = [1575.42, 1227.60, 1176.45] * 1e6;
end
n = numel(f);                       % ordered smallest ring -> largest ring
w = wInit * ones(1, n);

%% ring nesting
feasible = true;
for it = 1:200
    [a, b] = ringSizes(f, w, er, h, dl, c0);
    gaps = a(2:end) - b(1:end-1);
    bad  = find(gaps < gapMin);
    if isempty(bad), break; end

    progress = false;
    for j = bad
        deficit = gapMin - gaps(j);
        for idx = [j, j+1]          % shrink both neighbours of the bad gap
            newW = max(w(idx) - deficit, wMin);
            if newW < w(idx) - 1e-12
                w(idx) = newW;
                progress = true;
            end
        end
    end
    if ~progress                    % widths hit wMin and gaps still too small
        feasible = false;
        break;
    end
end
[a, b] = ringSizes(f, w, er, h, dl, c0);
gaps = a(2:end) - b(1:end-1);

%% results
fprintf('\nSubstrate: er = %.2f, h = %.3f mm | min gap = %.2f mm, min width = %.2f mm\n\n', ...
        er, h*1e3, gapMin*1e3, wMin*1e3);
fprintf('%-6s %-9s %-12s %-12s %-10s %-10s\n', ...
        'Band', 'f (MHz)', 'a_inner(mm)', 'b_outer(mm)', 'width(mm)', 'mean r(mm)');
fprintf('%s\n', repmat('-', 1, 66));
for i = 1:n
    fprintf('%-6s %-9.2f %-12.3f %-12.3f %-10.3f %-10.3f\n', ...
        names{i}, f(i)/1e6, a(i)*1e3, b(i)*1e3, w(i)*1e3, (a(i)+b(i))/2*1e3);
end
for j = 1:numel(gaps)
    fprintf('Gap %s -> %s : %.3f mm\n', names{j}, names{j+1}, gaps(j)*1e3);
end
gndR = b(end) + max(6*h, 0.25*c0/min(f));
fprintf('Suggested ground plane radius: %.1f mm\n', gndR*1e3);

if ~feasible || any(gaps < gapMin - 1e-9)
    warning(['Rings cannot be separated by the requested gap on one layer. ', ...
             'Use mergeL2L5 = true, stack the rings on separate layers, ', ...
             'or relax gapMin / wMin.']);
end

%% plot
figure('Name', 'Nested annular patches', 'Color', 'w'); hold on; axis equal; grid on;
th   = linspace(0, 2*pi, 500);
cols = lines(n);
for i = 1:n
    X = [b(i)*cos(th), a(i)*cos(fliplr(th))] * 1e3;
    Y = [b(i)*sin(th), a(i)*sin(fliplr(th))] * 1e3;
    patch(X, Y, cols(i,:), 'FaceAlpha', 0.6, 'EdgeColor', 'k');
end
xlabel('x (mm)'); ylabel('y (mm)');
title('Nested annular ring patches (no overlap)');
legend(names, 'Location', 'bestoutside');

%% functions
function [a, b] = ringSizes(f, w, er, h, dl, c0)
% Outer radius b for each ring of given width w that resonates at f (TM11)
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
% J1'(k be) Y1'(k ae) - J1'(k ae) Y1'(k be) = 0, fringing-corrected radii
    a  = b - w;
    k  = 2*pi*f*sqrt(effEps(w, h, er))/c0;
    ae = a - dl;  be = b + dl;
    J1p = @(x) besselj(0, x) - besselj(1, x)./x;
    Y1p = @(x) bessely(0, x) - bessely(1, x)./x;
    val = J1p(k*be)*Y1p(k*ae) - J1p(k*ae)*Y1p(k*be);
end