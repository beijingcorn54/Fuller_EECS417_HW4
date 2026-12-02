% Problem 1g
clear; close all; clc;

%% Parameters
h     = 0.25; % cm
sigma = 0.3e-2; % S/cm
L     = 10; % cm
N     = 1001; % # compartments
d     = 1.2e-4; % cm
Ri    = 200; % ohm*cm
Cm    = 1e-6; % F/cm^2
Ic    = -6e-3; % cathode current (A), at x = 0
Ia    = 6e-3; % anode current (A), at x = -0.25 cm
xa    = -0.25; % anode position (cm)

%% Compartment centers
dx = L/N;
x  = -L/2 + dx*((0:N-1) + 0.5); % cm

%% Extracellular potential (superposition)
r_c = sqrt(x.^2 + h^2); % distance to cathode
r_a = sqrt((x - xa).^2 + h^2); % distance to anode
Ve_mono = Ic ./ (4*pi*sigma*r_c) * 1e3; % mV
Ve_bi   = Ve_mono + Ia ./ (4*pi*sigma*r_a) * 1e3; % mV

%% Activating function
d2_mono = zeros(1,N);
d2_bi   = zeros(1,N);
for n = 2:N-1
    d2_mono(n) = (Ve_mono(n-1) - 2*Ve_mono(n) + Ve_mono(n+1)) / dx^2;
    d2_bi(n)   = (Ve_bi(n-1) - 2*Ve_bi(n) + Ve_bi(n+1)) / dx^2;
end
d2_mono(1) = (Ve_mono(2) - Ve_mono(1)) / dx^2; % sealed end
d2_mono(N) = (Ve_mono(N-1) - Ve_mono(N)) / dx^2;
d2_bi(1)   = (Ve_bi(2) - Ve_bi(1)) / dx^2;
d2_bi(N)   = (Ve_bi(N-1) - Ve_bi(N)) / dx^2;
f_mono = d/(4*Ri*Cm) * d2_mono * 1e-3; % mV/ms
f_bi   = d/(4*Ri*Cm) * d2_bi * 1e-3; % mV/ms

%% Results
[fmax_m, i1m] = max(f_mono);
[fmin_m, i2m] = min(f_mono);
[fmax_b, i1b] = max(f_bi);
[fmin_b, i2b] = min(f_bi);

% zero crossings of f
xz_m = [];
xz_b = [];
for n = 1:N-1
    if f_mono(n)*f_mono(n+1) < 0
        xz_m(end+1) = x(n) - f_mono(n)*(x(n+1) - x(n))/(f_mono(n+1) - f_mono(n));
    end
    if f_bi(n)*f_bi(n+1) < 0
        xz_b(end+1) = x(n) - f_bi(n)*(x(n+1) - x(n))/(f_bi(n+1) - f_bi(n));
    end
end

fprintf('Monopolar: Ve(0) = %.1f mV\n', Ve_mono((N+1)/2));
fprintf('  max f = %.3f mV/ms at x = %.3f cm\n', fmax_m, x(i1m));
fprintf('  min f = %.3f mV/ms at x = %.3f cm\n', fmin_m, x(i2m));
fprintf('  f = 0 at x = %s cm\n', mat2str(xz_m, 3));
fprintf('Bipolar: Ve(0) = %.1f mV\n', Ve_bi((N+1)/2));
fprintf('  max f = %.3f mV/ms at x = %.3f cm\n', fmax_b, x(i1b));
fprintf('  min f = %.3f mV/ms at x = %.3f cm\n', fmin_b, x(i2b));
fprintf('  f = 0 at x = %s cm\n', mat2str(xz_b, 3));
fprintf('Ratio max f (bipolar/monopolar) = %.2f\n', fmax_b/fmax_m);

%% Plot
fig = figure('Color','w', 'Position',[100 100 850 700]);
c1 = [0 0.3 0.8];
c2 = [0.85 0.2 0.1];

ax1 = subplot(2,1,1); hold on;
plot(x, Ve_mono, 'Color',c1, 'LineWidth',2);
plot(x, Ve_bi, 'Color',c2, 'LineWidth',2);
xline(0, 'k--', 'HandleVisibility','off'); % cathode
xline(xa, 'k:', 'HandleVisibility','off'); % anode
yline(0, 'k-', 'HandleVisibility','off');
xlim([-1.5 1.5]);
xlabel('Position along axon, x (cm)');
ylabel('V_e (mV)');
title('(a) Extracellular potential (cathode at x = 0, anode at x = -0.25 cm)');
legend('Monopolar cathodic', 'Bipolar', 'Location','southeast');

ax2 = subplot(2,1,2); hold on;
plot(x, f_mono, 'Color',c1, 'LineWidth',2);
plot(x, f_bi, 'Color',c2, 'LineWidth',2);
xline(0, 'k--', 'HandleVisibility','off');
xline(xa, 'k:', 'HandleVisibility','off');
yline(0, 'k-', 'HandleVisibility','off');
xlim([-1.5 1.5]);
xlabel('Position along axon, x (cm)');
ylabel('f(x) (mV/ms)');
title('(b) Activating function');
legend('Monopolar cathodic', 'Bipolar', 'Location','southeast');

for ax = [ax1 ax2] % black-on-white styling
    set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize',12, ...
        'GridColor',[0.3 0.3 0.3], 'GridAlpha',0.3, 'Box','on');
    grid(ax, 'on');
    ax.Title.Color = 'k';
    set(ax.Legend, 'TextColor','k', 'Color','w', 'EdgeColor','k');
end

exportgraphics(fig, 'p1g.png', 'Resolution', 300);
