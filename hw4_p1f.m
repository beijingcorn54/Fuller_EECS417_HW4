% Problem 1f
% Bc matlab is more comfortable than neuron for me to use for graphing
% All variable values were gotten via NEURON results

clear; close all; clc;

%% Parameters
h = 0.25; % cm
sigma = 0.3e-2; % S/cm
L = 10; % cm
N = 1001; % # compartments
d = 1.2e-4; % cm
Ri = 200; % ohm*cm
Cm = 1e-6; % F/cm^2
Vrest = -70; % mV
Ic = -6e-3; % cathodic (A)
Ia = 6e-3; % anodic (A)

%% Load NEURON output
Vm_c = readmatrix('vm_partc_d1.2_h0.25.txt')'; % cathodic
Vm_a = readmatrix('vm_partf_d1.2_h0.25.txt')'; % anodic

%% Compartment centers
dx = L/N;
x = -L/2 + dx*((0:N-1) + 0.5); % cm

%% Extracellular potential
r = sqrt(x.^2 + h^2);
Ve_c = Ic ./ (4*pi*sigma*r) * 1e3; % mV
Ve_a = Ia ./ (4*pi*sigma*r) * 1e3; % mV

%% Activating function
d2_c = zeros(1,N);
d2_a = zeros(1,N);
for n = 2:N-1
    d2_c(n) = (Ve_c(n-1) - 2*Ve_c(n) + Ve_c(n+1)) / dx^2;
    d2_a(n) = (Ve_a(n-1) - 2*Ve_a(n) + Ve_a(n+1)) / dx^2;
end
d2_c(1) = (Ve_c(2) - Ve_c(1)) / dx^2; % sealed end
d2_c(N) = (Ve_c(N-1) - Ve_c(N)) / dx^2;
d2_a(1) = (Ve_a(2) - Ve_a(1)) / dx^2;
d2_a(N) = (Ve_a(N-1) - Ve_a(N)) / dx^2;
f_c = d/(4*Ri*Cm) * d2_c * 1e-3; % mV/ms
f_a = d/(4*Ri*Cm) * d2_a * 1e-3; % mV/ms

%% Results
[fmax_c, if_c] = max(f_c);
[fmax_a, if_a] = max(f_a);
[Vmax_c, iv_c] = max(Vm_c);
[Vmax_a, iv_a] = max(Vm_a);

% zero crossings of f
xz = [];
for n = 1:N-1
    if f_c(n)*f_c(n+1) < 0
        xz(end+1) = x(n) - f_c(n)*(x(n+1) - x(n))/(f_c(n+1) - f_c(n));
    end
end

disp('Cathodic (-6 mA):\n');
disp('  Ve(0) = %.1f mV\n', Ve_c((N+1)/2));
disp('  max f = %.3f mV/ms at x = %.3f cm\n', fmax_c, x(if_c));
disp('  max Vm = %.4f mV (dVm = %+.4f) at x = %.3f cm\n', Vmax_c, Vmax_c - Vrest, x(iv_c));
disp('  Vm(0) = %.4f mV\n', Vm_c((N+1)/2));
disp('Anodic (+6 mA):\n');
disp('  Ve(0) = %.1f mV\n', Ve_a((N+1)/2));
disp('  max f = %.3f mV/ms at x = +/-%.3f cm\n', fmax_a, abs(x(if_a)));
disp('  max Vm = %.4f mV (dVm = %+.4f) at x = +/-%.3f cm\n', Vmax_a, Vmax_a - Vrest, abs(x(iv_a)));
disp('  Vm(0) = %.4f mV\n', Vm_a((N+1)/2));
disp('f = 0 at x = %.3f, %.3f cm (both cases)\n', xz(1), xz(2));
disp('Ratio max f (cathodic/anodic) = %.2f\n', fmax_c/fmax_a);

%% Plot
fig = figure('Color','w', 'Position',[100 100 850 900]);
c1 = [0 0.3 0.8];
c2 = [0.85 0.2 0.1];

ax1 = subplot(3,1,1); hold on;
plot(x, Ve_c, 'Color',c1, 'LineWidth',2);
plot(x, Ve_a, 'Color',c2, 'LineWidth',2);
yline(0, 'k:', 'HandleVisibility','off');
xlim([-1 1]);
xlabel('Position along axon, x (cm)');
ylabel('V_e (mV)');
title('(a) Extracellular potential, h = 0.25 cm');
legend('Cathodic (-6 mA)', 'Anodic (+6 mA)', 'Location','east');

ax2 = subplot(3,1,2); hold on;
plot(x, f_c, 'Color',c1, 'LineWidth',2);
plot(x, f_a, 'Color',c2, 'LineWidth',2);
yline(0, 'k:', 'HandleVisibility','off');
xlim([-1 1]);
xlabel('Position along axon, x (cm)');
ylabel('f(x) (mV/ms)');
title('(b) Activating function');
legend('Cathodic (-6 mA)', 'Anodic (+6 mA)', 'Location','east');

ax3 = subplot(3,1,3); hold on;
plot(x, Vm_c, 'Color',c1, 'LineWidth',2);
plot(x, Vm_a, 'Color',c2, 'LineWidth',2);
yline(Vrest, 'k:', 'HandleVisibility','off');
xlim([-1 1]);
xlabel('Position along axon, x (cm)');
ylabel('V_m (mV)');
title('(c) NEURON: V_m(x) at t = 5.1 ms, d = 1.2 \mum');
legend('Cathodic (-6 mA)', 'Anodic (+6 mA)', 'Location','east');

for ax = [ax1 ax2 ax3] % black-on-white styling
    set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize',12, ...
        'GridColor',[0.3 0.3 0.3], 'GridAlpha',0.3, 'Box','on');
    grid(ax, 'on');
    ax.Title.Color = 'k';
    set(ax.Legend, 'TextColor','k', 'Color','w', 'EdgeColor','k');
end

exportgraphics(fig, 'p1f.png', 'Resolution', 300);
