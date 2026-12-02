% Problem 1d
% Bc matlab is more comfortable than neuron for me to use for graphing
% All variable values were gotten via NEURON results

clear; close all; clc;

%% Parameters
I0 = -6e-3; % A
h = 0.25; % cm
sigma = 0.3e-2; % S/cm
L = 10; % cm
N = 1001; % # compartments
Ri = 200; % ohm*cm
Cm = 1e-6; % F/cm^2
Vrest = -70; % mV
PW = 0.1; % ms
d1 = 1.2; % um
d2 = 12; % um

%% Load NEURON output
Vm1 = readmatrix('vm_partc_d1.2_h0.25.txt')'; % d = 1.2 um
Vm2 = readmatrix('vm_partd_d12_h0.25.txt')'; % d = 12 um

%% Compartment centers
dx = L/N;
x = -L/2 + dx*((0:N-1) + 0.5); % cm

%% Activating function
Ve = I0 ./ (4*pi*sigma*sqrt(x.^2 + h^2)) * 1e3; % mV
d2Ve = zeros(1,N);
for n = 2:N-1
    d2Ve(n) = (Ve(n-1) - 2*Ve(n) + Ve(n+1)) / dx^2;
end
d2Ve(1) = (Ve(2) - Ve(1)) / dx^2; % sealed end
d2Ve(N) = (Ve(N-1) - Ve(N)) / dx^2; % sealed end
f1 = d1*1e-4/(4*Ri*Cm) * d2Ve * 1e-3; % mV/ms
f2 = d2*1e-4/(4*Ri*Cm) * d2Ve * 1e-3; % mV/ms

%% Results
[Vmax1, imax1] = max(Vm1);
[Vmin1, imin1] = min(Vm1);
[Vmax2, imax2] = max(Vm2);
[Vmin2, imin2] = min(Vm2);
dV1 = Vmax1 - Vrest;
dV2 = Vmax2 - Vrest;

fprintf('d = 1.2 um: max Vm = %.4f mV (dVm = %+.4f) at x = %.3f cm\n', Vmax1, dV1, x(imax1));
fprintf('min Vm = %.4f mV at x = %.3f cm, f(0)*PW = %.4f mV\n', Vmin1, x(imin1), max(f1)*PW);
fprintf('d = 12 um:  max Vm = %.4f mV (dVm = %+.4f) at x = %.3f cm\n', Vmax2, dV2, x(imax2));
fprintf('min Vm = %.4f mV at x = %.3f cm, f(0)*PW = %.4f mV\n', Vmin2, x(imin2), max(f2)*PW);
fprintf('Ratio dVm(12)/dVm(1.2) = %.2f\n', dV2/dV1);

%% Plot
fig = figure('Color','w', 'Position',[100 100 850 850]);
c1 = [0 0.3 0.8];
c2 = [0.85 0.2 0.1];

ax1 = subplot(3,1,1); hold on;
plot(x, Vm1, 'Color',c1, 'LineWidth',2);
plot(x, Vm2, 'Color',c2, 'LineWidth',2);
yline(Vrest, 'k:', 'HandleVisibility','off');
xlim([-5 5]);
xlabel('Position along axon, x (cm)');
ylabel('V_m (mV)');
title('NEURON: V_m(x) at t = 5.1 ms, I_0 = -6 mA, h = 0.25 cm');
legend('d = 1.2 \mum', 'd = 12 \mum', 'Location','northeast');

ax2 = subplot(3,1,2); hold on; % zoom
plot(x, Vm1, 'Color',c1, 'LineWidth',2);
plot(x, Vm2, 'Color',c2, 'LineWidth',2);
yline(Vrest, 'k:', 'HandleVisibility','off');
xline(0, 'k--', 'HandleVisibility','off');
xlim([-1 1]);
xlabel('Position along axon, x (cm)');
ylabel('V_m (mV)');
title('Zoom: |x| \leq 1 cm');
legend('d = 1.2 \mum', 'd = 12 \mum', 'Location','northeast');

ax3 = subplot(3,1,3); hold on; % normalized
plot(x, (Vm1 - Vrest)/dV1, 'Color',c1, 'LineWidth',2);
plot(x, (Vm2 - Vrest)/dV2, '--', 'Color',c2, 'LineWidth',2);
xline(0, 'k--', 'HandleVisibility','off');
xlim([-1 1]);
xlabel('Position along axon, x (cm)');
ylabel('\DeltaV_m / \DeltaV_{m,max}');
title('Normalized response: same shape, same excitation site');
legend('d = 1.2 \mum', 'd = 12 \mum', 'Location','northeast');

for ax = [ax1 ax2 ax3] % black-on-white styling
    set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize',12, ...
        'GridColor',[0.3 0.3 0.3], 'GridAlpha',0.3, 'Box','on');
    grid(ax, 'on');
    ax.Title.Color = 'k';
    set(ax.Legend, 'TextColor','k', 'Color','w', 'EdgeColor','k');
end

exportgraphics(fig, 'p1d.png', 'Resolution', 300);
