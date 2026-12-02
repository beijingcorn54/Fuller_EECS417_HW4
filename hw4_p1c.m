% Problem 1c
% Bc matlab is more comfortable than neuron for me to use for graphing
% All variable values were gotten via NEURON results

clear; close all; clc;

%% Parameters
I0 = -6e-3; % stim current (A)
h = 0.25; % electrode-axon distance (cm)
sigma = 0.3e-2; % extracellular conductivity (S/cm)
L = 10; % axon length (cm)
N = 1001; % # compartments
d = 1.2e-4; % diameter (cm)
Ri = 200; % axial resistivity (ohm*cm)
Cm = 1e-6; % membrane capacitance (F/cm^2)
Vrest = -70; % mV
PW = 0.1; % pulse width (ms)

%% Load NEURON output
Vm = readmatrix('vm_partc_d1.2_h0.25.txt'); % mV at t = 5.1 ms
VmT = readmatrix('vmt_partc_d1.2_h0.25.txt'); % [t, Vm] at x = 0
Vm = Vm';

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
f = d/(4*Ri*Cm) * d2Ve * 1e-3; % mV/ms
Vm_pred = Vrest + f*PW; % dVm ~ f*PW

%% Excitation site
dVm = Vm - Vrest;
[Vmax, imax] = max(Vm);
[Vmin, imin] = min(Vm);
[fmax, ifmax] = max(f);

% zero crossings of dVm
xz = [];
for n = 1:N-1
    if dVm(n)*dVm(n+1) < 0
        xz(end+1) = x(n) - dVm(n)*(x(n+1) - x(n))/(dVm(n+1) - dVm(n));
    end
end

fprintf('Max Vm: %.4f mV (dVm = %+.4f mV) at x = %.3f cm\n', Vmax, Vmax-Vrest, x(imax));
fprintf('Min Vm: %.4f mV (dVm = %+.4f mV) at x = %.3f cm\n', Vmin, Vmin-Vrest, x(imin));
fprintf('Depolarized region: %.3f to %.3f cm\n', xz(1), xz(2));
fprintf('AF max at x = %.3f cm; predicted dVm = f*PW = %.4f mV\n', x(ifmax), fmax*PW);

%% Plot
fig = figure('Color','w', 'Position',[100 100 850 850]);

ax1 = subplot(3,1,1); hold on;
plot(x, Vm, 'Color',[0 0.3 0.8], 'LineWidth',2);
yline(Vrest, 'k:', 'HandleVisibility','off');
plot(x(imax), Vmax, 'ro', 'MarkerFaceColor','r');
xlim([-5 5]);
xlabel('Position along axon, x (cm)');
ylabel('V_m (mV)');
title('NEURON: V_m(x) at t = 5.1 ms, I_0 = -6 mA, h = 0.25 cm, d = 1.2 \mum');
legend('V_m (NEURON)', sprintf('Excitation site: x = %.2f cm', x(imax)), 'Location','southeast');

ax2 = subplot(3,1,2); hold on; % zoom vs AF prediction
yl = [Vmin - 0.03, Vmax + 0.03];
patch([xz(1) xz(2) xz(2) xz(1)], [yl(1) yl(1) yl(2) yl(2)], [1 0.85 0.85], 'EdgeColor','none');
plot(x, Vm, 'Color',[0 0.3 0.8], 'LineWidth',2);
plot(x, Vm_pred, 'k--', 'LineWidth',1.2);
yline(Vrest, 'k:', 'HandleVisibility','off');
xlim([-1 1]); ylim(yl);
xlabel('Position along axon, x (cm)');
ylabel('V_m (mV)');
title('Zoom: NEURON vs. activating-function prediction');
legend('Depolarized (V_m > V_{rest})', 'V_m (NEURON)', 'V_{rest} + f(x)\cdotPW', 'Location','southeast');

ax3 = subplot(3,1,3); hold on; % Vm(t) at x = 0
plot(VmT(:,1), VmT(:,2), 'Color',[0 0.3 0.8], 'LineWidth',2);
xline(5, 'k--', 'HandleVisibility','off');
xlim([4.9 5.1]);
xlabel('Time (ms)');
ylabel('V_m (mV)');
title('V_m(t) at x = 0 (pulse starts at 5 ms)');
legend('V_m(t), x = 0', 'Location','northwest');

for ax = [ax1 ax2 ax3] % black-on-white styling
    set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize',12, ...
        'GridColor',[0.3 0.3 0.3], 'GridAlpha',0.3, 'Box','on', 'Layer','top');
    grid(ax, 'on');
    ax.Title.Color = 'k';
    set(ax.Legend, 'TextColor','k', 'Color','w', 'EdgeColor','k');
end

exportgraphics(fig, 'p1c.png', 'Resolution', 300);
