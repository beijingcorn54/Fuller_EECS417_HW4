% Problem 1e
% Bc matlab is more comfortable than neuron for me to use for graphing
% All variable values were gotten via NEURON results


clear; close all; clc;

%% Parameters
Vrest = -70; % mV
dlist = [1.2 6 12]; % diameters (um)
hlist = [1 1.5 2 2.5 3.5]; % distances (mm)

%% Load NEURON output
D = readmatrix('vmax_parte.txt'); % [d (um), h (cm), max Vm (mV)]
Vmax = zeros(3,5); % rows = diameter, cols = distance
for i = 1:3
    for j = 1:5
        Vmax(i,j) = D((i-1)*5 + j, 3);
    end
end
dV = Vmax - Vrest; % mV

%% Fit log(dVm) vs log(h)
slope = zeros(1,3);
for i = 1:3
    p = polyfit(log(hlist), log(dV(i,:)), 1);
    slope(i) = p(1);
end

fprintf('Max Vm (mV):\n');
fprintf('d (um)  h=1mm     h=1.5mm   h=2mm     h=2.5mm   h=3.5mm   slope\n');
for i = 1:3
    fprintf('%-6.1f  %.4f  %.4f  %.4f  %.4f  %.4f  %.2f\n', dlist(i), Vmax(i,:), slope(i));
end

%% Plot
fig = figure('Color','w', 'Position',[100 100 800 750]);
c1 = [0 0.3 0.8];
c2 = [0.1 0.6 0.2];
c3 = [0.85 0.2 0.1];

ax1 = subplot(2,1,1); hold on; % max Vm vs distance
plot(hlist, Vmax(1,:), 'o-', 'Color',c1, 'MarkerFaceColor',c1, 'LineWidth',1.8);
plot(hlist, Vmax(2,:), 's-', 'Color',c2, 'MarkerFaceColor',c2, 'LineWidth',1.8);
plot(hlist, Vmax(3,:), '^-', 'Color',c3, 'MarkerFaceColor',c3, 'LineWidth',1.8);
yline(Vrest, 'k:', 'HandleVisibility','off');
xlabel('Electrode-axon distance, h (mm)');
ylabel('Max V_m along axon (mV)');
title('Max V_m vs. electrode distance (I_0 = -6 mA, PW = 0.1 ms)');
legend('d = 1.2 \mum', 'd = 6 \mum', 'd = 12 \mum', 'Location','northeast');

ax2 = subplot(2,1,2); hold on; % log-log
plot(hlist, dV(1,:), 'o-', 'Color',c1, 'MarkerFaceColor',c1, 'LineWidth',1.8);
plot(hlist, dV(2,:), 's-', 'Color',c2, 'MarkerFaceColor',c2, 'LineWidth',1.8);
plot(hlist, dV(3,:), '^-', 'Color',c3, 'MarkerFaceColor',c3, 'LineWidth',1.8);
href = linspace(1, 3.5, 50);
plot(href, dV(3,1)*href.^-3, 'k--', 'LineWidth',1); % h^-3 reference
set(ax2, 'XScale','log', 'YScale','log');
xlabel('Electrode-axon distance, h (mm)');
ylabel('\DeltaV_{m,max} = V_{m,max} - V_{rest} (mV)');
title('Log-log: \DeltaV_{m,max} \propto d / h^3');
legend(sprintf('d = 1.2 \\mum (slope %.2f)', slope(1)), ...
    sprintf('d = 6 \\mum (slope %.2f)', slope(2)), ...
    sprintf('d = 12 \\mum (slope %.2f)', slope(3)), ...
    '\propto h^{-3}', 'Location','northeast');

for ax = [ax1 ax2] % black-on-white styling
    set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize',12, ...
        'GridColor',[0.3 0.3 0.3], 'GridAlpha',0.3, 'Box','on');
    grid(ax, 'on');
    ax.Title.Color = 'k';
    set(ax.Legend, 'TextColor','k', 'Color','w', 'EdgeColor','k');
end

exportgraphics(fig, 'p1e.png', 'Resolution', 300);
