% Load residual data files
data1 = readmatrix('Ramp_Exp5025.dat', 'NumHeaderLines', 1);
data2 = readmatrix('Ramp_Imp5025.dat', 'NumHeaderLines', 1);

% Extract iteration and residual columns
iter1 = data1(:,1);
res1 = data1(:,2);

iter2 = data2(:,1);
res2 = data2(:,2);

% Create log-log plot
figure;
loglog(iter1, res1, 'b-', 'LineWidth', 2, 'DisplayName', 'Explicit');
hold on;
loglog(iter2, res2, 'r-', 'LineWidth', 2, 'DisplayName', 'Implicit');
grid on;

% Labels and formatting
xlabel('Iteration', 'FontSize', 14);
ylabel('L2 Density Residual', 'FontSize', 14);
title('Convergence History', 'FontSize', 16);
legend('Location', 'best', 'FontSize', 12);