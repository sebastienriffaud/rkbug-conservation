%MAIN Conservation properties of the RK-BUG integrator on Vlasov--Poisson.
%   This script implements the last numerical experiment of the paper: the
%   two-stream instability of the 1D1V Vlasov--Poisson equations integrated
%   with the standard and conservative RK-BUG integrators.
%
%   It produces three figures for the selected Runge--Kutta scheme:
%     Figure 1 : solution snapshot at final time,
%     Figure 2 : relative mass conservation error,
%     Figure 3 : absolute momentum conservation error.
%
%   The full-order Runge--Kutta solution is included as a baseline for the
%   conservation properties of the underlying discretization.

clear;
clc;
close all;

% Test configuration.
testcase = "vlasov-poisson";
scheme   = "midpoint";
dt       = 1e-2;
rank     = 25;

[t, Nt, X0, ~, W, Hx, ~, x, v] = setup(testcase, dt);

% Reference values of the invariants. The initial momentum vanishes by
% symmetry of the two-stream initial condition, hence the momentum error is
% reported in absolute value while the mass error is relative.
[N0, J0] = invariants(X0, Hx, W);

err_N    = zeros(Nt+1, 3);
err_J    = zeros(Nt+1, 3);
snapshot = [];

variants = ["full RK", "RK-BUG", "RK-BUG (conservative)"];

for m = 1:3
    switch m
        case 1
            [~, Y] = rk(testcase, dt, scheme);
        case 2
            [~, Y] = rk_bug(testcase, dt, scheme, rank);
        case 3
            [~, Y] = rk_bug_cons(testcase, dt, scheme, rank);
    end

    [N, J] = invariants(Y, Hx, W);
    err_N(:,m) = abs(N(:) - N0)/abs(N0);
    err_J(:,m) = abs(J(:) - J0);

    if m == 3
        snapshot = Y(:,:,end);
    end

    fprintf("%-22s mass %.2e   momentum %.2e\n", variants(m), max(err_N(:,m)), max(err_J(:,m)));

    clear Y;
end

% ---------------------------------------------------------------- Figure 1
figure;
imagesc(x, v, snapshot.');
set(gca, 'YDir', 'normal', 'FontSize', 13);
colormap jet;
colorbar;
xlabel('$x$', 'Interpreter', 'latex', 'FontSize', 18);
ylabel('$v$', 'Interpreter', 'latex', 'FontSize', 18);
title('Conservative RK-BUG solution at final time', 'interpreter', 'latex', 'FontSize', 15);

% ---------------------------------------------------------------- Figure 2
figure; hold on;
semilogy(t, err_N(:,1), 'k:',  'LineWidth', 1.5, 'DisplayName', 'Full RK');
semilogy(t, err_N(:,2), '-',   'LineWidth', 1.5, 'DisplayName', 'RK-BUG');
semilogy(t, err_N(:,3), '-',   'LineWidth', 1.5, 'DisplayName', 'RK-BUG (cons.)');
set(gca, 'YScale', 'log', 'FontSize', 12);
grid on; grid minor;
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('Relative mass error', 'Interpreter', 'latex', 'FontSize', 16);
title('Mass conservation', 'Interpreter', 'latex', 'FontSize', 18);
legend('Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 12);

% ---------------------------------------------------------------- Figure 3
figure; hold on;
semilogy(t, err_J(:,1), 'k:',  'LineWidth', 1.5, 'DisplayName', 'Full RK');
semilogy(t, err_J(:,2), '-',   'LineWidth', 1.5, 'DisplayName', 'RK-BUG');
semilogy(t, err_J(:,3), '-',   'LineWidth', 1.5, 'DisplayName', 'RK-BUG (cons.)');
set(gca, 'YScale', 'log', 'FontSize', 12);
grid on; grid minor;
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('Absolute momentum error', 'Interpreter', 'latex', 'FontSize', 16);
title('Momentum conservation', 'Interpreter', 'latex', 'FontSize', 18);
legend('Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 12);
