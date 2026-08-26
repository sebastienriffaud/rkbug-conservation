function [t, X] = rk(testcase, dt, scheme)
%RK Integrate a matrix ODE with a fixed-step explicit Runge--Kutta method.
%   [t,X] = RK(testcase,dt,scheme) returns the time grid t and the
%   full-order trajectory X(:,:,k) of the selected test problem.
%
%   Inputs
%   ------
%   testcase : string, name of the test problem.
%   dt       : positive scalar, time-step size.
%   scheme   : string, name of the explicit Runge--Kutta method.
%
%   Outputs
%   -------
%   t : row vector, time grid.
%   X : 3D array, X(:,:,k) approximates the solution at time t(k).

    arguments
        testcase (1,1) string
        dt       (1,1) double {mustBePositive}
        scheme   (1,1) string
    end

    [t, Nt, X0, F] = setup(testcase, dt);
    [A, b, c]      = butcher_tableaux(scheme);
    s              = numel(b);
    F_stage        = cell(s,1);

    X = zeros(size(X0,1), size(X0,2), Nt+1);
    X(:,:,1) = X0;

    for k = 1:Nt
        t_old = t(k);
        X_old = X(:,:,k);

        % Intermediate stages.
        F_stage{1} = F(t_old, X_old);
        for i = 2:s
            X_stage = X_old;
            for j = 1:i-1
                if A(i,j) ~= 0
                    X_stage = X_stage + (dt*A(i,j))*F_stage{j};
                end
            end
            F_stage{i} = F(t_old + dt*c(i), X_stage);
        end

        % Final combination.
        X_new = X_old;
        for i = 1:s
            if b(i) ~= 0
                X_new = X_new + (dt*b(i))*F_stage{i};
            end
        end
        X(:,:,k+1) = X_new;
    end
end
