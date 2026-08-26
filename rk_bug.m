function [t, Y] = rk_bug(testcase, dt, scheme, rank)
%RK_BUG Integrate a matrix ODE with the fixed-rank RK-BUG method.
%   [t,Y] = RK_BUG(testcase,dt,scheme,rank) returns the time grid t and the
%   low-rank trajectory Y(:,:,k) produced by the fixed-rank Runge--Kutta
%   Basis-Update & Galerkin (RK-BUG) integrator. This is Algorithm 2 of the
%   paper cited in README.md.
%
%   Inputs
%   ------
%   testcase : string, name of the test problem.
%   dt       : positive scalar, time-step size.
%   scheme   : string, name of the explicit Runge--Kutta method.
%   rank     : positive integer, rank.
%
%   Outputs
%   -------
%   t : row vector, time grid.
%   Y : 3D array, Y(:,:,k) approximates the solution at time t(k).

    arguments
        testcase (1,1) string
        dt       (1,1) double {mustBePositive}
        scheme   (1,1) string
        rank     (1,1) double {mustBeInteger, mustBePositive}
    end

    [t, Nt, X0, F] = setup(testcase, dt);
    [A, b, c]      = butcher_tableaux(scheme);

    if rank > min(size(X0))
        error('rk_bug:RankTooLarge', 'The prescribed rank must not exceed min(size(X0)).');
    end

    s              = numel(b);
    F_stage        = cell(s,1);
    U_stage        = cell(s,1);
    S_stage        = cell(s,1);
    V_stage        = cell(s,1);

    [U0,S0,V0]          = svd(X0, 'econ');
    [U_new,S_new,V_new] = truncate(U0, S0, V0, rank);

    Y = zeros(size(X0,1), size(X0,2), Nt+1);
    Y(:,:,1) = U_new*S_new*V_new';

    for k = 1:Nt
        t_old = t(k);
        U_old = U_new;
        S_old = S_new;
        V_old = V_new;
        Y_old = Y(:,:,k);

        % Intermediate stages.
        U_stage{1} = U_old;
        S_stage{1} = S_old;
        V_stage{1} = V_old;
        F_stage{1} = F(t_old, Y_old);

        for i = 2:s
            [Uhat,Vhat] = augmented_bases(U_old, V_old, U_stage, V_stage, F_stage, A(i,1:i-1), rank);

            % S-step: Galerkin projection onto the augmented bases.
            Shat = Uhat'*Y_old*Vhat;
            for j = 1:i-1
                if A(i,j) ~= 0
                    Shat = Shat + (dt*A(i,j))*(Uhat'*F_stage{j}*Vhat);
                end
            end

            [U_stage{i},S_stage{i},V_stage{i}] = truncate(Uhat, Shat, Vhat, rank);
            F_stage{i} = F(t_old + dt*c(i), U_stage{i}*S_stage{i}*V_stage{i}');
        end

        % Final stage.
        [Uhat,Vhat] = augmented_bases(U_old, V_old, U_stage, V_stage, F_stage, b, rank);

        Shat = Uhat'*Y_old*Vhat;
        for i = 1:s
            if b(i) ~= 0
                Shat = Shat + (dt*b(i))*(Uhat'*F_stage{i}*Vhat);
            end
        end

        [U_new,S_new,V_new] = truncate(Uhat, Shat, Vhat, rank);
        Y(:,:,k+1) = U_new*S_new*V_new';
    end
end
