function [t, Y] = rk_bug_cons(testcase, dt, scheme, rank)
%RK_BUG_CONS Conservative fixed-rank RK-BUG integrator.
%   [t,Y] = RK_BUG_CONS(testcase,dt,scheme,rank) returns the time grid t
%   and the low-rank trajectory Y(:,:,k) produced by the conservative
%   variant of the fixed-rank Runge--Kutta Basis-Update & Galerkin (RK-BUG)
%   integrator. This is Algorithm 3 of the paper cited in README.md.
%
%   Inputs
%   ------
%   testcase : string, name of the test problem.
%   dt       : positive scalar, time-step size.
%   scheme   : string, name of the explicit Runge--Kutta method.
%   rank     : positive integer, rank of the remainder.
%
%   Outputs
%   -------
%   t     : row vector, time grid.
%   Y     : 3D array, Y(:,:,k) approximates the solution at time t(k).

    arguments
        testcase (1,1) string
        dt       (1,1) double {mustBePositive}
        scheme   (1,1) string
        rank     (1,1) double {mustBeInteger, mustBePositive}
    end

    [t, Nt, X0, F, W] = setup(testcase, dt);
    [A, b, c]         = butcher_tableaux(scheme);
    s                 = numel(b);
    F_stage           = cell(s,1);
    U_stage           = cell(s,1);
    S_stage           = cell(s,1);
    V_stage           = cell(s,1);

    % Conservative modes.
    [Vcons,~] = qr(W,0);
    rcons     = size(Vcons,2);

    max_rank = min(size(X0,1), size(X0,2)-rcons);
    if rank > max_rank
        error('rk_bug_cons:RankTooLarge', 'The remainder rank must not exceed %d.', max_rank);
    end

    % Initialization: split the initial condition into its conservative
    % component and its orthogonal remainder, then truncate the remainder.
    K_new               = X0*Vcons;
    X0_perp             = X0 - K_new*Vcons';
    [U0,S0,V0]          = svd(X0_perp, 'econ');
    [U_new,S_new,V_new] = truncate(U0, S0, V0, rank);
    [Q,~]   = qr([Vcons, V_new], 0);
    S_new   = S_new*(V_new'*Q(:,rcons+1:end));
    V_new   = Q(:,rcons+1:end);

    Y = zeros(size(X0,1), size(X0,2), Nt+1);
    Y(:,:,1) = K_new*Vcons' + U_new*S_new*V_new';

    for k = 1:Nt
        t_old = t(k);
        U_old = U_new;
        S_old = S_new;
        V_old = V_new;
        K_old = K_new;
        Y_old = Y(:,:,k);

        % Intermediate stages.
        U_stage{1} = U_old;
        S_stage{1} = S_old;
        V_stage{1} = V_old;
        F_stage{1} = F(t_old, Y_old);

        for i = 2:s
            % Conservative component.
            K_stage = K_old;
            for j = 1:i-1
                if A(i,j) ~= 0
                    K_stage = K_stage + (dt*A(i,j))*(F_stage{j}*Vcons);
                end
            end

            % Remainder: augmented bases.
            [Uhat,Vhat] = augmented_bases(U_old, V_old, U_stage, V_stage, F_stage, A(i,1:i-1), rank);
            [Q,~]       = qr([Vcons, Vhat], 0);
            Vhat        = Q(:, rcons+1:end);

            % Remainder: S-step.
            Shat = (Uhat'*U_old)*S_old*(V_old'*Vhat);
            for j = 1:i-1
                if A(i,j) ~= 0
                    Shat = Shat + (dt*A(i,j))*(Uhat'*F_stage{j}*Vhat);
                end
            end

            [U_stage{i},S_stage{i},V_stage{i}] = truncate(Uhat, Shat, Vhat, rank);
            F_stage{i} = F(t_old + dt*c(i), K_stage*Vcons' + U_stage{i}*S_stage{i}*V_stage{i}');
        end

        % Final stage.
        K_new = K_old;
        for i = 1:s
            if b(i) ~= 0
                K_new = K_new + (dt*b(i))*(F_stage{i}*Vcons);
            end
        end

        [Uhat,Vhat] = augmented_bases(U_old, V_old, U_stage, V_stage, F_stage, b, rank);
        [Q,~]       = qr([Vcons, Vhat], 0);
        Vhat        = Q(:, rcons+1:end);

        Shat = (Uhat'*U_old)*S_old*(V_old'*Vhat);
        for i = 1:s
            if b(i) ~= 0
                Shat = Shat + (dt*b(i))*(Uhat'*F_stage{i}*Vhat);
            end
        end

        [U_new,S_new,V_new] = truncate(Uhat, Shat, Vhat, rank);
        Y(:,:,k+1) = K_new*Vcons' + U_new*S_new*V_new';
    end
end
