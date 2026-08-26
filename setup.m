function [t, Nt, X0, F, W, Hx, Hv, x, v] = setup(testcase, dt)
%SETUP Construct the benchmark problem and its associated data.
%   [t,Nt,X0,F,W,Hx,Hv,x,v] = SETUP(testcase,dt) returns the time grid, the
%   number of time steps, the initial condition, the right-hand side
%   operator and the data required to evaluate the conserved quantities.
%
%   Inputs
%   ------
%   testcase : string
%       Name of the test problem. Supported value:
%           "vlasov-poisson" : 1D1V Vlasov--Poisson equations, two-stream
%                              instability.
%
%   dt : positive scalar
%       Time-step size used to define the temporal grid.
%
%   Outputs
%   -------
%   t  : row vector, time grid t = [0, dt, 2*dt, ..., Nt*dt].
%   Nt : integer, number of time steps.
%   X0 : matrix, initial condition (rows = space x, columns = velocity v).
%   F  : function handle, right-hand side of X'(t) = F(t,X(t)).
%   W  : matrix (nv x 2), directions defining the locally conserved
%        quantities M(t) = X(t)*W = [rho(x,t), j(x,t)]. It gathers the
%        evaluations of [1, v] on the velocity grid together with the SBP
%        quadrature weights, W = Hv*[1, v]. The same matrix is used to
%        build the conservative modes of RK_BUG_CONS and to evaluate the
%        invariants in INVARIANTS, which guarantees that both refer to
%        exactly the same discrete functionals.
%   Hx : diagonal matrix, SBP norm in x (spatial quadrature weights).
%   Hv : diagonal matrix, SBP norm in v (velocity quadrature weights).
%   x  : column vector of periodic spatial nodes.
%   v  : row vector of velocity nodes.

    arguments
        testcase (1,1) string
        dt       (1,1) double {mustBePositive}
    end

    switch testcase
        case "vlasov-poisson"
            T    = 40;
            xmin = 0;
            xmax = 10*pi;
            vmin = -9;
            vmax = 9;
            nx   = 128;
            nv   = 128;

            % Periodic grid in x. The duplicated right endpoint is excluded,
            % as required by both the FFT and the periodic SBP operator.
            x  = xmin + (0:nx-1)'*(xmax-xmin)/nx;
            dx = (xmax-xmin)/nx;

            % Bounded SBP grid in v. Both endpoints are included.
            v  = linspace(vmin, vmax, nv);
            dv = v(2) - v(1);

            [Dxp, Dxm, Hx] = sbp_upwind_operators(nx, dx, "periodic");
            [Dvp, Dvm, Hv] = sbp_upwind_operators(nv, dv, "sbp21");

            % FFT wavenumbers for the Poisson solve.
            if mod(nx,2) == 0
                kk = [0:nx/2, -nx/2+1:-1].';
            else
                kk = [0:(nx-1)/2, -(nx-1)/2:-1].';
            end
            kx  = (2*pi/(xmax-xmin))*kk;
            idx = (kx ~= 0);
            if mod(nx,2) == 0
                idx(nx/2+1) = false; % drop the Nyquist mode
            end

            F = @(~,X) vlasov_poisson(X, Dxp, Dxm, Dvp, Dvm, Hv, v, kx, idx);

            % Two-stream instability.
            X0 = (1 + 1e-3*cos(0.2*x)).*(exp(-0.5*(v-2.4).^2) + exp(-0.5*(v+2.4).^2))/(2*sqrt(2*pi));

            % Conservative directions for mass and momentum.
            W = full(Hv*[ones(nv,1), v(:)]);

        otherwise
            error('setup:UnknownTestcase', 'Unknown testcase "%s".', testcase);
    end

    Nt = round(T/dt);
    t  = (0:Nt)*dt;
end
