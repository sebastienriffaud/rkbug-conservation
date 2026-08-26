function [A, b, c] = butcher_tableaux(scheme)
%BUTCHER_TABLEAUX Butcher tableaux for explicit Runge--Kutta methods.
%   [A,b,c] = BUTCHER_TABLEAUX(scheme) returns the strictly lower
%   triangular matrix A, the weight vector b, and the node vector c of the
%   explicit Runge--Kutta scheme specified by scheme.
%
%   Supported methods
%   -----------------
%   "midpoint" : explicit midpoint method (order 2)
%   "heun"     : Heun's method (order 2)
%   "heun3"    : Heun's third-order method (order 3)
%   "ssp33"    : third-order SSP Runge--Kutta method (order 3)
%   "rk4"      : classical fourth-order Runge--Kutta method (order 4)
%
%   Outputs
%   -------
%   A : matrix, strictly lower triangular Runge--Kutta matrix.
%   b : row vector, weights of the final Runge--Kutta combination.
%   c : column vector, stage nodes.

    arguments
        scheme (1,1) string
    end

    switch scheme
        case "midpoint"
            A = [0,   0;
                 1/2, 0];
            b = [0, 1];
            c = [0; 1/2];

        case "heun"
            A = [0, 0;
                 1, 0];
            b = [1/2, 1/2];
            c = [0; 1];

        case "heun3"
            A = [0,   0,   0;
                 1/3, 0,   0;
                 0,   2/3, 0];
            b = [1/4, 0, 3/4];
            c = [0; 1/3; 2/3];

        case "ssp33"
            A = [0,   0,   0;
                 1,   0,   0;
                 1/4, 1/4, 0];
            b = [1/6, 1/6, 2/3];
            c = [0; 1; 1/2];

        case "rk4"
            A = [0,   0,   0, 0;
                 1/2, 0,   0, 0;
                 0,   1/2, 0, 0;
                 0,   0,   1, 0];
            b = [1/6, 1/3, 1/3, 1/6];
            c = [0; 1/2; 1/2; 1];

        otherwise
            error('butcher_tableaux:UnknownMethod', 'Unknown Runge--Kutta method "%s".', scheme);
    end
end
