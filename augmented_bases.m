function [Uhat, Vhat] = augmented_bases(U_old, V_old, U_stage, V_stage, F_stage, coeffs, rank)
%AUGMENTED_BASES Construct the orthonormal augmented bases of an RK-BUG stage.
%   [Uhat,Vhat] = AUGMENTED_BASES(U_old,V_old,U_stage,V_stage,F_stage,coeffs,rank)
%   builds the left and right augmented bases of a fixed-rank RK-BUG stage
%   update and orthonormalizes them by reduced QR factorizations.
%
%   Inputs
%   ------
%   U_old, V_old     : matrices, bases of the solution at the current step.
%   U_stage, V_stage : cell arrays, stage bases computed at previous stages.
%   F_stage          : cell array, stage right-hand side evaluations.
%   coeffs           : vector defining the augmented space.
%   rank             : positive integer, target rank of the scheme.
%
%   Outputs
%   -------
%   Uhat, Vhat       : orthonormal augmented left and right bases.

    arguments
        U_old   double
        V_old   double
        U_stage cell
        V_stage cell
        F_stage cell
        coeffs  double
        rank    (1,1) double {mustBeInteger, mustBePositive}
    end

    n     = numel(coeffs);
    n_nnz = nnz(coeffs);

    if n > 0 && coeffs(1) ~= 0
        % The first stage shares its bases with the current step, so U_old
        % and V_old are not duplicated.
        Uhat = zeros(size(U_old,1), 2*rank*n_nnz);
        Vhat = zeros(size(V_old,1), 2*rank*n_nnz);
    else
        Uhat = zeros(size(U_old,1), rank + 2*rank*n_nnz);
        Vhat = zeros(size(V_old,1), rank + 2*rank*n_nnz);
    end

    Uhat(:,1:rank) = U_old;
    Vhat(:,1:rank) = V_old;
    start = rank + 1;

    if n > 0 && coeffs(1) ~= 0
        Uhat(:,start:(start+rank-1)) = F_stage{1}*V_stage{1};
        Vhat(:,start:(start+rank-1)) = F_stage{1}'*U_stage{1};
        start = start + rank;
    end

    for j = 2:n
        if coeffs(j) ~= 0
            Uhat(:,start:(start+rank-1)) = U_stage{j};
            Vhat(:,start:(start+rank-1)) = V_stage{j};
            start = start + rank;

            Uhat(:,start:(start+rank-1)) = F_stage{j}*V_stage{j};
            Vhat(:,start:(start+rank-1)) = F_stage{j}'*U_stage{j};
            start = start + rank;
        end
    end

    [Uhat,~] = qr(Uhat,0);
    [Vhat,~] = qr(Vhat,0);
end
