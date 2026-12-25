function f = MHHM1(x)
% MHHM1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example MHHM1, see the previous cited paper for the original reference.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2010.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
% Problem characteristics:
% - Number of variables: 1
% - Number of objectives: 3
%   Bounds: x1 in [0,1]
%
%
%   Input: x is a scalar variable
%   Output: f is a 3-dimensional vector with the function values

% Objective function 1
f1 = (x-0.8)^2;

% Objective function 2
f2 = (x-0.85)^2;

% Objective function 3
f3 = (x-0.9)^2;

% Vector of objective functions
f = [f1; f2; f3];

% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm

end
