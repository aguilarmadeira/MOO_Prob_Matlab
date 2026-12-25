function f = lovison1(x)
% LOVISON1 function
%
%   As described by A. Lovison in "A synthetic approach to multiobjective
%   optimization", arxiv Item: http://arxiv.org/abs/1002.0093.
%
%   Example 1.
%
%   In the above paper/papers the variables bounds were not set.
%   We considered 0<=x[i]<=3, i=1,2.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2010.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values

% Note: this is originally a maximization problem, 
% but to stay consistent with the interface of the DMS collection
% it is converted to minimization by multiplying by -1.

% Objective function 1
%
%   Bounds: x1 in [0,3], x2 in [0,3]
%
f1 = -(-1.05*x(1)^2 - 0.98*x(2)^2);

% Objective function 2
f2 = -(-0.99*(x(1)-3)^2 - 1.03*(x(2)-2.5)^2);

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints

end
