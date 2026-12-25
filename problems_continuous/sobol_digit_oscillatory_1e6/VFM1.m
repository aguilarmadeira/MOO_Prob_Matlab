function varargout = VFM1(varargin)
%VFM1  VFM1 (n=2, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-1.08122e+06, 1.08122e+06 ]   (range: 2.16244e+06 )
%   x2   ∈ [-1.00016e+06, 1.00016e+06 ]   (range: 2.00032e+06 )
%
% Effective contrast ratio (max scale factor / min scale factor): 1.08104896977767
%
% Pareto information:
%   - This is a multiobjective problem. Optimality is defined by Pareto dominance.
%   - No analytical Pareto front is documented for this problem.
%
% Centre shift (since 1.1.0):
%   The centre of the box is not Pareto optimal. Working coordinates are mapped to x_orig by an increasing
%   piecewise-affine bijection that sends the fraction tk_i of the range to its midpoint; the Pareto front is
%   unchanged. tk = 43/64 22/64
%
% USAGE:
%   F = VFM1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = VFM1('bounds')  % Get bounds
%   info = VFM1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   "Wrapper/scaling formulation for heterogeneous benchmarking in multiobjective optimization",
%   2026.
%
nloc = 2;
mloc = 3;
lb_orig = [-2;-2];
ub_orig = [2;2];
lb_work = [-1081219.607000505;-1000157.84411956];
ub_work = [1081219.607000505;1000157.84411956];
scale_factors = [540609.8035002525;500078.9220597798];
contrast_ratio = 1.08104896977767;
centre_knots = [43/64;22/64];   % see centre_shift

if nargin == 0
    info.name = mfilename;
    info.problem = 'VFM1';
    info.source = 'MOModels_Matlab';
    info.dimension = nloc;
    info.n = nloc; info.m = mloc;
    info.type = 'MOO';
    info.strategy = 'sobol_digit_oscillatory';
    info.kappa = 1000000;
    info.lb_orig = lb_orig; info.ub_orig = ub_orig;
    info.lb_work = lb_work; info.ub_work = ub_work;
    info.scale_factors = scale_factors;
    info.contrast_ratio = contrast_ratio;
    info.pareto_front_known = false;
    info.pf_type = 'unknown';
    info.pf_expression = '';
    info.pareto_set_known = false;
    info.ps_expression = '';
    info.ideal_point = [];
    info.nadir_point = [];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [];  % No nadir known; let driver define.
    info.pareto_note = 'VFM1: Tri-objective, no analytical PF. Ref: Huband et al. (2006).';
    info.mapping = 't=(x-lb_work)./(ub_work-lb_work); t=max(0,min(1,t)); t=centre_shift(t,centre_knots); x_orig=lb_orig+t.*(ub_orig-lb_orig)';
    info.centre_knots = centre_knots;
    varargout{1} = info;
    return
end

arg1 = varargin{1};
if isempty(arg1)
    error('Input argument is empty. Use F=f(x) or [lb,ub]=f(''bounds'').');
end
if (ischar(arg1) || (isstring(arg1) && isscalar(arg1))) && strcmpi(char(arg1),'bounds')
    varargout{1} = lb_work;
    if nargout >= 2, varargout{2} = ub_work; end
    return
end

if (ischar(arg1) || (isstring(arg1) && isscalar(arg1)))
    error('Unknown string argument ''%s''. Use ''bounds'' or call with x.', char(arg1));
end

x = arg1(:);
if numel(x) ~= nloc
    error('Input x must have 2 components.');
end
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
t = centre_shift(t, centre_knots);
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = VFM1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

function u = centre_shift(t, tk)
% Coordinate-wise increasing piecewise-affine bijection of [0,1] with T(0) = 0, T(tk) = 1/2, T(1) = 1
% (identity where tk is NaN). It moves the optimum away from the centre and keeps the Pareto front.
u = t;
for i = 1:numel(t)
    if isnan(tk(i)), continue; end
    if t(i) <= tk(i)
        u(i) = 0.5*(t(i)/tk(i));
    else
        u(i) = 1 - 0.5*((1 - t(i))/(1 - tk(i)));
    end
end
end

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to VFM1_orig)
% -------------------------------------------------------------------------
function f = VFM1_orig(x)
% VFM1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computing 10(5): 477-506, 2006.
%
%   Example VFM1, see the previous cited paper for the original reference.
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
% - Number of variables: 2
% - Number of objectives: 3
%   Bounds: x1 in [-2,2], x2 in [-2,2]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 3-dimensional vector with the function values
%   Output: c is a vector of constraints (empty for this problem - bounds are
%          handled by the optimization algorithm)

% Função objetivo 1
f1 = x(1)^2 + (x(2)-1)^2;

% Função objetivo 2
f2 = x(1)^2 + (x(2)+1)^2 + 1;

% Função objetivo 3
f3 = (x(1)-1)^2 + x(2)^2 + 2;

% Vetor de funções objetivo
f = [f1; f2; f3];

% Não há restrições de desigualdade para este problema

end

