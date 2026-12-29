function varargout = SK1_mix(varargin)
%SK1_MIX  Self-contained mixed-variable MOO adaptation of SK1.
%
% Source: SK1, n=1, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-10,10] -> orig [-10,10]
%
% Pareto front of this mixed problem: KNOWN (mixed). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: wholly in this problem, so the two fronts are the same.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = SK1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = SK1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = SK1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [-10];
ub_orig = [10];
lb_C_work = [-10];
ub_C_work = [10];
var_types = {'C'};
ProblemData = { ...
    [-10; 10]; ... % x1 C
};
x_anchor = {0};
anchors_set = [0 -10 10];

PB = struct();
PB.name = 'SK1_mix';
PB.problem = 'SK1';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 1; PB.n = 1; PB.nobj = 2; PB.m = 2;
PB.var_types = var_types;
PB.type_counts = struct('C', 1, 'D', 0, 'K', 0);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor;
PB.anchors_set = anchors_set;
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'mixed';
PB.pf_expression = 'f1 = x^4 + 3*x^3 - 10*x^2 - 10*x - 10, f2 = -x^4/2 - 2*x^3 - 10*x^2 + 10*x - 5, with x in the Pareto set';
PB.ps_expression = 'x in [-8.25456132733008,-3.48026848037364] U [6.66909023052447,10]';
PB.ideal_point = [-76.0747900996365;-7905];
PB.nadir_point = [11890;-149.971004300932];
PB.reference_point_default = [13086.60747900996;625.531895268976];
PB.continuous_front = 'whole';
PB.pareto_note = 'SK1_mix: The front of the continuous problem is wholly in this one, so it is also its front. 1D problem; the three inner ends are rounded, and those at -8.25 and 6.67 give the same objective values. Ref: Huband et al. (2006).';
PB.core = @(xh) SK1_orig(xh);
PB.decode = @(xr) decode(xr, PB);
PB.encode = @(xo) encode(xo, PB);
PB.func_F = @(xr) objective(xr, PB);
PB_cached = PB;
else
    PB = PB_cached;
end

if nargin == 0
    varargout{1} = PB; return
end
arg1 = varargin{1};
if ischar(arg1) || (isstring(arg1) && isscalar(arg1))
    key = lower(char(arg1));
    switch key
        case {'problemdata','bounds','domain'}
            varargout{1} = PB.ProblemData; return
        case 'var_types'
            varargout{1} = PB.var_types; return
        case 'info'
            varargout{1} = PB; return
        otherwise
            error('Unknown string argument: %s', char(arg1));
    end
end
varargout{1} = PB.func_F(arg1);
end

function F = objective(xr, PB)
xh = decode(xr, PB);
F = PB.core(xh);
F = F(:);
end

function xh = decode(xr, PB)
if ~iscell(xr) || numel(xr) ~= 1
    error('SK1_mix: input must be a cell array with exactly 1 entries.');
end
xh = zeros(1,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 1, error('SK1_mix: the point must have 1 numbers.'); end
xr = cell(1, 1);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('SK1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('SK1_mix: %s=%g outside [%g,%g].', name, val, a, b);
end
v = double(val);
end

function xorig = map_C_to_orig(xwork, lbw, ubw, lbo, ubo)
if abs(ubw - lbw) <= 1e-14
    t = 0;
else
    t = (xwork - lbw) / (ubw - lbw);
end
t = max(0, min(1, t));
xorig = lbo + t * (ubo - lbo);
end

function v = check_D(val, grid, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('SK1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('SK1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('SK1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('SK1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = SK1_orig(x)
% SK1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example SK1, see the previous cited paper for the original reference.
%   Function f2 differs in the original and in the cited references. The herein 
%   codification follows the original reference.
%
%   In the above paper/papers the variables bounds were not set.
%   We considered -10<=x<=10.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
% Problem characteristics:
% - Number of variables: 1
% - Number of objectives: 2
%   Bounds: x1 in [-10,10]
%
%
%   Input: x is a scalar variable
%   Output: f is a 2-dimensional vector with the function values
% Note: this is originally a maximization problem, 
% but to stay consistent with the interface of the DMS collection
% it is converted to minimization by multiplying by -1.
% Objective function 1
f1 = -(-x^4 - 3*x^3 + 10*x^2 + 10*x + 10);
% Objective function 2
f2 = -(0.5*x^4 + 2*x^3 + 10*x^2 - 10*x + 5);
% Vector of objective functions
f = [f1; f2];
% This problem has no inequality constraints
end

