function varargout = DG01_mix(varargin)
%DG01_MIX  Self-contained mixed-variable MOO adaptation of DG01.
%
% Source: DG01, n=1, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-10,13] -> orig [-10,13]
%
% Pareto front of this mixed problem: KNOWN (convex). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: wholly in this problem, so the two fronts are the same.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = DG01_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = DG01_mix(xcell)              % also valid; PB is memoized persistently
%   PD = DG01_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [-10];
ub_orig = [13];
lb_C_work = [-10];
ub_C_work = [13];
var_types = {'C'};
ProblemData = { ...
    [-10; 13]; ... % x1 C
};
x_anchor = {1.5};
anchors_set = [1.5 -10 13];

PB = struct();
PB.name = 'DG01_mix';
PB.problem = 'DG01';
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
PB.pf_type = 'convex';
PB.pf_expression = 'f2 = f1*cos(0.7) - sin(0.7)*sqrt(1-f1^2), f1 in [-1,-cos(0.7)]';
PB.ps_expression = 'x in [-pi/2-0.7+2*k*pi,-pi/2+2*k*pi], k = -1, 0, 1, 2';
PB.ideal_point = [-1;-1];
PB.nadir_point = [-0.7648421872844885;-0.7648421872844885];
PB.reference_point_default = [-0.741326406012937;-0.741326406012937];
PB.continuous_front = 'whole';
PB.pareto_note = 'DG01_mix: The front of the continuous problem is wholly in this one, so it is also its front. 1D problem; the four intervals give the same front. Ref: Huband et al. (2006).';
PB.core = @(xh) DG01_orig(xh);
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
    error('DG01_mix: input must be a cell array with exactly 1 entries.');
end
xh = zeros(1,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 1, error('DG01_mix: the point must have 1 numbers.'); end
xr = cell(1, 1);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('DG01_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('DG01_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('DG01_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('DG01_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('DG01_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('DG01_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = DG01_orig(x)
%###############################################################################
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example DG01, See the previous cited paper for the original reference.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: 1 (fixed)
% - Number of objectives: 2 (fixed)
%   Bounds: x1 in [-10,13]
%
%
% Check dimension
n = length(x);
if n ~= 1
    error('DG01 requires exactly 1 variable, %d provided', n);
end
% Ensure x is a scalar
x = x(1);
% Objective functions
f = zeros(2, 1);
f(1) = sin(x);
f(2) = sin(x + 0.7);
end

