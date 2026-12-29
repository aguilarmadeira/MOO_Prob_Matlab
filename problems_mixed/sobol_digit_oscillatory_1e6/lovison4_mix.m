function varargout = lovison4_mix(varargin)
%LOVISON4_MIX  Self-contained mixed-variable MOO adaptation of lovison4.
%
% Source: lovison4, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,6] -> orig [0,6]
%   x2   K labels {k2_1,...,k2_48}, 48 levels, permuted embedding in [-1,1]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: not given here. See PB.pareto_note.
% Front of the continuous problem: not compared with this problem.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = lovison4_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = lovison4_mix(xcell)              % also valid; PB is memoized persistently
%   PD = lovison4_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [NaN;0.690324];   % see centre_shift
lb_orig = [0; -1];
ub_orig = [6; 1];
lb_C_work = [0; -1];
ub_C_work = [6; 1];
var_types = {'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48'};
K2_embed  = [ ...
    -0.423001861773855; -0.6765482012869917; -0.9972892707131106; -0.4712283401121732; 0.05468103924848866; 0.6155463781778954; -0.9945932148065115; 0.4410411836894435; ...
    0.5268396644080122; -0.9084919750007345; -0.9792875996182273; -0.849379843334; -0.1440890306554548; -0.890679295380622; 0.2780569121556158; -0.9244855389553648; ...
    -0.01426893582445621; -0.9856926850479428; -0.8709927379055137; 0.2008140716116367; -1; -0.8001753095533328; -0.7107179782814499; -0.9387173437778883; ...
    -0.7724882772949299; 0.8017941381584055; -0.8257902137344957; -0.5170177484570617; 0; -0.3190955884766928; -0.2050220470294409; 1; ...
    -0.9621403007865218; 0.7071888286221455; -0.6014322850954092; -0.9998059135857006; -0.9989756057638333; -0.08051523555444762; -0.9512476969380858; 0.1263653303699346; ...
    -0.7426838017656261; -0.2633465929498273; -0.971462816661369; -0.9907631658241901; -0.5604066059988519; -0.3723025973657589; 0.3581230365610504; 0.8993890617723173; ...
];
ProblemData = { ...
    [0; 6]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {3, 'k2_29'};
anchors_set = [3 0 6; 0 -1 1];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'lovison4_mix';
PB.problem = 'lovison4';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 2; PB.n = 2; PB.nobj = 2; PB.m = 2;
PB.var_types = var_types;
PB.type_counts = struct('C', 1, 'D', 0, 'K', 1);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor; PB.centre_knots = centre_knots;
PB.anchors_set = anchors_set;
PB.K2_labels = K2_labels; PB.K2_embed = K2_embed;
PB.pareto_front_known = false;
PB.pareto_set_known = false;
PB.pf_type = 'unknown';
PB.pf_expression = '';
PB.ps_expression = '';
PB.ideal_point = [];
PB.nadir_point = [];
PB.reference_point_default = [];
PB.continuous_front = 'not determined';
PB.pareto_note = 'lovison4_mix: Pareto front of the mixed problem not given here.';
PB.core = @(xh) lovison4_orig(xh);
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

function [xa, A] = move_anchors(xa, A, vt, PD, E, lb, ub, tk)
% x_anchor is the centre and anchors_set the reference values (end points, quarters), as the algorithm sees them:
% C keeps the value, D takes the nearest exposed value, K the level whose hidden position is nearest.
for j = 1:numel(vt)
    if vt{j} == 'C' || isnan(tk(j)), continue; end
    a = lb(j); b = ub(j);
    if vt{j} == 'D'
        s = PD{j}{1}; s = s(:); w = s;
    else
        w = E{j}(:); s = exposed_grid(w, a, b, tk(j));
    end
    [~, i] = min(abs(s - (a + b)/2));
    if vt{j} == 'D', xa{j} = s(i); else, xa{j} = PD{j}{i}; end
    for c = 1:size(A, 2)
        [~, i] = min(abs(s - A(j, c))); A(j, c) = w(i);
    end
end
end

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

function s = exposed_grid(v, a, b, tk)
% Values shown to the algorithm for the grid v of [a,b]: inverse of centre_shift, end points kept exactly.
u = (v - a)/(b - a);
s = a + (2*u*tk)*(b - a);
i = u > 0.5;
s(i) = b - (2*(1 - u(i))*(1 - tk))*(b - a);
s(v == a) = a; s(v == b) = b;
end

function F = objective(xr, PB)
xh = decode(xr, PB);
F = PB.core(xh);
F = F(:);
end

function xh = decode(xr, PB)
if ~iscell(xr) || numel(xr) ~= 2
    error('lovison4_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1), PB.centre_knots(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('lovison4_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('lovison4_mix: %s=%.16g is not one of its original values.', name, v); end
end

function t = centre_shift_inverse(u, tk)
% Inverse of centre_shift: fraction of the original interval -> fraction of the working interval.
t = u;
for i = 1:numel(u)
    if isnan(tk(i)), continue; end
    if u(i) <= 0.5
        t(i) = 2*u(i)*tk(i);
    else
        t(i) = 1 - 2*(1 - u(i))*(1 - tk(i));
    end
end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('lovison4_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('lovison4_mix: %s=%g outside [%g,%g].', name, val, a, b);
end
v = double(val);
end

function xorig = map_C_to_orig(xwork, lbw, ubw, lbo, ubo, tk)
if abs(ubw - lbw) <= 1e-14
    t = 0;
else
    t = (xwork - lbw) / (ubw - lbw);
end
t = max(0, min(1, t));
t = centre_shift(t, tk);
xorig = lbo + t * (ubo - lbo);
end

function v = check_D(val, grid, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('lovison4_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('lovison4_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('lovison4_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('lovison4_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = lovison4_orig(x)
% LOVISON4 function
%
%   As described by A. Lovison in "A synthetic approach to multiobjective
%   optimization", http://arxiv.org/abs/1002.0093v1. Published as "Singular
%   Continuation: Generating Piecewise Linear Approximations to Pareto Sets via
%   Global Analysis", SIAM J. Optim. 21(2): 463-490, 2011.
%
%   Example 4.
%
%   In the above paper/papers the variables bounds were not set.
%   We considered 0<=x[1]<=6 and -1<=x[2]<=1.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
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
%   Bounds: x1 in [0,6], x2 in [-1,1]
%
f1 = -(-x(1)^2-x(2)^2-4*(exp(-(x(1)+2)^2-x(2)^2)+exp(-(x(1)-2)^2-x(2)^2)));
% Objective function 2
f2 = -(-(x(1)-6)^2-(x(2)+0.5)^2);
% Vector of objective functions
f = [f1; f2];
% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm
end

