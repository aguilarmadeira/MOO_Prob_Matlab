function varargout = DTLZ3n2_mix(varargin)
%DTLZ3N2_MIX  Self-contained mixed-variable MOO adaptation of DTLZ3n2.
%
% Source: DTLZ3n2, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,1] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_97}, 97 levels, permuted embedding in [0,1]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: KNOWN (concave). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: wholly in this problem, so the two fronts are the same.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = DTLZ3n2_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = DTLZ3n2_mix(xcell)              % also valid; PB is memoized persistently
%   PD = DTLZ3n2_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [NaN;0.513663];   % see centre_shift
lb_orig = [0; 0];
ub_orig = [1; 1];
lb_C_work = [0; 0];
ub_C_work = [1; 1];
var_types = {'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63', 'k2_64', 'k2_65', 'k2_66', 'k2_67', 'k2_68', 'k2_69', 'k2_70', ...
    'k2_71', 'k2_72', 'k2_73', 'k2_74', 'k2_75', 'k2_76', 'k2_77', 'k2_78', 'k2_79', 'k2_80', ...
    'k2_81', 'k2_82', 'k2_83', 'k2_84', 'k2_85', 'k2_86', 'k2_87', 'k2_88', 'k2_89', 'k2_90', ...
    'k2_91', 'k2_92', 'k2_93', 'k2_94', 'k2_95', 'k2_96', 'k2_97'};
K2_embed  = [ ...
    0.1297867319094773; 0.6850184778716646; 0.1014455914372793; 0.4848072185334603; 0.005519395117796964; 0.01356553727584964; 0.006801176275750971; 9.2261610288324e-05; ...
    0.1990763331662063; 0.9266337566941981; 0.8115353718261809; 0.09498937770848064; 0.0828129854779098; 0.0008319113530113317; 0.7258039497448974; 0.2983844765738288; ...
    0.7052392297080998; 0.4685806351790346; 0.02913154208245754; 0.9029003603145904; 0.2626754563830845; 0.5354330416580999; 0; 0.518231616391771; ...
    0.07708723995818938; 0.08877942893585347; 0.001865453108472861; 0.03959178309556192; 0.1081507841339907; 0.004390854445440935; 0.1375141338333777; 1; ...
    0.03241125495686251; 0.1223187459465567; 0.02049074189912245; 0.001288581944114155; 0.9507271348315496; 0.6651400305027189; 0.162277785959259; 0.5708232608843693; ...
    0.03589682359365735; 0.8795253923425856; 0.2861862041015567; 0.009845920535223304; 0.06634636076551452; 0.06132535233177686; 0.75; 0.1455034644707897; ...
    0.8338444772203411; 0.008241629484688559; 0.2295921660919542; 0.377903555740975; 0.04349958121082274; 0.5013569413029385; 0.9751820380868735; 0.04762358386419338; ...
    0.421821359629364; 0.05196708014027375; 0.0004869596985443575; 0.0179971216794072; 0.02317506870324658; 0.02605405634757232; 0.4370895578112912; 0.1801291085618931; ...
    0.452675362948644; 0.3108807769534877; 0.6075416931226831; 0.05653328679156077; 0.5529630002423824; 0.3367756203032933; 0.6456022116492058; 1.748030639586736e-05; ...
    0.7467142897304743; 0.2191378837797228; 0.3638868482296934; 0.07159933499747269; 0.171067629254629; 0.7679718896562789; 0.856507289263811; 0.2513587825926381; ...
    0.589015578229136; 0.01161898155954516; 0.2403317383346352; 0.002570188697827454; 0.3501781915243551; 0.003409816934872617; 0.2742838933794407; 0.1537572009232648; ...
    0.3922302607491073; 0.4068688917779169; 0.5; 0.3236771501308581; 0.208966683984794; 0.1151076261389784; 0.25; 0.0002441406250000001; ...
    0.7895783779773412; ...
];
ProblemData = { ...
    [0; 1]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {0.5, 'k2_91'};
anchors_set = [0.5 0 1 0.25 0.75; 0.5 0 1 0.25 0.75];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'DTLZ3n2_mix';
PB.problem = 'DTLZ3n2';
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
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'concave';
PB.pf_expression = 'f1^2 + f2^2 = 1, f_i >= 0';
PB.ps_expression = 'x_i = 0.5 for i = m..n';
PB.ideal_point = [0;0];
PB.nadir_point = [1;1];
PB.reference_point_default = [1.1;1.1];
PB.continuous_front = 'whole';
PB.pareto_note = 'DTLZ3n2_mix: The front of the continuous problem is wholly in this one, so it is also its front. Quarter-circle PF, multimodal. Ref: Deb et al. (2002).';
PB.core = @(xh) DTLZ3n2_orig(xh);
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
    error('DTLZ3n2_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1), PB.centre_knots(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('DTLZ3n2_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('DTLZ3n2_mix: %s=%.16g is not one of its original values.', name, v); end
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
    error('DTLZ3n2_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('DTLZ3n2_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('DTLZ3n2_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('DTLZ3n2_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('DTLZ3n2_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('DTLZ3n2_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = DTLZ3n2_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ3 with M=2 and n=2.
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
% - Number of variables: 2 (fixed)
% - Number of objectives: 2 (fixed)
%   Bounds: x1 in [0,1], x2 in [0,1]
%
%
n = length(x);
if n ~= 2
    error('DTLZ3n2 requires exactly 2 variables, %d provided', n);
end
% Fixed parameters for this problem
M = 2;  % Number of objectives (fixed for DTLZ3n2)
k = n - M + 1;  % k = 2 - 2 + 1 = 1
x = x(:);
f = zeros(M, 1);
% Calculate g(x)
sum_term = 0;
for i = M:n
    sum_term = sum_term + ((x(i)-0.5)^2 - cos(20*pi*(x(i)-0.5)));
end
gx = 100 * (k + sum_term);
% Calculate objectives
f(1) = (1 + gx) * cos(0.5*pi*x(1));
f(2) = (1 + gx) * sin(0.5*pi*x(1));
end
