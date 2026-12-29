function varargout = BK1_mix(varargin)
%BK1_MIX  Self-contained mixed-variable MOO adaptation of BK1.
%
% Source: BK1, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-5,10] -> orig [-5,10]
%   x2   K labels {k2_1,...,k2_118}, 118 levels, permuted embedding in [-5,10]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: KNOWN (disconnected). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = BK1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = BK1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = BK1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [0.450391;0.635666];   % see centre_shift
lb_orig = [-5; -5];
ub_orig = [10; 10];
lb_C_work = [-5; -5];
ub_C_work = [10; 10];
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
    'k2_91', 'k2_92', 'k2_93', 'k2_94', 'k2_95', 'k2_96', 'k2_97', 'k2_98', 'k2_99', 'k2_100', ...
    'k2_101', 'k2_102', 'k2_103', 'k2_104', 'k2_105', 'k2_106', 'k2_107', 'k2_108', 'k2_109', 'k2_110', ...
    'k2_111', 'k2_112', 'k2_113', 'k2_114', 'k2_115', 'k2_116', 'k2_117', 'k2_118'};
K2_embed  = [ ...
    -4.053481016553396; 10; -3.565397397229793; -3.142555769776793; -4.756907534577176; -1.857778507051681; -1.604822301332768; 4.330311648208076; ...
    -4.891591281014661; 4.565272636070429; 4.098752329085247; -2.549156129610534; -4.995456514252464; -3.990919479031789; -3.319339280203632; -1.47404205197073; ...
    -0.6279966414643141; -4.873429309540939; 1.205963774288992; 1.967077035355664; -1.064275254787178; 7.378334202695561; 3.645781733706684; 1.771977046620244; ...
    -4.555657120742502; 2.165417067556346; -5; 9.391962134858474; -3.858727979900638; -4.832081245960409; -4.992238007812722; -4.999139170422844; ...
    7.655193381778956; -0.4765975617818992; 2.5; 6.56909823185779; -3.716950275301192; 0.3259589200975501; 0.8445383134107862; 0.6685533361146252; ...
    -4.936542905772844; 5.539414570835469; -2.329793526314792; 6.306422369226709; -4.968185345334301; -4.380967777333304; -2.440845794685942; -4.959031959622116; ...
    -3.789049343482145; 9.694146485874231; -0.7763977882234476; 2.991479937793262; -4.987977128877161; -4.227329036972572; 5.290706475074282; -4.853606227609723; ...
    -4.171660260078545; -3.23223650801326; -4.113719502710526; -0.004242854581951505; -4.948502323441356; 7.10504079278266; 3.424341749014491; -2.857833538374916; ...
    6.835299908506258; 0.495698910527322; -4.923103028418796; -3.92600997503791; 5.045456049773271; -4.331955890669128; -3.403885706134194; 1.580101799718775; ...
    -4.697592890342944; 2.571877932682688; 1.391435883323758; 8.798550114780754; -2.654744222896507; -0.1647375131101603; -4.630596325010151; 2.78002883860292; ...
    -2.099385465586898; 8.507296875198472; 8.219661655796301; -3.485897683418909; -1.732728340671871; 6.047258850245104; -1.203786439750991; -4.472526815737213; ...
    -4.783769386530076; -4.976019338454567; -4.908134492942875; 5.791594126603293; -4.427815350808358; -2.955375250406385; 1.02366983545948; -4.728193633577782; ...
    -4.515130946843842; -4.594135350736487; 9.093434261698505; 3.206246013068805; -3.642407330593561; -4.280752027089894; -4.808814992178193; 3.8705804603863; ...
    4.80364942239596; -1.979991315875261; -0.3221834906512209; 2.367012337215225; -1.340369429352914; -4.98259474113283; -4.999836903293621; -4.997722091882761; ...
    -4.665071448690428; 0.159317122189587; -2.757629982382258; 7.935631500192631; -0.9218182074431933; -3.050275714329261; ...
];
ProblemData = { ...
    [-5; 10]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {2.5, 'k2_35'};
anchors_set = [2.5 -5 10; 2.5 -5 10];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'BK1_mix';
PB.problem = 'BK1';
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
PB.pf_type = 'disconnected';
PB.pf_expression = 'f1 = x1^2 + x2^2, f2 = (x1-5)^2 + (x2-5)^2, with x1 and x2 in the Pareto set (27 arcs, one for each row of MIXED_FRONTS.csv)';
PB.ps_expression = 'x2 = v, x1 between from and to, for the 27 rows of MIXED_FRONTS.csv (original coordinates)';
PB.ideal_point = [1.800181500358688e-05;0.00206625246099005];
PB.nadir_point = [50.45662675019369;50.04244654763452];
PB.reference_point_default = [55;55];
PB.continuous_front = 'part';
PB.pareto_note = 'BK1_mix: x2 takes only the values of the file; for each one the points that no other point of the mixed problem dominates form intervals of x1 whose ends are roots of equations of degree 2. In MIXED_FRONTS.csv, from_included and to_included say which ends of the arcs belong to the set.';
PB.core = @(xh) BK1_orig(xh);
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
    error('BK1_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1), PB.centre_knots(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('BK1_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = centre_shift_inverse((xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)), PB.centre_knots(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('BK1_mix: %s=%.16g is not one of its original values.', name, v); end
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
    error('BK1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('BK1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('BK1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('BK1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('BK1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('BK1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = BK1_orig(x)
%###############################################################################
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example BK1, see the previous cited paper for the original reference.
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
% - Number of variables: 2
% - Number of objectives: 2
%   Bounds: x1 in [-5,10], x2 in [-5,10]
%
%
M = 2; % Number of objectives (fixed)
% Check dimension
n = length(x);
if n ~= 2
    error('BK1 requires exactly 2 variables, %d provided', n);
end
% Ensure x is a column vector
x = x(:);
% Initialize objectives
f = zeros(M, 1);
% Objective functions
f(1) = x(1)^2 + x(2)^2;
f(2) = (x(1)-5)^2 + (x(2)-5)^2;
end

