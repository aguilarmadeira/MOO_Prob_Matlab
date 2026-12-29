function varargout = LRS1_mix(varargin)
%LRS1_MIX  Self-contained mixed-variable MOO adaptation of LRS1.
%
% Source: LRS1, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-50,50] -> orig [-50,50]
%   x2   K labels {k2_1,...,k2_129}, 129 levels, permuted embedding in [-50,50]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: KNOWN (convex). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: wholly in this problem, so the two fronts are the same.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = LRS1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = LRS1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = LRS1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [0.273603;0.269661];   % see centre_shift
lb_orig = [-50; -50];
ub_orig = [50; 50];
lb_C_work = [-50; -50];
ub_C_work = [50; 50];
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
    'k2_111', 'k2_112', 'k2_113', 'k2_114', 'k2_115', 'k2_116', 'k2_117', 'k2_118', 'k2_119', 'k2_120', ...
    'k2_121', 'k2_122', 'k2_123', 'k2_124', 'k2_125', 'k2_126', 'k2_127', 'k2_128', 'k2_129'};
K2_embed  = [ ...
    -21.38137958984433; 2.679137346529338; -28.08621162202772; -45.23764161358066; -49.7232812945899; 15.04548245590894; -48.01503847264797; -45.54898170580989; ...
    24.14542129780219; -47.16566442523813; -34.41377645567184; -37.39795295897247; -14.64234169067067; 1.39823847652486; -50; -40.01916985179861; ...
    -36.83058366324234; -31.75628027911944; 39.11681702569852; -49.82904646111293; -47.81911830161832; -32.44357329863548; -48.37503923510377; -38.48923738610216; ...
    37.37374717898069; -49.95829154686191; -27.30480646288703; -12.56296076735332; -49.98775984030022; -43.86746476682232; -48.20028783205928; -46.13517771610765; ...
    -28.85169333599752; 10.75416931226832; -48.69376180010467; -47.6123585659964; -24.0180981919344; 19.50859614645412; -8.194628337846211; -20.46929513192588; ...
    -24.86412174073619; -33.1155205099341; 40.88000458961923; -47.39459436524277; -43.10563344753749; 0.1356941302938495; -35.04028714926669; -26.50738459928511; ...
    -4.732463705135601; -49.99537440012661; 16.51400305027188; 42.66337566941981; -49.87114180558859; -35.65185600685451; -37.95080147705291; -19.54047550220031; ...
    28.95783779773411; -49.41747429442512; 5.296300024238242; 3.978466197050125; -5.904383949685432; -39.5233102483166; -48.83810184404548; -49.50636793961487; ...
    -49.21336460432719; -30.33526361843736; 48.13524321254928; 25.72995801545625; 44.46699574357947; 13.59605107800701; 9.361574572960983; -33.7722214040741; ...
    -49.3198823724249; 30.60131754536187; -16.65274287690137; -29.60134569069073; 33.94769581610689; -49.58680018502044; -36.24858661666224; -44.57778536670681; ...
    -1.108571617119949; 46.29092997450145; -49.77986146455273; -43.49305210681599; -15.65612311982676; -40.50106222915193; -46.41031764063427; -11.49719623952903; ...
    -46.67367915000204; -45.84811349006305; -2.33463516671479; 7.987780334600927; -41.8640905590053; 50; -22.27681615447831; -49.65901830651273; ...
    12.16563735329693; -49.9064742135392; -9.313110822208309; -48.53946991661012; -18.59483409964957; -49.9755859375; -44.91395485683381; 27.33407400883681; ...
    -17.63228498691419; -23.15569279617662; -39.01337008645994; -25.69385357944791; 32.26458106326298; -41.42340566409541; -49.09770181225556; -3.542573403574558; ...
    -42.29127600418106; 6.632713371074885; 18.00168402418183; -46.92541089306153; -13.61131517703066; 35.65072892638111; -7.058412525102455; 22.58039497448974; ...
    -10.41393994983448; -42.70508281039441; -49.99912361270523; -48.9726824316428; -40.96910210917843; 0; -44.22899926383196; -49.93539604978807; ...
    21.03480979740546; ...
];
ProblemData = { ...
    [-50; 50]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {0, 'k2_126'};
anchors_set = [0 -50 50; 0 -50 50];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'LRS1_mix';
PB.problem = 'LRS1';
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
PB.pf_type = 'convex';
PB.pf_expression = 'sqrt(f1) + sqrt(f2) = 2, f1 in [0,4]';
PB.ps_expression = 'x1 in [-2,0], x2 = 0';
PB.ideal_point = [0;0];
PB.nadir_point = [4;4];
PB.reference_point_default = [4.4;4.4];
PB.continuous_front = 'whole';
PB.pareto_note = 'LRS1_mix: The front of the continuous problem is wholly in this one, so it is also its front. The Pareto set is the segment between the two minimisers. Ref: Huband et al. (2006).';
PB.core = @(xh) LRS1_orig(xh);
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
    error('LRS1_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1), PB.centre_knots(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('LRS1_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = centre_shift_inverse((xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)), PB.centre_knots(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('LRS1_mix: %s=%.16g is not one of its original values.', name, v); end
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
    error('LRS1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('LRS1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('LRS1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('LRS1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('LRS1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('LRS1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = LRS1_orig(x)
% LRS1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example LRS1, see the previous cited paper for the original reference.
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
% - Number of variables: 2
% - Number of objectives: 2
%   Bounds: x1 in [-50,50], x2 in [-50,50]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values
% Objective function 1
f1 = x(1)^2 + x(2)^2;
% Objective function 2
f2 = (x(1)+2)^2 + x(2)^2;
% Vector of objective functions
f = [f1; f2];
% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm
end

