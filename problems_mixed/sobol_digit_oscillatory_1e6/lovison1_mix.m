function varargout = lovison1_mix(varargin)
%LOVISON1_MIX  Self-contained mixed-variable MOO adaptation of lovison1.
%
% Source: lovison1, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,3] -> orig [0,3]
%   x2   K labels {k2_1,...,k2_118}, 118 levels, permuted embedding in [0,3]
%
% Pareto front of this mixed problem: KNOWN (disconnected). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = lovison1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = lovison1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = lovison1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0; 0];
ub_orig = [3; 3];
lb_C_work = [0; 0];
ub_C_work = [3; 3];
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
    3.261934127592148e-05; 0.0004555816234476601; 0.9046804876436201; 0.01537939431624096; 0.03823700156436151; 0.3361321439592737; 0.1772560994578947; 0.04861849308456472; ...
    0.0009086971495072628; 0.4284332923250168; 1.278287176664752; 0.00348105177343406; 2.158318825320658; 1.641249202613761; 0.9991514290836097; 0.242190131303571; ...
    2.421008158556532; 2.531038676355791; 1.031863424437917; 1.433083413511269; 2.209451770049021; 0.03358375080791823; 0.01269141884543114; 0.3535526983973479; ...
    0.9670524973779679; 1.168907662682157; 0.008193608075576755; 0.06048142193141119; 0.2869205205540414; 2.818686852339701; 1.06519178401951; 3; ...
    1.729156346741337; 0.6284442985896638; 0.04324612269398479; 2.878392426971695; 2.058141295014857; 2.107882914167094; 0; 0.165667947984291; ...
    2.313819646371558; 0.001552398437455634; 1.866062329641615; 0.1336088218661744; 1.77411609207726; 1.316020359943755; 1.598295987558652; 0.5340412947370416; ...
    0.01029953531172876; 0.7592427120498018; 0.00479613230908645; 1.913054527214086; 2.759710022956151; 0.7871449490425644; 0.3714888460446413; 0.1545341926054856; ...
    0.3192228587731611; 1.514375586536538; 0.3028204633162183; 0.7319261141294173; 2.938829297174846; 0.705191589605854; 0.6790355397334463; 0.4901687740778931; ...
    0.1144369298383284; 0.02531413809181216; 0.1893037966893208; 0.123806444533339; 1.556005767720584; 1.099139782105464; 1.393415407071133; 0.5118308410628115; ...
    0.8744006717071372; 0.01837310141142501; 0.4484740035235484; 0.002404574224567781; 0.4690511554206985; 0.0001721659154311168; 1.241192754857798; 0.006362930933139828; ...
    0.08886857585149954; 0.05436127328444347; 0.2018161041936421; 1.133710667222925; 0.3899448571341478; 2.009091209954654; 1.204733967091896; 2.261284473845342; ...
    0.8447204423553104; 1.684868349802898; 0.0216817437970678; 0.1438495945820211; 0.2566099449397616; 2.64393233115926; 0.0292787544780554; 1.819750465817049; ...
    0.1054946368525574; 1.473402467443045; 0.4089249499187231; 0.8156363585113614; 0.6040017368249477; 2.701459375039694; 0.2282544040198725; 0.07388073499796978; ...
    0.9355633018697559; 0.06698571026191433; 0.5801229068826205; 1.5; 1.354395409324049; 0.2715185338812878; 2.587126300038526; 0.09697381063123173; ...
    0.2147980049924181; 0.6534543318656256; 0.08117292985270251; 2.367059981701252; 2.475666840539112; 1.960729884479192; ...
];
ProblemData = { ...
    [0; 3]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {1.5, 'k2_108'};
anchors_set = [1.5 0 3; 1.5 0 3];

PB = struct();
PB.name = 'lovison1_mix';
PB.problem = 'lovison1';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 2; PB.n = 2; PB.nobj = 2; PB.m = 2;
PB.var_types = var_types;
PB.type_counts = struct('C', 1, 'D', 0, 'K', 1);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor;
PB.anchors_set = anchors_set;
PB.K2_labels = K2_labels; PB.K2_embed = K2_embed;
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'disconnected';
PB.pf_expression = 'f1 = 1.05*x1^2 + 0.98*x2^2, f2 = 0.99*(x1-3)^2 + 1.03*(x2-2.5)^2, with x1 and x2 in the Pareto set (109 arcs, one for each row of MIXED_FRONTS.csv)';
PB.ps_expression = 'x2 = v, x1 between from and to, for the 109 rows of MIXED_FRONTS.csv (original coordinates)';
PB.ideal_point = [0;0.0006098657288294727];
PB.nadir_point = [15.45634777923801;15.3475];
PB.reference_point_default = [17.1325;16.88225];
PB.continuous_front = 'part';
PB.pareto_note = 'lovison1_mix: x2 takes only the values of the file; for each one the points that no other point of the mixed problem dominates form intervals of x1 whose ends are roots of equations of degree 2. In MIXED_FRONTS.csv, from_included and to_included say which ends of the arcs belong to the set.';
PB.core = @(xh) lovison1_orig(xh);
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
if ~iscell(xr) || numel(xr) ~= 2
    error('lovison1_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('lovison1_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('lovison1_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('lovison1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('lovison1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('lovison1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('lovison1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('lovison1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('lovison1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = lovison1_orig(x)
% LOVISON1 function
%
%   As described by A. Lovison in "A synthetic approach to multiobjective
%   optimization", http://arxiv.org/abs/1002.0093v1. Published as "Singular
%   Continuation: Generating Piecewise Linear Approximations to Pareto Sets via
%   Global Analysis", SIAM J. Optim. 21(2): 463-490, 2011.
%
%   Example 1.
%
%   In the above paper/papers the variables bounds were not set.
%   We considered 0<=x[i]<=3, i=1,2.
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
%   Bounds: x1 in [0,3], x2 in [0,3]
%
f1 = -(-1.05*x(1)^2 - 0.98*x(2)^2);
% Objective function 2
f2 = -(-0.99*(x(1)-3)^2 - 1.03*(x(2)-2.5)^2);
% Vector of objective functions
f = [f1; f2];
% This problem has no inequality constraints
end

