function varargout = Deb521b_mix(varargin)
%DEB521B_MIX  Self-contained mixed-variable MOO adaptation of Deb521b.
%
% Source: Deb521b, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,1] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_96}, 96 levels, permuted embedding in [0,1]
%
% Pareto front of this mixed problem: KNOWN (concave). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: wholly in this problem, so the two fronts are the same.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = Deb521b_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = Deb521b_mix(xcell)              % also valid; PB is memoized persistently
%   PD = Deb521b_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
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
    'k2_91', 'k2_92', 'k2_93', 'k2_94', 'k2_95', 'k2_96'};
K2_embed  = [ ...
    0.001321375798350546; 0.04059937688478518; 0.6820675571584567; 0.06803484700730726; 0.1109031749048234; 0.9019089339135611; 0.2693604333590938; 0.01845514065734253; ...
    0.4022123515713952; 0.702451902432026; 0.02671712083488079; 0.133089748211621; 1.792517264792991e-05; 0.359090075337462; 0.01191467962467751; 0.9749227300132601; ...
    0.02376486419777764; 0.01608943370425766; 0.6423450273207265; 0.3319145938801874; 0.9258787847301962; 0.8550654592205056; 0.1492064648321872; 0.6230033669555352; ...
    0.1040273379484068; 0.09740681636715973; 0.07342150716592087; 0; 0.0790490769389275; 0.006974263276109577; 0.05797203453671954; 9.460962844365367e-05; ...
    0.7657178460704521; 0.1410138091788021; 0.2934695194581322; 0.2464480773314094; 0.41722352944084; 0.5; 0.6620325092489989; 0.604005770435103; ...
    0.0332361074045697; 0.03681038225855787; 0.2247148483268117; 0.549059581438272; 0.02987292725326261; 0.02101222243523014; 0.0002503538985182282; 0.4971453529687259; ...
    0.004502599795680177; 0.4641957555296131; 0.2812643000660008; 0.2354351876110963; 0.01391077434369352; 0.5670356699013791; 0.0008530831378348473; 0.7442753469585948; ...
    0.5853504664669779; 0.2041427399101375; 0.3731476114383443; 0.1180370655357827; 0.1754212265745091; 0.003496595303951708; 0.0004993526126667409; 0.06288605607634637; ...
    0.04460662677520279; 0.2577557551057416; 0.2142847958876969; 0.008451375397415145; 0.1576702553144928; 0.3059782326992035; 0.09103882707891367; 0.1664076855615778; ...
    0.8321885967242209; 0.0488355835158962; 0.1942863623549652; 0.4805058100724487; 0.5314203873242429; 0.08492054021049603; 0.00263559889071551; 0.9502161858026857; ...
    0.72318726367402; 0.01009649496266274; 0.001912928084824587; 0.8783050300476408; 0.4325565311445844; 0.3875210381052053; 0.005659861340991263; 0.3453464144643033; ...
    0.4482132983794286; 0.7875164427381144; 0.3187925585292549; 0.5141162590386795; 0.1254317052296445; 0.05328961989724864; 0.8096728068600891; 1; ...
];
ProblemData = { ...
    [0; 1]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {0.5, 'k2_38'};
anchors_set = [0.5 0 1; 0.5 0 1];

PB = struct();
PB.name = 'Deb521b_mix';
PB.problem = 'Deb521b';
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
PB.pf_type = 'concave';
PB.pf_expression = 'f1 = x1, f2 = g*(1-(f1/g)^2), on g=1 (x2=0)';
PB.ps_expression = 'x2 = 0';
PB.ideal_point = [0;0];
PB.nadir_point = [1;1];
PB.reference_point_default = [1.1;1.1];
PB.continuous_front = 'whole';
PB.pareto_note = 'Deb521b_mix: The front of the continuous problem is wholly in this one, so it is also its front. Concave PF. Ref: Deb (1999).';
PB.core = @(xh) Deb521b_orig(xh);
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
    error('Deb521b_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('Deb521b_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('Deb521b_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('Deb521b_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('Deb521b_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('Deb521b_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('Deb521b_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('Deb521b_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('Deb521b_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = Deb521b_orig(x)
%###############################################################################
%
%   As described by K. Deb in "Multi-objective Genetic Algorithms: Problem
%   Difficulties and Construction of Test Problems", Evolutionary Computation 
%   7(3): 205-230, 1999.
%
%   Example 5.2.1 (Biased Search Space).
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
%   Bounds: x1 in [0,1], x2 in [0,1]
%
% Note: Same as Deb521a but with gamma = 1.0
%
M = 2; % Number of objectives (fixed)
% Check dimension
n = length(x);
if n ~= 2
    error('Deb521b requires exactly 2 variables, %d provided', n);
end
% Ensure x is a column vector
x = x(:);
% Parameters
gamma = 1.0;  % Different from Deb521a where gamma = 0.25
% Initialize objectives
f = zeros(M, 1);
% Function f1
ff1 = x(1);
% g function
gx = 1 + x(2)^gamma;
% h function
h = 1 - (ff1/gx)^2;
% Objective functions
f(1) = ff1;
f(2) = gx * h;
end

