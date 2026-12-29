function varargout = DTLZ6n2_mix(varargin)
%DTLZ6N2_MIX  Self-contained mixed-variable MOO adaptation of DTLZ6n2.
%
% Source: DTLZ6n2, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,1] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_121}, 121 levels, permuted embedding in [0,1]
%
% Pareto front of this mixed problem: KNOWN (disconnected). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: wholly in this problem, so the two fronts are the same.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = DTLZ6n2_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = DTLZ6n2_mix(xcell)              % also valid; PB is memoized persistently
%   PD = DTLZ6n2_mix('ProblemData')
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
    'k2_91', 'k2_92', 'k2_93', 'k2_94', 'k2_95', 'k2_96', 'k2_97', 'k2_98', 'k2_99', 'k2_100', ...
    'k2_101', 'k2_102', 'k2_103', 'k2_104', 'k2_105', 'k2_106', 'k2_107', 'k2_108', 'k2_109', 'k2_110', ...
    'k2_111', 'k2_112', 'k2_113', 'k2_114', 'k2_115', 'k2_116', 'k2_117', 'k2_118', 'k2_119', 'k2_120', ...
    'k2_121'};
K2_embed  = [ ...
    0.7425044932503653; 0.1471329806411724; 0.1537572009232648; 0.1675192280672599; 0.1001345165815971; 0.2130013363524494; 1.023210550280666e-05; 0.01356553727584964; ...
    0.5708232608843693; 0.01705216174686891; 0.09498937770848064; 0.3236771501308581; 0.238160895593106; 0.001504461153181454; 0.4248496805467504; 0.9410464867688476; ...
    0.02546250015287328; 0.2837821315151189; 0.08517052080053805; 0.2295921660919542; 0.1343918815190893; 0.1406782951409983; 0.105438657720985; 0.09000184928308985; ...
    0.246913329624783; 0.2649737348600972; 0.04191070413949605; 0.03309178579435153; 0.02317506870324658; 0; 0.6456022116492058; 0.6000910806106846; ...
    0.08049396238517001; 0.0004869596985443575; 0.3033471183928589; 0.2934695194581322; 0.204976967755344; 0.5424055017249969; 0.009184223012847232; 0.3556248134675; ...
    0.004824241663310446; 0.01897194320777961; 0.06737830265435749; 0.1819742078053405; 0.05196708014027375; 0.1223187459465567; 0.3447805434727414; 0.05560207655106707; ...
    0.7093246032323672; 0.4370895578112912; 0.02787648702973483; 0.02101222243523014; 0.8293544104973307; 0.2558505765526843; 0.7939416847535639; 0.05938122426882986; ...
    0.4880912537018398; 0.1165294244813743; 0.5285131470833478; 0.847399618009957; 0.7765725275664881; 0.4495327038438292; 0.75; 0.2212060226325093; ...
    0.4128121120804482; 0.01053462357010396; 0.5148305986772841; 0.03589682359365735; 0.7258039497448974; 0.06330611194160086; 0.6770261159650239; 0.03041895460103605; ...
    0.3893400271206263; 0.0002850420866935585; 0.8841717865652724; 0.1282724624910471; 0.8115353718261809; 0.9029003603145904; 0.006801176275750971; 0.3341316620288669; ...
    0.03883587322248032; 0.5853504664669779; 0.3134159806964015; 0.5565085718564609; 0.25; 0.002570188697827454; 0.001995937933394686; 0.1109031749048234; ...
    0.3666654831080765; 0.001091943847216863; 0.400975885560678; 0.5013569413029385; 0.003981071705534973; 0.005763314178089755; 0.2742838933794407; 0.5; ...
    0.9801165368745665; 0.003230780506818012; 0.615045989763944; 5.400537661926498e-05; 0.04512305186817801; 0.1746594925489957; 0.1971317664392385; 0.4621800718612763; ...
    0.759427074016114; 0.07159933499747269; 0.04847461967901755; 0.0001429078287272895; 0.9218583284399169; 0.0007542720420681457; 0.4750326084529071; 0.1605522049340344; ...
    1; 0.01199426532890577; 0.661205270299008; 0.6930656086299476; 0.00794059357229376; 0.960465627023109; 0.377903555740975; 0.8656718072012205; ...
    0.07597072406443715; ...
];
ProblemData = { ...
    [0; 1]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {0.5, 'k2_96'};
anchors_set = [0.5 0 1 0.25 0.75; 0.5 0 1 0.25 0.75];

PB = struct();
PB.name = 'DTLZ6n2_mix';
PB.problem = 'DTLZ6n2';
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
PB.pf_expression = 'f2 = 4 - f1*(1 + sin(3*pi*f1)), f1 in [0,0.251411836088917] U (0.631626530700061,0.859400856644724] (2 segments)';
PB.ps_expression = 'x_i = 0 for i = m..n; x_1 in [0,0.251411836088917] U (0.631626530700061,0.859400856644724]';
PB.ideal_point = [0;2.3070043655015775];
PB.nadir_point = [0.859400856644724;4];
PB.reference_point_default = [0.9453409423611796;4.4];
PB.continuous_front = 'whole';
PB.pareto_note = 'DTLZ6n2_mix: The front of the continuous problem is wholly in this one, so it is also its front. Disconnected PF (2 segments); limits computed numerically. Numbering of the CEC 2002 paper; this is DTLZ7 in Deb et al. (2001, 2005). Ref: Deb et al. (2002).';
PB.core = @(xh) DTLZ6n2_orig(xh);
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
    error('DTLZ6n2_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('DTLZ6n2_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('DTLZ6n2_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('DTLZ6n2_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('DTLZ6n2_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('DTLZ6n2_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('DTLZ6n2_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('DTLZ6n2_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('DTLZ6n2_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = DTLZ6n2_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary 
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ6 with M=2 and n=2.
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
    error('DTLZ6n2 requires exactly 2 variables, %d provided', n);
end
% Fixed parameters for this problem
M = 2;  % Number of objectives (fixed for DTLZ6n2)
k = n - M + 1;  % k = 2 - 2 + 1 = 1
x = x(:);
f = zeros(M, 1);
% Calculate g(x)
sum_term = 0;
for i = M:n
    sum_term = sum_term + x(i);
end
gx = 1 + (9/k) * sum_term;
% Calculate objectives
f(1) = x(1);
f(2) = (1 + gx) * (2 - (x(1)/(1 + gx)) * (1 + sin(3*pi*x(1))));
end

