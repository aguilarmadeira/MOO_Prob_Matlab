function varargout = OKA1_mix(varargin)
%OKA1_MIX  Self-contained mixed-variable MOO adaptation of OKA1.
%
% Source: OKA1, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [1.55291427062,7.62200523018] -> orig [1.55291427062,7.62200523018]
%   x2   K labels {k2_1,...,k2_76}, 76 levels, permuted embedding in [-1.62620802141,5.79555495773]
%
% Pareto front of this mixed problem: KNOWN (disconnected). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = OKA1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = OKA1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = OKA1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [1.552914270615124; -1.626208021406409];
ub_orig = [7.6220052301799; 5.79555495773441];
lb_C_work = [1.552914270615124; -1.626208021406409];
ub_C_work = [7.6220052301799; 5.79555495773441];
var_types = {'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63', 'k2_64', 'k2_65', 'k2_66', 'k2_67', 'k2_68', 'k2_69', 'k2_70', ...
    'k2_71', 'k2_72', 'k2_73', 'k2_74', 'k2_75', 'k2_76'};
K2_embed  = [ ...
    4.240323911672163; -0.3512788732004617; -0.7357199346548943; -0.6652155253760835; -0.4346276106075626; 2.378651003185194; -0.8031109436286111; -0.08125561424610583; ...
    2.214928137451865; 1.31501848461788; -1.515590456450987; 1.178502598277638; -1.235210069539656; -1.580442114678848; 0.4374915409303088; 5.102908365524372; ...
    2.546373942140099; -1.35118522679741; 5.79555495773441; -1.191190394474958; 1.899371405894073; 0.2194802202043609; 1.455333850030025; 0.6698287788403949; ...
    -0.5147080665402262; -0.1746290088886358; -1.470260286827146; 3.445940781415205; 2.893929546475286; 0.5518531936142026; 3.83470794772311; -1.41561815949813; ...
    2.055177613375371; -1.315156708994173; -1.59171144330158; -1.625973404097808; 0.01553064813053462; -1.622931212919159; 4.880781171278613; 0.7914502103456218; ...
    -1.601170268765241; 3.638231059057325; -1.608912922522354; 4.662991092077961; -1.615042267316171; -1.144407762981569; 1.045756212852332; -1.444133990590741; ...
    -1.276515490853548; -1.384654117523566; 5.329397007267907; 2.084673468164; -1.094814727591065; 2.718124400441017; -0.9870134432839145; -1.5521277622669; ...
    -0.9287158721123913; 1.599478321988545; 1.747481188016688; 0.3267114785830749; -1.567274817999156; 0.115764518613827; 4.035397093828761; 3.257811230521064; ...
    -0.5915579210650592; 5.560271227015227; -0.8674291251423881; 3.073816278264162; -1.494057970694423; 4.449513588952208; -1.619672142041233; -1.042365013289952; ...
    -1.534923942225969; -1.624969703827595; -1.626208021406409; 0.9167489882095963; ...
];
ProblemData = { ...
    [1.552914270615124; 7.6220052301799]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {4.587459750397512, 'k2_52'};
anchors_set = [4.587459750397512 1.552914270615124 7.6220052301799; 2.084673468164 -1.626208021406409 5.79555495773441];

PB = struct();
PB.name = 'OKA1_mix';
PB.problem = 'OKA1';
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
PB.pf_expression = 'f1 = y1, f2 = sqrt(2*pi) - sqrt(f1) + 2*abs(y2 - 3*cos(y1) - 3)^(1/3), with y1 = cos(pi/12)*x1 - sin(pi/12)*x2 and y2 = sin(pi/12)*x1 + cos(pi/12)*x2, on the Pareto set (84 rows of MIXED_FRONTS.csv)';
PB.ps_expression = 'x2 = v, x1 between from and to, for the 84 rows of MIXED_FRONTS.csv (original coordinates)';
PB.ideal_point = [0;0.0831397488390091];
PB.nadir_point = [5.873296634645439;2.506628274631];
PB.reference_point_default = [6.911503837897546;2.7572911020941];
PB.continuous_front = 'part';
PB.pareto_note = 'OKA1_mix: For each f1, f2 is smallest at one of the values of the discrete variables, which gives an explicit function of f1; the front is where that function is smaller than at every smaller f1. The ends of the arcs were computed numerically. Next to the points where a cube-root term vanishes f2 is very sensitive to x1 (1e-15 in x1 gives 1e-5 in f2). The limits of the box are rounded, which also leaves about 1e-5 in f2 at f1 = 0; the ideal, nadir and reference points and the hypervolume are those of the exact formula. Rows with from = to are single points. In MIXED_FRONTS.csv, from_included and to_included say which ends of the arcs belong to the set.';
PB.core = @(xh) OKA1_orig(xh);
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
    error('OKA1_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('OKA1_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('OKA1_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('OKA1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('OKA1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('OKA1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('OKA1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('OKA1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('OKA1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = OKA1_orig(x)
% OKA1 function
%
%   As described by T. Okabe, Y. Jin, M. Olhofer, and B. Sendhoff. "On test
%   functions for evolutionary multi-objective optimization.", Parallel
%   Problem Solving from Nature, VIII, LNCS 3242, Springer, pp.792-802,
%   September 2004.
%
%   Test function OKA1.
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
%   Bounds: x1 in [1.55291427062,7.62200523018], x2 in [-1.62620802141,5.79555495773]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values
% Parameters
pi = 4*atan(1);
% Variables y
y = zeros(2,1);
y(1) = cos(pi/12)*x(1) - sin(pi/12)*x(2);
y(2) = sin(pi/12)*x(1) + cos(pi/12)*x(2);
% Objective function 1
f1 = y(1);
% Objective function 2
f2 = sqrt(2*pi) - sqrt(abs(y(1))) + 2*abs(y(2) - 3*cos(y(1)) - 3)^(1/3);
% Vector of objective functions
f = [f1; f2];
% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm
% Note: the constraints are
% 6*sin(pi/12) <= x(1) <= 6*sin(pi/12) + 2*pi*cos(pi/12)
% -2*pi*sin(pi/12) <= x(2) <= 6*cos(pi/12)
end

